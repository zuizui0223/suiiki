"""Independent public fish-position panels, with a common state-history benchmark.

Do not fill gaps, infer travel paths, or classify tags as alive based on the
future outcome. All model choices and observation windows fixed before fit.
"""
import argparse,datetime as dt,hashlib,json,math,re
from collections import Counter,defaultdict
from pathlib import Path
from urllib.parse import quote
import requests
import numpy as np
import pandas as pd
from sklearn.feature_extraction import DictVectorizer
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import GroupKFold
from threadpoolctl import threadpool_limits
from fish_residence_audit import seq_features,ORDER
from fish_flow_history import write
from fish_sequence_memory import panel as cod_panel,score,compare

RECORD=5025223
FILES={
 "carp":("carp positions.csv","b37e02fc5acf387fdb50d0c9ab2eb833","carp meta data.csv","9cc54b3f3300b7c2ee510e54546a6a47"),
 "tench":("tench positions.csv","606810f6f75ba616092568418d10a6be","tench metadata.csv","0230cb03163d4696ac1278b4beb15e21")}
WINDOW_START=pd.Timestamp("2015-09-08")
WINDOW_END=pd.Timestamp("2015-10-16")
GRAINS=(50,100)
STEPS=(24,6)
ALIASES={
 "id":("fishid","fish","id","tagid","tag","transmitterid","transmitter","tagcode","fishnumber","fishno","fishcode","tagname","fishname","individual","individualid","transmittercode","tagidentifier","tagserial","code"),
 "stamp":("datetime","timestamp","datetimeutc","datetimegmt","localdatetime","datetimecest","dttm","time","dateandtime","posixtime"),
 "date":("date","day","localdate"),
 "clock":("time","timeofday","clock","localtime","timeutc"),
 "x":("x","utmx","utmeasting","easting","xutm","xcoord","xcoordinate","east","xposition","positionx"),
 "y":("y","utmy","utmnorthing","northing","yutm","ycoord","ycoordinate","north","yposition","positiony")}
def norm(s):return re.sub(r"[^a-z0-9]","",str(s).lower())
def choose(cols,role,required=True):
    hit=[c for c in cols if norm(c) in ALIASES[role]]
    if len(hit)==1:return hit[0]
    if not hit and not required:return None
    raise ValueError(f"Unresolved {role}: candidates={hit}; schema={list(cols)}")
def download(name,md5,out):
    url=f"https://zenodo.org/records/{RECORD}/files/{quote(name)}?download=1"
    p=out/name
    h=hashlib.md5();sha=hashlib.sha256();size=0
    with requests.get(url,timeout=(20,180),stream=True) as r:
        r.raise_for_status()
        with p.open("wb") as f:
            for b in r.iter_content(1024*1024):
                if b:f.write(b);h.update(b);sha.update(b);size+=len(b)
    if h.hexdigest()!=md5:raise ValueError(f"Source fingerprint changed: {name}")
    return p,{"url":url,"bytes":size,"md5":md5,"sha256":sha.hexdigest()}
def get_schema(p):
    # Detect delimiter via the header; use explicit, unambiguous aliases.
    df=pd.read_csv(p,sep=None,engine="python",nrows=0,encoding="utf-8-sig")
    cols=list(df.columns);print("POSITION_SCHEMA "+json.dumps(cols),flush=True)
    header=p.open(encoding="utf-8-sig").readline()
    import csv
    sep=csv.Sniffer().sniff(header,delimiters=",;\t").delimiter
    m={k:choose(cols,k) for k in ("id","x","y")}
    date=choose(cols,"date",False);clock=choose(cols,"clock",False)
    stamp=choose(cols,"stamp",False)
    if date is not None and clock is not None and (stamp is None or stamp==clock):
        m.update({"date":date,"clock":clock})
    elif stamp is not None:
        m["stamp"]=stamp
    else:
        raise ValueError("No unambiguous timestamp column or date+time pair")
    return sep,m
def strings(df,m):
    if "stamp" in m:return df[m["stamp"]].astype("string").str.strip()
    return df[m["date"]].astype("string").str.strip()+" "+df[m["clock"]].astype("string").str.strip()
def parser(series):
    # The original paper fixes the field campaign in 2015, but does not
    # define a CSV locale. Accept a single full parser; do not resolve
    # month/day ambiguity by choosing the parser that yields more outcomes.
    z=series.dropna().unique()[:100000]
    if not len(z):raise ValueError("Empty timestamps")
    u=pd.Series(z,dtype="string");parsed=[]
    fmts=["ISO8601","%d/%m/%Y %H:%M:%S","%m/%d/%Y %H:%M:%S",
          "%d/%m/%Y %H:%M:%S.%f","%m/%d/%Y %H:%M:%S.%f",
          "%d.%m.%Y %H:%M:%S","%d-%m-%Y %H:%M:%S",
          "%d-%b-%Y %H:%M:%S","%Y/%m/%d %H:%M:%S",
          "%d/%m/%Y %H:%M","%m/%d/%Y %H:%M"]
    for f in fmts:
        q=pd.to_datetime(u,format=f,errors="coerce")
        if not q.isna().any() and not any(q.equals(old) for _,old in parsed):
            parsed.append((f,q))
    print("POSITION_TIME_FORMAT_AUDIT "+json.dumps({"unique_test_dates":len(u),"distinct_full_parses":len(parsed),"formats":[p[0] for p in parsed]}),flush=True)
    if len(parsed)!=1:raise ValueError("Timestamp format needs source-specific audit")
    return parsed[0][0]
def day_positions(path):
    sep,m=get_schema(path)
    fields=list(dict.fromkeys(m.values()))
    groups={s:{} for s in STEPS};counts=Counter();fmt=None;lo=hi=None;ids=set()
    xmin=ymin=float("inf");xmax=ymax=float("-inf")
    utm_like=0
    # Chunking avoids retaining millions of positions; choose closest to
    # prespecified clock time (ties earlier timestamp, then x,y).
    for df in pd.read_csv(path,sep=sep,usecols=fields,chunksize=250000,dtype="string",encoding="utf-8-sig"):
        counts["source_rows"]+=len(df)
        s=strings(df,m)
        if fmt is None:fmt=parser(s)
        t=pd.to_datetime(s,format=fmt,errors="coerce")
        if getattr(t.dt,"tz",None) is not None:
            t=t.dt.tz_localize(None) # retain source clock, not a timezone inference
        x=pd.to_numeric(df[m["x"]],errors="coerce")
        y=pd.to_numeric(df[m["y"]],errors="coerce")
        i=df[m["id"]].str.strip()
        good=t.notna()&i.notna()&i.ne("")&np.isfinite(x)&np.isfinite(y)
        counts["invalid"]+=int((~good).sum())
        if good.any():
            mn,mx=t[good].min(),t[good].max()
            lo=mn if lo is None else min(lo,mn);hi=mx if hi is None else max(hi,mx)
        d=pd.DataFrame({"fish":i[good],"time":t[good],"x":x[good],"y":y[good]})
        d=d[(d.time>=WINDOW_START)&(d.time<WINDOW_END)].copy()
        counts["common_period_rows"]+=len(d)
        ids.update(d.fish.unique())
        if not len(d):continue
        # Source dictionary explicitly specifies metric UTM x/y. Absolute
        # coordinate origin may have been shifted; do not reject translated
        # coordinates or guess a scale from outcomes. Preserve source origin.
        xmin=min(xmin,float(d.x.min()));xmax=max(xmax,float(d.x.max()))
        ymin=min(ymin,float(d.y.min()));ymax=max(ymax,float(d.y.max()))
        utm_like+=int((d.x.between(100000,900000)&d.y.between(0,10000000)).sum())
        for step in STEPS:
            q=d.copy()
            if step==24:
                q["clock"]=q.time.dt.floor("D")+pd.Timedelta(hours=12)
                band=7200
            else:
                q["clock"]=(q.time+pd.Timedelta(hours=3)).dt.floor("6h")
                band=3600
            q["lag"]=(q.time-q.clock).abs().dt.total_seconds()
            q=q[(q.lag<=band)&(q.clock>=WINDOW_START)&(q.clock<WINDOW_END)]
            if not len(q):continue
            sizes=q.groupby(["fish","clock"],sort=False).size()
            r=q.sort_values(["fish","clock","lag","time","x","y"]).drop_duplicates(["fish","clock"])
            for z in r.itertuples(index=False):
                k=(str(z.fish),z.clock)
                v=(float(z.lag),z.time,float(z.x),float(z.y))
                n=int(sizes.loc[(z.fish,z.clock)])
                prev=groups[step].get(k)
                groups[step][k]=(v,n) if prev is None else (min(v,prev[0]),prev[1]+n)
    if not counts["common_period_rows"]:raise ValueError("No positions in prespecified common period")
    extent={"x_span_m":xmax-xmin,"y_span_m":ymax-ymin,"conventional_absolute_utm_range_rows":utm_like,
            "common_period_rows":counts["common_period_rows"],
            "unit_basis":"published dataset usage notes: UTM x and y in metres; no coordinate rescaling"}
    print("POSITION_METRIC_EXTENT "+json.dumps(extent,allow_nan=False),flush=True)
    # A small lake must have a finite, locally plausible metric footprint.
    # This is a fail-closed diagnostic, not removal of distant detections.
    if not 100<=max(extent["x_span_m"],extent["y_span_m"])<=10000:
        raise ValueError("Metric extent inconsistent with documented small-lake positions; inspect source")
    if counts["invalid"]>counts["source_rows"]*.01:
        raise ValueError("More than 1% invalid timestamps/coordinates/IDs: inspect source")
    receipt={"schema":m,"delimiter":sep,"time_format":fmt,"source_rows":counts["source_rows"],
            "invalid_rows":counts["invalid"],"common_period_rows":counts["common_period_rows"],
            "common_period_tags":len(ids),"date_range":[str(lo),str(hi)],
            "clock_note":"source timestamps; exact timezone provenance not assumed",
            "metric_extent":extent,
            "selected_observations":{str(k):len(v) for k,v in groups.items()}}
    print("POSITION_DAILY_RECEIPT "+json.dumps(receipt,allow_nan=False),flush=True)
    return groups,receipt
def cell(x,y,grain,offset):
    return str(math.floor((x-offset*grain)/grain))+":"+str(math.floor((y-offset*grain)/grain))
def make_row(fish,t,origin,past,y,daycount,effort=None,controls=None):
    b=Counter(past);q=seq_features(past,origin)
    date=pd.Timestamp(t)
    # Dimensionless controls available at t. Never use future count or
    # next-state position as a predictor.
    d={"fish":str(fish),"date":date.strftime("%Y-%m-%d"),"time":date,
       "origin":origin,"y":int(y),"count":b,"prior_distinct":len(b),
       "prior_current":b[origin],"effort":effort,"day_index":daycount,
       "controls":controls or {},**q}
    return d
def make_positions(obs,grain,step,offset):
    look={k:(cell(v[0][2],v[0][3],grain,offset),v[1]) for k,v in obs.items()}
    rows=[]
    for (fish,t),(o,n) in sorted(look.items()):
        dates=[t-pd.Timedelta(hours=step*k) for k in range(7,0,-1)]
        prev=[look.get((fish,d)) for d in dates]
        nxt=look.get((fish,t+pd.Timedelta(hours=step)))
        if nxt is None or any(x is None for x in prev):continue
        # Exact scheduled time differences; no bridging absent observations.
        controls={"log_current_fixes":math.log1p(n),"log_prior_fixes":math.log1p(np.mean([x[1] for x in prev])),
                  "time_sin":math.sin(2*math.pi*t.hour/24),"time_cos":math.cos(2*math.pi*t.hour/24),
                  "weekday_sin":math.sin(2*math.pi*t.dayofweek/7),"weekday_cos":math.cos(2*math.pi*t.dayofweek/7)}
        rows.append(make_row(fish,t,o,[x[0] for x in prev],o!=nxt[0],(t-WINDOW_START).total_seconds()/86400,
                             controls=controls))
    return rows
def cod():
    from fish_flow_history import acquire,strict_dates,present
    f,h=acquire("fish"),acquire("hydro")
    _,rows,_=cod_panel(f,h)
    if len(rows)!=68665:raise ValueError("Frozen cod rows changed")
    dates,_=strict_dates([r["Date"] for r in f],"fish")
    lookup={(str(r["FishID"]).strip(),d):str(r["Location"]).strip() for d,r in zip(dates,f) if present(r["Location"])}
    out=[]
    for r in rows:
        t=dt.date.fromisoformat(r["date"])
        past=[lookup[(r["fish"],t-dt.timedelta(days=k))] for k in range(7,0,-1)]
        # Include the site-specific current and antecedent flow controls.
        controls={k:r[k] for k in ("lf","lf2","lf3","sin1","cos1","sin2","cos2","change")}
        controls["regime"]=r["regime"]
        out.append(make_row(r["fish"],t,r["origin"],past,r["y"],0,controls=controls))
    return out

def encode(r,model):
    # Exact labelled inventory, represented in a sparse dictionary;
    # dictionary vocabularies are fitted on training observations only.
    z={"fish":r["fish"],"origin":r["origin"],"season_sin":math.sin(2*math.pi*r["time"].dayofyear/365.2425),
       "season_cos":math.cos(2*math.pi*r["time"].dayofyear/365.2425),"study_day":r["day_index"]/38,**r["controls"]}
    if model!="current":
        z.update({"inv:"+k:v/7 for k,v in r["count"].items()})
        z.update({"distinct":r["prior_distinct"]/7,"current_count":r["prior_current"]/7})
    if model in ("residence","earlier","reference"):
        z.update({k:r[k] for k in ("tenure","last_state","previous_distinct")})
    if model in ("earlier","reference"):
        z.update({k:r[k if model=="earlier" else "alt_"+k]/(28 if k=="switch_recency" else 7) for k in ORDER})
    return z
def folds_for(rows,split,step):
    groups=np.asarray([r["fish"] for r in rows]);y=np.asarray([r["y"] for r in rows])
    if split=="fish":
        return [(k,tr,te) for k,(tr,te) in enumerate(GroupKFold(5).split(np.zeros(len(rows)),y,groups),1)]
    t=np.array([r["time"].value for r in rows],np.int64);dates=sorted({r["date"] for r in rows})
    # Five chronological date blocks; purge all overlapping 9-sample windows.
    delta=pd.Timedelta(hours=8*step).value
    folds=[]
    for k,block in enumerate(np.array_split(dates,5),1):
        if not len(block):continue
        begin=pd.Timestamp(str(block[0])).value;end=(pd.Timestamp(str(block[-1]))+pd.Timedelta(days=1)).value
        tr=np.flatnonzero((t<begin-delta)|(t>=end+delta));te=np.flatnonzero((t>=begin)&(t<end))
        if not len(te) or len({rows[i]["date"] for i in tr})<5:return None
        folds.append((k,tr,te))
    return folds
def fit(rows,split,step):
    n=len(rows);changed=sum(r["y"] for r in rows);fish=len({r["fish"] for r in rows})
    base={"rows":n,"fish":fish,"dates":len({r["date"] for r in rows}),"changes":changed,
          "contrast_rows":sum(r["contrast"] for r in rows),
          "contrast_changes":sum(r["contrast"]*r["y"] for r in rows)}
    if fish<10 or min(changed,n-changed)<30 or base["dates"]<10:
        return {**base,"status":"NOT_EVALUABLE_SAMPLE_GATE"}
    folds=folds_for(rows,split,step)
    if not folds:return {**base,"status":"NOT_EVALUABLE_PURGED_DATES"}
    y=np.array([r["y"] for r in rows]);ys=np.zeros(n,int)
    dc=Counter(r["date"] for r in rows);w=np.asarray([1/dc[r["date"]] for r in rows])
    for k,tr,te in folds:
        if len(set(y[tr]))!=2:return {**base,"status":"NOT_EVALUABLE_TRAIN_CLASS"}
        ys[te]=k
    if (ys==0).any():raise ValueError("Incomplete fold coverage")
    scores={}
    for name in ("current","inventory","residence","earlier","reference"):
        x=[encode(r,name) for r in rows];pred=np.full(n,np.nan)
        for k,tr,te in folds:
            v=DictVectorizer(sparse=True)
            a=v.fit_transform([x[i] for i in tr]);b=v.transform([x[i] for i in te])
            model=LogisticRegression(C=1.,max_iter=2000,solver="lbfgs")
            with threadpool_limits(limits=1):
                model.fit(a,y[tr],sample_weight=w[tr]*len(tr)/w[tr].sum())
                pred[te]=model.predict_proba(b)[:,1]
        if not np.isfinite(pred).all():raise ValueError("Incomplete held-out predictions")
        scores[name]=score(y,pred,w,ys)
    contrasts={k:compare(scores,a,b) for k,a,b in (
        ("inventory","inventory","current"),("residence","residence","inventory"),
        ("earlier_vs_residence","earlier","residence"),("earlier_vs_reference","earlier","reference"))}
    for v in contrasts.values():
        v["folds_improved"]=v.pop("years_improved");v["folds"]=v.pop("years")
        v["by_fold_delta"]=v.pop("by_year_delta")
    return {**base,"status":"EVALUATED","split":split,"scores":{k:{"log_loss":v["log_loss"],"brier":v["brier"]} for k,v in scores.items()},
            "contrasts":contrasts,"residence_gate":contrasts["residence"]["descriptive_gate"],
            "earlier_order_gate":all(contrasts[k]["descriptive_gate"] for k in ("earlier_vs_residence","earlier_vs_reference"))}

def run(species,out):
    out.mkdir(parents=True,exist_ok=True)
    if species=="cod":
        rows=cod();result={"species":species,"source":"10.6084/m9.figshare.16945750.v1","panels":{}}
        result["panels"]["released_states_24h"]={s:fit(rows,s,24) for s in ("fish","date")}
    else:
        name,md5,meta,metamd5=FILES[species]
        path,src=download(name,md5,out)
        mp,mr=download(meta,metamd5,out)
        # Metadata only: decode losslessly; German text in the small original
        # metadata CSV may use a Western European encoding. No metadata
        # fields are used for position selection or as model covariates.
        for enc in ("utf-8-sig","cp1252"):
            try:
                mp.read_bytes().decode(enc,errors="strict")
                mr["columns"]=list(pd.read_csv(mp,sep=None,engine="python",nrows=0,encoding=enc).columns)
                mr["encoding"]=enc
                break
            except UnicodeDecodeError:
                continue
        if "columns" not in mr:raise ValueError("Metadata encoding unresolved")
        positions,receipt=day_positions(path)
        result={"species":species,"source":"10.5061/dryad.4pr3r","file":src,"metadata_file":mr,
                "position_receipt":receipt,"panels":{}}
        for step in STEPS:
            for grain in GRAINS:
                for offset in (0.,.5):
                    rows=make_positions(positions[step],grain,step,offset)
                    tag=f"{step}h_{grain}m_offset{offset}"
                    q={"all":{s:fit(rows,s,step) for s in ("fish","date")}}
                    # Past-only mobility screen. Not proof of tag survival.
                    q["prior_active"]={"fish":fit([r for r in rows if r["prior_distinct"]>=2],"fish",step)}
                    result["panels"][tag]=q
                    print("CROSS_SYSTEM_PANEL "+json.dumps({"species":species,"panel":tag,"result":q},allow_nan=False),flush=True)
    result["scope"]="conditional observed-position-state prediction; not migration, cognition, or causal environment effect; German species share one experimental lake"
    write(out/f"comparison_{species}.json",result)
    print("CROSS_SYSTEM_SUMMARY "+json.dumps(result,allow_nan=False),flush=True)
def tests():
    t=pd.Timestamp("2015-09-12 12:00")
    r=make_row("i",t,"a",list("bcdbbaa"),True,4)
    assert r["prior_current"]==2 and r["tenure"]=="2"
    assert all(k in encode(r,"earlier") for k in ORDER)
    assert set(encode(r,"earlier"))==set(encode(r,"reference"))
    assert fit([],"fish",24)["status"]=="NOT_EVALUABLE_SAMPLE_GATE"
    # A NumPy string scalar from array_split must be converted to Python str.
    toy=[{"fish":"i","date":t.strftime("%Y-%m-%d"),"time":t,"y":0} for t in pd.date_range("2015-01-01",periods=60)]
    ff=folds_for(toy,"date",24)
    assert len(ff)==5 and sum(len(te) for k,tr,te in ff)==60
    for k,tr,te in ff:
        assert not set(tr)&set(te)
    print("Common state inventory and suffix-reference tests passed",flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--species",choices=["cod","carp","tench"]);p.add_argument("--out",type=Path);p.add_argument("--self-test",action="store_true")
    a=p.parse_args()
    if a.self_test:tests()
    else:run(a.species,a.out)
