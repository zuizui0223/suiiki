"""Seasonal fixed-path opportunity; no biological fit until contrast support exists.

Keep endpoint months fixed, enumerate every interior permutation (1 or 24).
All candidate donors retained; unmapped paths remain unknown. Class 0 is a
restrictive modeled continuous-flow proxy, not observed passability.
"""
import argparse,csv,gzip,hashlib,itertools,json,zipfile
from collections import Counter,defaultdict
from pathlib import Path
import numpy as np
import pandas as pd
import requests
from rivfishtime_dryver_inventory import sha,API,FILES
from rivfishtime_dryver_temporal import reachable,MODES,MONTHS,ARCHIVE_SHA,NATIVE_SHA
from rivfishtime_eu_network import load_frame,rebuild_events,COUNTRIES,write
from rivfishtime_seasonal_frame import complete_months,qnum,yq,PATH_SHA

SEASON_SHA="b4fdae7ae5d9790b0dd10f54ed7f13df6d009f027cdf3836e63f7f63cdc9a0a4"
VALID_ID_SHA="9e079164f11ce04fac80af4ca42916bc76c2e36e78e29503b1e8e73ce97dbc21"
MEMBER="results/reach_output/res_nets_mat_dt.fst"
def read(p):return json.loads(p.read_text())
def require(ok,why):
    if not ok:raise ValueError(why)
def permutations(n):
    return [(0,*p,n-1) for p in itertools.permutations(range(1,n-1))]
def exposure(x):
    require(x.shape[1] in (3,6) and np.all(x<=4),"Invalid seasonal state window")
    wet=x==0
    order=permutations(x.shape[1])
    return np.array([reachable(wet[:,p]) for p in order],bool),bool(wet.any(axis=1).all()),bool(wet.all(axis=0).any()),bool((~wet).any())

def inputs(season,temporal):
    a=season/"seasonal_candidate_edges.csv.gz"
    b=temporal/"native_paths.jsonl.gz"
    require(sha(a)==SEASON_SHA and sha(b)==PATH_SHA,"Frozen input hash mismatch")
    e=pd.read_csv(a,dtype=str,keep_default_na=False)
    require(len(e)==61561 and not e.duplicated(["source_series","target_series","year0","quarter0","lag_quarters"]).any(),"Seasonal edge identity")
    e=e[e.source_country.isin(COUNTRIES)&e.target_country.isin(COUNTRIES)]
    require(len(e)==53487,"European edge count")
    paths={}
    with gzip.open(b,"rt",encoding="utf-8") as f:
        for line in f:
            z=json.loads(line);k=(z["series_a"],z["series_b"])
            require(k not in paths,"Duplicate path")
            paths[k]=z
    require(len(paths)==38710,"Original native path inventory")
    return e,paths
def route(e,paths):
    y,q,lag=int(e.year0),int(e.quarter0),int(e.lag_quarters)
    start,n,period=complete_months(y,q,lag)
    require(n==int(e.complete_intervening_months) and period==bool(int(e.native_month_period_supported)),"Date mismatch")
    k=tuple(sorted((e.source_series,e.target_series)));p=paths.get(k)
    status="not_in_annual_pair_frame" if p is None else p["status"]
    require(status==e.annual_native_path_status,"Path status changed")
    if not period:return None,start,n,"outside_monthly_period"
    if p is None or status not in MODES:return None,start,n,status
    if p.get("missing_prediction_reaches")!=0:return None,start,n,"missing_path_prediction"
    path=tuple(p["path"] if e.source_series==k[0] else reversed(p["path"]))
    require(len(path)>0,"Empty route")
    return path,start,n,"evaluated"

def prepare(season,temporal,work,out):
    e,paths=inputs(season,temporal);needed=set();known=0
    for row in e.itertuples(index=False):
        p,_,_,_=route(row,paths)
        if p is not None:needed.update(p);known+=1
    require(known==13610 and 0<len(needed)<=18862,"Frozen reusable path count or reach budget")
    np.asarray(sorted(needed),dtype="<i4").tofile(work/"needed_ids.i32")
    # Only the forecast archive is needed. Do not redownload geometry or reroute.
    r=requests.get(API,timeout=(15,45));r.raise_for_status();m=r.json()
    require(m.get("doi")=="10.6084/m9.figshare.24591807.v1","Source DOI")
    fid,size,md5=FILES["results.zip"]
    hits=[f for f in m["files"] if f["name"]=="results.zip"]
    require(len(hits)==1 and (int(hits[0]["id"]),int(hits[0]["size"]),hits[0]["supplied_md5"])==(fid,size,md5),"Source manifest changed")
    p=work/"results.zip";h=hashlib.md5();n=0
    with requests.get(f"https://ndownloader.figshare.com/files/{fid}",stream=True,timeout=(30,120)) as response:
        response.raise_for_status()
        with p.open("wb") as f:
            for chunk in response.iter_content(1024*1024):
                n+=len(chunk);require(n<=size,"Archive byte cap");h.update(chunk);f.write(chunk)
    require(n==size and h.hexdigest()==md5 and sha(p)==ARCHIVE_SHA["results.zip"],"Forecast archive checksum")
    fst=work/"native.fst"
    with zipfile.ZipFile(p) as z:
        matches=[i for i in z.infolist() if i.filename==MEMBER]
        require(len(matches)==1 and matches[0].file_size==126701639 and f"{matches[0].CRC:08x}"=="3c848c46","FST member identity")
        with z.open(matches[0]) as a,fst.open("wb") as b:
            for chunk in iter(lambda:a.read(1024*1024),b""):b.write(chunk)
    require(sha(fst)==NATIVE_SHA,"FST fingerprint")
    a=read(temporal/"fst_id_audit.json");old=read(temporal/"native_network_receipt.json")
    require(a["discordant_id_examples"]==[5428123,5428839,5429081] and a["usable_unique_ids"]==1533412 and a["published_class_totals_match"] and old["id_join"]["fst_id_file_sha256"]==VALID_ID_SHA,"Original duplicate audit mismatch")
    write(out/"fst_id_audit.json",a)
    rc={"reusable_triplets":known,"needed_reaches":len(needed),"seasonal_edges_sha256":SEASON_SHA,"native_paths_sha256":PATH_SHA,"fst_sha256":NATIVE_SHA,"valid_id_sha256":VALID_ID_SHA}
    write(out/"seasonal_source_receipt.json",rc);print("SEASONAL_SOURCE "+json.dumps(rc),flush=True)

def run(frame,season,temporal,work,out):
    e,paths=inputs(season,temporal)
    require(sha(work/"fst_ids.i32")==VALID_ID_SHA and read(out/"monthly_state_receipt.json")["published_class_totals_match"],"State receipt")
    ids=np.fromfile(work/"needed_ids.i32",dtype="<i4");x=np.fromfile(work/"monthly_subset.u8",dtype=np.uint8)
    require(len(ids)==len(set(ids)) and x.size==len(ids)*MONTHS and np.all(x<=4),"State array shape or class")
    states=x.reshape(MONTHS,len(ids)).T;index={int(v):i for i,v in enumerate(ids)}
    rec,_,_=load_frame(frame);md,ev=rebuild_events(rec,work)
    risk={};stats=defaultdict(Counter);cache={}
    for row in e.itertuples(index=False):
        a,b=row.source_series,row.target_series;y,q,lag=int(row.year0),int(row.quarter0),int(row.lag_quarters)
        y1,q1=yq(qnum(y,q)+lag)
        require((y1,q1)==(int(row.year1),int(row.quarter1)),"Endpoint quarter")
        s0,t0,t1=ev[(a,y,q)],ev[(b,y,q)],ev[(b,y1,q1)]
        sp=s0["species"]-t0["species"]
        require(len(sp)==int(row.source_only_species_count) and len({s0["unit"],t0["unit"],t1["unit"]})==1,"Frozen species and unit")
        p,start,n,why=route(row,paths);m=1 if n==3 else 24;d=stats[lag];d["triplets_"+why]+=1
        h=None
        if p is not None:
            key=(p,start,n)
            if key not in cache:cache[key]=exposure(states[[index[v] for v in p],start:start+n])
            h=cache[key];v,pooled,simultaneous,variable=h
            d["actual_supported"]+=int(v[0]);d["reverse_supported"]+=int(v[-1])
            d["any_order_contrast"]+=int(v.any() and not v.all())
            d["actual_only_vs_reverse"]+=int(v[0] and not v[-1])
            d["reverse_only_vs_actual"]+=int(v[-1] and not v[0])
            d["pooled"]+=int(pooled);d["simultaneous"]+=int(simultaneous);d["variable"]+=int(variable)
        for s in sp:
            k=(b,y,q,lag,s)
            if k not in risk:risk[k]={"known":0,"unknown":0,"v":np.zeros(m,bool),"pooled":False}
            z=risk[k]
            if h is None:z["unknown"]+=1
            else:z["known"]+=1;z["v"]|=h[0];z["pooled"]|=h[1]
    require(sum(v["triplets_evaluated"] for v in stats.values())==13610 and len(risk)==33986,"Frozen seasonal risk or path count")
    groups=defaultdict(lambda:{"rows":0,"detected":0,"sites":set(),"basins":set(),"species":set(),"sources":set()})
    def count(lab,z,s,outcome):
        v=groups[lab];v["rows"]+=1;v["detected"]+=outcome
        for a,b in [("sites","SiteID"),("basins","HydroBasin"),("sources","SourceID")]:v[a].add(z[b])
        v["species"].add(s)
    with gzip.open(out/"seasonal_risk_support.csv.gz","wt",encoding="utf-8",newline="") as f:
        w=csv.writer(f);w.writerow(["target_series","year0","quarter0","lag","species","known_donors","unknown_donors","actual_lower","actual_upper","reverse_lower","reverse_upper","supported_orders_lower","supported_orders_upper","pooled_lower","pooled_upper","later_detected"])
        for (b,y,q,lag,s),z in sorted(risk.items()):
            y1,q1=yq(qnum(y,q)+lag);o=int(s in ev[(b,y1,q1)]["species"])
            lo=z["v"];hi=lo|bool(z["unknown"]);m=md[b];prefix=f"lag_{lag}/"
            labs=["all"]
            if not z["unknown"]:labs.append("all_donors_resolved")
            if lo[0] and not hi[-1]:labs.append("actual_only_reverse_certified")
            if lo[-1] and not hi[0]:labs.append("reverse_only_actual_certified")
            if lo[0] and (~hi).any():labs.append("actual_facilitation_vs_any_order")
            if not hi[0] and lo.any():labs.append("actual_inhibition_vs_any_order")
            if lo.any() and (~hi).any():labs.append("any_certified_order_contrast")
            if z["pooled"] and not hi[0]:labs.append("pooled_only_certified")
            for lab in labs:count(prefix+lab,m,s,o)
            w.writerow([b,y,q,lag,s,z["known"],z["unknown"],int(lo[0]),int(hi[0]),int(lo[-1]),int(hi[-1]),int(lo.sum()),int(hi.sum()),int(z["pooled"]),int(z["pooled"] or z["unknown"]>0),o])
    summary={k:{a:len(v) if isinstance(v,set) else v for a,v in z.items()} for k,z in groups.items()}
    require(sum(summary[f"lag_{l}/all"]["detected"] for l in (2,3))==5359,"Frozen detection count")
    require(not any(k.startswith("lag_2/") and ("order_contrast" in k or "reverse_certified" in k or "actual_certified" in k) for k in summary),"Three-month fixed-endpoint contrast impossible")
    # Support gate only, not inference: previous conservative minimum per
    # exposure class, on the only nondegenerate lag. Do not relax if failed.
    def enough(k):
        v=summary.get("lag_3/"+k,{})
        return v.get("detected",0)>=100 and v.get("rows",0)-v.get("detected",0)>=100 and v.get("basins",0)>=20
    result={"triplets_by_lag":{str(k):dict(v) for k,v in stats.items()},"risk_support":summary,
        "reverse_comparison_support_gate":enough("actual_only_reverse_certified") and enough("reverse_only_actual_certified"),
        "all_order_comparison_support_gate":enough("actual_facilitation_vs_any_order") and enough("actual_inhibition_vs_any_order"),
        "risk_sha256":sha(out/"seasonal_risk_support.csv.gz"),
        "scope":"post-annual, outcome-neutral seasonal proxy contrast audit; no biological model, route inference, or causal effect"}
    write(out/"seasonal_temporal_receipt.json",result);print("SEASONAL_TEMPORAL "+json.dumps(result,allow_nan=False),flush=True)

def tests():
    assert len(permutations(3))==1 and len(permutations(6))==24
    assert permutations(6)[0]==tuple(range(6)) and permutations(6)[-1]==(0,4,3,2,1,5)
    x=np.zeros((3,6),dtype=np.uint8);assert exposure(x)[0].all()
    x[:]=4;x[0,:]=0;x[1,1:3]=0;x[2,2:]=0
    v=exposure(x)[0];assert v[0] and not v[-1]
    print("Seasonal ordering tests passed",flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--mode",choices=["test","prepare","run"],required=True)
    for k in ("frame","season","temporal","work","out"):p.add_argument("--"+k,type=Path)
    a=p.parse_args()
    if a.mode=="test":tests()
    else:
        a.work.mkdir(parents=True,exist_ok=True);a.out.mkdir(parents=True,exist_ok=True)
        if a.mode=="prepare":prepare(a.season,a.temporal,a.work,a.out)
        else:run(a.frame,a.season,a.temporal,a.work,a.out)
