"""Post-replication diagnostic: observed spatial/temporal grain and sample-size support.
No change to the completed independent benchmark or its negative replication result.
"""
import argparse,hashlib,json,math
from collections import Counter,defaultdict
from pathlib import Path
import numpy as np
import pandas as pd
from fish_cross_system import (FILES,download,get_schema,strings,parser,WINDOW_START,WINDOW_END,
                              make_positions,cod,fit)
from fish_flow_history import write

STEPS=(1,3,6,24)
BANDS={1:600,3:1800,6:3600,24:7200}
GRAINS=(50,100,200)
OFFSETS=(0.,.5)
SEED=20261204
REPS=80
# Exact completed German all-row panel dimensions, not effect-based targets.
SIZES={"carp_daily":(20,106),"tench_daily":(17,78),
       "carp_6h":(35,691),"tench_6h":(25,449)}

def trailing_clock(t,step):
    if step==24:
        return (t-pd.Timedelta(hours=12)).dt.ceil("D")+pd.Timedelta(hours=12)
    return t.dt.ceil(f"{step}h")

def positions(path):
    sep,m=get_schema(path);fields=list(dict.fromkeys(m.values()))
    groups={s:{} for s in STEPS};counts=Counter();fmt=None
    xmin=ymin=float("inf");xmax=ymax=float("-inf")
    for df in pd.read_csv(path,sep=sep,usecols=fields,chunksize=250000,dtype="string",encoding="utf-8-sig"):
        counts["raw_rows"]+=len(df)
        s=strings(df,m)
        if fmt is None:fmt=parser(s)
        t=pd.to_datetime(s,format=fmt,errors="coerce")
        if getattr(t.dt,"tz",None) is not None:t=t.dt.tz_localize(None)
        x=pd.to_numeric(df[m["x"]],errors="coerce");y=pd.to_numeric(df[m["y"]],errors="coerce")
        i=df[m["id"]].str.strip()
        good=t.notna()&i.notna()&i.ne("")&np.isfinite(x)&np.isfinite(y)
        counts["invalid"]+=int((~good).sum())
        d=pd.DataFrame({"fish":i[good],"time":t[good],"x":x[good],"y":y[good]})
        d=d[(d.time>=WINDOW_START)&(d.time<WINDOW_END)].copy()
        counts["common_rows"]+=len(d)
        if not len(d):continue
        xmin=min(xmin,float(d.x.min()));xmax=max(xmax,float(d.x.max()))
        ymin=min(ymin,float(d.y.min()));ymax=max(ymax,float(d.y.max()))
        for step in STEPS:
            q=d.copy()
            q["clock"]=trailing_clock(q.time,step)
            q["lag"]=(q.clock-q.time).dt.total_seconds()
            q=q[(q.lag>=0)&(q.lag<=BANDS[step])&(q.clock>=WINDOW_START)&(q.clock<WINDOW_END)]
            if not len(q):continue
            sizes=q.groupby(["fish","clock"],sort=False).size()
            rr=q.sort_values(["fish","clock","lag","time","x","y"]).drop_duplicates(["fish","clock"])
            for z in rr.itertuples(index=False):
                k=(str(z.fish),z.clock);v=(float(z.lag),z.time,float(z.x),float(z.y))
                n=int(sizes.loc[(z.fish,z.clock)])
                old=groups[step].get(k)
                groups[step][k]=(v,n) if old is None else (min(v,old[0]),old[1]+n)
    if not counts["common_rows"] or counts["invalid"]>counts["raw_rows"]*.01:raise ValueError("Source feasibility failed")
    if not 100<=max(xmax-xmin,ymax-ymin)<=10000:raise ValueError("Unexpected metric footprint")
    receipt={"counts":dict(counts),"schema":m,"parser":fmt,"selected":{str(k):len(v) for k,v in groups.items()},
             "metric_span_m":[xmax-xmin,ymax-ymin],"clock_basis":"released clock; only actual fixes at or before scheduled time"}
    for step,gg in groups.items():
        if any(v[0][1]>t or not 0<=v[0][0]<=BANDS[step] for (_,t),v in gg.items()):
            raise AssertionError("Future-fix leakage")
    return groups,receipt

def describe(rows):
    n=len(rows);changes=sum(r["y"] for r in rows)
    # These are descriptive sample properties, not independent trials.
    return {"rows":n,"fish":len({r["fish"] for r in rows}),"dates":len({r["date"] for r in rows}),
            "changes":changes,"change_fraction":changes/n if n else None,
            "current_run_zero_fraction":sum(r["tenure"]=="0" for r in rows)/n if n else None,
            "current_run_seven_fraction":sum(r["tenure"]=="7" for r in rows)/n if n else None,
            "alternative_different_rows":sum(r["contrast"] for r in rows),
            "past_states_histogram":dict(Counter(str(r["prior_distinct"]) for r in rows))}

def compact(q):
    return {k:v for k,v in q.items() if k not in ("scores",)}|{"scores":q.get("scores",{})}

def fish_run(sp,out):
    name,md5,_,_=FILES[sp]
    p,source=download(name,md5,out);obs,receipt=positions(p)
    z={"species":sp,"source":source,"receipt":receipt,"panels":{}}
    for step in STEPS:
        for grain in GRAINS:
            for offset in OFFSETS:
                rr=make_positions(obs[step],grain,step,offset)
                tag=f"{step}h_{grain}m_offset{offset}"
                q={"sample":describe(rr),"fits":{s:compact(fit(rr,s,step)) for s in ("fish","date")}}
                z["panels"][tag]=q
                print("SCALE_PANEL "+json.dumps({"species":sp,"panel":tag,**q},allow_nan=False),flush=True)
    return z

def cod_run():
    rows=cod()
    if len(rows)!=68665:raise ValueError("Frozen cod panel changed")
    by=defaultdict(list)
    for r in rows:by[r["fish"]].append(r)
    ids=sorted(by);rng=np.random.default_rng(SEED);out={}
    for label,(nfish,n) in SIZES.items():
        reps=[];short=0
        for j in range(REPS):
            chosen=list(rng.choice(ids,nfish,replace=False))
            # Include one randomly selected record per chosen fish, then sample
            # the remaining records without replacement. No outcome-based draw.
            picked=[];pool=[]
            for i in chosen:
                rr=by[str(i)];k=int(rng.integers(len(rr)))
                picked.append(rr[k]);pool.extend(rr[:k]);pool.extend(rr[k+1:])
            if len(pool)<n-nfish:short+=1;continue
            picked.extend(pool[k] for k in rng.choice(len(pool),n-nfish,replace=False))
            q=describe(picked);q["replicate"]=j
            q["sample_gate"]=q["fish"]>=10 and q["dates"]>=10 and min(q["changes"],q["rows"]-q["changes"])>=30
            if q["sample_gate"]:
                f=fit(picked,"fish",24)
                q["residence_gate"]=f.get("residence_gate",False);q["earlier_order_gate"]=f.get("earlier_order_gate",False)
                q["fit_status"]=f["status"]
                q["residence_gain_pct"]=f.get("contrasts",{}).get("residence",{}).get("relative_improvement_pct")
            reps.append(q)
        changes=[q["changes"] for q in reps]
        out[label]={"target_fish":nfish,"target_rows":n,"replicates":len(reps),"insufficient_pool":short,
                    "changes_quantiles":np.quantile(changes,[0,.25,.5,.75,1]).tolist() if changes else [],
                    "sample_gate_pass":sum(q["sample_gate"] for q in reps),
                    "evaluated_fits":sum(q.get("fit_status")=="EVALUATED" for q in reps),
                    "residence_gate_pass":sum(q.get("residence_gate",False) for q in reps),
                    "earlier_order_gate_pass":sum(q.get("earlier_order_gate",False) for q in reps),
                    "replicate_details":reps}
    return {"species":"cod","full_sample":describe(rows),"sample_size_controls":out,
            "scope":"random fish/row count matching, not matching transition prevalence, physical zone scale, date blocks or study design"}

def tests():
    t=pd.Series(pd.to_datetime(["2015-09-08 11:59:59","2015-09-08 12:00:00","2015-09-08 12:00:01"]))
    q=trailing_clock(t,24)
    assert q.tolist()==list(pd.to_datetime(["2015-09-08 12:00:00","2015-09-08 12:00:00","2015-09-09 12:00:00"]))
    assert (trailing_clock(t,1)>=t).all()
    # Next observation never enters past/current features.
    assert describe([])["change_fraction"] is None
    print("Trailing scheduled-fix and sample diagnostics passed",flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--species",choices=["cod","carp","tench"])
    p.add_argument("--out",type=Path);p.add_argument("--self-test",action="store_true");a=p.parse_args()
    if a.self_test:tests()
    else:
        a.out.mkdir(parents=True,exist_ok=True)
        z=cod_run() if a.species=="cod" else fish_run(a.species,a.out)
        write(a.out/f"scale_{a.species}.json",z)
        if a.species=="cod":
            print("SCALE_SUMMARY "+json.dumps({**z,"sample_size_controls":{k:{x:v for x,v in q.items() if x!="replicate_details"} for k,q in z["sample_size_controls"].items()}},allow_nan=False),flush=True)
        else:
            print("SCALE_SUMMARY "+json.dumps({"species":a.species,"receipt":z["receipt"],"panels":{k:{"sample":q["sample"],"fits":{s:{x:v for x,v in f.items() if x not in ("scores",)} for s,f in q["fits"].items()}} for k,q in z["panels"].items()}},allow_nan=False),flush=True)
