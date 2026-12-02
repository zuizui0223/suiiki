"""Frozen 452-pair biological linkage, then source-deduplicated species hindcasts.
Retrospective detections, not inferred colonization or realized movement.
"""
import argparse
import csv
import hashlib
import json
import math
import traceback
from collections import defaultdict,Counter
from pathlib import Path
import numpy as np
from fish_water_pilot import (bounds,anchors,summarize_masks,idx,key,interval_key,
    modern_read,legacy_read,coarse,write)
from schedule_macro import graph_dist
from fish_feasibility import open_csv,number,integer,canon,valid_species

SHARDS=24
STUDIES=("644","667")
CAP=4.
def read(p):return json.loads(p.read_text())
def case_id(r):return hashlib.sha256(("fish-exact-v1|"+key(r)).encode()).hexdigest()[:24]
def frame(src,out):
    rows=read(src/"exact_supported_pairs.json")
    if len(rows)!=452 or len({key(r) for r in rows})!=452:raise ValueError("Exact-supported source pairs changed")
    if {s:sum(r["study"]==s for r in rows) for s in STUDIES}!={"644":178,"667":274}:raise ValueError("Study panel changed")
    if len({interval_key(r) for r in rows})!=85:raise ValueError("Target interval panel changed")
    rows=sorted(({**r,"case_id":case_id(r)} for r in rows),key=lambda r:r["case_id"])
    out.mkdir(parents=True,exist_ok=True);write(out/"cases.json",rows)
    summary={"pairs":len(rows),"target_intervals":85,"sha256":hashlib.sha256((out/"cases.json").read_bytes()).hexdigest()}
    write(out/"frame.json",summary);print("FISH_LINK_FRAME "+json.dumps(summary),flush=True)

def get_frame(src):
    q=read(src/"frame.json");p=src/"cases.json"
    if hashlib.sha256(p.read_bytes()).hexdigest()!=q["sha256"]:raise ValueError("Frozen frame changed")
    return read(p)

def exposure(r):
    box,tiles=bounds(r);t0=idx(r["t0_year"],r["t0_month"]);t1=idx(r["t1_year"],r["t1_month"])
    rd=legacy_read if t0//12<=2021 else modern_read
    stack=[];ref=None;manifest=[]
    for k in range(t0,t1+1):
        y,m=k//12,k%12+1;a,t,parts=rd(tiles,box,y,m)
        if ref is None:ref=(a.shape,t)
        if a.shape!=ref[0] or not np.allclose(t,ref[1],rtol=0,atol=1e-10):raise ValueError("Month grid changed")
        manifest.append({"year":y,"month":m,"parts":parts,"sha256":hashlib.sha256(a.tobytes()).hexdigest()})
        stack.append(a[:a.shape[0]//2*2,:a.shape[1]//2*2].copy())
    stack=np.asarray(stack);tr=ref[1]
    z={"case_id":r["case_id"],"status":"ok","manifest":manifest,"grains":{}}
    for b in (1,2):
        if b==1:ll,hh=stack==2,stack!=1
        else:ll,hh=map(np.asarray,zip(*(coarse(a,tr,block=b) for a in stack)))
        an=anchors(r,tr,b,ll.shape[1:])
        q=summarize_masks(ll,hh,an,tr,b)
        if b==2:
            # Same total distance budget, but optimistically available pooled
            # spatial graph. This separates distance restriction from chronology.
            ds=[]
            for masks,endpoint in ((ll,q["endpoint_support_known"]),(hh,q["endpoint_support_possible"])):
                d=graph_dist(np.any(masks,axis=0),an,tr,block=b)[0,1] if endpoint[0] and endpoint[2] else np.inf
                ds.append(float(d) if np.isfinite(d) else None)
            q["pooled_distance_km_known"]=ds[0];q["pooled_distance_km_possible"]=ds[1]
            q["static_cap4_known"]=ds[0] is not None and ds[0]<=CAP*len(stack)+1e-8
            q["static_cap4_possible"]=ds[1] is not None and ds[1]<=CAP*len(stack)+1e-8
            # Any valid ordered path with per-layer bound 4 has total <=4*T.
            if q["capacity_grid"]["4.0"]["known"] and not q["static_cap4_known"]:raise AssertionError("Capped reach exceeds pooled budget")
            if q["capacity_grid"]["4.0"]["possible"] and not q["static_cap4_possible"]:raise AssertionError("Capped possible reach exceeds pooled budget")
        z["grains"][str(b)]=q
    return z

def run(src,shard,out):
    rows=get_frame(src);out.mkdir(parents=True,exist_ok=True);status=[]
    for r in rows[int(shard)::SHARDS]:
        try:z=exposure(r)
        except Exception as e:
            traceback.print_exc();z={"case_id":r["case_id"],"status":"error","reason":str(e),"grains":{}}
        write(out/f"case_{r['case_id']}.json",z);status.append(z["status"])
    print("FISH_LINK_SHARD "+json.dumps({"shard":shard,"n":len(status),"ok":status.count("ok")}),flush=True)

def station_key(st,lat,lon,y,m):return (str(st),float(lat),float(lon),int(y),int(m))
def three_keys(r):
    st=r["study"];y0,m0=r["t0_year"],r["t0_month"];y1,m1=r["t1_year"],r["t1_month"]
    return (station_key(st,r["source_lat"],r["source_lon"],y0,m0),
            station_key(st,r["target_lat"],r["target_lon"],y0,m0),
            station_key(st,r["target_lat"],r["target_lon"],y1,m1))

def species_panel(src,fish,out):
    rows=get_frame(src);needed={k for r in rows for k in three_keys(r)}
    observations=defaultdict(set);samples=defaultdict(set);days=defaultdict(set)
    for r in csv.DictReader(open_csv(fish/"fish_records.csv.gz")):
        if r["study"] not in STUDIES:continue
        y,m=integer(r["year"]),integer(r["month"]);lat,lon=number(r["lat"]),number(r["lon"])
        if None in (y,m,lat,lon):continue
        k=station_key(r["study"],lat,lon,y,m)
        if k not in needed:continue
        sp=canon(r["species"]);a,b=number(r["abundance"]),number(r["biomass"])
        if not valid_species(sp) or not ((a is not None and a>0) or (b is not None and b>0)):continue
        observations[k].add(sp)
        if r["sample"] not in ("","NA"):samples[k].add(r["sample"])
        d=integer(r["day"])
        if d is not None and 1<=d<=31:days[k].add(d)
    panel=[]
    for r in rows:
        s,t,f=three_keys(r)
        for k,col in zip((s,t,f),("source_t0_species","target_t0_species","target_t1_species")):
            if len(observations[k])!=int(r[col]):raise ValueError("Species event count mismatch")
        for k,col in zip((s,t,f),("source_t0_sample_ids","target_t0_sample_ids","target_t1_sample_ids")):
            if len(samples[k])!=int(r[col]):raise ValueError("Sample count mismatch")
        eligible=observations[s]-observations[t]
        if len(eligible)!=int(r["source_candidate_species"]) or len(eligible&observations[f])!=int(r["newly_detected_at_target"]):
            raise ValueError("Archived species candidates/outcome mismatch")
        panel.append({"case_id":r["case_id"],"species":[{"name":x,"detected_later":int(x in observations[f])} for x in sorted(eligible)],
                      "known_sampling_days":[sorted(days[k]) for k in (s,t,f)]})
    out.mkdir(parents=True,exist_ok=True);write(out/"species_panel.json",panel)
    unique={(interval_key(r),z["name"]) for r,p in zip(rows,panel) for z in p["species"]}
    print("FISH_LINK_SPECIES "+json.dumps({"pairs":len(panel),"species_pair_records":sum(len(p["species"]) for p in panel),
          "unique_target_species_intervals":len(unique),"events":len(needed)},allow_nan=False),flush=True)

def mean(x):return float(np.mean(x))
def group_rows(rows,exposures,panel,b):
    # Restrict by exposure quality BEFORE looking at species outcomes.
    # A failed exposure discards its target interval; supported 60m source
    # subsets define a separate sensitivity panel (not same as native).
    failed={interval_key(r) for r in rows if exposures[r["case_id"]]["status"]!="ok"}
    groups=defaultdict(list);eligible_pair=[]
    for r in rows:
        k=interval_key(r);z=exposures[r["case_id"]]
        if k in failed or z["status"]!="ok":continue
        q=z["grains"][b]
        if not all(q["endpoint_support_known"]):continue
        eligible_pair.append((r,q))
        for sp in panel[r["case_id"]]["species"]:
            groups[(k,sp["name"])].append((r,q,sp["detected_later"]))
    result=[]
    for (k,sp),v in sorted(groups.items()):
        rr=[x[0] for x in v];qq=[x[1] for x in v];yy={x[2] for x in v}
        if len(yy)!=1:raise ValueError("Duplicated target-species outcome disagrees")
        a=rr[0];n=len(v);lag=idx(a["t1_year"],a["t1_month"])-idx(a["t0_year"],a["t0_month"])
        # All source aggregation is based on baseline records and graph exposure.
        features={"log_min_distance":math.log1p(min(float(r["distance_km"]) for r in rr)),
            "log_mean_distance":math.log1p(mean([float(r["distance_km"]) for r in rr])),
            "log_sources":math.log1p(n),"log_source_effort_proxy":math.log1p(mean([int(r["source_t0_sample_ids"]) for r in rr])),
            "log_target_t0_effort_proxy":math.log1p(int(a["target_t0_sample_ids"])),
            "log_target_t1_effort_proxy":math.log1p(int(a["target_t1_sample_ids"])),
            "lag":lag,"month_sin":math.sin(2*math.pi*int(a["t0_month"])/12),
            "month_cos":math.cos(2*math.pi*int(a["t0_month"])/12),
            "mean_known_wet":mean([q["mean_known_wet_fraction"] for q in qq]),
            "mean_ambiguous":mean([q["mean_ambiguous_fraction"] for q in qq])}
        if b=="1":
            sk,sh="static_known","static_possible";ok,oh="ordered_known","ordered_possible"
            features.update({"static_l":mean([q[sk] for q in qq]),"static_h":mean([q[sh] for q in qq]),
                             "ordered_l":mean([q[ok] for q in qq]),"ordered_h":mean([q[oh] for q in qq])})
            alt=[q for q in qq if q["alternative_n"]]
            features["alt_l"]=mean([q["alternative_known_n"]/q["alternative_n"] for q in alt]) if len(alt)==len(qq) else None
            features["alt_h"]=mean([q["alternative_possible_n"]/q["alternative_n"] for q in alt]) if len(alt)==len(qq) else None
        else:
            features.update({"static_l":mean([q["static_cap4_known"] for q in qq]),"static_h":mean([q["static_cap4_possible"] for q in qq]),
                "ordered_l":mean([q["capacity_grid"]["4.0"]["known"] for q in qq]),
                "ordered_h":mean([q["capacity_grid"]["4.0"]["possible"] for q in qq])})
            alt=[q for q in qq if q["alternative_n"]]
            features["alt_l"]=mean([q["capacity_4_alternative_known_n"]/q["alternative_n"] for q in alt]) if len(alt)==len(qq) else None
            features["alt_h"]=mean([q["capacity_4_alternative_possible_n"]/q["alternative_n"] for q in alt]) if len(alt)==len(qq) else None
        if features["ordered_l"]>features["static_l"]+1e-8 or features["ordered_h"]>features["static_h"]+1e-8:
            raise AssertionError("Aggregated ordered reach outside static")
        result.append({"study":a["study"],"station":"|".join(k[:3]),"interval":"|".join(k),
                       "species":sp,"y":next(iter(yy)),**features})
    return result,eligible_pair,len(failed)

BASE=("log_min_distance","log_mean_distance","log_sources","log_source_effort_proxy","log_target_t0_effort_proxy",
      "log_target_t1_effort_proxy","lag","month_sin","month_cos","mean_known_wet","mean_ambiguous")
STATIC=("static_l","static_h")
ORDERED=("ordered_l","ordered_h")
ALT=("alt_l","alt_h")

def evaluate(rows,alternative=False):
    """Identical-row, leave-target-station-group-out regularized hindcast."""
    from sklearn.compose import ColumnTransformer
    from sklearn.preprocessing import OneHotEncoder,StandardScaler
    from sklearn.pipeline import make_pipeline
    from sklearn.linear_model import LogisticRegression
    from sklearn.model_selection import GroupKFold
    import pandas as pd
    use=[r for r in rows if not alternative or r["alt_l"] is not None]
    n=len(use);stations={r["station"] for r in use};intervals={r["interval"] for r in use}
    outcomes=Counter(r["y"] for r in use)
    # Need independent target groups and an actual change in the explanatory
    # variables. Numerical success alone is not an ecological test.
    gap={r["interval"] for r in use if abs(r["static_l"]-r["ordered_l"])>1e-8 or abs(r["static_h"]-r["ordered_h"])>1e-8}
    alt_gap={r["interval"] for r in use if alternative and (abs(r["alt_l"]-r["ordered_l"])>1e-8 or abs(r["alt_h"]-r["ordered_h"])>1e-8)}
    info={"rows":n,"stations":len(stations),"intervals":len(intervals),"detections":outcomes[1],
          "nondetections":outcomes[0],"intervals_static_vs_ordered_differ":len(gap),
          "intervals_reference_vs_ordered_differ":len(alt_gap)}
    if len(stations)<4 or len(intervals)<10 or min(outcomes[0],outcomes[1])<20 or len(gap)<5 or (alternative and len(alt_gap)<5):
        return {**info,"status":"NOT_EVALUABLE_VARIATION_OR_SAMPLE_GATE"}
    df=pd.DataFrame(use);y=df.y.to_numpy();group=df.station.to_numpy()
    folds=list(GroupKFold(n_splits=min(5,len(stations))).split(df,y,group))
    if any(len(set(y[tr]))<2 for tr,te in folds):return {**info,"status":"NOT_EVALUABLE_TRAINING_CLASS"}
    models={"baseline":BASE,"static":BASE+STATIC,"ordered":BASE+STATIC+ORDERED}
    if alternative:models["shuffled"]=BASE+STATIC+ALT
    scores={};pred={}
    w=1/df.groupby("interval")["y"].transform("size").to_numpy()
    for name,cols in models.items():
        v=np.empty(n)
        for tr,te in folds:
            pre=ColumnTransformer([("num",StandardScaler(),list(cols)),
                   ("species",OneHotEncoder(handle_unknown="ignore"),["species"])])
            model=make_pipeline(pre,LogisticRegression(C=1.,max_iter=2000,solver="lbfgs"))
            wt=w[tr]*len(tr)/w[tr].sum()
            model.fit(df.iloc[tr],y[tr],logisticregression__sample_weight=wt)
            v[te]=model.predict_proba(df.iloc[te])[:,1]
        p=np.clip(v,1e-8,1-1e-8)
        scores[name]={"interval_weighted_log_loss":float(np.average(-y*np.log(p)-(1-y)*np.log(1-p),weights=w)),
                      "interval_weighted_brier":float(np.average((y-p)**2,weights=w))}
        pred[name]=p
    return {**info,"status":"EXPLORATORY_STATION_BLOCKED_HINDCAST","folds":len(folds),"scores":scores,
        "ordered_minus_static_log_loss":scores["ordered"]["interval_weighted_log_loss"]-scores["static"]["interval_weighted_log_loss"],
        "ordered_minus_shuffled_log_loss":scores["ordered"]["interval_weighted_log_loss"]-scores["shuffled"]["interval_weighted_log_loss"] if alternative else None,
        "interpretation":"Negative difference favors observed-order features. Detection changes, not colonization; effort proxies and only within-study validation."}

def summarize(src,folder,species,out):
    rows=get_frame(src)
    rr=[read(p) for p in sorted(folder.glob("**/case_*.json"))]
    ex={r["case_id"]:r for r in rr};pp=read(species/"species_panel.json");panel={r["case_id"]:r for r in pp}
    keys={r["case_id"] for r in rows}
    if len(rr)!=len(keys) or set(ex)!=keys or len(pp)!=len(keys) or set(panel)!=keys:raise ValueError("Incomplete pair or species panel")
    summary={"intended_pairs":len(rows),"graph_success":sum(r["status"]=="ok" for r in rr),
             "failures":[{"case_id":r["case_id"],"reason":r.get("reason")} for r in rr if r["status"]!="ok"],
             "grains":{}}
    out.mkdir(parents=True,exist_ok=True)
    for b in ("1","2"):
        ss,eligible,nfailed=group_rows(rows,ex,panel,b);summary["grains"][b]={"failed_target_intervals":nfailed,"studies":{}}
        for st in STUDIES:
            q=[r for r in ss if r["study"]==st];v=[(r,z) for r,z in eligible if r["study"]==st]
            d={"supported_pairs":len(v),"target_intervals":len({interval_key(r) for r,z in v}),
               "static_known":sum(z["static_known"] for r,z in v),"ordered_known":sum(z["ordered_known"] for r,z in v),
               "certified_unlimited_static_gap":sum(z["static_gap_certified"] for r,z in v),
               "certified_unlimited_order_facilitation":sum(z["order_facilitation_certified"] for r,z in v),
               "certified_unlimited_order_inhibition":sum(z["order_inhibition_certified"] for r,z in v),
               "unique_species_intervals":len(q),"later_detections":sum(r["y"] for r in q),
               "model_static_vs_order":evaluate(q),"model_matched_order_reference":evaluate(q,True)}
            if b=="2":
                d.update({"static_cap4_known":sum(z["static_cap4_known"] for r,z in v),
                   "ordered_cap4_known":sum(z["capacity_grid"]["4.0"]["known"] for r,z in v),
                   "certified_cap4_static_gap":sum(z["static_cap4_known"] and not z["capacity_grid"]["4.0"]["possible"] for r,z in v),
                   "certified_cap4_order_facilitation":sum(z["capacity_4_facilitation_certified"] for r,z in v),
                   "certified_cap4_order_inhibition":sum(z["capacity_4_inhibition_certified"] for r,z in v)})
            summary["grains"][b]["studies"][st]=d
        write(out/f"species_intervals_grain_{b}.json",ss)
    summary["scope"]="post-feasibility two-study retrospective analysis; fixed reported coordinates; not realized movement or population-level generalization"
    write(out/"fish_link_summary.json",summary)
    print("FISH_LINK_SUMMARY "+json.dumps(summary,allow_nan=False),flush=True)

def tests():
    from fish_water_pilot import tests as water_tests
    water_tests()
    assert station_key("667","-1.0","2.0","2019","5")==("667",-1.,2.,2019,5)
    assert evaluate([])["status"].startswith("NOT_EVALUABLE")
    # Two sources with one common target species must yield one outcome.
    a={"study":"667","source_lat":"0","source_lon":"1","target_lat":"0","target_lon":"2",
       "t0_year":"2019","t0_month":"1","t1_year":"2019","t1_month":"4",
       "distance_km":"2","source_t0_sample_ids":"1","target_t0_sample_ids":"1","target_t1_sample_ids":"1"}
    b={**a,"source_lon":"3","distance_km":"3"}
    a["case_id"]=case_id(a);b["case_id"]=case_id(b)
    q={"endpoint_support_known":[True]*3,"mean_known_wet_fraction":.2,"mean_ambiguous_fraction":.1,
       "static_known":True,"static_possible":True,"ordered_known":False,"ordered_possible":False,
       "alternative_n":1,"alternative_known_n":1,"alternative_possible_n":1}
    z={r["case_id"]:{"status":"ok","grains":{"1":q}} for r in (a,b)}
    p={r["case_id"]:{"species":[{"name":"Fish test","detected_later":1}]} for r in (a,b)}
    rows,_,_=group_rows([a,b],z,p,"1")
    assert len(rows)==1 and rows[0]["y"]==1 and rows[0]["ordered_l"]==0 and rows[0]["static_l"]==1
    print("Fish linkage deduplication, exposure and model-gate tests passed",flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--mode",choices=["test","frame","run","species","summary"],required=True)
    p.add_argument("--input",type=Path);p.add_argument("--frame",type=Path)
    p.add_argument("--fish",type=Path);p.add_argument("--species",type=Path);p.add_argument("--out",type=Path);p.add_argument("--shard")
    a=p.parse_args()
    if a.mode=="test":tests()
    elif a.mode=="frame":frame(a.input,a.out)
    elif a.mode=="run":run(a.frame,a.shard,a.out)
    elif a.mode=="species":species_panel(a.frame,a.fish,a.out)
    else:summarize(a.frame,a.input,a.species,a.out)
