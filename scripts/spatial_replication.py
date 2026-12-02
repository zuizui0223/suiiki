"""Spatially separated, unopened 90-lake replication of the mobility spectrum."""
import argparse
import csv
import hashlib
import json
import math
import traceback
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree
from global_lake_frame import records, window, tile, size_class
from order_holdout import load, study, anchors_from_training, BLOCK, graph_dist
from mobility_grid import window as grid_window, LABELS, tests as grid_tests

SALT="suiiki-independent-spatial-replication-20261202-v1"
SOURCE_SHA="587df22034639230899498775d6272966c93adcfbda831fc704bb36b6cc9d681"
R=6371.0088
SEP_KM=50.
CHORD=2*math.sin(SEP_KM/(2*R))
CONTINENTS=("Africa","Asia","Europe","North America","Oceania","South America")
STRATA=tuple((c,a) for c in CONTINENTS for a in ("1_10","10_100","100_plus"))
N=90

def write(p,x):
    p.write_text(json.dumps(x,indent=2,allow_nan=False)+"\n")

def xyz(lon,lat):
    p,q=np.radians([lon,lat])
    return np.array([np.cos(q)*np.cos(p),np.cos(q)*np.sin(p),np.sin(q)])

def prepare(src,old,out):
    with src.open("rb") as f: digest=hashlib.file_digest(f,"sha256").hexdigest()
    if digest!=SOURCE_SHA:raise ValueError("HydroLAKES source ZIP differs from frozen original")
    with old.open(newline="") as f: original=list(csv.DictReader(f))
    if len(original)!=180 or len({r["lake_id"] for r in original})!=180:
        raise ValueError("Original sample mismatch")
    orig_ids={int(r["lake_id"]) for r in original}
    orig_xyz=np.asarray([xyz(float(r["lon"]),float(r["lat"])) for r in original])
    # Also exclude four purposive pilot AOI centers (approximate 50-km buffer).
    from schedule_macro import SITES
    pilots=[xyz((b[0]+b[2])/2,(b[1]+b[3])/2) for t,b in SITES.values()]
    prior=np.vstack([orig_xyz,pilots]);oldtree=cKDTree(prior)
    groups=defaultdict(list);eligible=defaultdict(int);near=defaultdict(int)
    seen=0
    for r,lon,lat in records(src):
        seen+=1
        if lon is None or lat is None:continue
        i=int(r["hylak_id"]);lon=float(lon);lat=float(lat);a=float(r["lake_area"] or 0)
        if i in orig_ids or not all(map(math.isfinite,[lon,lat,a])) or a<1 or not (-180<=lon<180 and -60<lat<80):continue
        b=window(lon,lat)
        if not (-60<=b[1] and b[3]<=80 and -180<=b[0] and b[2]<180):continue
        c=str(r["continent"]).strip();k=(c,size_class(a))
        if k not in STRATA:continue
        eligible[k]+=1
        v=xyz(lon,lat)
        if oldtree.query(v)[0]<CHORD:near[k]+=1;continue
        rank=hashlib.sha256(f"{SALT}:{i}".encode()).hexdigest()
        tiles=sorted({tile(x,y) for x in (b[0],b[2]) for y in (b[1],b[3])})
        row={"lake_id":i,"continent":c,"area_class":k[1],"lake_type":str(r["lake_type"]),
             "lake_area_km2":a,"lon":lon,"lat":lat,"west":b[0],"south":b[1],
             "east":b[2],"north":b[3],"tiles":";".join(tiles),"rank_sha256":rank}
        groups[k].append((rank,row,v))
    if seen!=1427688:raise ValueError(f"Unexpected source count {seen}")
    selected=[];selxyz=[];report=[]
    for k in STRATA:
        count=0
        for rank,row,v in sorted(groups[k],key=lambda x:x[0]):
            if selxyz and np.min(np.linalg.norm(np.asarray(selxyz)-v,axis=1))<CHORD:continue
            selected.append(row);selxyz.append(v);count+=1
            if count==5:break
        report.append({"continent":k[0],"area_class":k[1],"eligible_before_separation":eligible[k],
                       "excluded_near_prior":near[k],"remaining_candidates":len(groups[k]),"selected":count})
        if count!=5:raise ValueError(f"Insufficient separated sites in {k}")
    if len(selected)!=N or len({r["lake_id"] for r in selected})!=N:raise ValueError("Sample count")
    x=np.asarray(selxyz)
    prior_min=float(np.min(oldtree.query(x)[0]))
    d=np.linalg.norm(x[:,None,:]-x[None,:,:],axis=2);np.fill_diagonal(d,np.inf)
    sep_min=float(d.min())
    if min(prior_min,sep_min)<CHORD-1e-12:raise AssertionError("Separation failed")
    km=lambda q:2*R*math.asin(q/2)
    out.mkdir(parents=True,exist_ok=True)
    with (out/"replication_sample.csv").open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(selected[0]));w.writeheader();w.writerows(selected)
    sample_hash=hashlib.sha256((out/"replication_sample.csv").read_bytes()).hexdigest()
    summary={"n":N,"source_sha256":digest,"sample_sha256":sample_hash,"salt":SALT,
             "min_km_to_previous_sample_or_pilot":km(prior_min),"min_km_within_new_sample":km(sep_min),
             "strata":report,"scope":"geographically separated stratified sample; no equal inclusion probabilities claimed"}
    write(out/"replication_frame.json",summary)
    print("REPLICATION_FRAME "+json.dumps(summary,allow_nan=False),flush=True)

def process(row):
    site=str(row["lake_id"])
    selection={"site":site,"tiles":row["tiles"].split(";"),
               "bbox":[float(row[k]) for k in ("west","south","east","north")],"sample":row}
    lo,hi,tr,manifest=load(selection)
    an=anchors_from_training(lo[:12]);a,_,c,_,e,f=tr
    res={"site":site,"continent":row["continent"],"selection":selection,
         "status":"ok" if len(an)>=2 else "insufficient_anchors","anchors_n":len(an),
         "manifest":manifest,"anchor_lonlat":[[float(c+(j+.5)*BLOCK*a),float(f+(i+.5)*BLOCK*e)] for i,j in an],
         "windows":{},"fixed_4km":{}}
    if len(an)<2:return res
    tp=np.isfinite(graph_dist(np.logical_or.reduce(lo[:12]),an,tr))&~np.eye(len(an),dtype=bool)
    for start in (12,18,24,30):
        k=f"{2022+start//12}-{start%12+1:02d}"
        ll,hh=lo[start:start+6],hi[start:start+6]
        old=study(ll,hh,an,tr,tp)
        res["fixed_4km"][k]=old
        res["windows"][k]=grid_window(ll,hh,tr,an,old)
        print(f"REPLICATION_WINDOW {site} {k} complete",flush=True)
    return res

def run(sample,shard,out):
    with sample.open(newline="") as f: rows=list(csv.DictReader(f))
    if len(rows)!=N or len({r["lake_id"] for r in rows})!=N:raise ValueError("Frozen sample mismatch")
    out.mkdir(parents=True,exist_ok=True)
    for r in rows[int(shard)::30]:
        try:z=process(r)
        except Exception as ex:
            traceback.print_exc()
            z={"site":str(r["lake_id"]),"continent":r["continent"],"status":"error","reason":str(ex),"windows":{}}
        write(out/f"replication_{r['lake_id']}.json",z)
        print("REPLICATION_SITE "+json.dumps({"site":z["site"],"status":z["status"],"reason":z.get("reason")}),flush=True)

def summarize(folder,sample,out):
    with sample.open(newline="") as f: expected={r["lake_id"]:r for r in csv.DictReader(f)}
    rows=[json.loads(p.read_text()) for p in sorted(folder.glob("**/replication_*.json")) if p.name not in ("replication_summary.json","replication_frame.json")]
    if len(rows)!=N or set(r["site"] for r in rows)!=set(expected):raise ValueError("Missing or duplicated frozen IDs")
    ok=[r for r in rows if r["status"]=="ok"]
    W=[(r["site"],r["continent"],k,w) for r in ok for k,w in r["windows"].items()]
    if len(W)!=4*len(ok):raise ValueError("Incomplete site windows")
    result={"intended":N,"reported":len(rows),"success":len(ok),"windows":len(W),
        "failures":[{"site":r["site"],"status":r["status"],"reason":r.get("reason")} for r in rows if r["status"]!="ok"],"references":{}}
    for ref in ("all_23","block_1","matched"):
        ws=[(i,c,k,w) for i,c,k,w in W if ref in w["4.0"]]
        table={};anyrev=set();anycap=set();capequal=set();anyupper=set()
        for label in LABELS:
            if any(ref not in w[label] for i,c,k,w in ws):raise ValueError("Budget-dependent eligibility")
            q=[(i,c,k,w[label][ref]) for i,c,k,w in ws]
            ids=lambda key:{i for i,c,k,v in q if v[key]>0}
            rv=ids("reverse_lower_comparisons");cp=ids("capacity_only_lower_comparisons");up=ids("reverse_upper_comparisons")
            anyrev.update(rv);anycap.update(cp);anyupper.update(up)
            # Equal-count AND capacity-only reversal in the same site-window-budget
            # is not necessarily same comparison; do not claim that conjunction.
            equal=ids("equal_count_swap_lower_comparisons");capequal.update(equal)
            table[label]={"reverse_sites_lower":len(rv),"reverse_sites_outer_upper":len(up),
                "capacity_only_sites_lower":len(cp),"capacity_only_sites_outer_upper":len(ids("capacity_only_upper_comparisons")),
                "equal_count_swap_sites_lower":len(equal),
                "reverse_pairs_lower":sum(v["reverse_lower_pair_comparisons"] for i,c,k,v in q),
                "capacity_only_pairs_lower":sum(v["capacity_only_lower_pair_comparisons"] for i,c,k,v in q),
                "reverse_ids":sorted(rv),"capacity_only_ids":sorted(cp)}
        if table["0.0"]["reverse_sites_lower"] or table["unlimited"]["capacity_only_sites_lower"]:
            raise AssertionError("Zero/unlimited control")
        result["references"][ref]={"eligible_sites":len({i for i,c,k,w in ws}),"eligible_windows":len(ws),
            "any_budget_reversal_sites":len(anyrev),"any_budget_reversal_outer_upper_sites":len(anyupper),
            "any_budget_capacity_only_sites":len(anycap),
            "any_budget_capacity_only_continents":sorted({expected[i]["continent"] for i in anycap}),
            "any_budget_capacity_only_ids":sorted(anycap),"any_budget_equal_count_swap_sites":len(capequal),
            "table":table}
    m=result["references"]["matched"];b=result["references"]["block_1"]
    result["predeclared_gate"]={"matched_capacity_only_ge3_and_ge2_continents":
       m["any_budget_capacity_only_sites"]>=3 and len(m["any_budget_capacity_only_continents"])>=2,
       "block_capacity_only_ge3_and_ge2_continents":
       b["any_budget_capacity_only_sites"]>=3 and len(b["any_budget_capacity_only_continents"])>=2,
       "interpretation":"Descriptive replication gate, not p-value or population inference"}
    out.mkdir(parents=True,exist_ok=True);write(out/"replication_summary.json",result)
    print("REPLICATION_SUMMARY "+json.dumps(result,allow_nan=False),flush=True)

def tests():
    grid_tests()
    assert abs(np.linalg.norm(xyz(0,0)-xyz(1,0))-2*math.sin(math.pi/360))<1e-12
    assert len(STRATA)==18 and len(LABELS)==12
    print("Separated sampling and grid control tests passed",flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--mode",choices=["prepare","run","summary","test"],required=True)
    p.add_argument("--zip",type=Path);p.add_argument("--sample",type=Path);p.add_argument("--old",type=Path)
    p.add_argument("--input",type=Path);p.add_argument("--out",type=Path);p.add_argument("--shard")
    a=p.parse_args()
    if a.mode=="test":tests()
    elif a.mode=="prepare":prepare(a.zip,a.old,a.out)
    elif a.mode=="run":run(a.sample,a.shard,a.out)
    else:summarize(a.input,a.sample,a.out)
