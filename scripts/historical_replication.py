"""Same 90 frozen outlets, independent observation period 2018–2020.
Unchanged algorithm, new period-specific training anchors. No pooled inference.
"""
import argparse
import csv
import hashlib
import json
import traceback
from pathlib import Path
import numpy as np
from order_holdout import study, anchors_from_training, BLOCK, graph_dist
from legacy_monthly import read, PRODUCT, tests as legacy_tests
from schedule_macro import coarse
from mobility_grid import window as grid_window, LABELS
from spatial_replication import N, summarize as original_summary, tests as original_tests
START=2018
SAMPLE_SHA="c0955c1c26ff1372de2b946db61a2d5035ec3b924a264bb399dadefa7601521e"

def verify_sample(path):
    if hashlib.sha256(path.read_bytes()).hexdigest()!=SAMPLE_SHA:raise ValueError("Frozen 90-site sample changed")
    with path.open(newline="") as f:r=list(csv.DictReader(f))
    if len(r)!=N or len({x["lake_id"] for x in r})!=N:raise ValueError("Sample size")
    return r

def load(row):
    low=[];high=[];ref=None;manifest=[]
    for y in range(START,START+3):
        for m in range(1,13):
            a,t,parts=read(row["tiles"],row["bbox"],y,m)
            if ref is None:ref=(a.shape,t)
            if a.shape!=ref[0] or not np.allclose(t,ref[1],rtol=0,atol=1e-10):raise ValueError("Monthly grid mismatch")
            l,h=coarse(a,t);low.append(l);high.append(h)
            manifest.append({"year":y,"month":m,"parts":parts,"mosaic_sha256":hashlib.sha256(a.tobytes()).hexdigest()})
    return np.asarray(low),np.asarray(high),ref[1],manifest

def process(row):
    site=str(row["lake_id"])
    selection={"site":site,"tiles":row["tiles"].split(";"),
               "bbox":[float(row[k]) for k in ("west","south","east","north")],"sample":row}
    lo,hi,tr,manifest=load(selection)
    an=anchors_from_training(lo[:12]);a,_,c,_,e,f=tr
    res={"site":site,"continent":row["continent"],"selection":selection,
         "period":"2018–2020","product":PRODUCT,"status":"ok" if len(an)>=2 else "insufficient_anchors","anchors_n":len(an),
         "manifest":manifest,"anchor_lonlat":[[float(c+(j+.5)*BLOCK*a),float(f+(i+.5)*BLOCK*e)] for i,j in an],
         "windows":{},"fixed_4km":{}}
    if len(an)<2:return res
    tp=np.isfinite(graph_dist(np.logical_or.reduce(lo[:12]),an,tr))&~np.eye(len(an),dtype=bool)
    for start in (12,18,24,30):
        k=f"{START+start//12}-{start%12+1:02d}"
        ll,hh=lo[start:start+6],hi[start:start+6]
        old=study(ll,hh,an,tr,tp)
        res["fixed_4km"][k]=old;res["windows"][k]=grid_window(ll,hh,tr,an,old)
        print(f"HISTORICAL_WINDOW {site} {k} complete",flush=True)
    return res

def write(p,z):p.write_text(json.dumps(z,indent=2,allow_nan=False)+"\n")

def run(sample,shard,out):
    rows=verify_sample(sample);out.mkdir(parents=True,exist_ok=True)
    for r in rows[int(shard)::30]:
        try:z=process(r)
        except Exception as ex:
            traceback.print_exc();z={"site":str(r["lake_id"]),"continent":r["continent"],"period":"2018–2020","product":PRODUCT,"status":"error","reason":str(ex),"windows":{}}
        write(out/f"replication_{r['lake_id']}.json",z)
        print("HISTORICAL_SITE "+json.dumps({"site":z["site"],"status":z["status"],"reason":z.get("reason")}),flush=True)

def summarize(folder,sample,modern,out):
    verify_sample(sample)
    original_summary(folder,sample,out)
    s=json.loads((out/"replication_summary.json").read_text())
    m=json.loads(modern.read_text())
    s["scope"]="same outlets, 2019–2020 VER5-0 versus 2023–2024 v1.5; period AND processing edition differ; new 2018 anchors; no spatial or sensor independence"
    s["product"]=PRODUCT
    s["modern_product"]="JRC Monthly History v1.5 (Landsat Collection 2)"
    s["scientific_status"]="NOT_EVALUABLE_NO_DATA" if s["success"]==0 else ("PARTIAL_DATA" if s["success"]<N else "EVALUATED_COMPLETE_PANEL")
    if not s["success"]:
        s["predeclared_gate"]={"matched_capacity_only_ge3_and_ge2_continents":None,"block_capacity_only_ge3_and_ge2_continents":None,"interpretation":"Not evaluable: zero successfully analyzed sites"}
    s["training_year"]=2018;s["evaluation_years"]=[2019,2020]
    s["cross_period_site_recurrence"]={}
    for ref in ("all_23","block_1","matched"):
        h=set(s["references"][ref]["any_budget_capacity_only_ids"])
        a=set(m["references"][ref]["any_budget_capacity_only_ids"])
        s["cross_period_site_recurrence"][ref]=({"historical":len(h),"modern":len(a),"both":len(h&a),"both_ids":sorted(h&a),"historical_only":sorted(h-a)} if s["success"] else None)
    write(out/"historical_summary.json",s)
    print("HISTORICAL_SUMMARY "+json.dumps(s,allow_nan=False),flush=True)
    if not s["success"]:raise RuntimeError("No successfully analyzed historical sites; scientific gate not evaluable")


def probe(sample,out):
    rows=verify_sample(sample)
    selected={}
    for r in rows:selected.setdefault(r["continent"],r)
    picks=list(selected.values())
    cross=next((r for r in rows if ";" in r["tiles"]),None)
    if cross is not None and cross["lake_id"] not in {r["lake_id"] for r in picks}:picks.append(cross)
    receipt=[]
    for r in picks:
        tiles=r["tiles"].split(";");bbox=[float(r[k]) for k in ("west","south","east","north")]
        for y,m in ((2018,1),(2019,7),(2020,2)):
            a,t,parts=read(tiles,bbox,y,m)
            q={"site":r["lake_id"],"continent":r["continent"],"year":y,"month":m,
               "shape":list(a.shape),"transform":list(t),"known_fraction":float((a!=0).mean()),
               "class_counts":{str(i):int((a==i).sum()) for i in (0,1,2)},"parts":parts}
            receipt.append(q);print("LEGACY_PROBE "+json.dumps(q,allow_nan=False),flush=True)
    if not any(z["known_fraction"]>0 for z in receipt):raise ValueError("Every probe had no observations")
    out.mkdir(parents=True,exist_ok=True)
    write(out/"legacy_probe.json",{"product":PRODUCT,"sites":len(picks),"windows":len(receipt),"records":receipt})
    print("LEGACY_PROBE_SUMMARY "+json.dumps({"product":PRODUCT,"sites":len(picks),"windows":len(receipt),"any_known":True}),flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--mode",choices=["test","probe","run","summary"],required=True)
    p.add_argument("--sample",type=Path);p.add_argument("--shard");p.add_argument("--input",type=Path);p.add_argument("--modern",type=Path);p.add_argument("--out",type=Path)
    a=p.parse_args()
    if a.mode=="test":original_tests();legacy_tests();assert START==2018;print("Historical period tests passed")
    elif a.mode=="probe":probe(a.sample,a.out)
    elif a.mode=="run":run(a.sample,a.shard,a.out)
    else:summarize(a.input,a.sample,a.modern,a.out)
