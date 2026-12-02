"""Post-replication native-grid refinement audit of every capacity-only reversal
in the two 90-outlet era panels. No new population estimate or changed gate."""
import argparse
import hashlib
import json
import itertools
from collections import defaultdict
from pathlib import Path
import numpy as np
from order_holdout import read as modern_read, OBS, ORDERS, ALT, ref_sets
from legacy_monthly import read as historic_read
from schedule_macro import coarse, anchors_from_training, BLOCK
from handoff_sensitivity import Landscape
from global_wave import turnover, area_rows
from rewiring_audit import match
from mobility_grid import LABELS

GRAINS=(10,5,2)
EXPECTED={"modern":{"10043","116148","118329","1497","16220","1632","1650","907"},
          "historical":{"1611","16220","182427"}}
START={"modern":2022,"historical":2018}

def dump(path,obj):
    path.write_text(json.dumps(obj,indent=2,allow_nan=False)+"\n")

def records(folder):
    for p in sorted(folder.glob("**/replication_*.json")):
        if p.name in ("replication_summary.json","replication_frame.json"):continue
        yield json.loads(p.read_text())

def targets(r):
    items={}
    for k,w in r["windows"].items():
        for label in LABELS:
            z=w[label]
            if label in ("0.0","unlimited"):continue
            for q in z["all_23"]["certificates"]:
                alt=tuple(q["alternative"])
                for pair in q["capacity_only_pairs"]:
                    key=(k,label,alt,tuple(pair))
                    items[key]={"window":k,"budget":float(label),"alternative":list(alt),"pair":pair,
                        "block":False,"coarse_matched":False}
            for ref,field in (("block_1","block"),("matched","coarse_matched")):
                for q in z.get(ref,{}).get("certificates",[]):
                    for pair in q["capacity_only_pairs"]:
                        key=(k,label,tuple(q["alternative"]),tuple(pair))
                        if key not in items:raise ValueError("Reference certificate not in full panel")
                        items[key][field]=True
    return [items[k] for k in sorted(items)]

def prepare(modern,historical,out):
    out.mkdir(parents=True,exist_ok=True)
    allrows=[]
    for era,folder in (("modern",modern),("historical",historical)):
        rows=list(records(folder));seen=set()
        if len(rows)!=90 or len({r["site"] for r in rows})!=90:raise ValueError("Original IDs incomplete")
        for r in rows:
            if r["status"]!="ok":continue
            t=targets(r)
            if not t:continue
            i=r["site"];seen.add(i);tag=era+"_"+i
            dump(out/f"target_{tag}.json",{"era":era,"original":r,"targets":t})
            allrows.append({"tag":tag,"era":era,"site":i,"n":len(t)})
        if seen!=EXPECTED[era]:raise ValueError("Frozen positive cohort mismatch")
    dump(out/"targets.json",allrows)
    print("GRAIN_TARGETS "+json.dumps({"cohorts":len(allrows),"sites":len({r["site"] for r in allrows}),
        "certificates":sum(r["n"] for r in allrows),"by_era":{e:sum(r["n"] for r in allrows if r["era"]==e) for e in EXPECTED}}),flush=True)

def read_verified(era,r,dates):
    rd=modern_read if era=="modern" else historic_read
    known={(m["year"],m["month"]):m["mosaic_sha256"] for m in r["manifest"]}
    if len(known)!=36:raise ValueError("Incomplete archived manifest")
    tr=None;shape=None;out={}
    for y,m in sorted(dates):
        a,t,parts=rd(r["selection"]["tiles"],r["selection"]["bbox"],y,m)
        if hashlib.sha256(a.tobytes()).hexdigest()!=known[(y,m)]:raise ValueError("Raster fingerprint changed")
        if tr is None:tr=t;shape=a.shape
        if a.shape!=shape or not np.allclose(tr,t,rtol=0,atol=1e-10):raise ValueError("Grid changed")
        # Same physical AOI at every grain: crop incomplete 10x10 blocks.
        out[(y,m)]=a[:shape[0]//10*10,:shape[1]//10*10].copy()
    return out,tr

def fixed_native_anchors(train,an):
    """Within each original 10x10 anchor footprint, choose a native pixel
    by 2018/2022 training wet count, then known count, distance, row,col.
    Never choose endpoints by test-window water status or reachability."""
    wet=np.sum(train==2,axis=0);valid=np.sum(train!=0,axis=0)
    native=[]
    for r,c in an:
        rr,cc=np.indices((10,10));rr=rr.ravel()+int(r)*10;cc=cc.ravel()+int(c)*10
        d=(rr-(r*10+4.5))**2+(cc-(c*10+4.5))**2
        k=np.lexsort((cc,rr,d,-valid[rr,cc].astype(int),-wet[rr,cc].astype(int)))[0]
        native.append((int(rr[k]),int(cc[k])))
    a=np.asarray(native,int)
    if not np.array_equal(a//10,an):raise AssertionError("Endpoint left original footprint")
    return a

def descriptors(lo,hi,tr,b):
    t=(tr[0]*b,0,tr[2],0,tr[4]*b,tr[5])
    w=area_rows(lo.shape[1:],t)
    x=np.where(lo,2,np.where(hi,0,1)).astype(np.uint8)
    a=np.full((6,6,3),np.nan)
    for i,j in itertools.combinations(range(6),2):
        z=turnover(x[i],x[j],w)
        a[i,j]=a[j,i]=[np.nan if z[k] is None else z[k] for k in ("known_jaccard_dissimilarity","known_net_component","common_valid_fraction")]
    return {p:np.mean([a[i,j] for i,j in zip(p[:-1],p[1:])],axis=0) for p in ORDERS}

def classify(good_l,good_h,bad_l,bad_h,common):
    lower=all(good_l) and not any(bad_h)
    upper=all(good_h) and not any(bad_l)
    if lower and not upper:raise AssertionError("Non-nested certificates")
    if lower and common:return "capacity_only_retained"
    if lower:return "reversal_retained_not_capacity_only"
    return "unresolved" if upper else "excluded_at_same_budget"

def assess(ll,hh,tr,an,items,b):
    A=Landscape(ll,an,tr,b);B=Landscape(hh,an,tr,b)
    cache={};reach={}
    def decision(label,p,s,t,cap):
        G=A if label=="L" else B;key=(label,p,s,cap)
        if key not in cache:cache[key]=G.budget(p,s,cap)
        return bool(cache[key][t])
    def unlimited(p,s,t):
        if p not in reach:reach[p]=A.reachable(p)
        return bool(reach[p][s,t])
    desc=descriptors(ll,hh,tr,b)
    matched={p for p in ALT if np.isfinite(desc[OBS]).all() and np.isfinite(desc[p]).all() and
             (np.abs(desc[p]-desc[OBS])<=np.array([.05,.025,.05])+1e-8).all()}
    results=[]
    for z in items:
        i,j=z["pair"];p=tuple(z["alternative"]);v=z["budget"]
        good=[(OBS,i,j),(p,j,i)];bad=[(OBS,j,i),(p,i,j)]
        gl=[decision("L",*q,v) for q in good];gh=[decision("H",*q,v) for q in good]
        bl=[decision("L",*q,v) for q in bad];bh=[decision("H",*q,v) for q in bad]
        if any(l and not h for l,h in zip(gl+bl,gh+bh)):raise AssertionError("Nesting failed")
        common=all(unlimited(*q) for q in good+bad)
        # First and last snapshots fixed; endpoint wetness can explain losses.
        ep=bool(ll[0,an[i,0],an[i,1]] and ll[-1,an[i,0],an[i,1]] and
                ll[0,an[j,0],an[j,1]] and ll[-1,an[j,0],an[j,1]])
        result={**z,"grain_native_pixels":b,"classification":classify(gl,gh,bl,bh,common),
                "common_known_unlimited":common,"both_endpoints_known_wet_both_ends":ep,
                "good_known":gl,"good_permissive":gh,"bad_known":bl,"bad_permissive":bh,
                "grain_matched":len(matched)>=4 and p in matched}
        results.append(result)
    return results

def process(target,out):
    obj=json.loads(target.read_text());era=obj["era"];r=obj["original"];items=obj["targets"]
    start=START[era];train_dates={(start,m) for m in range(1,13)}
    dates=set(train_dates)
    for z in items:
        y,m=map(int,z["window"].split("-"))
        dates.update((y,m+j) for j in range(6))
    raw,tr=read_verified(era,r,dates)
    train=np.asarray([raw[(start,m)] for m in range(1,13)])
    tlo=np.asarray([coarse(a,tr,block=10)[0] for a in train])
    an=anchors_from_training(tlo)
    a,_,c,_,e,f=tr
    coords=[[float(c+(j+.5)*10*a),float(f+(i+.5)*10*e)] for i,j in an]
    if len(an)!=r["anchors_n"] or not np.allclose(coords,r["anchor_lonlat"],rtol=0,atol=1e-10):
        raise ValueError("Coarse training anchors changed")
    native=fixed_native_anchors(train,an)
    result={"era":era,"site":r["site"],"continent":r["continent"],"n":len(items),
            "verified_rasters":len(raw),"native_training_endpoints":native.tolist(),"records":[]}
    for k in sorted({z["window"] for z in items}):
        y,m=map(int,k.split("-"))
        z=[q for q in items if q["window"]==k]
        stack=[raw[(y,m+j)] for j in range(6)]
        for b in GRAINS:
            fine=native//b
            lo,hi=map(np.asarray,zip(*(coarse(x,tr,block=b) for x in stack)))
            if len({tuple(x) for x in fine})!=len(an):raise AssertionError("Endpoints merged")
            rec=assess(lo,hi,tr,fine,z,b)
            if b==10:
                if any(q["classification"]!="capacity_only_retained" or q["grain_matched"]!=q["coarse_matched"] for q in rec):
                    raise ValueError("Frozen 300 m certificates failed to reproduce")
            result["records"].extend(rec)
            print(f"GRAIN_WINDOW {era} {r['site']} {k} {b} {len(rec)}",flush=True)
    out.mkdir(parents=True,exist_ok=True)
    dump(out/f"grain_{era}_{r['site']}.json",result)
    print("GRAIN_SITE "+json.dumps({"era":era,"site":r["site"],"n":len(items),
        "retained":{str(b):sum(q["classification"]=="capacity_only_retained" for q in result["records"] if q["grain_native_pixels"]==b) for b in GRAINS}}),flush=True)

def summarize(folder,target,out):
    expected=json.loads((target/"targets.json").read_text())
    rows=[json.loads(p.read_text()) for p in sorted(folder.glob("**/grain_*.json")) if p.name!="grain_summary.json"]
    tags={r["era"]+"_"+r["site"]:r for r in rows}
    if set(tags)!={r["tag"] for r in expected} or len(tags)!=len(rows):raise ValueError("Incomplete cohort panel")
    records=[]
    for v in expected:
        r=tags[v["tag"]]
        for b in GRAINS:
            q=[z for z in r["records"] if z["grain_native_pixels"]==b]
            if len(q)!=v["n"]:raise ValueError("Incomplete witness panel")
            records.extend({**z,"site":r["site"],"era":r["era"],"continent":r["continent"]} for z in q)
    result={"scope":"selected previously positive site-era-pair-order-budget comparisons; not new replication or prevalence",
            "site_era_cohorts":len(rows),"unique_sites":len({r["site"] for r in rows}),
            "certificates_per_grain":sum(r["n"] for r in expected),"results":{}}
    for label,cond in (("all",lambda q:True),("modern",lambda q:q["era"]=="modern"),
        ("historical",lambda q:q["era"]=="historical"),("block",lambda q:q["block"]),
        ("coarse_matched",lambda q:q["coarse_matched"])):
        result["results"][label]={}
        for b in GRAINS:
            q=[z for z in records if cond(z) and z["grain_native_pixels"]==b]
            p=[z for z in q if z["classification"]=="capacity_only_retained"]
            result["results"][label][str(b)]={"witnesses":len(q),"retained_capacity_only":len(p),
                "retained_reversal_any":sum(z["classification"] in ("capacity_only_retained","reversal_retained_not_capacity_only") for z in q),
                "unresolved":sum(z["classification"]=="unresolved" for z in q),
                "excluded_at_same_budget":sum(z["classification"]=="excluded_at_same_budget" for z in q),
                "endpoints_known_wet":sum(z["both_endpoints_known_wet_both_ends"] for z in q),
                "common_known_unlimited":sum(z["common_known_unlimited"] for z in q),
                "retained_cohorts":len({(z["era"],z["site"]) for z in p}),
                "retained_sites":len({z["site"] for z in p}),"retained_ids":sorted({z["era"]+"_"+z["site"] for z in p}),
                "retained_grain_matched":sum(z["grain_matched"] for z in p),
                "retained_grain_matched_sites":len({z["site"] for z in p if z["grain_matched"]})}
    out.mkdir(parents=True,exist_ok=True);dump(out/"grain_summary.json",result)
    print("GRAIN_SUMMARY "+json.dumps(result,allow_nan=False),flush=True)

def tests():
    assert classify([1,1],[1,1],[0,0],[0,0],True)=="capacity_only_retained"
    assert classify([1,1],[1,1],[0,0],[0,0],False)=="reversal_retained_not_capacity_only"
    assert classify([1,0],[1,1],[0,0],[0,1],True)=="unresolved"
    assert classify([1,0],[1,0],[0,0],[0,1],True)=="excluded_at_same_budget"
    x=np.ones((12,20,20),np.uint8);x[:,2,3]=2;x[:,11,14]=2
    an=np.array([[0,0],[1,1]])
    y=fixed_native_anchors(x,an)
    assert np.array_equal(y,[[2,3],[11,14]])
    assert np.array_equal(y//10,an)
    tr=(.00025,0,0,0,-.00025,20)
    for b in GRAINS:
        l,h=coarse(x[0],tr,block=b)
        assert l.shape==(20//b,20//b) and np.all(l<=h)
    print("Grid refinement endpoint and certificate tests passed",flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--mode",choices=["test","prepare","site","summary"],required=True)
    p.add_argument("--modern",type=Path);p.add_argument("--historical",type=Path)
    p.add_argument("--target",type=Path);p.add_argument("--input",type=Path);p.add_argument("--out",type=Path)
    a=p.parse_args()
    if a.mode=="test":tests()
    elif a.mode=="prepare":prepare(a.modern,a.historical,a.out)
    elif a.mode=="site":process(a.target,a.out)
    else:summarize(a.input,a.target,a.out)
