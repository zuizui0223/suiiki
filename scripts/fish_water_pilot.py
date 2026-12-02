"""Fish-station water exposure pilot, frozen before seeing the corrected candidates.

Exact reported station coordinates, no outcome-guided snapping; 30 m
topological sensitivity, 60 m capped graph. All results are image-defined
opportunity, not realized movement. No ecological regression at this gate.
"""
import argparse
import csv
import hashlib
import itertools
import json
import math
import traceback
from collections import Counter,defaultdict
from pathlib import Path
import numpy as np
from scipy import ndimage
from order_holdout import read as modern_read
from legacy_monthly import read as legacy_read
from handoff_sensitivity import Landscape
from schedule_macro import coarse,area_rows

SALT="fish-station-water-pilot-v1-20261202"
N_PER_STUDY=4
SHARDS=8
BUFFER_KM=5.0
CAPS=(1.,4.,8.)
R=6371.0088
KEYS=("study","source_lat","source_lon","target_lat","target_lon","t0_year","t0_month","t1_year","t1_month")

def write(p,x):p.write_text(json.dumps(x,indent=2,allow_nan=False)+"\n")
def key(r):return "|".join(str(r[k]) for k in KEYS)
def rank(r):return hashlib.sha256((SALT+"|"+key(r)).encode()).hexdigest()
def interval_key(r):return tuple(r[k] for k in ("study","target_lat","target_lon","t0_year","t0_month","t1_year","t1_month"))
def idx(y,m):return 12*int(y)+int(m)-1

def prepare(src,out):
    meta=json.loads((src/"fish_feasibility.json").read_text())
    if meta["valid_species"]<=0:raise RuntimeError("Corrected fish taxonomy not evaluable")
    out.mkdir(parents=True,exist_ok=True)
    p=src/"candidate_pairs.csv"
    rows=list(csv.DictReader(p.open(newline=""))) if p.exists() else []
    if len(rows)!=meta["candidate_ordered_site_time_pairs"]:raise ValueError("Candidate receipt mismatch")
    if len({key(r) for r in rows})!=len(rows):raise ValueError("Duplicate source-target intervals")
    groups=defaultdict(list);ex=Counter()
    for r in rows:
        n=int(r["source_candidate_species"])
        if n<=0:ex["no_baseline_candidate_species"]+=1;continue
        if min(int(r[k]) for k in ("source_t0_sample_ids","target_t0_sample_ids","target_t1_sample_ids"))<=0:
            ex["sample_identifier_missing"]+=1;continue
        t0,t1=idx(r["t0_year"],r["t0_month"]),idx(r["t1_year"],r["t1_month"])
        if not 2<=t1-t0<=5 or t0//12<=2021<t1//12:raise ValueError("Invalid candidate time interval")
        groups[r["study"]].append(r)
    selected=[];counts={}
    for s,rr in sorted(groups.items()):
        seen=set();chosen=[]
        # Select one source per target interval, hash-ranked independent of
        # target follow-up species or richness. Same target may recur in time.
        for r in sorted(rr,key=rank):
            k=interval_key(r)
            if k in seen:continue
            seen.add(k);chosen.append({**r,"case_id":rank(r)[:20]})
        counts[s]={"eligible_source_pairs":len(rr),"eligible_target_intervals":len(chosen),"pilot_cases":min(len(chosen),N_PER_STUDY)}
        selected.extend(chosen[:N_PER_STUDY])
    if len({r["case_id"] for r in selected})!=len(selected):raise ValueError("Case ID collision")
    write(out/"pilot_cases.json",selected)
    digest=hashlib.sha256((out/"pilot_cases.json").read_bytes()).hexdigest()
    summary={"source_run":46893270693,"candidate_rows":len(rows),"eligible_studies":len(groups),"selected_cases":len(selected),
             "study_counts":counts,"exclusions":dict(ex),"sample_sha256":digest,
             "scope":"fixed outcome-blind feasibility subset, not biological inference"}
    write(out/"pilot_frame.json",summary)
    print("FISH_WATER_FRAME "+json.dumps(summary,allow_nan=False),flush=True)

def tile(x,y):
    a=int(math.floor(x/10)*10);b=int(math.ceil(y/10)*10)
    return f"{abs(a)}{'W' if a<0 else 'E'}_{abs(b)}{'S' if b<0 else 'N'}"

def bounds(r):
    x0,x1=map(float,(r["source_lon"],r["target_lon"]))
    y0,y1=map(float,(r["source_lat"],r["target_lat"]))
    if abs(x0-x1)>180:raise ValueError("Dateline pair not supported")
    dy=BUFFER_KM/111.195
    dx=BUFFER_KM/(111.195*math.cos(math.radians((y0+y1)/2)))
    box=[min(x0,x1)-dx,min(y0,y1)-dy,max(x0,x1)+dx,max(y0,y1)+dy]
    if not (-180<=box[0]<box[2]<180 and -60<=box[1]<box[3]<=80):
        raise ValueError("AOI outside product domain")
    tiles=sorted({tile(x,y) for x in (box[0],box[2]) for y in (box[1],box[3])})
    return box,tiles

def anchors(r,tr,b,shape):
    a,_,c,_,e,f=tr
    q=[]
    for label in ("source","target"):
        x,y=float(r[label+"_lon"]),float(r[label+"_lat"])
        i=math.floor((y-f)/e/b);j=math.floor((x-c)/a/b)
        if not (0<=i<shape[0] and 0<=j<shape[1]):raise ValueError("Station outside retained raster")
        q.append((i,j))
    an=np.asarray(q,int)
    if np.array_equal(an[0],an[1]):raise ValueError("Stations occupy same grid cell")
    return an

def static(mask,an):
    z,n=ndimage.label(np.any(mask,axis=0),structure=ndimage.generate_binary_structure(2,1))
    i,j=an
    return bool(mask[0,*i] and mask[-1,*j] and z[*i]>0 and z[*i]==z[*j])

def endpoints(mask,an):
    i,j=an
    return [bool(mask[0,*i]),bool(mask[0,*j]),bool(mask[-1,*j])]

def summarize_masks(ll,hh,an,tr,b):
    n=len(ll);obs=tuple(range(n))
    alts=[(0,*p,n-1) for p in itertools.permutations(range(1,n-1)) if (0,*p,n-1)!=obs]
    A=Landscape(ll,an,tr,b);B=A if np.array_equal(ll,hh) else Landscape(hh,an,tr,b)
    def reach(p):
        return [bool(A.reachable(p)[0,1]),bool(B.reachable(p)[0,1])]
    st=[static(ll,an),static(hh,an)];rr=reach(obs)
    if rr[0]>rr[1] or st[0]>st[1] or any(x>y for x,y in zip(rr,st)):
        raise AssertionError("Reachability nesting")
    # Every source/target observation month must be supported by known water
    # for the primary biological alignment gate, including target at t0.
    ep=[endpoints(ll,an),endpoints(hh,an)]
    alt=[reach(p) for p in alts]
    for a in alt:
        if a[0]>a[1] or any(x>y for x,y in zip(a,st)):raise AssertionError("Alternative reach outside union")
    w=area_rows(ll.shape[1:],(tr[0]*b,0,tr[2],0,tr[4]*b,tr[5]))
    total=float(w.sum()*ll.shape[2])
    wa=lambda m:float((m*w).sum()/total)
    out={"grain":b,"endpoint_support_known":ep[0],"endpoint_support_possible":ep[1],
         "static_known":st[0],"static_possible":st[1],"ordered_known":rr[0],"ordered_possible":rr[1],
         "static_gap_certified":bool(st[0] and not rr[1]),
         "alternative_n":len(alt),"alternative_known_n":sum(a[0] for a in alt),"alternative_possible_n":sum(a[1] for a in alt),
         "order_facilitation_certified":bool(rr[0] and any(not a[1] for a in alt)),
         "order_inhibition_certified":bool(not rr[1] and any(a[0] for a in alt)),
         "mean_known_wet_fraction":float(np.mean([wa(m) for m in ll])),
         "mean_ambiguous_fraction":float(np.mean([wa(h&~l) for l,h in zip(ll,hh)]))}
    if b==2:
        def budget(G,p,v,unlimited):
            return bool(unlimited and G.budget(p,0,v)[1])
        cap={}
        for v in CAPS:
            q=[budget(A,obs,v,rr[0]),budget(B,obs,v,rr[1])]
            if q[0]>q[1] or any(x>y for x,y in zip(q,rr)):raise AssertionError("Capacity nesting")
            cap[str(v)]={"known":q[0],"possible":q[1]}
        # Only one order-specific capped comparison at frozen 4 km.
        for p,a in zip(alts,alt):
            if a[0]>a[1]:raise AssertionError("Alternative nesting")
        aq=[[budget(A,p,4.,a[0]),budget(B,p,4.,a[1])] for p,a in zip(alts,alt)]
        q=cap["4.0"]
        if any(x[0]>x[1] for x in aq):raise AssertionError("Capped reference nesting")
        out["capacity_grid"]=cap
        out["capacity_4_alternative_known_n"]=sum(x[0] for x in aq)
        out["capacity_4_alternative_possible_n"]=sum(x[1] for x in aq)
        out["capacity_4_facilitation_certified"]=bool(q["known"] and any(not x[1] for x in aq))
        out["capacity_4_inhibition_certified"]=bool(not q["possible"] and any(x[0] for x in aq))
    return out

def process(r):
    box,tiles=bounds(r);t0=idx(r["t0_year"],r["t0_month"]);t1=idx(r["t1_year"],r["t1_month"])
    rd=legacy_read if t0//12<=2021 else modern_read
    stack=[];tr=None;shape=None;manifest=[]
    for k in range(t0,t1+1):
        y,m=k//12,k%12+1
        a,t,parts=rd(tiles,box,y,m)
        if tr is None:tr=t;shape=a.shape
        if a.shape!=shape or not np.allclose(tr,t,rtol=0,atol=1e-10):raise ValueError("Month grid changed")
        manifest.append({"year":y,"month":m,"parts":parts,"sha256":hashlib.sha256(a.tobytes()).hexdigest()})
        # Same AOI extent for native and 2x2 block.
        stack.append(a[:a.shape[0]//2*2,:a.shape[1]//2*2].copy())
    stack=np.asarray(stack)
    result={"case_id":r["case_id"],"study":r["study"],"status":"ok","candidate":r,
            "product":"VER5-0" if t0//12<=2021 else "v1.5","manifest":manifest,"grains":{}}
    for b in (1,2):
        if b==1:ll,hh=stack==2,stack!=1
        else:ll,hh=map(np.asarray,zip(*(coarse(a,tr,block=b) for a in stack)))
        an=anchors(r,tr,b,ll.shape[1:])
        result["grains"][str(b)]=summarize_masks(ll,hh,an,tr,b)
    return result

def run(src,shard,out):
    frame=json.loads((src/"pilot_frame.json").read_text());p=src/"pilot_cases.json"
    if hashlib.sha256(p.read_bytes()).hexdigest()!=frame["sample_sha256"]:raise ValueError("Pilot frame hash changed")
    rows=json.loads(p.read_text());out.mkdir(parents=True,exist_ok=True)
    status=[]
    for r in rows[int(shard)::SHARDS]:
        try:z=process(r)
        except Exception as e:
            traceback.print_exc()
            z={"case_id":r["case_id"],"study":r["study"],"status":"error","reason":str(e),"candidate":r,"grains":{}}
        write(out/f"case_{z['case_id']}.json",z)
        status.append({"case_id":z["case_id"],"study":z["study"],"status":z["status"],"reason":z.get("reason")})
    write(out/f"status_{shard}.json",status)
    print("FISH_WATER_SHARD "+json.dumps({"shard":shard,"cases":len(status),"success":sum(z["status"]=="ok" for z in status)}),flush=True)

def summarize(folder,src,out):
    expected=json.loads((src/"pilot_cases.json").read_text())
    rows=[json.loads(p.read_text()) for p in sorted(folder.glob("**/case_*.json"))]
    if len(rows)!=len(expected) or {r["case_id"] for r in rows}!={r["case_id"] for r in expected}:raise ValueError("Missing/duplicate pilot cases")
    ok=[r for r in rows if r["status"]=="ok"]
    result={"status":"FEASIBILITY_ONLY" if ok else "NOT_EVALUABLE_NO_EXPOSURES",
        "intended":len(expected),"reported":len(rows),"successful":len(ok),"studies":len({r["study"] for r in ok}),
        "failures":[{"case_id":r["case_id"],"study":r["study"],"reason":r.get("reason")} for r in rows if r["status"]!="ok"],
        "grains":{}}
    for b in ("1","2"):
        q=[r for r in ok if all(r["grains"][b]["endpoint_support_known"])]
        # Not ecological estimates; these counts describe whether a future
        # model can use the actual station panel. No fit or p-value.
        result["grains"][b]={"known_wet_observed_endpoints":len(q),"studies":len({r["study"] for r in q}),
           "static_known":sum(r["grains"][b]["static_known"] for r in q),
           "ordered_known":sum(r["grains"][b]["ordered_known"] for r in q),
           "ordered_possible":sum(r["grains"][b]["ordered_possible"] for r in q),
           "static_gap_certified":sum(r["grains"][b]["static_gap_certified"] for r in q),
           "has_interior_order_alternatives":sum(r["grains"][b]["alternative_n"]>0 for r in q),
           "order_facilitation":sum(r["grains"][b]["order_facilitation_certified"] for r in q),
           "order_inhibition":sum(r["grains"][b]["order_inhibition_certified"] for r in q),
           "by_study":{s:sum(r["study"]==s for r in q) for s in sorted({r["study"] for r in q})},
           "baseline_candidate_species_count":sum(int(r["candidate"]["source_candidate_species"]) for r in q),
           "later_new_detection_count":sum(int(r["candidate"]["newly_detected_at_target"]) for r in q)}
        if b=="2":
            result["grains"][b]["capacity_4_known"]=sum(r["grains"][b]["capacity_grid"]["4.0"]["known"] for r in q)
            result["grains"][b]["capacity_4_possible"]=sum(r["grains"][b]["capacity_grid"]["4.0"]["possible"] for r in q)
            result["grains"][b]["capacity_4_order_facilitation"]=sum(r["grains"][b]["capacity_4_facilitation_certified"] for r in q)
            result["grains"][b]["capacity_4_order_inhibition"]=sum(r["grains"][b]["capacity_4_inhibition_certified"] for r in q)
    result["known_endpoint_support_both_grains"]=sum(all(all(r["grains"][b]["endpoint_support_known"]) for b in ("1","2")) for r in ok)
    out.mkdir(parents=True,exist_ok=True);write(out/"fish_water_pilot_summary.json",result)
    print("FISH_WATER_SUMMARY "+json.dumps(result,allow_nan=False),flush=True)

def tests():
    # Toy route opens in order. The fixed first/last endpoints are wet.
    r={"source_lon":.000125,"source_lat":.999875,"target_lon":.001125,"target_lat":.999875}
    tr=(.00025,0,0,0,-.00025,1)
    an=anchors(r,tr,1,(1,6));assert an.tolist()==[[0,0],[0,4]]
    l=np.array([[[1,1,0,0,1,0]],[[0,1,1,0,0,0]],[[0,0,1,1,0,0]],[[0,0,0,1,1,0]]],bool)
    q=summarize_masks(l,l,an,tr,1)
    assert q["static_known"] and q["ordered_known"] and q["order_facilitation_certified"]
    assert q["endpoint_support_known"]==[True,True,True]
    assert tile(-.1,0.1)=="10W_10N"
    # Changing a future count must not change the deterministic rank.
    z={k:"1" for k in KEYS};assert rank({**z,"newly_detected_at_target":0})==rank({**z,"newly_detected_at_target":10})
    print("Fish-station alignment and temporal reference tests passed",flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--mode",choices=["test","prepare","run","summary"],required=True)
    p.add_argument("--input",type=Path);p.add_argument("--frame",type=Path);p.add_argument("--out",type=Path);p.add_argument("--shard")
    a=p.parse_args()
    if a.mode=="test":tests()
    elif a.mode=="prepare":prepare(a.input,a.out)
    elif a.mode=="run":run(a.frame,a.shard,a.out)
    else:summarize(a.input,a.frame,a.out)
