"""Post-holdout capacity-interval audit of ALL previously certified 4-km
reciprocal reversals. Fixed equal-duration layers, no new prevalence inference.

A monotone distance-budget decision brackets the minimum capacity of a
coherent path. For a reciprocal reversal, two directions must succeed in
known water and their opposing directions fail even in permissive water.
Their intersection gives a continuous, observation-completion-robust interval
of constant per-layer capacity, not a continuous-duration schedule envelope.
"""
import argparse
from collections import defaultdict
import hashlib
import json
import math
from pathlib import Path
import shutil
import numpy as np

from handoff_sensitivity import Landscape
from order_holdout import load, OBS, CAP, BLOCK, anchors_from_training
from rewiring_audit import unpack, evaluate, match

TOL=.005 # km per equal-duration layer, numerical bracket width
EPS=1e-8
GRID=(1.,2.,3.,3.5,4.,4.5,5.,6.,8.,12.,16.)
EXPECTED_IDS=("10196","10363","118091","1525","1614","1628","940")


def read_json(p):return json.loads(p.read_text())
def write_json(p,x):p.write_text(json.dumps(x,indent=2,allow_nan=False)+"\n")
def median(x):return float(np.median(x)) if len(x) else None

def prepare(raw,cert,out):
    # Use every all-23 reciprocal witness, not selected best examples.
    q=read_json(cert/"rewiring_certificates.json")
    expected={(str(r["site"]),r["window"],tuple(r["alternative"]),tuple(pair))
              for r in q if r["reference"]=="all_23" for pair in r["reciprocal_pairs"]}
    if len({(i,w,p) for i,w,p,_ in expected})!=72 or len({(i,w) for i,w,p,_ in expected})!=9:
        raise ValueError("Frozen witness count mismatch")
    if tuple(sorted({i for i,w,p,a in expected}))!=EXPECTED_IDS:
        raise ValueError("Frozen witness sites differ")
    out.mkdir(parents=True,exist_ok=True)
    observed=set();targets=[]
    files=sorted(raw.glob("**/holdout_*.json"))
    files=[p for p in files if p.name!="holdout_summary.json"]
    ids=[]
    for path in files:
        r=read_json(path);site=str(r["selection"]["site"]);ids.append(site)
        if r["status"]!="ok":continue
        items=[]
        for window,w in sorted(r["windows"].items()):
            records={tuple(z["order"]):z for z in w["order_records"]}
            data={p:unpack(z,r["anchors_n"]) for p,z in records.items()}
            alts=sorted(set(records)-{OBS})
            matched=[p for p in alts if match(records[OBS]["descriptor"],records[p]["descriptor"])]
            if len(matched)!=w["n_matched_candidate"]:raise ValueError("Matched reference mismatch")
            for alt in alts:
                z=evaluate(data[OBS],data[alt])
                cap_only=set(z["capacity_only_reciprocal_pairs"])
                for pair in z["reciprocal_pairs"]:
                    pair=tuple(pair);observed.add((site,window,alt,pair))
                    items.append({"window":window,"alternative":list(alt),"pair":list(pair),
                                  "capacity_only":pair in cap_only,
                                  "block":alt==(0,3,4,1,2,5),
                                  "matched":len(matched)>=4 and alt in matched})
        if items:
            shutil.copyfile(path,out/f"original_{site}.json")
            write_json(out/f"targets_{site}.json",items)
            targets.extend((site,x) for x in items)
    if len(ids)!=126 or len(set(ids))!=126 or observed!=expected:
        raise ValueError("Raw holdout and archived certificate disagree")
    summary={"sites":list(EXPECTED_IDS),"witness_pairs":len(targets),
             "comparisons":72,"windows":9,
             "targets":[{"site":site,**x} for site,x in targets]}
    write_json(out/"targets.json",summary)
    print("INTERVAL_TARGETS "+json.dumps({k:v for k,v in summary.items() if k!="targets"}),flush=True)


def bracket(decision,unlimited,success4):
    """Return [last tested failure, first tested success] for v*, or infinity.
    Off-diagonal endpoints and strictly positive edge lengths imply failure at 0.
    For finite paths, a sufficient budget is found by doubling, with an upper
    limit supplied by the caller's finite graph (see Thresholds).
    """
    if bool(decision(CAP))!=bool(success4):raise ValueError("4-km witness not reproduced")
    if not unlimited:
        if success4:raise AssertionError("Finite budget cannot beat unlimited")
        return (None,None)
    if success4:
        lo,hi=0.,CAP
    else:
        lo,hi=CAP,2*CAP
        while not decision(hi):
            lo,hi=hi,2*hi
            if hi>1e8:raise ValueError("Finite upper search exceeded guard")
    if decision(lo) or not decision(hi):
        raise AssertionError("Initial threshold bracket invalid")
    while hi-lo>TOL:
        m=(hi+lo)/2
        if decision(m):hi=m
        else:lo=m
    return lo,hi


class Thresholds:
    def __init__(self,lo,hi,an,tr):
        self.land={"known":Landscape(lo,an,tr),"permissive":Landscape(hi,an,tr)}
        self.reach={};self.cache={};self.thresholds={}
    def unlimited(self,mask,order):
        k=(mask,order)
        if k not in self.reach:self.reach[k]=self.land[mask].reachable(order)
        return self.reach[k]
    def decision(self,mask,order,source,target,budget):
        k=(mask,order,source,float(budget))
        if k not in self.cache:
            self.cache[k]=self.land[mask].budget(order,source,budget)
        return bool(self.cache[k][target])
    def get(self,mask,order,source,target,success4):
        key=(mask,order,source,target)
        if key in self.thresholds:
            old,br=self.thresholds[key]
            if old!=success4:raise ValueError("Contradictory archived witness")
            return br
        unlimited=bool(self.unlimited(mask,order)[source,target])
        def decide(v):return self.decision(mask,order,source,target,v)
        br=bracket(decide,unlimited,success4)
        self.thresholds[key]=(success4,br)
        return br


def interval(good,bad):
    """Sufficient interval and enclosing endpoint brackets for the certificate.
    Good known-water thresholds must all be <= v. Bad permissive thresholds
    must all be > v. The failed test lower endpoint is itself safe.
    None means an infinite upper boundary (both bad directions disconnected).
    """
    if any(a is None or b is None for a,b in good):
        raise ValueError("Good direction unexpectedly impossible")
    lo0=max(a for a,b in good);lo1=max(b for a,b in good)
    finite=[(a,b) for a,b in bad if a is not None]
    hi0=min((a for a,b in finite),default=None)
    hi1=min((b for a,b in finite),default=None)
    if lo1>CAP+EPS or (hi0 is not None and hi0<CAP-EPS):
        raise AssertionError("Conservative interval must contain frozen budget")
    return {"inner_start_km":lo1,"inner_end_km":hi0,
            "lower_endpoint_bracket_km":[lo0,lo1],
            "upper_endpoint_bracket_km":[hi0,hi1],
            "certified_width_km":None if hi0 is None else max(0.,hi0-lo1),
            "enclosing_width_km":None if hi1 is None else max(0.,hi1-lo0),
            "grid_certified": [v for v in GRID if v>=lo1 and (hi0 is None or v<=hi0)]}


def verify_anchor_and_input(original,row,lo,hi,tr,manifest):
    before={(m["year"],m["month"]):m["mosaic_sha256"] for m in original["manifest"]}
    after={(m["year"],m["month"]):m["mosaic_sha256"] for m in manifest}
    if len(before)!=36 or before!=after:raise ValueError("Source raster fingerprints changed")
    an=anchors_from_training(lo[:12]);a,_,c,_,e,f=tr
    coords=[[float(c+(j+.5)*BLOCK*a),float(f+(i+.5)*BLOCK*e)] for i,j in an]
    if len(an)!=original["anchors_n"] or not np.allclose(coords,original["anchor_lonlat"],rtol=0,atol=1e-10):
        raise ValueError("Frozen anchors changed")
    return an


def process(site,folder,out):
    original=read_json(folder/f"original_{site}.json")
    targets=read_json(folder/f"targets_{site}.json")
    row=original["selection"]
    lo,hi,tr,manifest=load(row)
    an=verify_anchor_and_input(original,row,lo,hi,tr,manifest)
    records=[]
    for window in sorted({x["window"] for x in targets}):
        y,m=map(int,window.split("-"));start=(y-2022)*12+m-1
        th=Thresholds(lo[start:start+6],hi[start:start+6],an,tr)
        for r in [x for x in targets if x["window"]==window]:
            alt=tuple(r["alternative"]);i,j=r["pair"]
            # Observed i->j, alternative j->i must be feasible. Reverse
            # orientations must fail even allowing every unknown cell.
            g1=th.get("known",OBS,i,j,True)
            g2=th.get("known",alt,j,i,True)
            b1=th.get("permissive",OBS,j,i,False)
            b2=th.get("permissive",alt,i,j,False)
            if r["capacity_only"] and (b1[0] is None or b2[0] is None):
                raise AssertionError("Capacity-only witness must be finite in both opposing directions")
            z=interval((g1,g2),(b1,b2))
            # Independently recheck boundary decisions and 4 km.
            for v in {z["inner_start_km"],CAP,z["inner_end_km"]}-{None}:
                assert th.decision("known",OBS,i,j,v) and th.decision("known",alt,j,i,v)
                assert not th.decision("permissive",OBS,j,i,v) and not th.decision("permissive",alt,i,j,v)
            records.append({"site":site,"continent":row["sample"]["continent"],**r,
                "observed_i_to_j_known_vstar":list(g1),"alternative_j_to_i_known_vstar":list(g2),
                "observed_j_to_i_permissive_vstar":list(b1),"alternative_i_to_j_permissive_vstar":list(b2),**z})
        print(f"{site} {window} {len(th.thresholds)} unique thresholds",flush=True)
    if len(records)!=len(targets):raise AssertionError("Missing witnesses")
    out.mkdir(parents=True,exist_ok=True)
    write_json(out/f"interval_{site}.json",{"site":site,"status":"ok","n":len(records),
        "raster_hashes_verified":36,"anchors_verified":len(an),"records":records})
    print("INTERVAL_SITE "+json.dumps({"site":site,"n":len(records),
        "median_width_km":median([r["certified_width_km"] for r in records if r["certified_width_km"] is not None])}),flush=True)


def summarize(folder,targets,out):
    expected=read_json(targets/"targets.json")
    files=sorted(folder.glob("**/interval_*.json"))
    rows=[read_json(p) for p in files if p.name!="interval_summary.json"]
    if len({r["site"] for r in rows})!=len(rows) or set(r["site"] for r in rows)!=set(EXPECTED_IDS):
        raise ValueError("Missing site results")
    rec=[z for r in rows for z in r["records"]]
    def key(x):return (x["site"],x["window"],tuple(x["alternative"]),tuple(x["pair"]))
    if len(rec)!=expected["witness_pairs"] or {key(x) for x in rec}!={key(x) for x in expected["targets"]}:
        raise ValueError("Incomplete/duplicate witness panel")
    result={"scope":"post-hoc sensitivity conditional on 4-km reversal; no new population inference",
            "sites":len(rows),"witnesses":len(rec),"tolerance_km":TOL,"results":{}}
    for label,subset in {
        "all":rec,"capacity_only":[r for r in rec if r["capacity_only"]],
        "block":[r for r in rec if r["block"]],
        "matched":[r for r in rec if r["matched"]],
        "matched_capacity_only":[r for r in rec if r["matched"] and r["capacity_only"]]
    }.items():
        widths=[r["certified_width_km"] for r in subset if r["certified_width_km"] is not None]
        group=defaultdict(list)
        for r in subset:group[r["site"]].append(r)
        result["results"][label]={"witnesses":len(subset),"sites":len(group),
            "comparisons":len({(r["site"],r["window"],tuple(r["alternative"])) for r in subset}),
            "unbounded_witnesses":sum(r["inner_end_km"] is None for r in subset),
            "finite_width_median_km":median(widths),
            "finite_width_range_km":[min(widths),max(widths)] if widths else None,
            "site_median_finite_width_km":{i:median([r["certified_width_km"] for r in x if r["certified_width_km"] is not None]) for i,x in sorted(group.items())},
            "sites_with_interval_width_ge_0_5km":sum(any(r["certified_width_km"] is None or r["certified_width_km"]>=.5 for r in x) for x in group.values()),
            "sites_with_interval_width_ge_1km":sum(any(r["certified_width_km"] is None or r["certified_width_km"]>=1 for r in x) for x in group.values()),
            "grid_sites":{str(v):len({r["site"] for r in subset if v in r["grid_certified"]}) for v in GRID}}
    out.mkdir(parents=True,exist_ok=True)
    write_json(out/"interval_summary.json",result)
    write_json(out/"interval_witnesses.json",rec)
    print("INTERVAL_SUMMARY "+json.dumps(result,allow_nan=False),flush=True)
    # Specific fixed witness from previous report (not largest interval).
    q=[r for r in rec if r["site"]=="1628" and r["window"]=="2023-07" and r["alternative"]==[0,3,4,1,2,5]]
    print("INTERVAL_FIXED_WITNESS "+json.dumps(q,allow_nan=False),flush=True)


def tests():
    def decision(th):return lambda v:v>=th
    for th in (0.27,2.75,4.,4.23,17.9):
        lo,hi=bracket(decision(th),True,th<=CAP)
        assert lo<th<=hi and hi-lo<=TOL
    assert bracket(lambda v:False,False,False)==(None,None)
    z=interval(((2.,2.003),(3.,3.004)),((5.,5.003),(6.,6.004)))
    assert z["inner_start_km"]==3.004 and z["inner_end_km"]==5.
    assert 4. in z["grid_certified"] and 3. not in z["grid_certified"]
    z=interval(((2.,2.004),(3.,3.004)),((None,None),(None,None)))
    assert z["inner_end_km"] is None and 16. in z["grid_certified"]
    # Actual graph oracle, 4 equal edges over two constant snapshots.
    # Choose 4 km only as the known success anchor, distance ~2.22 km.
    from handoff_sensitivity import Landscape
    masks=np.ones((2,1,5),bool);an=np.array([[0,0],[0,4]])
    tr=(.01,0,0,0,-.01,1)
    land=Landscape(masks,an,tr,1);seq=(0,1)
    expect=2*float(land.graph(0)[0,1])
    lo,hi=bracket(lambda v:land.budget(seq,0,v)[1],True,True)
    assert lo<expect+EPS and hi>=expect-EPS and hi-lo<=TOL
    print("Threshold bisection and continuous certificate tests passed",flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--mode",choices=["prepare","site","summary","test"],required=True)
    p.add_argument("--raw",type=Path);p.add_argument("--cert",type=Path)
    p.add_argument("--targets",type=Path);p.add_argument("--input",type=Path)
    p.add_argument("--out",type=Path);p.add_argument("--site")
    a=p.parse_args()
    if a.mode=="test":tests()
    elif a.mode=="prepare":prepare(a.raw,a.cert,a.out)
    elif a.mode=="site":process(a.site,a.targets,a.out)
    else:summarize(a.input,a.targets,a.out)
