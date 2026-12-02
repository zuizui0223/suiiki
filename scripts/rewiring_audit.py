"""Post-holdout descriptive decomposition from frozen order-record artifacts.
No new landscape data, no re-fitting, no changes to preregistered endpoints.
"""
import argparse
import itertools
import json
import math
from collections import defaultdict
from pathlib import Path

OBS=tuple(range(6))
ORDERS={ (0,*p,5) for p in itertools.permutations(range(1,5)) }
TOL=(.05,.025,.05)
EPS=1e-8

def pairs(record,k,n):
    p={tuple(z) for z in record[k]}
    if len(p)!=len(record[k]) or any(len(z)!=2 or z[0]==z[1] or not all(isinstance(i,int) and 0<=i<n for i in z) for z in p):
        raise ValueError("Invalid directed pair list")
    return p

def unpack(record,n):
    ul,uh,cl,ch=[pairs(record,k,n) for k in ("known_pairs","possible_pairs","cap_known_pairs","cap_possible_pairs")]
    if not (ul<=uh and cl<=ch and cl<=ul and ch<=uh):
        raise ValueError("Non-nested unlimited/capped/unknown reach sets")
    for p,k in zip((ul,uh,cl,ch),("reach_known","reach_possible","reach_cap_known","reach_cap_possible")):
        if len(p)!=record[k]:raise ValueError("Stored count mismatch")
    return ul,uh,cl,ch

def match(a,b):
    return len(a)==len(b)==3 and all(x is not None and y is not None and math.isfinite(x) and math.isfinite(y) and abs(x-y)<=t+EPS for x,y,t in zip(a,b,TOL))

def evaluate(a,b):
    """Observed gained/lost versus ONE alternative, with same endpoints.
    The robust gain/loss sets are disjoint and all members are certified
    by lower vs upper observation-completion graphs.
    """
    ul,uh,cl,ch=a; vl,vh,dl,dh=b
    fg=cl-dh; il=dl-ch
    fu=ul-vh; iu=vl-uh
    # Only certified pairs that both orders can reach without a budget.
    # Thus their finite-budget differences cannot be due to unlimited reachability.
    common=ul&vl
    fgcap=fg&common; ilcap=il&common
    reverse={(i,j) for i,j in fg if (j,i) in il}
    reverse_cap={(i,j) for i,j in fgcap if (j,i) in ilcap}
    # A source (target) changes which target (source) it can reach.
    s={i for i,j in fg}&{i for i,j in il}
    t={j for i,j in fg}&{j for i,j in il}
    # Bounds on observed minus alternative total reach counts.
    low=len(cl)-len(dh); high=len(ch)-len(dl)
    return dict(gained=len(fg),lost=len(il),
                unlimited_gained=len(fu),unlimited_lost=len(iu),
                capacity_only_gained=len(fgcap),capacity_only_lost=len(ilcap),
                balanced_min=min(len(fg),len(il)),
                capacity_only_balanced_min=min(len(fgcap),len(ilcap)),
                source_switches=len(s),target_switches=len(t),
                reciprocal_reversals=len(reverse),
                capacity_only_reciprocal_reversals=len(reverse_cap),
                net_lower=low,net_upper=high,
                equal_count_swap=bool(fg and il and low==high==0),
                gained_pairs=sorted(fg),lost_pairs=sorted(il),
                capacity_only_gained_pairs=sorted(fgcap),capacity_only_lost_pairs=sorted(ilcap),
                reciprocal_pairs=sorted(reverse),capacity_only_reciprocal_pairs=sorted(reverse_cap))

def tests():
    # Equal cardinality, different pairs, same source.
    u={(0,1),(0,2)};a={ (0,1) };b={ (0,2) }
    q=evaluate((u,u,a,a),(u,u,b,b))
    assert q["balanced_min"]==1 and q["source_switches"]==1
    assert q["equal_count_swap"] and q["capacity_only_balanced_min"]==1
    # Robust direction reversal with both directions possible uncapped.
    u={(0,1),(1,0)}
    q=evaluate((u,u,{(0,1)},{(0,1)}),(u,u,{(1,0)},{(1,0)}))
    assert q["reciprocal_reversals"]==q["capacity_only_reciprocal_reversals"]==1
    # Unknown water prevents a certificate, even if known-only maps differ.
    q=evaluate((u,u,{(0,1)},u),(u,u,{(1,0)},u))
    assert q["balanced_min"]==q["reciprocal_reversals"]==0
    # Uncapped difference cannot be attributed specifically to the budget.
    q=evaluate(({(0,1)},{(0,1)},{(0,1)},{(0,1)}),
               ({(1,0)},{(1,0)},{(1,0)},{(1,0)}))
    assert q["balanced_min"]==1 and q["capacity_only_balanced_min"]==0

def summarize(data):
    # Site and window counts, not independent permutation/pair replicates.
    checks={"swap":lambda q:q["balanced_min"]>0,
            "capacity_only_swap":lambda q:q["capacity_only_balanced_min"]>0,
            "same_source_swap":lambda q:q["source_switches"]>0,
            "same_target_swap":lambda q:q["target_switches"]>0,
            "reciprocal_reversal":lambda q:q["reciprocal_reversals"]>0,
            "capacity_only_reciprocal_reversal":lambda q:q["capacity_only_reciprocal_reversals"]>0,
            "equal_count_swap":lambda q:q["equal_count_swap"],
            "unlimited_swap":lambda q:q["unlimited_gained"]>0 and q["unlimited_lost"]>0}
    result={"eligible_sites":len({r["site"] for r in data}),
            "eligible_windows":len({(r["site"],r["window"]) for r in data}),
            "order_comparisons":len(data),"endpoints":{}}
    for key,fn in checks.items():
        q=[r for r in data if fn(r)]
        result["endpoints"][key]={"sites":len({r["site"] for r in q}),
                "windows":len({(r["site"],r["window"]) for r in q}),
                "comparisons":len(q),"ids":sorted({r["site"] for r in q}),
                "continents":sorted({r["continent"] for r in q})}
    return result

def run(folder,out):
    tests()
    sites=[];records=[];counts=defaultdict(list)
    files=sorted(folder.glob("**/holdout_*.json"))
    for path in files:
        if path.name=="holdout_summary.json":continue
        r=json.loads(path.read_text());site=str(r["selection"]["site"])
        s=r["selection"]["sample"]
        sites.append(site)
        if r["status"]!="ok":continue
        n=r["anchors_n"]
        if len(r["anchor_lonlat"])!=n:raise ValueError("Anchor count mismatch")
        for window,w in r["windows"].items():
            raw={tuple(z["order"]):z for z in w["order_records"]}
            if len(w["order_records"])!=24 or set(raw)!=ORDERS:raise ValueError("Order set incomplete")
            decoded={k:unpack(z,n) for k,z in raw.items()}
            obs=decoded[OBS]
            if len(obs[0])!=w["ordered_lower"] or len(obs[2])!=w["capped_ordered_lower"]:raise ValueError("Observed summary mismatch")
            alts=sorted(ORDERS-{OBS});matched=[p for p in alts if match(raw[OBS]["descriptor"],raw[p]["descriptor"])]
            if len(matched)!=w["n_matched_candidate"]:raise ValueError("Matched order count mismatch")
            refs={"all_23":alts,"block_1":[(0,3,4,1,2,5)],"matched":matched if len(matched)>=4 else []}
            for ref,orders in refs.items():
                if not orders:continue
                union_f=set();union_i=set()
                for p in orders:
                    q=evaluate(obs,decoded[p])
                    union_f.update(q["gained_pairs"]);union_i.update(q["lost_pairs"])
                    row={"site":site,"window":window,"continent":s["continent"],"reference":ref,
                         "alternative":list(p),"anchor_lonlat":r["anchor_lonlat"],
                         "observed_descriptor":raw[OBS]["descriptor"],
                         "alternative_descriptor":raw[p]["descriptor"],**q}
                    counts[ref].append(row)
                    if q["gained"] or q["lost"]:records.append(row)
                old=w["references"]["all"][ref]["capacity_4km"]
                if len(union_f)!=old["facilitated_pairs_lower"] or len(union_i)!=old["inhibited_pairs_lower"]:
                    raise ValueError("Primary frozen endpoint mismatch")
    if len(sites)!=126 or len(set(sites))!=126:raise ValueError("Incomplete/duplicate frozen sites")
    summary={k:summarize(counts[k]) for k in ("all_23","block_1","matched")}
    # One witness per type per reference, deterministic lexicographic order;
    # full nonempty comparison records are also exported.
    witnesses={}
    for ref in summary:
        q=counts[ref]
        for label,fn in [
            ("swap",lambda x:x["balanced_min"]>0),
            ("capacity_only_swap",lambda x:x["capacity_only_balanced_min"]>0),
            ("same_source_swap",lambda x:x["source_switches"]>0),
            ("reciprocal_reversal",lambda x:x["reciprocal_reversals"]>0),
            ("equal_count_swap",lambda x:x["equal_count_swap"])]:
            hit=next((r for r in q if fn(r)),None)
            if hit:witnesses[f"{ref}:{label}"]=hit
    out.mkdir(parents=True,exist_ok=True)
    (out/"rewiring_summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False)+"\n")
    (out/"rewiring_certificates.json").write_text(json.dumps(records,indent=2,allow_nan=False)+"\n")
    (out/"rewiring_examples.json").write_text(json.dumps(witnesses,indent=2,allow_nan=False)+"\n")
    print("REWIRING_SUMMARY "+json.dumps(summary,allow_nan=False),flush=True)
    for k,v in witnesses.items():
        print("REWIRING_WITNESS "+json.dumps({"type":k,"site":v["site"],"window":v["window"],"continent":v["continent"],
            "alternative":v["alternative"],"gained":v["gained"],"lost":v["lost"],"capacity_only_gained":v["capacity_only_gained"],
            "capacity_only_lost":v["capacity_only_lost"],"net_lower":v["net_lower"],"net_upper":v["net_upper"],
            "reciprocal_pairs":v["reciprocal_pairs"],"gained_pairs":v["gained_pairs"][:5],"lost_pairs":v["lost_pairs"][:5]},allow_nan=False),flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--input",type=Path);p.add_argument("--out",type=Path)
    p.add_argument("--self-test",action="store_true")
    a=p.parse_args()
    if a.self_test:tests();print("Rewiring certificate tests passed")
    else:run(a.input,a.out)
