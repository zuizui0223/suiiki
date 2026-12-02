"""Audit the failed matched-reference gate without changing eligibility.
Post-outcome diagnosis only, not an independent test or a rescue of the gate.
"""
import argparse
import itertools
import json
import math
from collections import Counter, defaultdict
from pathlib import Path
OBS=tuple(range(6))
ORDERS={(0,*p,5) for p in itertools.permutations(range(1,5))}
TOL=(.05,.025,.05)
LABELS=("0.0","0.5","1.0","2.0","3.0","4.0","6.0","8.0","12.0","16.0","24.0","unlimited")
NAMES=("jaccard","net_change","joint_coverage")

def differences(a,b):
    if len(a)!=3 or len(b)!=3:raise ValueError("Wrong descriptor dimension")
    return [abs(x-y) if x is not None and y is not None and math.isfinite(x) and math.isfinite(y) else None for x,y in zip(a,b)]

def match(a,b):
    d=differences(a,b)
    return all(x is not None and x<=t+1e-8 for x,t in zip(d,TOL))

def category(p,matched):
    if p in matched:return "eligible_and_matched" if len(matched)>=4 else "alt_matches_but_window_ineligible"
    return "eligible_window_alt_unmatched" if len(matched)>=4 else "ineligible_window_alt_unmatched"

def tests():
    x=[.2,.1,.8];y=[.25,.125,.85]
    assert match(x,y) and not match(x,[.251,.1,.8]) and not match(x,[None,.1,.8])
    assert category(1,{1,2,3})=="alt_matches_but_window_ineligible"
    assert category(1,{1,2,3,4})=="eligible_and_matched"
    assert category(5,{1,2,3,4})=="eligible_window_alt_unmatched"

def run(folder,out):
    tests()
    rows=[json.loads(p.read_text()) for p in sorted(folder.glob("**/replication_*.json")) if p.name not in ("replication_summary.json","replication_frame.json")]
    if len(rows)!=90 or len({r["site"] for r in rows})!=90 or any(r["status"]!="ok" for r in rows):
        raise ValueError("Incomplete 90-site panel")
    matched_sites=set();all_sites=set();cap_sites=set();all_matched_upper=set();window_eligible=set()
    site_rows=defaultdict(lambda:{"eligible_windows":0,"all_certified_windows":0,"matched_certified_windows":0,"matched_possible_windows":0,"categories":Counter()})
    comparisons={};window_counts=Counter();violation=Counter()
    geography=defaultdict(lambda:{"sites":set(),"matched_sites":set(),"all_cap_sites":set(),"matched_cap_sites":set(),"matched_outer_sites":set()})
    for r in rows:
        i=r["site"];c=r["continent"];geography[c]["sites"].add(i)
        for k,w in sorted(r["windows"].items()):
            old=r["fixed_4km"][k]
            desc={tuple(z["order"]):z["descriptor"] for z in old["order_records"]}
            if len(desc)!=24 or set(desc)!=ORDERS:raise ValueError("Original reference panel invalid")
            matched={p for p in ORDERS-{OBS} if match(desc[OBS],desc[p])}
            eligible=len(matched)>=4
            if len(matched)!=old["n_matched_candidate"]:raise ValueError("Matching drift")
            if eligible:
                window_eligible.add((i,k));site_rows[i]["eligible_windows"]+=1
                geography[c]["matched_sites"].add(i)
            any_all=False;any_matched=False;any_upper=False
            for v in LABELS:
                if ("matched" in w[v])!=eligible:raise ValueError("Eligibility drift")
                if eligible and w[v]["matched"]["capacity_only_upper_comparisons"]>0:any_upper=True
                # Same certified alternative and pair, not a union of unrelated tests.
                a={tuple(z["alternative"]):{tuple(p) for p in z["capacity_only_pairs"]} for z in w[v]["all_23"]["certificates"]}
                a={p:q for p,q in a.items() if q}
                b={tuple(z["alternative"]):{tuple(p) for p in z["capacity_only_pairs"]} for z in w[v].get("matched",{}).get("certificates",[])}
                b={p:q for p,q in b.items() if q}
                if b!={p:q for p,q in a.items() if eligible and p in matched}:raise ValueError("Matched subset inconsistent")
                any_all|=bool(a);any_matched|=bool(b)
                for p,q in a.items():
                    key=(i,k,p);d=differences(desc[OBS],desc[p]);cat=category(p,matched)
                    if key not in comparisons:
                        comparisons[key]={"site":i,"continent":c,"window":k,"alternative":list(p),
                            "category":cat,"matched_candidates":len(matched),"descriptor_differences":d,
                            "budgets":{}}
                    comparisons[key]["budgets"][v]=[list(t) for t in sorted(q)]
            if any_all:
                all_sites.add(i);site_rows[i]["all_certified_windows"]+=1
                geography[c]["all_cap_sites"].add(i)
            if any_matched:
                cap_sites.add(i);site_rows[i]["matched_certified_windows"]+=1
                geography[c]["matched_cap_sites"].add(i)
            if any_upper:
                all_matched_upper.add(i);site_rows[i]["matched_possible_windows"]+=1
                geography[c]["matched_outer_sites"].add(i)
    if len(window_eligible)!=79 or len({i for i,k in window_eligible})!=28 or len(all_sites)!=8 or len(cap_sites)!=2:
        raise ValueError("Prior frozen gate summary mismatch")
    categories=defaultdict(set)
    counts=Counter()
    for z in comparisons.values():
        cat=z["category"];counts[cat]+=1;categories[cat].add(z["site"])
        site_rows[z["site"]]["categories"][cat]+=1
        if "unmatched" in cat:
            for n,d,t in zip(NAMES,z["descriptor_differences"],TOL):
                if d is None or d>t+1e-8:violation[n]+=1
    for i in all_sites:
        matched_sites.add(i) if site_rows[i]["eligible_windows"] else None
    summary={
        "scope":"post-outcome eligibility and certificate audit; not a changed gate",
        "intended_sites":90,"eligible_matched_sites":28,"eligible_matched_windows":79,
        "all_capacity_only_certified_sites":len(all_sites),
        "all_certified_sites_with_any_eligible_matched_window":len(matched_sites),
        "all_certified_sites_with_same_window_and_alt_matched":len(cap_sites),
        "matched_capacity_only_outer_sites":len(all_matched_upper),
        "matched_eligible_but_unresolved_sites":len(all_matched_upper-cap_sites),
        "matched_eligible_sites_without_outer_candidate":28-len(all_matched_upper),
        "categories":{k:{"site_count":len(categories[k]),"site_window_alternative_count":n,"ids":sorted(categories[k])} for k,n in sorted(counts.items())},
        "failed_descriptor_counts_nonexclusive":dict(violation),
        "certified_site_details":{i:{**site_rows[i],"categories":dict(site_rows[i]["categories"])} for i in sorted(all_sites)},
        "geography":{c:{k:len(v) for k,v in d.items()} for c,d in sorted(geography.items())},
        "note":"Outer bound is a necessary condition for reversal in the fixed common known unlimited-reachable pair panel, not proof of a feasible common completion. Matched ineligibility does not establish absence. Categories may overlap at site level."}
    out.mkdir(parents=True,exist_ok=True)
    (out/"matched_gate_diagnostic.json").write_text(json.dumps(summary,indent=2,allow_nan=False)+"\n")
    (out/"matched_gate_comparisons.json").write_text(json.dumps(list(comparisons.values()),indent=2,allow_nan=False)+"\n")
    print("MATCHED_DIAG "+json.dumps(summary,allow_nan=False),flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--input",type=Path);p.add_argument("--out",type=Path);p.add_argument("--self-test",action="store_true")
    a=p.parse_args()
    if a.self_test:tests();print("Match eligibility tests passed")
    else:run(a.input,a.out)
