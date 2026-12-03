"""Post-outcome audit of whether a chronology contrast was actually identifiable.
No refitting, no change to the previous negative result."""
import argparse,json
from collections import Counter
from pathlib import Path

def read(p):return json.loads(p.read_text())
def ik(r):return tuple(r[k] for k in ("study","target_lat","target_lon","t0_year","t0_month","t1_year","t1_month"))
def run(frame,cases,species,out):
    rows=read(frame/"cases.json")
    z=[read(p) for p in sorted(cases.glob("**/case_*.json"))]
    lookup={q["case_id"]:q for q in z}
    if len(rows)!=452 or len(z)!=452 or {r["case_id"] for r in rows}!=set(lookup) or any(q["status"]!="ok" for q in z):
        raise ValueError("Frozen case panel mismatch")
    result={"scope":"diagnostic on opened panel; no causal effect or new predictive fit","studies":{}}
    for b in ("1","2"):
        d={}
        for st in ("644","667"):
            cats=Counter();intervals={};cert=set();amb=set();order_cert=0;order_missing=0;matched_ref=0
            for r in rows:
                if r["study"]!=st:continue
                q=lookup[r["case_id"]]["grains"][b]
                if not all(q["endpoint_support_known"]):continue
                k=ik(r)
                if b=="1":
                    sl,sh=q["static_known"],q["static_possible"]
                    ol,oh=q["ordered_known"],q["ordered_possible"]
                    al,ah=q["alternative_known_n"],q["alternative_possible_n"]
                else:
                    sl,sh=q["static_cap4_known"],q["static_cap4_possible"]
                    ol,oh=q["capacity_grid"]["4.0"]["known"],q["capacity_grid"]["4.0"]["possible"]
                    al,ah=q["capacity_4_alternative_known_n"],q["capacity_4_alternative_possible_n"]
                if ol>sl or oh>sh or sl>sh or ol>oh:raise AssertionError("non-nested")
                if sl and not oh:cat="certified_static_gap";cert.add(k)
                elif (sl,sh)!=(ol,oh):cat="gap_not_certified";amb.add(k)
                elif sl and ol:cat="both_guaranteed"
                elif not sh and not oh:cat="both_excluded_in_AOI"
                else:cat="both_unresolved"
                cats[cat]+=1
                intervals.setdefault(k,set()).add(cat)
                n=q["alternative_n"]
                if n:
                    matched_ref+=1
                    if (ol and ah<n) or (not oh and al>0):order_cert+=1
                    elif al!=n*int(ol) or ah!=n*int(oh):order_missing+=1
            # Species aggregation identical rows, frozen outcome already used
            # only for descriptive counts, not filtering.
            rr=[r for r in read(species/f"species_intervals_grain_{b}.json") if r["study"]==st]
            gaps=[r for r in rr if abs(r["static_l"]-r["ordered_l"])>1e-8 or abs(r["static_h"]-r["ordered_h"])>1e-8]
            d[st]={"supported_pairs":sum(cats.values()),"pair_categories":dict(cats),
                "target_intervals":len(intervals),"intervals_any_certified_gap":len(cert),
                "intervals_any_uncertified_gap":len(amb),"alternative_eligible_pairs":matched_ref,
                "certified_actual_vs_alternative_pairs":order_cert,
                "alternative_bound_difference_without_certificate":order_missing,
                "unique_species_intervals":len(rr),"species_intervals_differing_static_ordered_bounds":len(gaps),
                "target_intervals_differing_static_ordered_bounds":len({r["interval"] for r in gaps}),
                "later_detections_on_differing_bound_rows":sum(r["y"] for r in gaps)}
        result["studies"][b]=d
    out.mkdir(parents=True,exist_ok=True)
    (out/"diagnosis.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print("FISH_CONTRAST_DIAG "+json.dumps(result,allow_nan=False),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--frame",type=Path);p.add_argument("--cases",type=Path);p.add_argument("--species",type=Path);p.add_argument("--out",type=Path)
    a=p.parse_args();run(a.frame,a.cases,a.species,a.out)
