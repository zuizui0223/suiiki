"""Integrate all fixed stages, checking provenance, completeness and overlap.
No new choices of models, feature definitions, thresholds, or biological outcomes.
"""
import argparse,hashlib,json,math,re
from collections import Counter
from pathlib import Path
from federal_conus_stage import (frame,reach_order,load_plan,STAGE_SIZES,MIN_COVERAGE,sha,morphology)
from federal_full_flow import attach,fit
from federal_western_trait import fit as fit_traits
from federal_fish_flow import rank,write
from federal_conus_stream import EXPECTED_META

SHA=re.compile(r"^[0-9a-f]{64}$")
def read(p):return json.loads(p.read_text())
def is_ok(w):
    return w["status"]=="ok"
def case_check(c,w0,w1):
    if set(c["windows"])!={"date0","date1"}:raise ValueError("Invalid interval windows")
    if c["windows"]["date0"]!=w0 or c["windows"]["date1"]!=w1:
        raise ValueError("Interval/window receipt mismatch")
    ok=is_ok(w0) and is_ok(w1)
    if c["status"]!=("ok" if ok else "incomplete"):raise ValueError("Interval status mismatch")
    for w in (w0,w1):
        if is_ok(w) and (not SHA.fullmatch(w.get("daily_sha256","")) or "flow" not in w):
            raise ValueError("Invalid daily hash/feature receipt")
    return ok
def load_stage(src,root,n,new,order):
    p,rc=load_plan(root/"plan");summary=read(root/"summary"/"stage_summary.json")
    if p["stage"]!=n or summary["stage"]!=n or p["source"]["metadata_sha256"]!=EXPECTED_META:
        raise ValueError("Stage identity mismatch")
    if p["frame_sha256"]!=sha(src/"national_frame.json") or p["all_new_reach_order"]!=order:
        raise ValueError("National frame/order mismatch")
    start=sum(STAGE_SIZES[:n-1]);reaches=set(order[start:start+STAGE_SIZES[n-1]])
    expected=sorted((r for r in new if r["comid"] in reaches),key=rank)
    keys=[rank(r) for r in expected]
    if set(p["selected_reaches"])!=reaches or p["case_ids"]!=keys:
        raise ValueError("Stage membership mismatch")
    cases=read(root/"summary"/"stage_flow_cases.json")
    c={x["case_id"]:x for x in cases}
    if len(c)!=len(cases) or set(c)!=set(keys):raise ValueError("Missing/duplicate stage interval")
    ww=read(root/"summary"/"stage_window_receipts.json")
    lookup={(w["comid"],w["date"]):{k:v for k,v in w.items() if k not in ("comid","date")} for w in ww}
    wk={(w["comid"],w["date"]) for w in p["windows"]}
    if len(lookup)!=len(ww) or set(lookup)!=wk:raise ValueError("Missing/duplicate stage windows")
    expected_windows={(r["comid"],r[k]) for r in expected for k in ("date0","date1")}
    if wk!=expected_windows:raise ValueError("Stage windows do not match fish dates")
    for w in p["windows"]:
        if w["plan"] is None and lookup[(w["comid"],w["date"])]["status"]!=w["error"]:
            raise ValueError("Unsupported window disposition changed")
    joined=[];flows={}
    for r in expected:
        z=c[rank(r)];w0=lookup[(r["comid"],r["date0"])];w1=lookup[(r["comid"],r["date1"])]
        if case_check(z,w0,w1):
            joined.append(r);flows[rank(r)]={"date0":w0["flow"],"date1":w1["flow"]}
    computed={"intended_intervals":len(expected),"intended_reaches":len(reaches),
              "joined_intervals":len(joined),"joined_reaches":len({r["comid"] for r in joined}),
              "window_status":dict(Counter(w["status"] for w in lookup.values()))}
    if any(summary.get(k)!=v for k,v in computed.items()):raise ValueError("Stage summary receipt mismatch")
    if sum(summary["chunk_status"].values())!=len(p["tasks"]):raise ValueError("Stage chunk disposition mismatch")
    quality=computed["joined_intervals"]/len(expected)>=MIN_COVERAGE and computed["joined_reaches"]/len(reaches)>=MIN_COVERAGE
    if summary["coverage_gate"]!=quality:raise ValueError("Stage coverage discrepancy")
    receipt={"stage":n,**computed,"coverage_gate":quality,
             "plan_sha256":rc["plan_sha256"],"cases_sha256":sha(root/"summary"/"stage_flow_cases.json"),
             "windows_sha256":sha(root/"summary"/"stage_window_receipts.json"),
             "summary_sha256":sha(root/"summary"/"stage_summary.json"),
             "chunk_status":summary["chunk_status"],
             "compressed_bytes_from_head":summary["compressed_bytes_from_head"],
             "decoded_bytes_estimate":summary["decoded_bytes_estimate"]}
    return expected,joined,flows,receipt,lookup,{tuple(t["chunk"]) for t in p["tasks"]},summary

def analyze(joined,flows,src,fish,traits):
    z=[attach(r,flows[rank(r)]) for r in joined]
    sp,sr=morphology(joined,flows,src,fish,traits)
    return {"community":{"reach":fit(z,"reach"),"ecoregion":fit(z,"ecoregion"),
                          "length_comparable":fit([r for r in z if r["length_comparable"]],"reach")},
            "morphology":{"receipt":sr,"models":{k:fit_traits(sp,k) for k in ("reach","species")}}}

def run(src,stages,fish,traits,pilot,west,out):
    allrows,new=frame(src);order=reach_order(new)
    all_intended=[];joined=[];flows={};receipts=[];win={};chunks=set();ns=0;per_stage=[]
    for n in range(1,5):
        exp,rr,ff,rc,ww,cc,ss=load_stage(src,stages/f"stage{n}",n,new,order)
        if set(flows)&set(ff) or set(win)&set(ww):raise ValueError("Cross-stage data overlap")
        if {r["comid"] for r in all_intended}&{r["comid"] for r in exp}:raise ValueError("Cross-stage reach overlap")
        all_intended.extend(exp);joined.extend(rr);flows.update(ff);win.update(ww);chunks|=cc;ns+=len(cc)
        receipts.append(rc)
        per_stage.append({"stage":n,"community":ss["community"],"morphology":ss["morphology"]})
    if len(all_intended)!=449 or {rank(r) for r in all_intended}!={rank(r) for r in new}:raise ValueError("Incomplete new cohort")
    # Verify exact daily hash for any previously acquired new-reach pilot.
    pp=read(pilot/"conus_stream_summary.json")
    if pp["status"]!="PILOT_COMPLETE":raise ValueError("Streaming pilot missing")
    pilot_checks=[]
    for w in pp["windows"]:
        if w["previous_western"]:continue
        hits=[r for r in new if rank(r)==w["case_id"]]
        if len(hits)!=1:raise ValueError("Pilot case identity missing")
        r=hits[0];v=win[(r["comid"],r[w["date_label"]])]
        if is_ok(v) and v["daily_sha256"]!=w["daily_sha256"]:raise ValueError("Pilot daily hash discrepancy")
        pilot_checks.append({"case_id":w["case_id"],"status":v["status"],"hash_match":is_ok(v)})
    covered=len({r["comid"] for r in joined})
    quality=len(joined)/449>=MIN_COVERAGE and covered/133>=MIN_COVERAGE
    result={"new_reaches":{"intended_intervals":449,"intended_reaches":133,"joined_intervals":len(joined),
             "joined_reaches":covered,"coverage_gate":quality,"window_status":dict(Counter(w["status"] for w in win.values()))},
            "stage_receipts":receipts,"stage_models":per_stage,"pilot_checks":pilot_checks,
            "sum_stage_chunks":ns,"unique_chunks_across_stages":len(chunks),
            "scope":"same frozen fish dataset, new-reach-only primary, pooled western sensitivity; no causal or population representativeness claim"}
    # Previous regional data are same NWM v3 model and a single parity
    # window was exact; still keep pooled analysis secondary.
    wr=[r for r in allrows if r["previous_western_reach"]]
    old=[read(p) for p in sorted(west.glob("**/interval_*.json"))]
    if len(wr)!=86 or len(old)!=86 or {x["case_id"] for x in old}!={rank(r) for r in wr} or any(x["status"]!="ok" for x in old):
        raise ValueError("Archived western flow data not reproduced")
    wf={x["case_id"]:x["flow"] for x in old}
    if set(wf)&set(flows):raise ValueError("Western/new overlap")
    result["pooled_coverage"]={"intended_intervals":535,"intended_reaches":157,
          "joined_intervals":len(joined)+86,"joined_reaches":covered+24}
    if quality:
        result["primary_new_reaches"]=analyze(joined,flows,src,fish,traits)
        result["secondary_pooled_with_opened_west"]=analyze(wr+joined,{**wf,**flows},src,fish,traits)
    else:
        result["primary_new_reaches"]={"status":"NOT_EVALUABLE_ACQUISITION_COVERAGE"}
        result["secondary_pooled_with_opened_west"]={"status":"NOT_EVALUABLE_ACQUISITION_COVERAGE"}
    out.mkdir(parents=True,exist_ok=True);write(out/"conus_combined_summary.json",result)
    print("CONUS_COMBINED_SUMMARY "+json.dumps(result,allow_nan=False),flush=True)

def tests():
    a={"status":"ok","daily_sha256":"a"*64,"flow":{}};b={"status":"missing_comid"}
    assert case_check({"status":"ok","windows":{"date0":a,"date1":a}},a,a)
    assert not case_check({"status":"incomplete","windows":{"date0":a,"date1":b}},a,b)
    try:case_check({"status":"ok","windows":{"date0":a,"date1":b}},a,b)
    except ValueError:pass
    else:raise AssertionError("Accepted incomplete interval as successful")
    print("Combined interval and missing-window integrity tests passed",flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("source","stages","fish","traits","pilot","west","out"):p.add_argument("--"+k,type=Path)
    p.add_argument("--self-test",action="store_true");a=p.parse_args()
    if a.self_test:tests()
    else:run(a.source,a.stages,a.fish,a.traits,a.pilot,a.west,a.out)
