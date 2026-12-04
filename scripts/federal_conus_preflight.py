"""Plan all four frozen cohorts without reading hourly flow values.
Also verify actual stage-1 and stage-2 plans and quantify cross-stage redundancy.
"""
import argparse,json,math
from collections import Counter
from pathlib import Path
from federal_conus_stage import frame,reach_order,load_plan,STAGE_SIZES,MAX_STAGE_CHUNKS,BATCH,sha
from federal_conus_pilot import open_nwm
from federal_conus_stream import EXPECTED_META,MAX_TOTAL_DECODE,MAX_CHUNK_DECODE,build
from federal_fish_flow import rank,write

def run(src,prior1,prior2,out):
    _,new=frame(src);order=reach_order(new)
    ds,ids,times,meta=open_nwm()
    try:
        if meta["metadata_sha256"]!=EXPECTED_META:raise ValueError("Source metadata changed")
        ct,cf=map(int,ds.streamflow.encoding["chunks"]);cb=meta["estimated_uncompressed_chunk_bytes"]
        if cb>MAX_CHUNK_DECODE or BATCH*cb>MAX_TOTAL_DECODE:raise ValueError("Fixed per-batch budget changed")
        chunks=set();counts=Counter();stage_stats=[];case_ids=set()
        for k,n in enumerate(STAGE_SIZES,1):
            start=sum(STAGE_SIZES[:k-1]);chosen=set(order[start:start+n])
            rr=sorted((r for r in new if r["comid"] in chosen),key=rank)
            cases={rank(r) for r in rr}
            if cases&case_ids:raise ValueError("Case repeated across stages")
            case_ids.update(cases)
            windows,tasks,q=build(rr,ids,times,ct,cf,cb)
            keys=set(tasks)
            before=len(chunks);chunks|=keys;counts.update(keys)
            prior_ok=None
            if k<=2:
                p,rc=load_plan(prior1 if k==1 else prior2)
                if p["stage"]!=k or p["frame_sha256"]!=sha(src/"national_frame.json") or p["all_new_reach_order"]!=order:
                    raise ValueError("Archived stage plan identity mismatch")
                if set(p["selected_reaches"])!=chosen or p["case_ids"]!=[rank(r) for r in rr] or {tuple(t["chunk"]) for t in p["tasks"]}!=keys:
                    raise ValueError("Archived stage cohort or chunk plan mismatch")
                prior_ok=True
            stage_stats.append({"stage":k,"reaches":n,"intervals":len(rr),"ecoregions":dict(Counter(r["ecoregion"] for r in rr)),
                "windows":q,"batches":math.ceil(len(keys)/BATCH),
                "new_unique_chunks_vs_prior_stages":len(chunks)-before,
                "duplicate_chunks_vs_prior_stages":len(keys)-(len(chunks)-before),
                "stage_chunk_cap_pass":0<len(keys)<=MAX_STAGE_CHUNKS,
                "archived_plan_exactly_reproduced":prior_ok})
        if case_ids!={rank(r) for r in new}:raise ValueError("Incomplete national partition")
        result={"source":meta,"stages":stage_stats,"all_new_intervals":len(case_ids),"all_new_reaches":len(order),
            "sum_stage_chunks":sum(counts.values()),"union_unique_chunks":len(chunks),
            "repeated_across_stages":sum(counts.values())-len(chunks),
            "decoded_estimate_sum_stages":sum(counts.values())*cb,"decoded_estimate_union":len(chunks)*cb,
            "scope":"metadata and coordinate-only plan; no additional hourly flow downloaded; no biological model fit"}
        out.mkdir(parents=True,exist_ok=True);write(out/"conus_remaining_plan.json",result)
        print("CONUS_REMAINING_PLAN "+json.dumps(result,allow_nan=False),flush=True)
    finally:ds.close()
if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("source","stage1","stage2","out"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args();run(a.source,a.stage1,a.stage2,a.out)
