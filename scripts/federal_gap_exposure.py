"""Audit exposure timing using the already acquired hourly windows.

Post-result design diagnostic, not an independent replication or a replacement
for the frozen nationwide negative result. No hydrology network access.
"""
import argparse,hashlib,json,math
from collections import Counter,defaultdict
from pathlib import Path
import numpy as np
import pandas as pd
from federal_conus_stage import load_plan,segment,sha,frame,reach_order,STAGE_SIZES,HOUR,morphology
from federal_conus_combined import load_stage
from federal_fish_flow import features,rank,write,longest,REFERENCE,HISTORY
from federal_full_flow import fit,attach
from federal_western_trait import fit as fit_traits
from federal_conus_baseline_audit import audit

# Exact frozen collector from federal_conus_stage.py at commit d00ff3e,
# only augmented to retain daily vectors after the original integrity checks.
def read(p):return json.loads(p.read_text())
def collect_daily(plan,rec,cases):
    ct,cf=plan["chunk_shape"];tmax=plan["shape"][0]
    buffers={i:np.full(HOUR,np.nan) for i,w in enumerate(plan["windows"]) if w["plan"] is not None}
    filled={i:np.zeros(HOUR,bool) for i in buffers};chunkstatus={};batchinfo=[]
    for b,taskids in enumerate(plan["batches"]):
        matches=list(cases.glob(f"**/batch_{b:03d}.json"))
        if not matches:
            for t in taskids:chunkstatus[t]="missing_batch"
            continue
        if len(matches)!=1:raise ValueError("Duplicate batch receipt")
        q=read(matches[0]);path=matches[0].with_suffix(".npz")
        if q["batch"]!=b or q["plan_sha256"]!=rec["plan_sha256"] or not path.exists() or sha(path)!=q["npz_sha256"]:
            raise ValueError("Batch receipt or file hash mismatch")
        if {x["task"] for x in q["tasks"]}!=set(taskids) or len(q["tasks"])!=len(taskids):
            raise ValueError("Batch task accounting mismatch")
        statuses={x["task"]:x["status"] for x in q["tasks"]}
        chunkstatus.update(statuses)
        expected={}
        for tid in taskids:
            if statuses[tid]!="ok":continue
            task=plan["tasks"][tid];lo=task["chunk"][0]*ct;hi=min(lo+ct,tmax)
            for wid in task["windows"]:
                w=plan["windows"][wid]["plan"];off,n,_,_=segment(plan,w,ct,lo,hi)
                expected[(tid,wid)]=(off,n)
        with np.load(path,allow_pickle=False) as z:
            arrays=[z[k] for k in ("task","window","start","length")]
            if len({len(a) for a in arrays})!=1:raise ValueError("Segment metadata length mismatch")
            used=set();cursor=0
            for ti,wi,off,n in zip(*arrays):
                ti,wi,off,n=map(int,(ti,wi,off,n));k=(ti,wi)
                if k in used or expected.get(k)!=(off,n) or filled[wi][off:off+n].any():
                    raise ValueError("Incorrect/duplicate hourly segment")
                v=z["values"][cursor:cursor+n]
                if len(v)!=n:raise ValueError("Truncated segment")
                buffers[wi][off:off+n]=v;filled[wi][off:off+n]=True
                used.add(k);cursor+=n
            if used!=set(expected) or cursor!=len(z["values"]):raise ValueError("Incomplete successful chunk segments")
        batchinfo.append({k:v for k,v in q.items() if k!="tasks"})
    if set(chunkstatus)!=set(range(len(plan["tasks"]))):raise ValueError("Chunk status accounting incomplete")
    result={};daily={}
    for i,w in enumerate(plan["windows"]):
        key=(w["comid"],w["date"])
        if w["plan"] is None:
            result[key]={"status":w["error"]};continue
        if not filled[i].all():
            result[key]={"status":"incomplete_chunks","hours_filled":int(filled[i].sum())};continue
        v=buffers[i]
        if not np.isfinite(v).all() or (v<0).any():
            result[key]={"status":"invalid_source_hours","invalid_hours":int((~np.isfinite(v)|(v<0)).sum())};continue
        d=v.reshape(-1,24).mean(axis=1)
        daily[key]=d
        result[key]={"status":"ok","flow":features(d),"daily_sha256":hashlib.sha256(d.astype("<f8").tobytes()).hexdigest()}
    return result,chunkstatus,batchinfo,daily

def history_summary(ref,hist):
    ref=np.asarray(ref,float);hist=np.asarray(hist,float)
    if ref.shape!=(365,) or hist.ndim!=1 or len(hist)<90 or not np.isfinite(ref).all() or not np.isfinite(hist).all() or (ref<0).any() or (hist<0).any():
        raise ValueError("Invalid reference/history support")
    threshold=float(np.quantile(ref,.2))
    alt=np.r_[hist[:-1][::-1],hist[-1:]]
    l=hist<=threshold;r=alt<=threshold
    if l.sum()!=r.sum() or sorted(hist)!=sorted(alt) or hist[-1]!=alt[-1]:raise AssertionError("Reference inventory changed")
    def orders(a):
        ix=np.flatnonzero(a)
        return {"max_low_run":longest(a)/len(a),
                "days_since_low":(len(a)-1-int(ix[-1]))/len(a) if len(ix) else 1.,
                "last30_low_days":float(a[-30:].mean())}
    return {"reference_q20_m3s":threshold,"prior_day_flow":float(hist[-1]),"mean_flow":float(hist.mean()),
            "flow_quantiles":[float(v) for v in np.quantile(hist,[.1,.25,.5,.75,.9])],
            "low_days":float(l.mean()),**orders(l),**{"reversed_"+k:v for k,v in orders(r).items()}}

def dates_for(date):
    d=pd.Timestamp(date);return pd.date_range(d-pd.Timedelta(days=455),d-pd.Timedelta(days=1),freq="D")

def gap_support(r,by):
    d0,d1=pd.Timestamp(r["date0"]),pd.Timestamp(r["date1"])
    expected=pd.date_range(d0+pd.Timedelta(days=1),d1-pd.Timedelta(days=1),freq="D")
    if len(expected)!=r["lag_days"]-1:raise ValueError("Survey lag changed")
    merged={};counts=Counter()
    # Use only existing windows whose sampling endpoint is no later than
    # followup, so no data selection depends on later survey availability.
    for date,v in by:
        if pd.Timestamp(date)>d1:continue
        for day,x in zip(dates_for(date),v):
            if day<expected[0] or day>expected[-1]:continue
            if day in merged and merged[day]!=x:raise ValueError("Overlapping daily values differ")
            merged[day]=float(x);counts[day]+=1
    n=len(merged)
    return expected,merged,{"interval_days":len(expected),"covered_days":n,
          "fraction_covered":n/len(expected),"days_redundantly_covered":sum(x>1 for x in counts.values()),
          "endpoint90_fraction":min(90,len(expected))/len(expected)}

def stage(src,root,batches,out,n):
    _,new=frame(src);order=reach_order(new)
    expected,joined,flows,rc,ww,cc,ss=load_stage(src,root,n,new,order)
    p,planrec=load_plan(root/"plan")
    actual,status,batchinfo,daily=collect_daily(p,planrec,batches)
    if actual!=ww or dict(Counter(status.values()))!=ss["chunk_status"]:
        raise ValueError("Archived daily receipt/features did not exactly reproduce")
    by=defaultdict(list)
    for (reach,date),v in daily.items():by[reach].append((date,v))
    records=[]
    for r in expected:
        cid=rank(r);k0=(r["comid"],r["date0"]);k1=(r["comid"],r["date1"])
        if k0 not in daily or k1 not in daily:
            records.append({"case_id":cid,"status":"missing_endpoint"});continue
        a,b=daily[k0],daily[k1]
        expected_days,merged,cov=gap_support(r,by[r["comid"]])
        z={"case_id":cid,"status":"complete_gap" if cov["covered_days"]==cov["interval_days"] else "partial_gap",**cov}
        if z["status"]=="complete_gap":
            hist=np.array([merged[d] for d in expected_days],float)
            first=history_summary(a[:365],a[365:])
            # Three fixed definitions; initial window is identical in all.
            z["original_endpoint"]={"date0":first,"date1":history_summary(b[:365],b[365:])}
            z["common_reference_endpoint"]={"date0":first,"date1":history_summary(a[:365],b[365:])}
            z["full_between_surveys"]={"date0":first,"date1":history_summary(a[:365],hist)}
            z["gap_daily_sha256"]=hashlib.sha256(hist.astype("<f8").tobytes()).hexdigest()
        records.append(z)
    out.mkdir(parents=True,exist_ok=True)
    write(out/"gap_cases.json",records)
    receipt={"stage":n,"plan_sha256":rc["plan_sha256"],"source_window_receipt_sha256":rc["windows_sha256"],
          "reproduced_windows":len(actual),"reproduced_complete_windows":len(daily),"case_count":len(records),
          "status_counts":dict(Counter(z["status"] for z in records)),
          "cases_sha256":sha(out/"gap_cases.json")}
    write(out/"gap_receipt.json",receipt)
    print("GAP_STAGE "+json.dumps(receipt,allow_nan=False),flush=True)

MODES=("original_endpoint","common_reference_endpoint","full_between_surveys")
def run(src,stages,fish,traits,combined,out):
    _,new=frame(src);order=reach_order(new)
    orig=read(combined/"conus_combined_summary.json")
    if orig["new_reaches"]["joined_intervals"]!=448 or orig["new_reaches"]["joined_reaches"]!=132:
        raise ValueError("Expected frozen national result")
    previous={r["stage"]:r for r in orig["stage_receipts"]}
    cases={};receipts=[]
    for n in range(1,5):
        root=stages/f"stage{n}";rc=read(root/"gap_receipt.json");z=read(root/"gap_cases.json")
        if rc["stage"]!=n or sha(root/"gap_cases.json")!=rc["cases_sha256"] or rc["plan_sha256"]!=previous[n]["plan_sha256"] or rc["source_window_receipt_sha256"]!=previous[n]["windows_sha256"]:
            raise ValueError("Gap reconstruction provenance mismatch")
        if rc["case_count"]!=len(z) or dict(Counter(r["status"] for r in z))!=rc["status_counts"]:
            raise ValueError("Gap case receipt mismatch")
        start=sum(STAGE_SIZES[:n-1]);chosen=set(order[start:start+STAGE_SIZES[n-1]])
        keys={rank(r) for r in new if r["comid"] in chosen}
        if len({r["case_id"] for r in z})!=len(z) or {r["case_id"] for r in z}!=keys or set(cases)&keys:
            raise ValueError("Gap stage membership mismatch")
        cases.update({r["case_id"]:r for r in z});receipts.append(rc)
    if len(cases)!=449 or set(cases)!={rank(r) for r in new}:raise ValueError("Full case coverage mismatch")
    joined=[r for r in new if cases[rank(r)]["status"]!="missing_endpoint"]
    eligible=[r for r in joined if cases[rank(r)]["status"]=="complete_gap"]
    if len(joined)!=448 or len({r["comid"] for r in joined})!=132:raise ValueError("Frozen joined panel discrepancy")
    def describe(rr):
        a=[cases[rank(r)] for r in rr]
        def quant(v):return np.quantile(v,[0,.25,.5,.75,1]).tolist() if v else []
        return {"intervals":len(rr),"reaches":len({r["comid"] for r in rr}),"regions":dict(Counter(r["ecoregion"] for r in rr)),
                "lag_days_quantiles":quant([r["lag_days"] for r in rr]),
                "endpoint90_fraction_quantiles":quant([r["endpoint90_fraction"] for r in a]),
                "acquired_gap_fraction_quantiles":quant([r["fraction_covered"] for r in a]),
                "length_comparable":sum(r["length_comparable"] for r in rr)}
    result={"scope":"post-outcome alternative temporal exposure definition, same source and outcomes; not independent confirmation",
            "status_counts":dict(Counter(z["status"] for z in cases.values())),
            "stage_receipts":receipts,"all_joined":describe(joined),"complete_gap":describe(eligible),
            "incomplete_gap":describe([r for r in joined if cases[rank(r)]["status"]=="partial_gap"]),
            "models":{}}
    for mode in MODES:
        flows={rank(r):cases[rank(r)][mode] for r in eligible}
        z=[attach(r,flows[rank(r)]) for r in eligible]
        sp,sr=morphology(eligible,flows,src,fish,traits)
        models={"community":{"reach":fit(z,"reach"),"ecoregion":fit(z,"ecoregion"),
                   "length_comparable":fit([r for r in z if r["length_comparable"]],"reach")},
                "morphology":{"receipt":sr,"models":{k:fit_traits(sp,k) for k in ("reach","species")}}}
        models["baseline_audit"]={"community":{k:audit(v,"community") for k,v in models["community"].items()},
             "morphology":{k:audit(v,"morphology") for k,v in models["morphology"]["models"].items()}}
        result["models"][mode]=models
    # Same cases and same holdout algorithm for all three designs. Baseline
    # scores must be identical for community because its inputs did not change.
    if eligible:
        x=[result["models"][m]["community"]["reach"].get("scores",{}).get("baseline") for m in MODES]
        if any(v!=x[0] for v in x[1:]):raise ValueError("Community baseline changed across exposure definitions")
    out.mkdir(parents=True,exist_ok=True);write(out/"gap_summary.json",result)
    print("GAP_SUMMARY "+json.dumps(result,allow_nan=False),flush=True)

def tests():
    ref=np.arange(365,dtype=float)
    hist=np.arange(90,dtype=float)
    q=history_summary(ref,hist);old=features(np.r_[ref,hist])
    assert abs(q["low_days"]-old["low_days"]/90)<1e-14
    assert abs(q["max_low_run"]-old["max_low_run"]/90)<1e-14
    assert abs(q["reversed_last30_low_days"]-old["reversed_last30_low_days"]/30)<1e-14
    r={"date0":"2001-01-01","date1":"2002-01-01","lag_days":365}
    d,m,c=gap_support(r,[("2002-01-01",np.ones(455))])
    assert len(d)==364 and c["covered_days"]==364
    # A later window may not fill earlier gaps.
    d,m,c=gap_support(r,[("2002-01-02",np.ones(455))])
    assert not m
    print("Exposure reference, complete-gap boundaries and no-later-window tests passed",flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--mode",choices=["test","stage","summary"],required=True)
    for k in ("source","stage-folder","batches","stages","fish","traits","combined","out"):p.add_argument("--"+k,type=Path)
    p.add_argument("--stage",type=int);a=p.parse_args()
    if a.mode=="test":tests()
    elif a.mode=="stage":stage(a.source,a.stage_folder,a.batches,a.out,a.stage)
    else:run(a.source,a.stages,a.fish,a.traits,a.combined,a.out)
