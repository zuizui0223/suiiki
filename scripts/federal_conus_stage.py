"""Bounded expansion to new US river reaches, using shared source chunks.

Stage 1 uses the first 32 reaches in an outcome-blind, ecoregion-stratified
ordering of all 133 previously unopened reaches. All repeat intervals in
selected reaches are retained; never select on turnover or flow values.
"""
import argparse,hashlib,json,math,os,time
from collections import Counter,defaultdict
from pathlib import Path
import numpy as np
import pandas as pd
from federal_conus_pilot import open_nwm
from federal_conus_stream import (EXPECTED_META,MAX_TOTAL_DECODE,MAX_CHUNK_DECODE,
    MAX_COMPRESSED_TOTAL,MAX_COMPRESSED_CHUNK,HOUR,build,meta_config,head_sizes,read)
from federal_fish_flow import features,rank,write,obtain_fish
from federal_full_flow import MATRIX_SHA,attach,fit
from federal_western_trait import (tvec,TC,EXPOSURES,ORDER,ALT,fit as fit_traits)

SALT="suiiki-national-stage-v1-20261204"
STAGE_SIZES=(32,32,32,37)
BATCH=40
MAX_STAGE_CHUNKS=2200
MIN_COVERAGE=.90

def digest(x):return hashlib.sha256((SALT+"|"+str(x)).encode()).hexdigest()
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def frame(src):
    rows=read(src/"national_frame.json")
    if len(rows)!=535 or len({rank(r) for r in rows})!=535 or len({r["comid"] for r in rows})!=157:
        raise ValueError("Frozen national frame mismatch")
    new=[r for r in rows if not r["previous_western_reach"]]
    if len(new)!=449 or len({r["comid"] for r in new})!=133:
        raise ValueError("New reach frame changed")
    if read(src/"national_frame_receipt.json")["matrix_sha256"]!=MATRIX_SHA:
        raise ValueError("Frozen fish matrix provenance mismatch")
    return rows,new

def reach_order(new):
    by=defaultdict(set)
    for r in new:by[int(r["comid"])].add(r["ecoregion"])
    # If a reach has multiple region labels, use lexicographic first only
    # for stratified sampling. Preserve original labels for evaluation.
    regions=defaultdict(list)
    for k,v in by.items():regions[sorted(v)[0]].append(k)
    for k in regions:regions[k].sort(key=digest)
    order=[];names=sorted(regions,key=digest)
    while any(regions.values()):
        for name in names:
            if regions[name]:order.append(regions[name].pop(0))
    if len(order)!=133 or len(set(order))!=133:raise ValueError("Reach ordering invalid")
    return order

def make_plan(src,out,stage):
    _,new=frame(src);order=reach_order(new)
    start=sum(STAGE_SIZES[:stage-1]);chosen=set(order[start:start+STAGE_SIZES[stage-1]])
    rr=sorted((r for r in new if r["comid"] in chosen),key=rank)
    out.mkdir(parents=True,exist_ok=True)
    ds,ids,times,meta=open_nwm()
    try:
        if meta["metadata_sha256"]!=EXPECTED_META:raise ValueError("National source metadata changed")
        a=ds.streamflow;ct,cf=map(int,a.encoding["chunks"]);cb=meta["estimated_uncompressed_chunk_bytes"]
        m,sep=meta_config(a)
        windows,tasks,stats=build(rr,ids,times,ct,cf,cb)
        keys=sorted(windows)
        ix={k:i for i,k in enumerate(keys)}
        ws=[{"comid":k[0],"date":k[1],"plan":windows[k][0],"error":windows[k][1]} for k in keys]
        tt=[{"chunk":list(ch),"windows":sorted(ix[k] for k in tasks[ch])}
            for ch in sorted(tasks,key=lambda k:(k[1],k[0]))]
        if not tt or len(tt)>MAX_STAGE_CHUNKS or cb>MAX_CHUNK_DECODE or BATCH*cb>MAX_TOTAL_DECODE:
            raise ValueError("Stage predeclared workload gate: "+str(stats))
        batches=[list(range(i,min(i+BATCH,len(tt)))) for i in range(0,len(tt),BATCH)]
        p={"stage":stage,"frame_sha256":sha(src/"national_frame.json"),"source":meta,
           "shape":[int(a.sizes["time"]),int(a.sizes["feature_id"])],"chunk_shape":[ct,cf],
           "chunk_key_separator":sep,"compressor":m["compressor"],
           "all_new_reach_order":order,"selected_reaches":sorted(chosen),
           "case_ids":[rank(r) for r in rr],"windows":ws,"tasks":tt,"batches":batches}
        write(out/"stage_plan.json",p)
        q={"stage":stage,"selected_intervals":len(rr),"selected_reaches":len(chosen),
           "ecoregions":dict(Counter(r["ecoregion"] for r in rr)),
           "windows":stats,"batches":len(batches),"max_chunks_per_batch":BATCH,
           "plan_sha256":sha(out/"stage_plan.json"),
           "decoded_limit_per_batch":MAX_TOTAL_DECODE,"compressed_limit_per_batch":MAX_COMPRESSED_TOTAL}
        write(out/"stage_plan_receipt.json",q)
        print("CONUS_STAGE_PLAN "+json.dumps(q,allow_nan=False),flush=True)
        if os.getenv("GITHUB_OUTPUT"):
            with open(os.environ["GITHUB_OUTPUT"],"a") as f:
                f.write("matrix="+json.dumps({"batch":list(range(len(batches)))},separators=(",",":"))+"\n")
    finally:ds.close()

def load_plan(src):
    p=read(src/"stage_plan.json");r=read(src/"stage_plan_receipt.json")
    if sha(src/"stage_plan.json")!=r["plan_sha256"] or p["source"]["metadata_sha256"]!=EXPECTED_META:
        raise ValueError("Frozen plan provenance mismatch")
    tasks=p["tasks"]
    if len(tasks)>MAX_STAGE_CHUNKS or len({tuple(t["chunk"]) for t in tasks})!=len(tasks):
        raise ValueError("Duplicate/excess chunk plan")
    if [i for b in p["batches"] for i in b]!=list(range(len(tasks))) or any(len(b)>BATCH for b in p["batches"]):
        raise ValueError("Batch partition mismatch")
    return p,r

def segment(p,w,ct,lo,hi):
    s=max(lo,w["time_start"]);e=min(hi,w["time_stop"])
    if e<=s:raise ValueError("Nonoverlapping planned segment")
    return s-w["time_start"],e-s,s-lo,e-lo

def worker(src,out,batch):
    p,rec=load_plan(src);ids=p["batches"][batch]
    out.mkdir(parents=True,exist_ok=True)
    ds,feature_ids,times,meta=open_nwm()
    statuses=[];pieces=[];ct,cf=p["chunk_shape"]
    q={"batch":batch,"plan_sha256":rec["plan_sha256"],"planned_chunks":len(ids)}
    started=time.monotonic()
    try:
        if meta["metadata_sha256"]!=p["source"]["metadata_sha256"] or list(meta["chunk_shape"])!=[ct,cf]:
            raise ValueError("Source changed")
        a=ds.streamflow
        m,sep=meta_config(a)
        if sep!=p["chunk_key_separator"] or m["compressor"]!=p["compressor"]:raise ValueError("Chunk layout changed")
        keys=[tuple(p["tasks"][i]["chunk"]) for i in ids]
        sizes=head_sizes(keys,sep)
        q["compressed_bytes_from_head"]=sum(sizes.values())
        q["max_compressed_chunk_bytes"]=max(sizes.values())
        q["decoded_bytes_estimate"]=len(ids)*meta["estimated_uncompressed_chunk_bytes"]
        if q["compressed_bytes_from_head"]>MAX_COMPRESSED_TOTAL or q["max_compressed_chunk_bytes"]>MAX_COMPRESSED_CHUNK or q["decoded_bytes_estimate"]>MAX_TOTAL_DECODE:
            raise ValueError("Fixed batch byte budget")
        for tid in ids:
            task=p["tasks"][tid];it,jf=task["chunk"]
            lo=it*ct;hi=min(lo+ct,a.sizes["time"])
            try:
                ww=[(wid,p["windows"][wid]) for wid in task["windows"]]
                col=sorted({w["plan"]["feature_index"] for _,w in ww})
                if any(c//cf!=jf for c in col):raise ValueError("Cross-chunk selection")
                if any(int(feature_ids[w["plan"]["feature_index"]])!=w["comid"] for _,w in ww):
                    raise ValueError("COMID position changed")
                for _,w in ww:
                    k=w["plan"]
                    if times[k["time_stop"]-1]!=pd.Timestamp(w["date"])-pd.Timedelta(hours=1):
                        raise ValueError("Time coordinate changed")
                x=np.asarray(a.isel(time=slice(lo,hi),feature_id=col).values,float)
                if x.shape!=(hi-lo,len(col)):raise ValueError("Unexpected chunk slice")
                ci={c:i for i,c in enumerate(col)};local=[]
                for wid,w in ww:
                    k=w["plan"];off,n,s,e=segment(p,k,ct,lo,hi)
                    local.append((tid,wid,off,np.array(x[s:e,ci[k["feature_index"]]],dtype="<f8",copy=True)))
                pieces.extend(local);del x
                statuses.append({"task":tid,"status":"ok","segments":len(local)})
            except Exception as e:
                statuses.append({"task":tid,"status":"chunk_error","reason":str(e)})
    except Exception as e:
        seen={z["task"] for z in statuses}
        statuses.extend({"task":i,"status":"batch_error","reason":str(e)} for i in ids if i not in seen)
    finally:ds.close()
    # Keep partial segments even when another chunk fails; no missing
    # hours are filled, and all chunk dispositions are explicit.
    path=out/f"batch_{batch:03d}.npz"
    np.savez_compressed(path,
        task=np.asarray([x[0] for x in pieces],dtype="<i4"),
        window=np.asarray([x[1] for x in pieces],dtype="<i4"),
        start=np.asarray([x[2] for x in pieces],dtype="<i4"),
        length=np.asarray([len(x[3]) for x in pieces],dtype="<i4"),
        values=np.concatenate([x[3] for x in pieces]) if pieces else np.array([],dtype="<f8"))
    q.update({"status_counts":dict(Counter(z["status"] for z in statuses)),"tasks":statuses,
              "npz_sha256":sha(path),"elapsed_s":time.monotonic()-started})
    write(out/f"batch_{batch:03d}.json",q)
    print("CONUS_STAGE_BATCH "+json.dumps({k:v for k,v in q.items() if k!="tasks"},allow_nan=False),flush=True)

def collect(plan,rec,cases):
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
    result={}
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
        result[key]={"status":"ok","flow":features(d),"daily_sha256":hashlib.sha256(d.astype("<f8").tobytes()).hexdigest()}
    return result,chunkstatus,batchinfo

def morphology(rows,flows,src,fish,traits):
    events={e["sample_id"]:e for e in read(src/"national_events.json")}
    tv=read(traits/"national_trait_values.json");tr=read(traits/"national_trait_receipt.json")
    if tv["source_doi"]!="10.14278/rodare.1316" or tr["exact_name_observed_species"]!=274 or len(tv["species"])!=274:
        raise ValueError("Frozen morphology receipt mismatch")
    vectors={k:tvec(v) for k,v in tv["species"].items()}
    df,rc=obtain_fish(fish)
    if rc["csv_sha256"]!=MATRIX_SHA:raise ValueError("Fish matrix changed")
    lookup=defaultdict(list)
    for j,v in df[df.Agency.eq("USGS")&df.SampleMethod.eq("Shocking")].iterrows():lookup[str(v.SampleID)].append(j)
    records=[];ex=Counter();allsp=set();total=0
    for r in rows:
        a=set(events[r["sample0"]]["species"]);b=set(events[r["sample1"]]["species"])
        if (len(a),len(b),len(a-b))!=(r["richness0"],r["richness1"],r["lost"]):raise ValueError("Frozen species risk set mismatch")
        hits=[]
        for j in lookup[r["sample0"]]:
            v=df.loc[j]
            if str(v.SiteNumber)==r["site"] and str(v.StudyReachName)==r["reach_name"] and str(v.ProjectLabel)==r["project"] and str(v.CollectionDate)==r["date0"] and float(v.COMID)==r["comid"] and float(v.MethodEffort)==r["effort0"]:hits.append(j)
        if len(hits)!=1:raise ValueError("Initial sample crosswalk")
        cpue={s:float(df.loc[hits[0],s.replace(" ",".")]) for s in a}
        if not all(math.isfinite(x) and x>0 for x in cpue.values()):raise ValueError("Invalid initial CPUE")
        q=flows[rank(r)];z=attach(r,q)
        for t in (0,1):
            f=q[f"date{t}"];z[f"relative_mean_{t}"]=math.log1p(f["mean_flow"])-math.log1p(f["reference_q20_m3s"])
        for s in sorted(a):
            total+=1;allsp.add(s)
            if vectors.get(s) is None:
                ex["missing_or_invalid_morphology"]+=1;continue
            v={**z,**vectors[s],"species":s,"genus":s.split()[0],"log_cpue0":math.log(cpue[s]),
                "log_relative_cpue0":math.log(cpue[s]/sum(cpue.values())),"y":int(s not in b)}
            for t in TC:
                for k in EXPOSURES+ORDER+ALT:v[f"{t}__{k}"]=v[t]*v[k]
            records.append(v)
    return records,{"source_risk_rows":total,"source_species":len(allsp),"eligible_rows":len(records),
                    "eligible_species":len({r["species"] for r in records}),"excluded":dict(ex)}

def summarize(src,planfolder,cases,fish,traits,pilot,out):
    p,rec=load_plan(planfolder);_,new=frame(src)
    if sha(src/"national_frame.json")!=p["frame_sha256"] or reach_order(new)!=p["all_new_reach_order"]:
        raise ValueError("Frozen cohort changed")
    rr=sorted((r for r in new if r["comid"] in set(p["selected_reaches"])),key=rank)
    if [rank(r) for r in rr]!=p["case_ids"]:raise ValueError("Case list mismatch")
    win,chunk,batches=collect(p,rec,cases)
    # Confirm the previous unopened pilot daily hash if it occurs in stage.
    old=read(pilot/"conus_stream_summary.json")
    if old.get("status")!="PILOT_COMPLETE":raise ValueError("Pilot not completed")
    oldw={v["case_id"]:v for v in old["windows"] if not v["previous_western"]}
    checked=0
    for r in rr:
        if rank(r) in oldw:
            v=win[(r["comid"],r["date0"])]
            if v["status"]=="ok":
                if v["daily_sha256"]!=oldw[rank(r)]["daily_sha256"]:raise ValueError("Previous pilot daily hash changed")
                checked+=1
    results=[];joined=[];flows={}
    for r in rr:
        w={k:win[(r["comid"],r[k])] for k in ("date0","date1")}
        z={"case_id":rank(r),"status":"ok" if all(v["status"]=="ok" for v in w.values()) else "incomplete","windows":w}
        results.append(z)
        if z["status"]=="ok":
            joined.append(r);flows[rank(r)]={k:v["flow"] for k,v in w.items()}
    covered=len({r["comid"] for r in joined})
    quality=len(joined)/len(rr)>=MIN_COVERAGE and covered/len(p["selected_reaches"])>=MIN_COVERAGE
    result={"stage":p["stage"],"intended_intervals":len(rr),"intended_reaches":len(p["selected_reaches"]),
        "joined_intervals":len(joined),"joined_reaches":covered,"window_status":dict(Counter(v["status"] for v in win.values())),
        "chunk_status":dict(Counter(chunk.values())),"batch_receipts":len(batches),
        "compressed_bytes_from_head":sum(v.get("compressed_bytes_from_head",0) for v in batches),
        "decoded_bytes_estimate":sum(v.get("decoded_bytes_estimate",0) for v in batches),
        "pilot_windows_reproduced":checked,"coverage_gate":quality,
        "scope":"previously unopened reaches only; staged acquisition; not nationwide representativeness or a causal result"}
    out.mkdir(parents=True,exist_ok=True)
    write(out/"stage_flow_cases.json",results)
    write(out/"stage_window_receipts.json",[{"comid":k[0],"date":k[1],**v} for k,v in win.items()])
    if quality:
        z=[attach(r,flows[rank(r)]) for r in joined]
        result["community"]={"reach":fit(z,"reach"),"ecoregion":fit(z,"ecoregion"),
                             "length_comparable":fit([r for r in z if r["length_comparable"]],"reach")}
        sp,sr=morphology(joined,flows,src,fish,traits)
        result["morphology"]={"receipt":sr,"models":{k:fit_traits(sp,k) for k in ("reach","species")}}
    else:
        result["community"]={"status":"NOT_EVALUABLE_ACQUISITION_COVERAGE"}
        result["morphology"]={"status":"NOT_EVALUABLE_ACQUISITION_COVERAGE"}
    write(out/"stage_summary.json",result)
    print("CONUS_STAGE_SUMMARY "+json.dumps(result,allow_nan=False),flush=True)

def tests():
    from tempfile import TemporaryDirectory
    # Verify split-window reconstruction across batch/chunk boundaries.
    p={"chunk_shape":[672,2],"shape":[12000,4],"windows":[{"comid":1,"date":"2000-01-01",
        "plan":{"time_start":25,"time_stop":25+HOUR,"feature_index":0},"error":None}]}
    tasks=[]
    for t in range(25//672,(25+HOUR-1)//672+1):tasks.append({"chunk":[t,0],"windows":[0]})
    p.update({"tasks":tasks,"batches":[list(range(8)),list(range(8,len(tasks)))]})
    rec={"plan_sha256":"toy"}
    with TemporaryDirectory() as root:
        root=Path(root)
        for b,ids in enumerate(p["batches"]):
            parts=[]
            for i in ids:
                lo=tasks[i]["chunk"][0]*672;hi=lo+672
                off,n,s,e=segment(p,p["windows"][0]["plan"],672,lo,hi)
                parts.append((i,off,np.arange(off,off+n,dtype="<f8")))
            path=root/f"batch_{b:03d}.npz"
            np.savez_compressed(path,task=[v[0] for v in parts],window=[0]*len(parts),start=[v[1] for v in parts],
                length=[len(v[2]) for v in parts],values=np.concatenate([v[2] for v in parts]))
            write(path.with_suffix(".json"),{"batch":b,"plan_sha256":"toy","npz_sha256":sha(path),"tasks":[{"task":i,"status":"ok"} for i in ids]})
        v,_,_=collect(p,rec,root)
        expect=np.arange(HOUR,dtype="<f8").reshape(-1,24).mean(axis=1)
        assert v[(1,"2000-01-01")]["daily_sha256"]==hashlib.sha256(expect.tobytes()).hexdigest()
        (root/"batch_001.json").unlink()
        assert collect(p,rec,root)[0][(1,"2000-01-01")]["status"]=="incomplete_chunks"
    print("Cross-batch reconstruction, hourly integrity and missing-batch tests passed",flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--mode",choices=["test","plan","worker","summary"],required=True)
    for k in ("source","plan","cases","fish","traits","pilot","out"):p.add_argument("--"+k,type=Path)
    p.add_argument("--stage",type=int,choices=[1,2,3,4],default=1);p.add_argument("--batch",type=int);a=p.parse_args()
    if a.mode=="test":tests()
    elif a.mode=="plan":make_plan(a.source,a.out,a.stage)
    elif a.mode=="worker":worker(a.plan,a.out,a.batch)
    else:summarize(a.source,a.plan,a.cases,a.fish,a.traits,a.pilot,a.out)
