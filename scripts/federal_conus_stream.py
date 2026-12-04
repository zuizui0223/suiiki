"""NWM v3: shared-chunk workload plan and bounded single-chunk streaming pilot.
Keep prior per-window *bulk read* guard intact. No unbounded national retrieval.
"""
import argparse,hashlib,json,math,time
from collections import defaultdict,Counter
from pathlib import Path
from urllib.parse import quote
import numpy as np
import pandas as pd
import requests
from federal_conus_pilot import open_nwm,select,plan,ROOT
from federal_fish_flow import open_flow,features,rank,write,REFERENCE,HISTORY

EXPECTED_META="88d9c32df2d869331011b0bfb89307937ab2380403760a87021409d07bb0ccb6"
REGIONAL_META="44300607ad3d783a428fe0e0a7c5c09c4f429f64f6e93f43ee8dbef40634b29c"
MAX_TOTAL_DECODE=8*1024**3
MAX_CHUNK_DECODE=256*1024**2
MAX_COMPRESSED_TOTAL=1024**3
MAX_COMPRESSED_CHUNK=96*1024**2
HOUR=24*(REFERENCE+HISTORY)
BASE="https://noaa-nwm-retrospective-3-0-pds.s3.amazonaws.com/CONUS/zarr/chrtout.zarr/streamflow/"
def read(p):return json.loads(p.read_text())
def keys_for(p,ct,cf):
    return [(it,p["feature_index"]//cf) for it in range(p["time_start"]//ct,(p["time_stop"]-1)//ct+1)]
def window_for(times,id_index,r,day,ct,cf,chunkbytes):
    end=pd.Timestamp(day);start=end-pd.Timedelta(days=REFERENCE+HISTORY)
    t0,t1=times.get_indexer([start,end-pd.Timedelta(hours=1)])
    fid=id_index.get(r["comid"])
    if fid is None:return None,"missing_comid"
    if t0<0 or t1<0 or t1-t0+1!=HOUR:return None,"missing_hour_support"
    n=t1//ct-t0//ct+1
    return {"time_start":int(t0),"time_stop":int(t1+1),"feature_index":fid,"chunks":int(n),
            "estimated_uncompressed_bytes":int(n*chunkbytes),"chunk_bytes":chunkbytes},None

def build(rows,ids,times,ct,cf,chunkbytes):
    target={r["comid"] for r in rows}
    ix={int(v):i for i,v in enumerate(ids) if int(v) in target}
    windows={};membership=defaultdict(list);missing=Counter()
    for r in rows:
        for lab in ("date0","date1"):
            # Same reach and collection date can be shared between adjacent intervals.
            key=(r["comid"],r[lab])
            if key not in windows:
                p,e=window_for(times,ix,r,r[lab],ct,cf,chunkbytes)
                windows[key]=(p,e)
            membership[key].append((rank(r),lab))
    active={k:p for k,(p,e) in windows.items() if p is not None}
    tasks=defaultdict(list)
    for k,p in active.items():
        for ch in keys_for(p,ct,cf):tasks[ch].append(k)
    for k,(p,e) in windows.items():
        if e:missing[e]+=1
    uses=sum(len(v) for v in tasks.values())
    q={"unique_event_windows":len(windows),"supported_windows":len(active),"unsupported_windows":dict(missing),
       "separate_window_chunk_reads":uses,"shared_unique_chunks":len(tasks),
       "deduplication_reduction_pct":100*(1-len(tasks)/uses) if uses else None,
       "decoded_bytes_separate":uses*chunkbytes,"decoded_bytes_shared_upper":len(tasks)*chunkbytes,
       "feature_chunk_groups":len({k[1] for k in tasks}),
       "time_chunk_groups":len({k[0] for k in tasks}),
       "windows_per_chunk_quantiles":np.quantile([len(v) for v in tasks.values()],[0,.25,.5,.75,1]).tolist() if tasks else []}
    return windows,tasks,q

def meta_config(a):
    r=requests.get(BASE+".zarray",timeout=(15,30));r.raise_for_status()
    m=r.json()
    if m["zarr_format"]!=2 or tuple(m["chunks"])!=tuple(a.encoding["chunks"]) or list(a.dims)!=["time","feature_id"]:
        raise ValueError("Unexpected Zarr v2 streamflow layout")
    sep=m.get("dimension_separator",".")
    if sep not in (".","/"):raise ValueError("Unknown chunk separator")
    if not m.get("compressor"):raise ValueError("Uncompressed source unsupported")
    return m,sep

def head_sizes(keys,sep):
    session=requests.Session();sizes={}
    for k in sorted(keys):
        url=BASE+sep.join(map(str,k))
        r=session.head(url,timeout=(15,30),allow_redirects=False)
        if r.status_code!=200:raise ValueError(f"Chunk HEAD status {r.status_code}")
        if "Content-Length" not in r.headers:raise ValueError("Missing chunk compressed byte length")
        n=int(r.headers["Content-Length"])
        if n<=0:raise ValueError("Empty compressed chunk")
        sizes[k]=n
    return sizes

def stream(a,plans,ct,cf):
    tasks=defaultdict(list)
    buffers={k:np.full(HOUR,np.nan) for k in plans}
    filled={k:np.zeros(HOUR,dtype=bool) for k in plans}
    for k,p in plans.items():
        for ch in keys_for(p,ct,cf):tasks[ch].append(k)
    # Each actual read touches a single time/feature source chunk. Only
    # requested columns and 672 time steps are returned to Python; no
    # bulk per-window array selection or concurrent chunk decode.
    for (it,jf),ks in sorted(tasks.items()):
        lo=it*ct;hi=min(lo+ct,a.sizes["time"])
        col=sorted({plans[k]["feature_index"] for k in ks})
        if any(c//cf!=jf for c in col):raise AssertionError("Cross-feature chunk read")
        x=np.asarray(a.isel(time=slice(lo,hi),feature_id=col).values,float)
        if x.shape!=(hi-lo,len(col)):raise ValueError("Chunk slice shape mismatch")
        idx={c:i for i,c in enumerate(col)}
        for k in ks:
            p=plans[k];start=max(lo,p["time_start"]);end=min(hi,p["time_stop"])
            src=slice(start-lo,end-lo);dst=slice(start-p["time_start"],end-p["time_start"])
            if filled[k][dst].any():raise AssertionError("Duplicate hour placement")
            buffers[k][dst]=x[src,idx[p["feature_index"]]];filled[k][dst]=True
        del x
    result={}
    for k,v in buffers.items():
        if not filled[k].all() or not np.isfinite(v).all() or (v<0).any():raise ValueError("Incomplete/nonphysical source flow")
        result[k]=v.reshape(-1,24).mean(axis=1)
    return result

def parity(v,reg,r,lab):
    end=pd.Timestamp(r[lab])-pd.Timedelta(days=1);start=end-pd.Timedelta(days=REFERENCE+HISTORY-1)
    q=reg.streamflow.sel(feature_id=r["comid"],time=slice(start,end))
    if not pd.DatetimeIndex(q.time.values).equals(pd.date_range(start,end)):raise ValueError("Regional day axis mismatch")
    w=np.asarray(q.values,float)
    if w.shape!=v.shape or not np.isfinite(w).all():raise ValueError("Regional value support mismatch")
    av,bv=features(v),features(w)
    return {"allclose_rtol1e-5_atol1e-5":bool(np.allclose(v,w,rtol=1e-5,atol=1e-5)),
            "max_abs_m3s":float(np.max(abs(v-w))),"mean_abs_m3s":float(np.mean(abs(v-w))),
            "low_day_count_equal":av["low_days"]==bv["low_days"],
            "order_metrics_equal":all(av[k]==bv[k] for k in ("max_low_run","days_since_low","last30_low_days")),
            "national_daily_sha256":hashlib.sha256(v.astype("<f8").tobytes()).hexdigest(),
            "regional_daily_sha256":hashlib.sha256(w.astype("<f8").tobytes()).hexdigest()}

def run(src,out):
    out.mkdir(parents=True,exist_ok=True)
    rows=read(src/"national_frame.json")
    if len(rows)!=535 or len({r["comid"] for r in rows})!=157:raise ValueError("Frozen cohort mismatch")
    ds,ids,times,meta=open_nwm();reg=None
    result={"source":meta,"scope":"data access feasibility; no new biological fit"}
    try:
        if meta["metadata_sha256"]!=EXPECTED_META:raise ValueError("NWM v3 metadata changed")
        a=ds.streamflow;ct,cf=map(int,a.encoding["chunks"]);cb=meta["estimated_uncompressed_chunk_bytes"]
        windows,tasks,national=build(rows,ids,times,ct,cf,cb)
        result["national_plan"]=national
        print("CONUS_SHARED_PLAN "+json.dumps(national,allow_nan=False),flush=True)
        # Fixed subset of the prior hash-selected pilot: first western and
        # first unopened reach, first survey only, regardless of fish outcome.
        old=select(rows);chosen=[old[0],old[2]]
        plans={}
        for r in chosen:
            k=(r["comid"],r["date0"]);p,e=windows[k]
            if e:raise ValueError("Fixed pilot window unsupported: "+str(e))
            plans[k]=p
        keys={ch for p in plans.values() for ch in keys_for(p,ct,cf)}
        decoded=len(keys)*cb
        result["pilot_plan"]={"windows":len(plans),"chunks":len(keys),"estimated_decoded_bytes":decoded,
                             "max_decoded_chunk_bytes":cb,
                             "chosen":[{"case_id":rank(r),"previous_western":r["previous_western_reach"],"date_label":"date0"} for r in chosen]}
        if cb>MAX_CHUNK_DECODE or decoded>MAX_TOTAL_DECODE:
            result["status"]="DECODE_BUDGET_GATE";return
        m,sep=meta_config(a);sizes=head_sizes(keys,sep)
        result["pilot_plan"].update({"compressed_bytes_from_head":sum(sizes.values()),"max_compressed_chunk_bytes":max(sizes.values()),
             "zarr_compressor":m.get("compressor"),"chunk_key_separator":sep})
        print("CONUS_STREAM_PLAN "+json.dumps(result["pilot_plan"],allow_nan=False),flush=True)
        if sum(sizes.values())>MAX_COMPRESSED_TOTAL or max(sizes.values())>MAX_COMPRESSED_CHUNK:
            result["status"]="COMPRESSED_BUDGET_GATE";return
        begin=time.monotonic()
        q=stream(a,plans,ct,cf)
        result["seconds"]=time.monotonic()-begin
        result["windows"]=[]
        for r in chosen:
            v=q[(r["comid"],r["date0"])]
            z={"case_id":rank(r),"previous_western":r["previous_western_reach"],"date_label":"date0",
               "flow":features(v),"daily_sha256":hashlib.sha256(v.astype("<f8").tobytes()).hexdigest()}
            if r["previous_western_reach"]:
                reg,_,rmeta=open_flow()
                if rmeta["metadata_sha256"]!=REGIONAL_META:raise ValueError("Regional metadata changed")
                z["parity"]=parity(v,reg,r,"date0")
            result["windows"].append(z)
        result["status"]="PILOT_COMPLETE"
    except Exception as e:
        result.update({"status":"ERROR","reason":str(e)})
    finally:
        if reg is not None:reg.close()
        ds.close()
        write(out/"conus_stream_summary.json",result)
        print("CONUS_STREAM_SUMMARY "+json.dumps(result,allow_nan=False),flush=True)

def tests():
    import xarray as xr
    v=np.arange(11000*4,dtype=float).reshape(-1,4)
    a=xr.DataArray(v,dims=("time","feature_id"))
    p={"time_start":25,"time_stop":25+HOUR,"feature_index":2}
    q={"time_start":35,"time_stop":35+HOUR,"feature_index":3}
    z=stream(a,{"a":p,"b":q},672,2)
    for k,g in (("a",p),("b",q)):
        expect=v[g["time_start"]:g["time_stop"],g["feature_index"]].reshape(-1,24).mean(axis=1)
        assert np.array_equal(expect,z[k])
    print("Single-chunk shared-column and daily boundary tests passed",flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--source",type=Path);p.add_argument("--out",type=Path);p.add_argument("--self-test",action="store_true");a=p.parse_args()
    if a.self_test:tests()
    else:run(a.source,a.out)
