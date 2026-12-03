"""Bounded pilot of official NWM v3 hourly CONUS store and daily regional parity."""
import argparse,hashlib,json,math
from collections import Counter
from pathlib import Path
import numpy as np
import pandas as pd
import requests
import s3fs
import xarray as xr
from federal_fish_flow import open_flow,features,REFERENCE,HISTORY,rank,write
ROOT="noaa-nwm-retrospective-3-0-pds/CONUS/zarr/chrtout.zarr"
META="https://noaa-nwm-retrospective-3-0-pds.s3.amazonaws.com/CONUS/zarr/chrtout.zarr/.zmetadata"
MAX_WINDOW=768*1024**2
MAX_CHUNK=256*1024**2
MAX_TOTAL=8*1024**3
SALT="suiiki-national-conus-pilot-v1-20261204"
def order(r):return hashlib.sha256((SALT+"|"+rank(r)).encode()).hexdigest()
def select(rows):
    west=[];seen=set()
    for r in sorted((r for r in rows if r["previous_western_reach"]),key=order):
        if r["comid"] in seen:continue
        west.append(r);seen.add(r["comid"])
        if len(west)==2:break
    fresh=[];reg=set()
    for r in sorted((r for r in rows if not r["previous_western_reach"]),key=order):
        if r["comid"] in seen or r["ecoregion"] in reg:continue
        fresh.append(r);seen.add(r["comid"]);reg.add(r["ecoregion"])
        if len(fresh)==6:break
    if len(west)!=2 or len(fresh)!=6:raise ValueError("Outcome-blind pilot selection mismatch")
    return west+fresh

def open_nwm():
    r=requests.get(META,timeout=(20,90));r.raise_for_status()
    fs=s3fs.S3FileSystem(anon=True,default_fill_cache=False,default_cache_type="none")
    ds=xr.open_zarr(fs.get_mapper(ROOT),consolidated=True,chunks=None,decode_times=True)
    a=ds["streamflow"]
    if set(a.dims)!={"time","feature_id"} or not {"time","feature_id"}<=set(ds.coords):raise ValueError("Unexpected NWM streamflow schema")
    ids=np.asarray(ds.feature_id.values)
    if not np.issubdtype(ids.dtype,np.integer) or len(np.unique(ids))!=len(ids):raise ValueError("Unexpected feature IDs")
    times=pd.DatetimeIndex(ds.time.values)
    if times.has_duplicates or not np.all(np.diff(times.asi8)==pd.Timedelta(hours=1).value):
        raise ValueError("Expected complete hourly time axis")
    units=str(a.attrs.get("units",""))
    normalized=units.lower().replace(" ","").replace("^","").replace("**","").replace("³","3").replace("−","-")
    if normalized not in ("m3s-1","m3/s","m3sec-1","m3sec-1.0"):raise ValueError("Unexpected discharge units: "+units)
    ch=a.encoding.get("chunks")
    if not ch:raise ValueError("No chunk metadata")
    raw_dtype=np.dtype(a.encoding.get("dtype",a.dtype))
    chbytes=int(np.prod(ch))*max(raw_dtype.itemsize,np.dtype(a.dtype).itemsize)
    out={"root":"s3://"+ROOT,"metadata_sha256":hashlib.sha256(r.content).hexdigest(),
         "shape":dict(ds.sizes),"dims":list(a.dims),"units":units,"chunk_shape":list(ch),"raw_dtype":str(raw_dtype),
         "estimated_uncompressed_chunk_bytes":chbytes,"time_range":[str(times.min()),str(times.max())]}
    print("CONUS_SCHEMA "+json.dumps(out,allow_nan=False),flush=True)
    return ds,ids,times,out

def plan(a,times,ids,r,day):
    end=pd.Timestamp(day)
    begin=end-pd.Timedelta(days=REFERENCE+HISTORY)
    t0=times.get_indexer([begin])[0];t1=times.get_indexer([end-pd.Timedelta(hours=1)])[0]
    hit=np.flatnonzero(ids==r["comid"])
    if len(hit)!=1 or t0<0 or t1<0 or t1-t0+1!=(REFERENCE+HISTORY)*24:raise ValueError("Exact reach/hour support missing")
    ch=dict(zip(a.dims,a.encoding["chunks"]))
    n=t1//ch["time"]-t0//ch["time"]+1
    dtype=np.dtype(a.encoding.get("dtype",a.dtype))
    chunk=int(np.prod(list(ch.values())))*max(dtype.itemsize,np.dtype(a.dtype).itemsize)
    return {"time_start":int(t0),"time_stop":int(t1+1),"feature_index":int(hit[0]),
            "chunks":int(n),"estimated_uncompressed_bytes":int(n*chunk),"chunk_bytes":chunk}

def daily(a,p):
    v=np.asarray(a.isel(feature_id=p["feature_index"],time=slice(p["time_start"],p["time_stop"])).values,float)
    if v.shape!=((REFERENCE+HISTORY)*24,) or not np.isfinite(v).all() or (v<0).any():raise ValueError("Incomplete/nonphysical hourly flow")
    return v.reshape(-1,24).mean(axis=1)

def run(src,out):
    rows=json.loads((src/"national_frame.json").read_text())
    if len(rows)!=535 or len({r["comid"] for r in rows})!=157:raise ValueError("Frozen national frame mismatch")
    chosen=select(rows);out.mkdir(parents=True,exist_ok=True)
    ds,ids,times,meta=open_nwm()
    reg=None;spent=0;cases=[]
    try:
        a=ds.streamflow
        avail=set(int(x) for x in ids)
        for r in chosen:
            rec={"case_id":rank(r),"comid":r["comid"],"ecoregion":r["ecoregion"],"previous_western_reach":r["previous_western_reach"],"windows":{}}
            for label in ("date0","date1"):
                try:
                    p=plan(a,times,ids,r,r[label])
                    z={"plan":p}
                    if p["chunk_bytes"]>MAX_CHUNK or p["estimated_uncompressed_bytes"]>MAX_WINDOW or spent+p["estimated_uncompressed_bytes"]>MAX_TOTAL:
                        z.update({"status":"BUDGET_GATE"});rec["windows"][label]=z;continue
                    spent+=p["estimated_uncompressed_bytes"]
                    v=daily(a,p);z.update({"status":"ok","flow":features(v),"daily_sha256":hashlib.sha256(v.astype("<f8").tobytes()).hexdigest()})
                    if r["previous_western_reach"]:
                        if reg is None:reg,_,regmeta=open_flow()
                        end=pd.Timestamp(r[label])-pd.Timedelta(days=1);start=end-pd.Timedelta(days=REFERENCE+HISTORY-1)
                        q=reg.streamflow.sel(feature_id=r["comid"],time=slice(start,end))
                        if not pd.DatetimeIndex(q.time.values).equals(pd.date_range(start,end)):raise ValueError("Regional date support changed")
                        w=np.asarray(q.values,float)
                        if not np.isfinite(w).all():raise ValueError("Regional nonfinite")
                        z["regional_parity"]={"allclose_rtol1e-5_atol1e-5":bool(np.allclose(v,w,rtol=1e-5,atol=1e-5)),
                            "max_absolute_m3s":float(np.max(abs(v-w))),"mean_absolute_m3s":float(np.mean(abs(v-w))),
                            "low_days_equal":features(v)["low_days"]==features(w)["low_days"],
                            "order_metrics_equal":all(features(v)[k]==features(w)[k] for k in ("max_low_run","days_since_low","last30_low_days"))}
                    rec["windows"][label]=z
                except Exception as e:
                    rec["windows"][label]={"status":"error","reason":str(e)}
            cases.append(rec)
            print("CONUS_PILOT_CASE "+json.dumps(rec,allow_nan=False),flush=True)
        ok=[z for z in cases if all(x["status"]=="ok" for x in z["windows"].values())]
        w=[x["regional_parity"] for z in ok if z["previous_western_reach"] for x in z["windows"].values()]
        result={"source":meta,"national_exact_id_intervals":sum(r["comid"] in avail for r in rows),
                 "national_exact_id_reaches":len({r["comid"] for r in rows if r["comid"] in avail}),
                 "selected_intervals":len(chosen),"completed_intervals":len(ok),
                 "completed_new_reaches":sum(not z["previous_western_reach"] for z in ok),
                 "western_parity_windows":len(w),"western_close_windows":sum(x["allclose_rtol1e-5_atol1e-5"] for x in w),
                 "western_order_equal_windows":sum(x["order_metrics_equal"] for x in w),
                 "status_counts":dict(Counter(x["status"] for z in cases for x in z["windows"].values())),
                 "estimated_uncompressed_bytes_requested":spent,
                 "scope":"exact-ID and data transfer feasibility; no ecological model or independent validation of hydrology"}
        write(out/"conus_pilot_cases.json",cases);write(out/"conus_pilot_summary.json",result)
        print("CONUS_PILOT_SUMMARY "+json.dumps(result,allow_nan=False),flush=True)
    finally:
        if reg is not None:reg.close()
        ds.close()

def tests():
    t=pd.date_range("2000-01-01",periods=455*24,freq="h")
    v=np.repeat(np.arange(455),24).reshape(-1,1)
    a=xr.DataArray(v,dims=("time","feature_id"));a.encoding["chunks"]=(24,1)
    p=plan(a,t,np.array([123]),{"comid":123},"2001-03-31")
    assert p["chunks"]==455 and np.array_equal(daily(a,p),np.arange(455))
    assert features(daily(a,p))["low_days"]==0
    print("Complete-hour, 24-hour aggregation and cost-gate tests passed",flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--source",type=Path);p.add_argument("--out",type=Path);p.add_argument("--self-test",action="store_true");a=p.parse_args()
    if a.self_test:tests()
    else:run(a.source,a.out)
