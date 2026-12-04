"""Test reach-oriented NWM v2.1 public archive; no mixing with v3 or measured flow."""
import argparse,hashlib,json,math
from collections import Counter
from pathlib import Path
import numpy as np
import pandas as pd
import requests
import netCDF4
from federal_fish_flow import features,rank,write,HISTORY,REFERENCE
from federal_conus_pilot import select
URL="https://cida.usgs.gov/thredds/dodsC/demo/morethredds/nwm/nwm_v21_retro_full.ncml"
MAX_COORD=64*1024**2
MAX_VALUE=2*1024**2

def report_error(out,e,stage):
    result={"source":URL,"version":"2.1","status":"SOURCE_UNAVAILABLE_OR_UNSUPPORTED","stage":stage,"reason":str(e)}
    write(out/"nwm21_pilot_summary.json",result);print("NWM21_PILOT "+json.dumps(result),flush=True)

def run(src,out):
    out.mkdir(parents=True,exist_ok=True)
    rows=json.loads((src/"national_frame.json").read_text())
    if len(rows)!=535 or len({r["comid"] for r in rows})!=157:raise ValueError("Frozen frame mismatch")
    chosen=select(rows)
    stage="OPeNDAP DDS"
    try:
        d=requests.get(URL+".dds",timeout=(15,45))
        d.raise_for_status()
        if "streamflow" not in d.text or "feature_id" not in d.text or len(d.content)>1000000:raise ValueError("Invalid DDS response")
        print("NWM21_DDS "+json.dumps(d.text[:10000]),flush=True)
        stage="open metadata and coordinate vectors"
        ds=netCDF4.Dataset(URL)
        try:
            a=ds.variables["streamflow"];iv=ds.variables["feature_id"];tv=ds.variables["time"]
            if iv.ndim!=1 or tv.ndim!=1 or a.ndim!=2 or set(a.dimensions)!={iv.dimensions[0],tv.dimensions[0]}:raise ValueError("Unexpected dimension schema")
            if iv.size*np.dtype(iv.dtype).itemsize+tv.size*np.dtype(tv.dtype).itemsize>MAX_COORD:raise ValueError("Coordinate read budget")
            ids=np.asarray(iv[:]);rawtime=np.asarray(tv[:])
            if len(np.unique(ids))!=len(ids) or not np.issubdtype(ids.dtype,np.integer):raise ValueError("Invalid feature IDs")
            if np.ma.is_masked(iv[:]) or not np.isfinite(rawtime).all():raise ValueError("Invalid coordinate values")
            cal=getattr(tv,"calendar","standard")
            times=pd.DatetimeIndex(netCDF4.num2date(rawtime,tv.units,calendar=cal,only_use_cftime_datetimes=False))
            if times.has_duplicates or not np.all(np.diff(times.asi8)==pd.Timedelta(hours=1).value):raise ValueError("Nonhourly/gapped source clock")
            unit=str(getattr(a,"units",""));u=unit.lower().replace(" ","").replace("^","").replace("**","").replace("³","3").replace("−","-")
            if u not in ("m3s-1","m3/s","m3sec-1","cms"):raise ValueError("Unexpected units "+unit)
            lookup={int(x):i for i,x in enumerate(ids) if int(x) in {r["comid"] for r in rows}}
            meta={"url":URL,"version":"2.1","dds_sha256":hashlib.sha256(d.content).hexdigest(),
                  "features":len(ids),"time_count":len(times),"dims":list(a.dimensions),"unit":unit,
                  "time_range":[str(times.min()),str(times.max())],
                  "coordinate_sha256":{"feature_id":hashlib.sha256(ids.tobytes()).hexdigest(),"time":hashlib.sha256(rawtime.tobytes()).hexdigest()}}
            print("NWM21_SCHEMA "+json.dumps(meta,allow_nan=False),flush=True)
            stage="fixed reach windows";cases=[]
            for r in chosen:
                rec={"case_id":rank(r),"comid":r["comid"],"previous_western_reach":r["previous_western_reach"],"ecoregion":r["ecoregion"],"windows":{}}
                for k in ("date0","date1"):
                    try:
                        end=pd.Timestamp(r[k]);begin=end-pd.Timedelta(days=455)
                        t0,t1=times.get_indexer([begin,end-pd.Timedelta(hours=1)])
                        if r["comid"] not in lookup or t0<0 or t1-t0+1!=455*24:raise ValueError("Exact hourly support unavailable")
                        if (t1-t0+1)*max(8,np.dtype(a.dtype).itemsize)>MAX_VALUE:raise ValueError("Returned vector budget")
                        i=lookup[r["comid"]];index={iv.dimensions[0]:i,tv.dimensions[0]:slice(t0,t1+1)}
                        raw=a[tuple(index[k] for k in a.dimensions)]
                        if np.ma.is_masked(raw):raise ValueError("Masked flow values")
                        v=np.asarray(raw,float).reshape(-1)
                        if len(v)!=455*24 or not np.isfinite(v).all() or (v<0).any():raise ValueError("Incomplete/nonphysical flow")
                        q=v.reshape(455,24).mean(axis=1)
                        rec["windows"][k]={"status":"ok","flow":features(q),"daily_sha256":hashlib.sha256(q.astype("<f8").tobytes()).hexdigest()}
                    except Exception as e:rec["windows"][k]={"status":"error","reason":str(e)}
                cases.append(rec);print("NWM21_CASE "+json.dumps(rec,allow_nan=False),flush=True)
            ok=[z for z in cases if all(x["status"]=="ok" for x in z["windows"].values())]
            result={"source":meta,"status":"PILOT_COMPLETE","national_exact_id_intervals":sum(r["comid"] in lookup for r in rows),
                    "national_exact_id_reaches":len(lookup),"selected":len(chosen),"complete":len(ok),
                    "new_complete":sum(not z["previous_western_reach"] for z in ok),
                    "window_status":dict(Counter(w["status"] for z in cases for w in z["windows"].values())),
                    "scope":"separate NWM v2.1 modeled discharge; not v3 parity or independent observed flow; no ecological regression"}
            write(out/"nwm21_pilot_cases.json",cases);write(out/"nwm21_pilot_summary.json",result)
            print("NWM21_PILOT "+json.dumps(result,allow_nan=False),flush=True)
        finally:ds.close()
    except Exception as e:report_error(out,e,stage)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--source",type=Path,required=True);p.add_argument("--out",type=Path,required=True);a=p.parse_args();run(a.source,a.out)
