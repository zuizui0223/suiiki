"""Join federal observed fish communities to modeled daily river flow by exact COMID.
First outcome-blind coverage and hydrograph pilot. No satellite-coordinate snapping.
"""
import argparse,csv,hashlib,io,json,math,re
from collections import Counter,defaultdict
from pathlib import Path
import numpy as np
import pandas as pd
import requests
import xarray as xr
import gcsfs

ARTICLE=24938607
ZARR="gs://nmfs_odp_nwfsc/CB/nwm_daily_means/wr1718/streamflow/zarr"
META="https://storage.googleapis.com/nmfs_odp_nwfsc/CB/nwm_daily_means/wr1718/streamflow/zarr/.zmetadata"
SALT="suiiki-federal-fish-flow-pilot-20261204"
N_REACHES=12
HISTORY=90
REFERENCE=365
REQ=("Agency","SampleID","ProjectLabel","SiteNumber","StudyReachName","CollectionDate","COMID",
     "SampleTypeCode","SampleMethod","MethodEffort","MethodEffort_units","FishCollection")
NAME=re.compile(r"^[A-Z][a-zA-Z-]+\.[a-z][a-z-]+$")
def write(p,x):p.write_text(json.dumps(x,indent=2,allow_nan=False)+"\n")
def fetch(s,u,timeout=120):
    r=s.get(u,timeout=(20,timeout));r.raise_for_status();return r
def obtain_fish(out):
    s=requests.Session()
    m=fetch(s,f"https://api.figshare.com/v2/articles/{ARTICLE}/versions/1").json()
    if m.get("version")!=1 or m.get("id")!=ARTICLE:raise ValueError("Fixed Figshare version not identified")
    files=m.get("files",[])
    print("FEDERAL_FIGSHARE_FILES "+json.dumps([{"id":f["id"],"name":f["name"],"size":f.get("size"),"md5":f.get("computed_md5")} for f in files]),flush=True)
    matches=[f for f in files if f["name"].lower().endswith(".csv") and "fish" in f["name"].lower() and not any(x in f["name"].lower() for x in ("invert","metadata","meta_data","metadata","trait","taxonomy","dictionary","nlcd"))]
    if len(matches)!=1:raise ValueError("Fish assemblage CSV not uniquely identified; review published files")
    f=matches[0]
    p=out/"fish.csv";url=f"https://api.figshare.com/v2/file/download/{f['id']}"
    with s.get(url,timeout=(20,180),stream=True) as r:
        r.raise_for_status();md=hashlib.md5();sha=hashlib.sha256();n=0
        with p.open("wb") as fp:
            for b in r.iter_content(1<<20):
                if b:fp.write(b);md.update(b);sha.update(b);n+=len(b)
    if f.get("size") is not None and n!=f["size"]:raise ValueError("Fish byte count mismatch")
    expected=f.get("computed_md5") or f.get("supplied_md5")
    if not expected or md.hexdigest()!=expected:raise ValueError("Published fish MD5 not verified")
    df=pd.read_csv(p,dtype={k:"string" for k in REQ if k not in ("COMID","MethodEffort")},low_memory=False)
    print("FEDERAL_FISH_SCHEMA "+json.dumps({"file":f["name"],"rows":len(df),"columns":list(df.columns[:75]),"last_columns":list(df.columns[-15:])}),flush=True)
    receipt={"doi":m.get("doi"),"version":1,"file_id":f["id"],"name":f["name"],"md5":md.hexdigest(),"sha256":sha.hexdigest(),"bytes":n}
    return df,receipt

def open_flow():
    s=requests.Session();r=fetch(s,META)
    md=hashlib.sha256(r.content).hexdigest()
    # Public read-only cloud store. The NOAA product is daily modeled flow,
    # not an observational gauge and not the same as actual inundation.
    fs=gcsfs.GCSFileSystem(token="anon")
    ds=xr.open_zarr(fs.get_mapper(ZARR),consolidated=True,chunks=None)
    if "streamflow" not in ds or "feature_id" not in ds.coords or "time" not in ds.coords:raise ValueError("Unexpected NOAA schema")
    a=ds["streamflow"]
    if set(a.dims)!={"time","feature_id"}:raise ValueError("Unexpected flow dimensions")
    unit=str(a.attrs.get("units",""))
    print("FEDERAL_FLOW_SCHEMA "+json.dumps({"dims":dict(ds.sizes),"streamflow_dims":list(a.dims),"attrs":{k:str(v) for k,v in a.attrs.items()},"chunks":a.encoding.get("chunks"),"metadata_sha256":md},allow_nan=False),flush=True)
    ids=np.asarray(ds.feature_id.values)
    if not np.issubdtype(ids.dtype,np.integer) or len(np.unique(ids))!=len(ids):raise ValueError("NOAA feature IDs not unique integer COMIDs")
    t=pd.DatetimeIndex(ds.time.values)
    if len(t)<1000 or t.has_duplicates or not np.all(np.diff(t.values)==np.timedelta64(1,"D")):raise ValueError("NOAA daily calendar mismatch")
    return ds,set(map(int,ids)),{"zarr":ZARR,"metadata_sha256":md,"features":len(ids),"dates":len(t),"range":[str(t.min().date()),str(t.max().date())],"units":unit,"chunks":a.encoding.get("chunks")}

def pairs(df,ids):
    missing=set(REQ)-set(df.columns)
    if missing:raise ValueError("Missing documented fish fields: "+str(missing))
    # Species-name columns follow documented Genus.species convention.
    # Never silently use metadata or morphospecies as a species.
    taxa=[c for c in df.columns if NAME.fullmatch(c)]
    if len(taxa)<200:raise ValueError("Species matrix not recognized")
    a=df[taxa].apply(pd.to_numeric,errors="coerce")
    bad=a.isna().any(axis=1)|(a<0).any(axis=1)
    com=pd.to_numeric(df.COMID,errors="coerce");eff=pd.to_numeric(df.MethodEffort,errors="coerce")
    dates=pd.to_datetime(df.CollectionDate,format="%Y-%m-%d",errors="coerce")
    print("FEDERAL_FISH_FIELD_COUNTS "+json.dumps({"fish_collection":df.FishCollection.value_counts(dropna=False).to_dict().__str__(),"sample_method":df.SampleMethod.value_counts(dropna=False).to_dict().__str__(),"species_cols":len(taxa)},allow_nan=False),flush=True)
    good=~bad&com.notna()&com.mod(1).eq(0)&dates.notna()&eff.gt(0)&df.SampleMethod.eq("Shocking")
    good &= df[list(REQ)].notna().all(axis=1)
    good &= df.FishCollection.isin(["Fish Collected","No Fish Collected"])
    valid=df.loc[good].copy()
    valid["comid_int"]=com[good].astype("int64");valid["date"]=dates[good];valid["eff"]=eff[good]
    valid["src_idx"]=np.flatnonzero(good.to_numpy(dtype=bool))
    region=valid[valid.comid_int.isin(ids)].copy()
    if region.SampleID.duplicated().any():raise ValueError("Duplicate fish SampleID in regional panel")
    group=("Agency","ProjectLabel","SiteNumber","StudyReachName","comid_int","SampleTypeCode","MethodEffort_units")
    out=[];ex=Counter()
    for key,g in region.groupby(list(group),sort=True):
        # Duplicate survey dates are not independent replicate events.
        g=g[~g.date.duplicated(keep=False)].sort_values("date")
        rr=list(g.itertuples(index=False))
        for x,y in zip(rr,rr[1:]):
            lag=(y.date-x.date).days
            if not 180<=lag<=1827:ex["lag_outside_180_1827"]+=1;continue
            # Same seasonal sampling window, with circular calendar distance.
            season=abs(x.date.dayofyear-y.date.dayofyear);season=min(season,366-season)
            if season>30:ex["different_season"]+=1;continue
            if max(x.eff,y.eff)/min(x.eff,y.eff)>2:ex["effort_ratio_over_2"]+=1;continue
            i,j=int(x.src_idx),int(y.src_idx)
            aa=a.iloc[i].to_numpy()>0;bb=a.iloc[j].to_numpy()>0
            # Explicit sampled zero assemblages are valid. For both empty
            # Jaccard undefined; keep and report, do not manufacture turnover.
            union=int((aa|bb).sum());inter=int((aa&bb).sum())
            out.append({"agency":str(x.Agency),"project":str(x.ProjectLabel),"site":str(x.SiteNumber),
                        "reach_name":str(x.StudyReachName),"comid":int(x.comid_int),
                        "sample0":str(x.SampleID),"sample1":str(y.SampleID),
                        "date0":str(x.date.date()),"date1":str(y.date.date()),
                        "effort0":float(x.eff),"effort1":float(y.eff),"lag_days":lag,
                        "richness0":int(aa.sum()),"richness1":int(bb.sum()),
                        "gained":int((~aa&bb).sum()),"lost":int((aa&~bb).sum()),
                        "jaccard_turnover":1-inter/union if union else None})
    receipt={"source_rows":len(df),"species_columns":len(taxa),"eligible_fish_rows":len(valid),
             "exact_regional_comid_events":len(region),"exact_regional_comids":int(region.comid_int.nunique()),
             "same_site_reach_project_method_candidate_intervals":len(out),"candidate_comids":len({r["comid"] for r in out}),
             "candidate_sites":len({(r["agency"],r["site"]) for r in out}),"exclusions":dict(ex),
             "by_agency":dict(Counter(r["agency"] for r in out)),
             "zero_union_intervals":sum(r["jaccard_turnover"] is None for r in out)}
    print("FEDERAL_FISH_FRAME "+json.dumps(receipt,allow_nan=False),flush=True)
    return out,receipt

def rank(r):
    # No fish response or flow feature in selection.
    s="|".join(str(r[k]) for k in ("agency","project","site","reach_name","comid","date0","date1","sample0","sample1"))
    return hashlib.sha256((SALT+"|"+s).encode()).hexdigest()
def longest(x):
    best=run=0
    for z in x:
        run=run+1 if z else 0;best=max(best,run)
    return best
def features(q):
    q=np.asarray(q,float)
    if q.shape!=(HISTORY+REFERENCE,) or not np.isfinite(q).all() or (q<0).any():raise ValueError("Incomplete/nonphysical discharge window")
    ref=q[:REFERENCE];hist=q[REFERENCE:]
    threshold=float(np.quantile(ref,.2));low=hist<=threshold
    # Reverse preceding 90 days with current day (last day before
    # sampling) fixed; the same flow values and low-day count are retained.
    alt=np.r_[hist[:-1][::-1],hist[-1:]];alow=alt<=threshold
    assert sorted(hist)==sorted(alt) and low.sum()==alow.sum() and hist[-1]==alt[-1]
    last=np.flatnonzero(low)
    return {"reference_q20_m3s":threshold,"prior_day_flow":float(hist[-1]),
            "mean_flow":float(hist.mean()),"flow_quantiles":[float(x) for x in np.quantile(hist,[.1,.25,.5,.75,.9])],
            "low_days":int(low.sum()),"max_low_run":longest(low),
            "days_since_low":int(len(low)-1-last[-1]) if len(last) else len(low),
            "last30_low_days":int(low[-30:].sum()),
            "reversed_max_low_run":longest(alow),
            "reversed_days_since_low":int(len(alow)-1-np.flatnonzero(alow)[-1]) if alow.any() else len(alow),
            "reversed_last30_low_days":int(alow[-30:].sum())}
def probe(ds,row):
    a=ds.streamflow
    ans={}
    # Avoid a giant accidental cloud read: inspect chunk sizes first.
    ch=a.encoding.get("chunks")
    if not ch:raise ValueError("No declared flow chunks")
    shape=dict(zip(a.dims,ch));bytes_per_chunk=int(np.prod(ch))*np.dtype(a.dtype).itemsize
    estimate=math.ceil((REFERENCE+HISTORY-1)/shape["time"])+1
    if estimate*bytes_per_chunk>512*1024*1024:raise ValueError("Estimated uncompressed query >512 MiB; plan chunk-aware extraction")
    for k in ("date0","date1"):
        d=pd.Timestamp(row[k]);end=d-pd.Timedelta(days=1);start=d-pd.Timedelta(days=REFERENCE+HISTORY)
        q=a.sel(feature_id=row["comid"],time=slice(start,end))
        expected=pd.date_range(start,end,freq="D")
        if not pd.DatetimeIndex(q.time.values).equals(expected):raise ValueError("Antecedent daily window dates mismatch")
        v=np.asarray(q.values,dtype=float)
        ans[k]=features(v)
        ans[k]["window_sha256"]=hashlib.sha256(v.astype("<f8").tobytes()).hexdigest()
    return ans
def run(out):
    out.mkdir(parents=True,exist_ok=True)
    df,fish=obtain_fish(out)
    ds,ids,flow=open_flow()
    try:
        rr,frame=pairs(df,ids)
        selected=[];seen=set()
        for r in sorted(rr,key=rank):
            if r["comid"] not in seen:
                seen.add(r["comid"]);selected.append(r)
            if len(selected)>=N_REACHES:break
        if not selected:raise ValueError("No repeated exact regional COMID pairs")
        write(out/"candidate_frame.json",rr)
        cases=[]
        for r in selected:
            try:
                z=probe(ds,r);cases.append({"status":"ok","case":r,"flow":z})
            except Exception as e:
                cases.append({"status":"error","case":r,"reason":str(e)})
        ok=[z for z in cases if z["status"]=="ok"]
        receipt={"fish_source":fish,"flow_source":flow,"frame":frame,
                 "pilot_selected":len(selected),"pilot_success":len(ok),
                 "pilot_failures":[z["reason"] for z in cases if z["status"]!="ok"],
                 "unique_reaches":len({z["case"]["comid"] for z in ok}),
                 "windows_with_different_recency":sum(x["days_since_low"]!=x["reversed_days_since_low"] for z in ok for x in z["flow"].values()),
                 "windows_with_different_last30":sum(x["last30_low_days"]!=x["reversed_last30_low_days"] for z in ok for x in z["flow"].values()),
                 "scope":"real sampled fish communities joined to modeled daily hydrographs; outcome-blind pilot, no ecological regression or causal effect"}
        write(out/"pilot_cases.json",cases);write(out/"federal_flow_summary.json",receipt)
        print("FEDERAL_FLOW_SUMMARY "+json.dumps(receipt,allow_nan=False),flush=True)
        if not ok:raise RuntimeError("No successful hydrograph joins")
    finally:ds.close()
def tests():
    q=np.r_[np.arange(365,dtype=float),np.arange(90,dtype=float)]
    a=features(q)
    assert a["low_days"]==73 and a["prior_day_flow"]==89
    assert a["max_low_run"]==73 and a["days_since_low"]==17
    assert a["reversed_days_since_low"]!=a["days_since_low"]
    assert longest([False,True,True,False,True])==2
    print("Hydrograph inventory, chronology and endpoint tests passed",flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path);p.add_argument("--self-test",action="store_true");a=p.parse_args()
    if a.self_test:tests()
    else:run(a.out)
