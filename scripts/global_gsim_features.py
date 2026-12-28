"""Compute observation-only temporal flow features, no fish records opened."""
import csv,hashlib,io,json,re,zipfile
from pathlib import Path
import numpy as np,pandas as pd
o=Path("hydro");o.mkdir(exist_ok=True)
source=Path("global_sources")
sha={"GSIM_metadata.zip":"4cc63ea0af01586cd8be8adf2992402eaf474cb1d44763b68d11895c5bb723d6","GSIM_indices.zip":"227e48e25cac415146b0d53c6ad8fea799c769f20390c8dcd082b46791f3c06b"}
for name,h in sha.items():
    with (source/name).open("rb") as f:assert hashlib.file_digest(f,"sha256").hexdigest()==h
def norm(s):return re.sub("[^a-z0-9]","",s.lower())
def split(s):
    s=s.strip().lstrip("#").strip()
    if "," in s:return [x.strip().strip('"') for x in next(csv.reader([s]))]
    return [x.strip('"') for x in s.split()]
def read_mon(z,path):
    lines=z.read(path).decode("utf-8-sig",errors="strict").splitlines()
    header=None
    for i,line in enumerate(lines):
        k=[norm(x) for x in split(line)]
        if "date" in k and "mean" in k:
            header=i;break
    if header is None:raise ValueError("no date/MEAN header "+repr(lines[:15]))
    cols=[norm(x) for x in split(lines[header])]
    assert len(cols)==len(set(cols)),cols
    # Quality columns must explicitly identify counts; no positional guesses.
    nkeys=[k for k in cols if k in ("navailable","nvalid","nobs","nobserved","nvalues")]
    mkeys=[k for k in cols if k in ("nmissing","nmiss","nmissingdays")]
    if len(nkeys)!=1 or len(mkeys)!=1:raise ValueError("unknown count columns "+str(cols))
    rows=[split(x) for x in lines[header+1:] if x.strip() and not x.lstrip().startswith("#")]
    if any(len(r)!=len(cols) for r in rows):raise ValueError("inconsistent row length "+str(cols))
    d=pd.DataFrame(rows,columns=cols)
    dates=pd.to_datetime(d.date,format="%Y-%m-%d",errors="raise")
    ix=pd.PeriodIndex(dates,freq="M")
    assert ix.is_unique
    q=pd.to_numeric(d["mean"],errors="coerce").to_numpy(float);a=pd.to_numeric(d[nkeys[0]],errors="coerce").to_numpy(float);m=pd.to_numeric(d[mkeys[0]],errors="coerce").to_numpy(float)
    valid=np.isfinite(q)&(q>=0)&(a>=.9*ix.days_in_month)&(a+m==ix.days_in_month)
    return pd.Series(np.where(valid,q,np.nan),index=ix).reindex(pd.period_range("1981-01","2010-12",freq="M"))
def features(s):
    n=int(s.notna().sum());by=s.groupby(s.index.month);ct=by.count()
    if n<240 or ct.min()<20:return {"status":"INSUFFICIENT_MONTHS","months":n,"minimum_calendar_month_count":int(ct.min())}
    clim=by.mean();mu=float(s.mean())
    if not np.isfinite(mu) or mu<=0:return {"status":"NONPOSITIVE_MEAN","months":n}
    q20=by.quantile(.2)
    low=pd.Series(np.where(s.notna(),s.le(s.index.month.map(q20)).astype(float),np.nan),index=s.index)
    freq=low.groupby(low.index.month).mean()
    x=low.to_numpy();ok=np.isfinite(x[:-1])&np.isfinite(x[1:])
    if ok.sum()<180 or low.nunique()<2:return {"status":"INSUFFICIENT_TRANSITIONS","months":n}
    p=low.index.month.map(freq).to_numpy(float);obs=float(np.mean((x[:-1]*x[1:])[ok]));expected=float(np.mean((p[:-1]*p[1:])[ok]))
    tmp=s.groupby(s.index.year);annual=tmp.mean()[tmp.count().eq(12)]
    if len(annual)<15:return {"status":"INSUFFICIENT_COMPLETE_YEARS","months":n,"complete_years":len(annual)}
    anom=s-s.index.month.map(clim)
    return {"status":"QUALIFIED","months":n,"adjacent_pairs":int(ok.sum()),"complete_years":len(annual),"mean_flow":mu,"seasonal_cv":float(clim.std(ddof=0)/clim.mean()),"anomaly_cv":float(anom.std(ddof=0)/mu),"annual_cv":float(annual.std(ddof=0)/annual.mean()),"low_month_fraction":float(low.mean()),"low_low_observed":obs,"low_low_seasonal_null":expected,"low_persistence_excess":obs-expected,"zero_month_fraction":float(s.dropna().eq(0).mean())}
with zipfile.ZipFile(source/"GSIM_metadata.zip") as z:
    c=pd.read_csv(z.open("GSIM_metadata/GSIM_catalog/GSIM_catchment_characteristics.csv"))
    suspect=pd.read_csv(z.open("GSIM_metadata/GSIM_catalog/GSIM_suspect_coordinates_stations.csv"))
    print("GSIM_SUSPECT_COLUMNS",list(suspect.columns),flush=True)
    assert "gsim.no" in suspect.columns
    suspect=set(suspect["gsim.no"].astype(str).str.upper())
    assert c["gsim.no"].is_unique
    meta=c.set_index("gsim.no")
with zipfile.ZipFile(source/"GSIM_indices.zip") as z:
    # Read the publisher CSV with explicit row-width validation; quarantine, never shift columns.
    with z.open("GSIM_indices/HOMOGENEITY/monthly_homogeneity.csv") as fh:
        reader=csv.reader(io.TextIOWrapper(fh,encoding="utf-8-sig"))
        header=next(reader); valid=[];bad=[]
        assert "gsim.no" in header and len(set(header))==len(header)
        for row in reader:
            if len(row)!=len(header):
                bad.append({"line":reader.line_num,"width":len(row),"expected":len(header),"row":row})
            else:valid.append(row)
        (o/"homogeneity_malformed_rows.json").write_text(json.dumps(bad,indent=2))
        print("GSIM_HOMOGENEITY_AUDIT",json.dumps({"valid":len(valid),"malformed":len(bad),"header":header,"first_bad":bad[:2]}),flush=True)
        h=pd.DataFrame(valid,columns=header)
        h=h.replace({"NA":np.nan,"":np.nan})
    assert h["gsim.no"].is_unique
    h=h.set_index("gsim.no")
    paths=[p for p in z.namelist() if p.endswith(".mon")]
    assert len(paths)==30959
    print("GSIM_MON_SAMPLE "+z.read(paths[0]).decode("utf-8-sig",errors="replace")[:1800],flush=True)
    print("GSIM_METADATA_SAMPLE "+json.dumps({"rows":len(meta),"quality":meta.quality.value_counts(dropna=False).astype(int).to_dict(),"suspect":len(suspect)}),flush=True)
    # Fail fast on unknown file schema using first member, even if outside window.
    read_mon(z,paths[0])
    rows=[];errors=[]
    for i,path in enumerate(paths):
        sid=Path(path).stem;info={"station":sid}
        try:
            if sid not in h.index or sid not in meta.index or sid.upper() in suspect:info["status"]="COORDINATE_OR_METADATA_EXCLUDED"
            else:
                v=meta.loc[sid];w=h.loc[sid]
                if v.quality not in ["High","Medium"] or not (np.isfinite(v["area.est"]) and v["area.est"]>0 and np.isfinite(v["long.new"]) and np.isfinite(v["lat.new"])):info["status"]="GEOGRAPHY_QUALITY_EXCLUDED"
                else:
                    start=pd.to_datetime(w["first.time.step"],errors="coerce");end=pd.to_datetime(w["last.time.step"],errors="coerce")
                    if pd.isna(start) or pd.isna(end) or end<pd.Timestamp("2000-01-01") or start>pd.Timestamp("1991-01-01"):info["status"]="TEMPORAL_SPAN_EXCLUDED"
                    else:
                        info.update(features(read_mon(z,path)),lon=float(v["long.new"]),lat=float(v["lat.new"]),area_km2=float(v["area.est"]),quality=str(v.quality),country=str(w.country),homogeneous_mean=all(w["MEAN."+k+"test"]=="NS" for k in ["SNH","BHR","PET","VON"]))
        except Exception as e:
            info.update(status="PARSE_ERROR")
            if len(errors)<20:errors.append({"station":sid,"error":repr(e)})
        rows.append(info)
        if i%5000==0:print("GSIM_PROGRESS",i,flush=True)
df=pd.DataFrame(rows);df.to_csv(o/"station_support.csv",index=False)
qual=df[df.status.eq("QUALIFIED")];summary={"stations":len(df),"status_counts":{str(k):int(v) for k,v in df.status.value_counts().items()},"qualified":len(qual),"countries":int(qual.country.nunique()) if len(qual) else 0,"quality_counts":qual.quality.value_counts().astype(int).to_dict() if len(qual) else {},"errors":errors,"scope":"1981–2010 observed monthly mean discharge, conditional calendar-month low persistence; corrected gauge coordinates, not basin-level exposure."}
(o/"summary.json").write_text(json.dumps(summary,indent=2)+"\n");print("GSIM_FEATURES "+json.dumps(summary),flush=True)
