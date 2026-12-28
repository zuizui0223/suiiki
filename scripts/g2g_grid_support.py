"""Response-blind G2G grid support and official gauge-cell checks."""
import json,hashlib
from pathlib import Path
import numpy as np
import pandas as pd
import xarray as xr
from nfpd_age_proxy import fold,SPECIES
out=Path("results");out.mkdir(exist_ok=True)
def verify(p,sha,n):
    assert p.stat().st_size==n
    with p.open("rb") as f:assert hashlib.file_digest(f,"sha256").hexdigest()==sha
rc=json.loads(Path("evidence/g2g_source_preflight_20261228.json").read_text())["result"]
for f in rc["files"]:verify(Path("g2g")/f["file"],f["sha256_observed"],f["bytes"])
raw=json.loads(Path("evidence/nfpd_source_20261226.json").read_text())
for j in raw["jobs"]:
    if j["receipt"]["kind"]=="counts":
        for f in j["receipt"]["files"]:verify(Path("source/counts")/f["file"],f["sha256_observed"],f["bytes"])
nr=json.loads(Path("evidence/nrfa_station_source_20261227.json").read_text())["result"]
verify(Path("nrfa/station_info.json"),nr["sha256"],nr["bytes"])
area=xr.open_dataset("g2g/G2G_Catchment_Area_Grid_1km.nc")
coast=xr.open_dataset("g2g/G2G_Coastal_Cell_Grid_1km.nc")
dr=xr.open_dataset("g2g/G2G_Drainage_Direction_Grid_1km.nc")
for ds in [coast,dr]:
    assert np.array_equal(area.x,ds.x) and np.array_equal(area.y,ds.y)
    assert np.array_equal(area.x_bnds,ds.x_bnds) and np.array_equal(area.y_bnds,ds.y_bnds)
assert area.crsOSGB.attrs["EPSG_code"]=="EPSG:27700"
a=area.catchment_area.values;c=coast.coastal_outflow_locations.values;d=dr["outflow drainage_directions"].values
def index_axis(v,coords,bounds):
    cc=np.asarray(coords);bb=np.sort(np.asarray(bounds),axis=1);o=np.argsort(cc);lo=bb[o,0];hi=bb[o,1]
    assert np.all(hi-lo==1000) and np.all(lo[1:]==hi[:-1]) and np.all(cc[o]==lo+500)
    j=np.searchsorted(lo,np.asarray(v),side="right")-1
    safe=np.clip(j,0,len(lo)-1);good=np.isfinite(v)&(j>=0)&(j<len(lo))&(np.asarray(v)<hi[safe])
    return np.where(good,o[safe],-1)
def map_grid(e,n):
    x=index_axis(e,area.x,area.x_bnds);y=index_axis(n,area.y,area.y_bnds)
    valid=(x>=0)&(y>=0);ix=np.maximum(x,0);iy=np.maximum(y,0)
    av=np.where(valid,a[iy,ix],np.nan);cv=np.where(valid,c[iy,ix],np.nan);dv=np.where(valid,d[iy,ix],np.nan)
    return pd.DataFrame({"xi":x,"yi":y,"cell_e":np.where(valid,area.x.values[ix],np.nan),"cell_n":np.where(valid,area.y.values[iy],np.nan),"area_km2":av,"coast":cv,"direction":dv})
def cell_valid(z):
    return z.area_km2.ge(1)&np.isfinite(z.area_km2)&z.direction.isin([1,2,4,8,16,32,64,128])
q=pd.read_csv("support/qualified_survey_frame.csv");assert len(q)==92242
r=pd.read_csv(next(Path("source/counts").glob("FW_*.zip")),usecols=["SURVEY_ID","SITE_ID","SURVEY_RANKED_EASTING","SURVEY_RANKED_NORTHING"],low_memory=False).drop_duplicates()
keys=["SURVEY_ID","SITE_ID"];r=r[~r.duplicated(keys,keep=False)]
q=q.merge(r,on=keys,how="left",validate="many_to_one")
q=q.join(map_grid(pd.to_numeric(q.SURVEY_RANKED_EASTING,errors="coerce").to_numpy(),pd.to_numeric(q.SURVEY_RANKED_NORTHING,errors="coerce").to_numpy()))
q["valid_grid"]=cell_valid(q);q["noncoastal"]=q.coast.eq(0)
q["cell"]=q.yi.astype(str)+":"+q.xi.astype(str)
q=q.sort_values(["LATIN_NAME","SITE_ID","year"]);g=q.groupby(["LATIN_NAME","SITE_ID"],sort=False)
stable=q.triple.eq(True)&q.cell.eq(g.cell.shift(1))&q.cell.eq(g.cell.shift(2))&q.year.eq(g.year.shift(1)+1)&q.year.eq(g.year.shift(2)+2)
thresholds=json.loads(Path("size/thresholds.json").read_text())
good={(r["species"],r["month"]) for r in thresholds if r["status"]=="QUALIFIED"}
frozen=q.SITE_ID.map(fold).ge(6)&q.LATIN_NAME.isin(SPECIES)&pd.Series([(s,m) in good for s,m in zip(q.LATIN_NAME,q.month)],index=q.index)
policies={}
for end in [2014,2021]:
    for minimum in [1,10,50,100]:
        name=f"noncoastal_area{minimum}_through{end}"
        flag=q.valid_grid&q.noncoastal&q.area_km2.ge(minimum)&q.year.le(end)
        q[name]=flag;g=q.groupby(["LATIN_NAME","SITE_ID"],sort=False)
        t=q[stable&flag&g[name].shift(1).eq(True)&g[name].shift(2).eq(True)]
        z=t[frozen.loc[t.index]]
        def summarize(v):
            rec=[]
            for sp,w in v.groupby("LATIN_NAME"):
                rec.append({"species":sp,"triplets":len(w),"sites":int(w.SITE_ID.nunique()),"years":int(w.year.nunique()),"cells":int(w.cell.nunique())})
            return sorted(rec,key=lambda w:-w["triplets"])
        s=summarize(t);s2=summarize(z)
        policies[name]={"visits":int(flag.sum()),"triplets":len(t),"sites":int(t.SITE_ID.nunique()),"cells":int(t.cell.nunique()),"species":s,"frozen_size_upper_bound":len(z),"frozen_size_species":s2,"frozen_species_meeting_floor":sum(w["triplets"]>=40 and w["sites"]>=6 and w["years"]>=10 for w in s2)}
# Publisher's exact gauge cell mapping, not arbitrary coordinate-nearest.
gc=pd.read_csv("g2g/G2G_626_NRFA_Station_ID_Grid.csv");assert len(gc)==626 and gc.NRFA_Gauging_Station_ID.is_unique
z=gc.join(map_grid(gc.iloc[:,1].to_numpy(),gc.iloc[:,2].to_numpy()))
assert z.cell_e.eq(gc.iloc[:,1]).all() and z.cell_n.eq(gc.iloc[:,2]).all()
inv=json.loads(Path("nrfa/station_info.json").read_text())["data"]
rows=[]
for s in inv:
    gdf=[v for v in (s.get("data-summary") or {}).get("data-types",[]) if v.get("data-type")=="gdf" and v.get("period")=="P1D" and v.get("units")=="m3/s"]
    if len(gdf)==1:rows.append({"NRFA_Gauging_Station_ID":s["id"],"nrfa_area":s.get("catchment-area"),"start":gdf[0].get("first"),"end":gdf[0].get("last")})
z=z.merge(pd.DataFrame(rows),on="NRFA_Gauging_Station_ID",how="left",validate="one_to_one")
z["area_ratio"]=z.area_km2/pd.to_numeric(z.nrfa_area,errors="coerce")
z["candidate"]=cell_valid(z)&z.coast.eq(0)&z.area_ratio.between(.8,1.25)&pd.to_datetime(z.start,errors="coerce").le(pd.Timestamp("2001-01-01"))&pd.to_datetime(z.end,errors="coerce").ge(pd.Timestamp("2014-12-31"))
# Fixed hash selected up to 6 per area stratum, not using daily flow outcomes.
z["area_stratum"]=pd.cut(z.area_km2,[0,50,200,1000,np.inf],right=False)
z["hash"]=z.NRFA_Gauging_Station_ID.map(lambda v:hashlib.sha256(("g2g-gauge-audit-v1:"+str(v)).encode()).hexdigest())
z["chosen"]=False
selected=z[z.candidate].sort_values("hash").groupby("area_stratum",observed=True).head(6)
z.loc[selected.index,"chosen"]=True
z.to_csv(out/"gauge_grid.csv",index=False)
q[["LATIN_NAME","SITE_ID","SURVEY_ID","year","month","xi","yi","cell_e","cell_n","area_km2","coast","direction","valid_grid","noncoastal"]+list(policies)].to_csv(out/"fish_grid.csv",index=False)
res={"frame_rows":len(q),"grid_dims":[len(area.y),len(area.x)],"grid_coast_values":{str(k):int(v) for k,v in pd.Series(c.ravel()).value_counts(dropna=False).items()},"fish_valid_grid":int(q.valid_grid.sum()),"noncoastal_valid_grid":int((q.valid_grid&q.noncoastal).sum()),"official_gauge_cells":len(z),"valid_gauge_grid":int(cell_valid(z).sum()),"gauge_candidates":int(z.candidate.sum()),"selected_gauge_ids":selected.NRFA_Gauging_Station_ID.tolist(),"policies":policies,"scope":"Containing grid cell only, not verified local reach or discharge. Area thresholds are sensitivity support diagnostics; actual model daily series and measured gauges not opened; age not inferred."}
(out/"summary.json").write_text(json.dumps(res,indent=2)+"\n")
print("G2G_GRID "+json.dumps(res),flush=True)
