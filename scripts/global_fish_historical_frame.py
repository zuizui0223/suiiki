"""Freeze same-station same-quarter year pairs before opening satellite observations."""
from pathlib import Path
import zipfile,json
import numpy as np,pandas as pd
from scipy.spatial import cKDTree
from rivfishtime_frame import acquire,readcsv,prepare
o=Path("historical_frame");o.mkdir(exist_ok=True)
files=o/"source";receipt=acquire(files)
with zipfile.ZipFile(files/"RivFishTIME_SurveyTable.csv.zip") as z:
    names=[n for n in z.namelist() if Path(n).name.lower()=="rivfishtime_surveytable.csv"];assert len(names)==1
    a,_=readcsv(z.read(names[0]))
b,_=readcsv((files/"RivFishTIME_TimeseriesTable.csv").read_bytes());md,ev,rc=prepare(a,b)
rows=[]
for (sid,y,q),t1 in sorted(ev.items()):
    if y<2001 or y>2020:continue
    t0=ev.get((sid,y-1,q))
    if t0 is None or t0["unit"]!=t1["unit"]:continue
    a,b=t0["species"],t1["species"];m=md[sid]
    # Complete preceding calendar quarter, before unknown survey date within its quarter.
    end=pd.Period(f"{y}Q{q}",freq="Q").start_time
    months=[(end-pd.DateOffset(months=k)).strftime("%Y_%m") for k in (3,2,1)]
    prev=[(end-pd.DateOffset(months=k)).strftime("%Y_%m") for k in (15,14,13)]
    rows.append({"series":sid,"year":y,"quarter":q,"source":m["SourceID"],"site":m["SiteID"],"region":m["BioRealm"],"basin":m["HydroBasin"],"country":m["Country"],"lat":m["Latitude"],"lon":m["Longitude"],"n0":len(a),"n1":len(b),"gains":len(b-a),"losses":len(a-b),"jaccard":len(a^b)/len(a|b),"before0":";".join(prev),"before1":";".join(months)})
p=pd.DataFrame(rows);assert len(p)>0 and not p.duplicated(["series","year","quarter"]).any()
p.to_csv(o/"survey_pairs.csv",index=False)
pts=p[["series","lat","lon"]].drop_duplicates();assert pts.series.is_unique
def tile(lon,lat):
    x=int(np.floor(lon/10)*10);y=int(np.ceil(lat/10)*10)
    return f"{abs(y)}{'N' if y>=0 else 'S'}_{abs(x)}{'E' if x>=0 else 'W'}"
pts["tile"]=[tile(x,y) for x,y in zip(pts.lon,pts.lat)]
# Match the earlier RiverATLAS observation sample as an ancillary overlap, not a unique river snap.
r=pd.read_csv("monthly_points/points.csv")
def xyz(lon,lat):
    a,b=np.deg2rad(lon),np.deg2rad(lat);return np.column_stack([np.cos(b)*np.cos(a),np.cos(b)*np.sin(a),np.sin(b)])
d,j=cKDTree(xyz(r.lon,r.lat)).query(xyz(pts.lon,pts.lat));pts["nearest_prior_sample_km"]=2*6371.0088*np.arcsin(np.minimum(d/2,1))
pts["prior_basin"]=np.where(pts.nearest_prior_sample_km<=1.5,r.iloc[j].basin.to_numpy(),"");pts["prior_reach_id"]=np.where(pts.nearest_prior_sample_km<=1.5,r.iloc[j].reach_id.to_numpy(),-1)
pts.to_csv(o/"stations.csv",index=False)
requests=[]
for z in p.itertuples(index=False):
    for month in (z.before0+";"+z.before1).split(";"):requests.append((z.series,month))
req=pd.DataFrame(requests,columns=["series","month"]).drop_duplicates().merge(pts,on="series",validate="many_to_one")
req.to_csv(o/"requests.csv",index=False)
summary={"pairs":len(p),"sites":int(p.site.nunique()),"series":len(pts),"tiles":int(pts.tile.nunique()),"site_months":len(req),"tile_months":len(req[["tile","month"]].drop_duplicates()),"near_prior_river_sample":int((pts.prior_reach_id>=0).sum()),"regions":p.region.value_counts().to_dict(),"source":receipt}
(o/"summary.json").write_text(json.dumps(summary,indent=2));print("HISTORICAL_FISH_FRAME "+json.dumps(summary),flush=True)
