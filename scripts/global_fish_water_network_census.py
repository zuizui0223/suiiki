"""Acquire original regional HydroRIVERS v1.0 products and assign reaches by midpoint.
HydroRIVERS: Lehner & Grill (2013), doi:10.1002/hyp.9740.
Boundary-crossing reaches follow midpoint assignment; this may truncate graph paths.
"""
import argparse,hashlib,json,zipfile,time
from pathlib import Path
import geopandas as gpd,numpy as np,pandas as pd,requests,shapely
p=argparse.ArgumentParser();p.add_argument("--region",choices=["af","ar","as","au","eu","gr","na","sa","si"],required=True);args=p.parse_args()
code=args.region
o=Path("river_parts");o.mkdir(exist_ok=True);d=o/"reach";d.mkdir(exist_ok=True)
q=pd.read_csv("gsw_all/basin_water_occurrence.csv");q=q[q.status.eq("QUALIFIED")]
assert len(q)==3103
bid={v:i for i,v in enumerate(sorted(q.basin.unique()))}
f=Path("raw_fish/figshare/5245072/data to Figshare.zip")
with f.open("rb") as h:assert hashlib.file_digest(h,"sha256").hexdigest()=="27a98c143876a446136c7dbeb9d091981ad5b9ad14de16bcf350746c3e47ffba"
with zipfile.ZipFile(f) as z:z.extractall("fish_original")
b=gpd.read_file("fish_original/Basin042017_3119.shp").rename(columns={"BasinName":"basin"})
assert len(b)==3119 and b.basin.is_unique and b.crs.to_epsg()==4326
b=b[b.basin.isin(bid)][["basin","geometry"]].copy()
assert len(b)==3103
url=f"https://data.hydrosheds.org/file/HydroRIVERS/HydroRIVERS_v10_{code}_shp.zip"
raw=Path("hydrorivers.zip")
for attempt in range(3):
    try:
        with requests.get(url,stream=True,timeout=(45,120)) as r:
            r.raise_for_status();h=hashlib.sha256();n=0
            with raw.open("wb") as f:
                for chunk in r.iter_content(1<<20):
                    n+=len(chunk);assert n<600_000_000
                    h.update(chunk);f.write(chunk)
        break
    except (requests.ConnectionError,requests.Timeout,requests.HTTPError):
        if attempt==2:raise
        time.sleep(10*(attempt+1))
with zipfile.ZipFile(raw) as z:z.extractall("hydrorivers")
paths=list(Path("hydrorivers").rglob("*.shp"));assert len(paths)==1,paths
cols=["HYRIV_ID","NEXT_DOWN","LENGTH_KM"]
r=gpd.read_file(paths[0],columns=cols,engine="pyogrio")
assert r.crs.to_epsg()==4326 and len(r)>0
assert r.HYRIV_ID.is_unique and r[cols].notna().all().all() and r.LENGTH_KM.ge(0).all()
assert r.geometry.notna().all() and not r.geometry.is_empty.any()
pts=gpd.GeoDataFrame({"rid":np.arange(len(r),dtype=np.int64)},geometry=shapely.line_interpolate_point(r.geometry.to_numpy(),.5,normalized=True),crs=r.crs)
j=gpd.sjoin(pts,b,how="inner",predicate="within")[["rid","basin"]]
assert not j.duplicated(["rid","basin"]).any()
for basin,g in j.groupby("basin"):
    v=r.iloc[g.rid.to_numpy()].copy()
    v.to_parquet(d/f"{bid[basin]}_{code}.parquet",index=False)
summary={"region":code,"source":url,"sha256":h.hexdigest(),"bytes":n,"source_reaches":len(r),"matched_unique_reaches":int(j.rid.nunique()),"matched_reach_basin_pairs":len(j),"multi_assigned_reaches":int((j.groupby("rid").size()>1).sum()),"basins":int(j.basin.nunique()),"source_length_km":float(r.LENGTH_KM.sum()),"matched_length_km":float(r.iloc[j.rid.unique()].LENGTH_KM.sum())}
(o/"source.json").write_text(json.dumps(summary,indent=2,allow_nan=False)+"\n")
print("HYDRORIVERS_REGION "+json.dumps(summary,allow_nan=False),flush=True)
