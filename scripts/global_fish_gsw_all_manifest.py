"""Open the complete fish-basin geographic frame, without testing outcomes."""
import hashlib,json,re,zipfile
from pathlib import Path
import geopandas as gpd,pandas as pd,numpy as np
from shapely.geometry import box
from shapely.ops import unary_union
o=Path("gsw_all_manifest");o.mkdir(exist_ok=True)
f=Path("raw_fish/figshare/5245072/data to Figshare.zip")
with f.open("rb") as h:assert hashlib.file_digest(h,"sha256").hexdigest()=="27a98c143876a446136c7dbeb9d091981ad5b9ad14de16bcf350746c3e47ffba"
with zipfile.ZipFile(f) as z:z.extractall("fish_original")
b=gpd.read_file("fish_original/Basin042017_3119.shp").rename(columns={"BasinName":"basin","Ecoregion":"region","Med_Longit":"basin_lon","Med_Latit":"basin_lat"})
assert len(b)==3119 and b.basin.is_unique and b.crs.to_epsg()==4326
native=pd.read_csv("fish_panel/native_basin_trait_coverage.csv",usecols=["basin","native_species"])
assert native.basin.is_unique
prior=pd.read_csv("preflight/surface_water/basin_tile_manifest.csv")
assert prior.basin.nunique()==331
old=pd.read_csv("gsw_global/tile_basin_parts.csv")
old=old[old.status.eq("OK")].copy()
assert len(old)==591 and not old.duplicated(["basin","key"]).any()
keys=Path("preflight/surface_water/occurrence_keys.txt").read_text().splitlines()
assert len(set(keys))==504
tiles={}
for k in keys:
    m=re.search(r"occurrence_(\d+)([EW])_(\d+)([NS])_v1_5_2024\.tif$",k)
    assert m,k
    x=int(m[1])*(-1 if m[2]=="W" else 1);y=int(m[3])*(-1 if m[4]=="S" else 1)
    assert (x,y) not in tiles;tiles[x,y]=k
frame=b[["basin","region","basin_lon","basin_lat"]].copy()
frame["prior_gauge_frame"]=frame.basin.isin(prior.basin)
frame["has_native_records"]=frame.basin.isin(native.basin)
valid=b.is_valid&~b.is_empty&((b.bounds.maxx-b.bounds.minx)<180)
frame["geometry_valid"]=valid
frame["area_km2"]=np.nan
frame.loc[valid,"area_km2"]=b[valid].to_crs("EPSG:6933").area/1e6
g=b[valid&frame.has_native_records].copy().reset_index(drop=True)
rows=[];indx=g.sindex
for (x,y),key in tiles.items():
    gb=box(x,y-10,x+10,y)
    for i in indx.query(gb,predicate="intersects"):
        v=g.iloc[int(i)]
        if v.geometry.intersection(gb).area>0:rows.append({"basin":v.basin,"region":v.region,"lon":x,"lat":y,"key":key})
m=pd.DataFrame(rows).sort_values(["key","basin"])
assert not m.duplicated(["basin","key"]).any()
assert set(zip(prior.basin,prior.key))<=set(zip(m.basin,m.key)),"Prior support changed unexpectedly"
frame["tile_count"]=frame.basin.map(m.groupby("basin").size()).fillna(0).astype(int)
m.to_csv(o/"basin_tile_manifest.csv",index=False)
frame.to_csv(o/"basin_frame.csv",index=False)
new=m.merge(old[["basin","key"]].assign(reused=True),on=["basin","key"],how="left",validate="one_to_one")
new=new[new.reused.isna()].drop(columns="reused")
assert len(new)+len(old)==len(m)
new.to_csv(o/"new_parts_manifest.csv",index=False)
summary={"source_basins":len(b),"native_basins":int(frame.has_native_records.sum()),"valid_native_basins":len(g),"basins_with_tiles":int(m.basin.nunique()),"tiles":int(m.key.nunique()),"pairs":len(m),"reused_parts":len(old),"new_pairs":len(new),"new_tiles":int(new.key.nunique()),"new_basins":int(m.loc[~m.basin.isin(prior.basin),"basin"].nunique()),"scope":"All native-fish basin polygons with valid geographic geometry; exclude antimeridian-spanning polygons rather than silently altering them. Reuse 591 original successful parts, preserve original 331 as development frame."}
(o/"summary.json").write_text(json.dumps(summary,indent=2)+"\n")
print("GSW_ALL_FRAME "+json.dumps(summary),flush=True)
