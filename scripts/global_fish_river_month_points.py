"""Create sample points on the exact RiverATLAS reaches used by river-agent experiment."""
import json
from pathlib import Path
import geopandas as gpd,numpy as np,pandas as pd,shapely
o=Path("monthly_points");o.mkdir(exist_ok=True)
q=pd.read_csv("gsw_all/basin_water_occurrence.csv");q=q[q.status.eq("QUALIFIED")];assert len(q)==3103
bid={v:i for i,v in enumerate(sorted(q.basin.unique()))}
reaches={}
for f in Path("river_shards").glob("**/reach/*.parquet"):reaches.setdefault(int(f.stem.split("_")[0]),[]).append(f)
m=json.loads(Path("river_agent/landscapes/manifest.json").read_text())
rows=[]
for item in m["landscapes"]:
    basin=item["basin"]
    with np.load(Path("river_agent/landscapes")/item["file"],allow_pickle=False) as z:ids=z["ids"]
    r=gpd.GeoDataFrame(pd.concat([gpd.read_parquet(f) for f in reaches[bid[basin]]],ignore_index=True),geometry="geometry",crs="EPSG:4326").set_index("HYRIV_ID")
    assert r.index.is_unique and set(ids)<=set(r.index)
    geom=r.loc[ids].geometry.to_numpy()
    for k,fraction in enumerate([.25,.5,.75]):
        pt=shapely.line_interpolate_point(geom,fraction,normalized=True);lon=(shapely.get_x(pt)+180)%360-180;lat=shapely.get_y(pt)
        assert np.isfinite(lon).all() and np.isfinite(lat).all()
        X=np.floor(lon/10).astype(int)*10;Y=np.ceil(lat/10).astype(int)*10
        for j in range(len(ids)):
            tile=f"{abs(X[j])}{'W' if X[j]<0 else 'E'}_{abs(Y[j])}{'S' if Y[j]<0 else 'N'}"
            rows.append((basin,j,int(ids[j]),k,float(lon[j]),float(lat[j]),tile))
p=pd.DataFrame(rows,columns=["basin","node","reach_id","point","lon","lat","tile"])
assert len(p)>0 and not p.duplicated(["basin","node","point"]).any()
p.to_csv(o/"points.csv",index=False)
summary={"basins":p.basin.nunique(),"reaches":int(len(p)/3),"points":len(p),"tiles":p.tile.nunique(),"months":36}
(o/"summary.json").write_text(json.dumps(summary,indent=2)+"\n")
print("MONTHLY_RIVER_POINTS "+json.dumps(summary),flush=True)
