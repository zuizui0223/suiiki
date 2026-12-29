"""Combine only basin-complete native GSW occurrence coverage."""
import json
from pathlib import Path
import numpy as np,pandas as pd
o=Path("gsw_all");o.mkdir(exist_ok=True)
m=pd.read_csv("gsw_all_manifest/basin_tile_manifest.csv")
frame=pd.read_csv("gsw_all_manifest/basin_frame.csv")
assert len(frame)==3119 and frame.basin.is_unique and not m.duplicated(["basin","key"]).any()
files=sorted(Path("shards").glob("**/parts.csv"))
assert files,"No shard results"
old=pd.read_csv("gsw_global/tile_basin_parts.csv");old=old[old.status.eq("OK")].copy()
assert len(old)==591
keep=["basin","region","key","basin_area_km2","status","pixel_center_area_km2","masked_area_km2","code255_area_km2","detected_water_km2","low_occurrence_km2","high_occurrence_km2","occurrence_weighted_km2","error"]
p=pd.concat([old.reindex(columns=keep)]+[pd.read_csv(f) for f in files],ignore_index=True)
assert not p.duplicated(["basin","key"]).any()
assert set(zip(p.basin,p.key))<=set(zip(m.basin,m.key))
p=m.merge(p,on=["basin","region","key"],how="left",validate="one_to_one")
p["status"]=p.status.fillna("MISSING_PART")
p.to_csv(o/"tile_basin_parts.csv",index=False)
rows=[]
for (basin,region),g in p.groupby(["basin","region"]):
    r={"basin":basin,"region":region,"expected_parts":len(g),"completed_parts":int(g.status.eq("OK").sum())}
    if not g.status.eq("OK").all():r["status"]="INCOMPLETE_TILE_SUPPORT"
    else:
        area=float(g.basin_area_km2.iloc[0]);assert np.allclose(g.basin_area_km2,area)
        r["area_km2"]=area
        for k in ["pixel_center_area_km2","masked_area_km2","code255_area_km2","detected_water_km2","low_occurrence_km2","high_occurrence_km2","occurrence_weighted_km2"]:r[k]=float(g[k].sum())
        r["area_closure"]=r["pixel_center_area_km2"]/area
        r["valid_area_fraction"]=1-(r["masked_area_km2"]+r["code255_area_km2"])/max(r["pixel_center_area_km2"],1e-12)
        water=r["detected_water_km2"]
        assert np.isclose(water,r["low_occurrence_km2"]+r["high_occurrence_km2"],rtol=1e-8,atol=1e-8)
        r["status"]="QUALIFIED" if .97<=r["area_closure"]<=1.03 and r["valid_area_fraction"]>=.95 and water>0 else "INSUFFICIENT_RASTER_SUPPORT"
        r["low_occurrence_fraction"]=r["low_occurrence_km2"]/water if water>0 else None
        r["water_area_fraction"]=water/area
    rows.append(r)
d=pd.DataFrame(rows).merge(frame[["basin","prior_gauge_frame","geometry_valid","has_native_records","basin_lon","basin_lat"]],on="basin",validate="one_to_one");d.to_csv(o/"basin_water_occurrence.csv",index=False)
q=d[d.status.eq("QUALIFIED")]
summary={"scope":"GSW v1.5 1984–2024 occurrence frequency, not time-specific wetted area; complete basin tile support, 3% area closure tolerance, 95% valid area; no fish outcomes analyzed.","shard_files":len(files),"expected_basins":int(m.basin.nunique()),"expected_tiles":int(m.key.nunique()),"expected_parts":len(m),"qualified_new_basins":int((~q.prior_gauge_frame).sum()),"part_status":p.status.value_counts().astype(int).to_dict(),"basin_status":d.status.value_counts().astype(int).to_dict(),"qualified_regions":q.region.value_counts().astype(int).to_dict(),"qualified":len(q)}
(o/"summary.json").write_text(json.dumps(summary,indent=2)+"\n")
print("GSW_ALL_CENSUS "+json.dumps(summary),flush=True)
