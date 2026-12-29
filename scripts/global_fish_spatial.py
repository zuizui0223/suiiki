"""Spatial qualification of fish basins against GSIM upstream catchments."""
import hashlib,io,json,zipfile
from pathlib import Path
import geopandas as gpd
import pandas as pd,numpy as np
import shapefile
from shapely.geometry import shape,Point
from shapely.ops import transform,unary_union
from shapely.validation import make_valid
from pyproj import CRS,Transformer
out=Path("macro_spatial");out.mkdir(exist_ok=True)
gfile=Path("raw_gsim/GSIM_metadata.zip")
ffile=Path("raw_fish/figshare/5245072/data to Figshare.zip")
for f,h in [(gfile,"4cc63ea0af01586cd8be8adf2992402eaf474cb1d44763b68d11895c5bb723d6"),(ffile,"27a98c143876a446136c7dbeb9d091981ad5b9ad14de16bcf350746c3e47ffba")]:
    with f.open("rb") as x:assert hashlib.file_digest(x,"sha256").hexdigest()==h
s=pd.read_csv("hydro/station_support.csv")
s=s[s.status.eq("QUALIFIED")].copy();assert len(s)==4338 and s.station.is_unique
p=pd.read_csv("fish_panel/native_basin_trait_coverage.csv");assert p.basin.is_unique
with zipfile.ZipFile(ffile) as z:
    z.extractall("fish_original")
b=gpd.read_file("fish_original/Basin042017_3119.shp")
assert len(b)==3119 and b.BasinName.is_unique and CRS(b.crs).equals(CRS("EPSG:4326"))
b=b.rename(columns={"BasinName":"basin","Ecoregion":"region","Med_Longit":"basin_lon","Med_Latit":"basin_lat"})
assert set(p.basin)<=set(b.basin)
# Exclude nonvalid, empty or antimeridian-spanning polygons instead of silently repairing geography.
valid=b.is_valid & ~b.is_empty & ((b.bounds.maxx-b.bounds.minx)<180)
base_excluded=b.loc[~valid,"basin"].tolist()
b=b[valid].to_crs("EPSG:6933").reset_index(drop=True)
b["basin_area_km2"]=b.area/1e6
idx=b.sindex
proj=Transformer.from_crs("EPSG:4326","EPSG:6933",always_xy=True).transform
rows=[];geoms={}
with zipfile.ZipFile(gfile) as z:
    m=pd.read_csv(z.open("GSIM_metadata/GSIM_catalog/GSIM_catchment_characteristics.csv")).set_index("gsim.no")
    names=set(z.namelist())
    for v in s.to_dict("records"):
        sid=v["station"];r={**v,"match_status":"UNSET"}
        pref="GSIM_metadata/GSIM_catchments/"+sid.lower()
        try:
            if pref+".shp" not in names: r["match_status"]="MISSING_POLYGON";rows.append(r);continue
            crs=CRS.from_wkt(z.read(pref+".prj").decode())
            assert crs.equals(CRS("EPSG:4326"),ignore_axis_order=True),str(crs)
            reader=shapefile.Reader(shp=io.BytesIO(z.read(pref+".shp")),shx=io.BytesIO(z.read(pref+".shx")))
            gg=unary_union([shape(x.__geo_interface__) for x in reader.shapes()])
            if gg.is_empty or not gg.is_valid or gg.bounds[2]-gg.bounds[0]>=180:
                r["match_status"]="INVALID_OR_WRAP_CATCHMENT";rows.append(r);continue
            g=transform(proj,gg)
            if not g.is_valid or g.area<=0:
                r["match_status"]="INVALID_PROJECTED_CATCHMENT";rows.append(r);continue
            ratio=g.area/1e6/v["area_km2"]
            r["shape_meta_area_ratio"]=ratio
            if not .75<=ratio<=1.25:
                r["match_status"]="CATCHMENT_AREA_MISMATCH";rows.append(r);continue
            candidates=idx.query(g,predicate="intersects")
            overlaps=sorted([(int(i),float(g.intersection(b.geometry.iloc[i]).area/g.area)) for i in candidates],key=lambda a:-a[1])
            if not overlaps or overlaps[0][1]<.9:
                r["match_status"]="NO_90PCT_CONTAINMENT";rows.append(r);continue
            if len(overlaps)>1 and overlaps[1][1]>=.9:
                r["match_status"]="AMBIGUOUS_BASIN";rows.append(r);continue
            i,frac=overlaps[0];bb=b.iloc[i];bg=bb.geometry
            d=bg.distance(transform(proj,Point(v["lon"],v["lat"])))/1000
            r.update(basin=bb.basin,catchment_containment=frac,gauge_basin_distance_km=d,basin_coverage=g.intersection(bg).area/bg.area,basin_area_km2=bb.basin_area_km2,region=bb.region,basin_lon=bb.basin_lon,basin_lat=bb.basin_lat)
            if d>1:
                r["match_status"]="GAUGE_OUTSIDE_BASIN";rows.append(r);continue
            r.update(match_status="MATCHED",climate_type=m.loc[sid,"climate.type"],no_dams=m.loc[sid,"no.dams"],elevation_mean=m.loc[sid,"ele.mean"],specific_flow=v["mean_flow"]/v["area_km2"])
            geoms[sid]=g.intersection(bg)
        except Exception as e:r.update(match_status="ERROR",error=repr(e))
        rows.append(r)
a=pd.DataFrame(rows);a.to_csv(out/"station_basin_audit.csv",index=False)
print("SPATIAL_STAGE_DIAGNOSTICS "+json.dumps({"status":a.match_status.value_counts().astype(int).to_dict(),"sample":a.head(3).to_dict("records"),"errors":a.loc[a.match_status.eq("ERROR")].head(5).to_dict("records")},default=str),flush=True)
q=a[a.match_status.eq("MATCHED")].copy()
assert len(q)>0,"No spatial matches; see stage diagnostics"
cols=["low_persistence_excess","specific_flow","seasonal_cv","anomaly_cv","annual_cv","low_month_fraction","zero_month_fraction"]
br=[]
for basin,grp in q.groupby("basin"):
    # Primary: largest covered catchment, deterministic tie-break by station identifier.
    g=grp.sort_values(["basin_coverage","months","station"],ascending=[False,False,True]);r=g.iloc[0].to_dict()
    r["station_count"]=len(g)
    r["union_coverage"]=unary_union([geoms[x] for x in g.station]).area/(r["basin_area_km2"]*1e6)
    for k in cols:r["median_"+k]=float(g[k].median())
    br.append(r)
d=pd.DataFrame(br).merge(p,on="basin",how="inner",validate="one_to_one")
d.to_csv(out/"basin_macro_panel.csv",index=False)
traits=["MBL","AgeMatMin","Longevity","MaxFec","MaxWeight"]
summary={"qualified_stations":len(a),"station_status":a.match_status.value_counts().astype(int).to_dict(),"excluded_basin_geometry":base_excluded,"matched_basins":int(q.basin.nunique()),"fish_hydro_basins":len(d),"thresholds":{},"errors":a.loc[a.match_status.eq("ERROR"),["station","error"]].head(20).to_dict("records") if "error" in a else []}
for cut in [0,.2,.5,.8]:
    dd=d[d.basin_coverage.ge(cut)]
    summary["thresholds"][str(cut)]={"basins":len(dd),"regions":dd.region.value_counts().astype(int).to_dict(),"countries":int(dd.country.nunique()),"traits":{k:int((dd[k+"_n"].ge(5)&dd[k+"_coverage"].ge(.5)).sum()) for k in traits}}
(out/"summary.json").write_text(json.dumps(summary,indent=2,default=str)+"\n")
print("GLOBAL_BASIN_SPATIAL "+json.dumps(summary,default=str),flush=True)
assert len(d)>0
