"""Official author-deposited HydroATLAS v1.0 RiverATLAS recovery for HydroRIVERS topology.
Linke et al. (2019), doi:10.1038/s41597-019-0300-6; data doi:10.6084/m9.figshare.9890531.v1.
Exact file listed by Figshare version API; no alternate auth or access-control bypass.
"""
import hashlib,json,zipfile,shutil
from pathlib import Path
import geopandas as gpd,numpy as np,pandas as pd,requests,shapely,pyogrio
o=Path("river_parts");o.mkdir(exist_ok=True);d=o/"reach";d.mkdir(exist_ok=True)
api="https://api.figshare.com/v2/articles/9890531/versions/1"
r=requests.get(api,timeout=60);r.raise_for_status();meta=r.json()
(o/"figshare_metadata.json").write_text(json.dumps(meta,indent=2)+"\n")
files=[f for f in meta["files"] if f["name"]=="RiverATLAS_Data_v10.gdb.zip"]
assert len(files)==1;f=files[0];size=int(f["size"]);md5=f.get("computed_md5") or f.get("supplied_md5")
assert md5 and len(md5)==32 and size>2_000_000_000
raw=Path("RiverATLAS.zip");assert shutil.disk_usage(".").free>size+1_000_000_000
h=hashlib.md5();sha=hashlib.sha256();n=0
print("RIVERATLAS_SOURCE "+json.dumps({"file_id":f["id"],"name":f["name"],"bytes":size,"md5":md5,"url":f["download_url"]}),flush=True)
with requests.get(f["download_url"],stream=True,timeout=(60,180)) as r:
    r.raise_for_status()
    with raw.open("wb") as out:
        for c in r.iter_content(4<<20):
            n+=len(c);assert n<=size;h.update(c);sha.update(c);out.write(c)
assert n==size and h.hexdigest()==md5
with zipfile.ZipFile(raw) as z:
    entries=z.infolist();names=[v.filename for v in entries]
    roots={str(Path(*Path(v).parts[:i+1])) for v in names for i,k in enumerate(Path(v).parts) if k.lower().endswith(".gdb")}
    assert len(roots)==1,roots
    root=next(iter(roots));unzip_size=sum(v.file_size for v in entries)
    if shutil.disk_usage(".").free>unzip_size+2_500_000_000:
        z.extractall("riveratlas");path=str(Path("riveratlas")/root);mode="extracted"
    else:path="/vsizip/"+str(raw.resolve())+"/"+root;mode="GDAL_VSIZIP"
if mode=="extracted":raw.unlink()
cols=["HYRIV_ID","NEXT_DOWN","LENGTH_KM"]
layers=[]
for name,geom in pyogrio.list_layers(path):
    info=pyogrio.read_info(path,layer=name,force_feature_count=True)
    if set(cols)<=set(info["fields"]):layers.append((name,info))
assert len(layers)==1
layer,info=layers[0];assert int(info["features"])==8477883 and "4326" in str(info["crs"])
q=pd.read_csv("gsw_all/basin_water_occurrence.csv");q=q[q.status.eq("QUALIFIED")];assert len(q)==3103
bid={v:i for i,v in enumerate(sorted(q.basin.unique()))}
f0=Path("raw_fish/figshare/5245072/data to Figshare.zip")
with f0.open("rb") as h0:assert hashlib.file_digest(h0,"sha256").hexdigest()=="27a98c143876a446136c7dbeb9d091981ad5b9ad14de16bcf350746c3e47ffba"
with zipfile.ZipFile(f0) as z:z.extractall("fish_original")
b=gpd.read_file("fish_original/Basin042017_3119.shp").rename(columns={"BasinName":"basin"})
assert len(b)==3119 and b.basin.is_unique and b.crs.to_epsg()==4326
b=b[b.basin.isin(bid)][["basin","geometry"]].copy()
assert len(b)==3103
all_ids=[];all_next=[];total=0;matched=0;pairs=0;length=0.;basins=set()
for start in range(0,int(info["features"]),400000):
    v=pyogrio.read_dataframe(path,layer=layer,columns=cols,skip_features=start,max_features=400000)
    assert len(v)==min(400000,int(info["features"])-start)
    assert v.crs.to_epsg()==4326 and v[cols].notna().all().all() and v.LENGTH_KM.ge(0).all()
    assert v.HYRIV_ID.is_unique and v.geometry.notna().all() and not v.geometry.is_empty.any()
    all_ids.append(v.HYRIV_ID.to_numpy(np.int64));all_next.append(v.NEXT_DOWN.to_numpy(np.int64))
    pts=gpd.GeoDataFrame({"rid":np.arange(len(v),dtype=np.int64)},geometry=shapely.line_interpolate_point(v.geometry.to_numpy(),.5,normalized=True),crs=v.crs)
    j=gpd.sjoin(pts,b,how="inner",predicate="within")[["rid","basin"]]
    assert not j.duplicated(["rid","basin"]).any()
    for basin,g in j.groupby("basin"):
        v.iloc[g.rid.to_numpy()].to_parquet(d/f"{bid[basin]}_{start}.parquet",index=False);basins.add(basin)
    total+=len(v);matched+=j.rid.nunique();pairs+=len(j);length+=float(v.LENGTH_KM.sum())
    print("RIVERATLAS_CHUNK "+json.dumps({"start":start,"rows":len(v),"total":total,"matched":matched}),flush=True)
ids=np.concatenate(all_ids);down=np.concatenate(all_next)
assert len(ids)==total==8477883 and len(np.unique(ids))==len(ids)
assert np.isin(down[down>0],ids).all(),"Unresolved downstream ID in global original"
assert 35_000_000<length<37_000_000
summary={"region":"global","source":"https://doi.org/10.6084/m9.figshare.9890531.v1","file":files[0],"sha256":sha.hexdigest(),"bytes":n,"unzip_mode":mode,"source_reaches":total,"source_length_km":length,"matched_unique_reaches":matched,"matched_reach_basin_pairs":pairs,"basins":len(basins),"all_positive_downstream_ids_resolved":True,"layer":layer}
(o/"source.json").write_text(json.dumps(summary,indent=2,allow_nan=False)+"\n")
print("RIVERATLAS_RECOVERY "+json.dumps(summary,allow_nan=False),flush=True)
