"""Source-verified WorldClim 2.1 1970–2000 climate summaries on fish basin polygons."""
import hashlib,json,zipfile
from pathlib import Path
import requests,geopandas as gpd,pandas as pd,numpy as np,rasterio
from rasterio.mask import mask
from rasterio.transform import xy
o=Path("macro_climate");o.mkdir(exist_ok=True)
f=Path("raw_fish/figshare/5245072/data to Figshare.zip")
with f.open("rb") as x:assert hashlib.file_digest(x,"sha256").hexdigest()=="27a98c143876a446136c7dbeb9d091981ad5b9ad14de16bcf350746c3e47ffba"
with zipfile.ZipFile(f) as z:z.extractall("fish_original")
g=gpd.read_file("fish_original/Basin042017_3119.shp")
assert len(g)==3119 and g.BasinName.is_unique and g.crs.to_epsg()==4326
url="https://geodata.ucdavis.edu/climate/worldclim/2_1/base/wc2.1_10m_bio.zip"
p=Path("wc.zip")
with requests.get(url,stream=True,timeout=(30,180)) as r:
    r.raise_for_status()
    with p.open("wb") as f:
        for chunk in r.iter_content(1024*1024):f.write(chunk)
    receipt={"url":url,"bytes":p.stat().st_size,"last_modified":r.headers.get("Last-Modified")}
with p.open("rb") as f:receipt["sha256"]=hashlib.file_digest(f,"sha256").hexdigest()
with zipfile.ZipFile(p) as z:
    assert z.testzip() is None
    names=[n for n in z.namelist() if n.endswith(".tif")]
    assert len(names)==19
    z.extractall("wc")
    receipt["members"]=names
(o/"source.json").write_text(json.dumps(receipt,indent=2))
print("WORLDCLIM_SOURCE "+json.dumps(receipt),flush=True)
# Equal-area approximation by cos(latitude) for geographic 10 arcmin cells.
# Primary: center-in-polygon grid cells. Tiny polygons without centers are explicitly flagged, not filled.
rows=[{"basin":v} for v in g.BasinName]
for k in [1,4,12,15]:
    name=next(n for n in names if n.endswith("_"+str(k)+".tif"))
    with rasterio.open(Path("wc")/name) as ds:
        assert ds.crs.to_epsg()==4326 and abs(ds.res[0]-1/6)<1e-5
        for i,gg in enumerate(g.geometry):
            if gg.is_empty or not gg.is_valid or gg.bounds[2]-gg.bounds[0]>=180:continue
            try:
                ar,tf=mask(ds,[gg],crop=True,filled=False,indexes=1)
            except ValueError:continue
            y,x=np.where(~np.ma.getmaskarray(ar)&np.isfinite(ar.data))
            if not len(y):continue
            lat=tf.f+(y+.5)*tf.e
            w=np.cos(np.deg2rad(lat))
            rows[i]["bio"+str(k)]=float(np.average(ar.data[y,x],weights=w))
            rows[i]["bio"+str(k)+"_cells"]=len(y)
d=pd.DataFrame(rows);d.to_csv(o/"basin_climate.csv",index=False)
summary={"basins":len(d),"complete":int(d[["bio1","bio4","bio12","bio15"]].notna().all(axis=1).sum()),"range":{k:[float(d[k].min()),float(d[k].max())] for k in ["bio1","bio4","bio12","bio15"]},"scope":"WorldClim 1970–2000 10 arcmin cell-center zonal mean, cosine latitude weights, no imputation"}
(o/"summary.json").write_text(json.dumps(summary,indent=2));print("WORLDCLIM_BASINS "+json.dumps(summary),flush=True)
