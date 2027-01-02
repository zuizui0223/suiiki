"""Sample the same native pixel locations in two nonoverlapping 36-month windows.
Modern: JRC v1.5 (2022–24); historical: legacy VER5-0 (2019–21).
No substitution or imputation of failed/unknown pixels; store source receipts.
"""
import argparse, hashlib, json, math, re, tempfile, time, zipfile
from pathlib import Path
from urllib.parse import quote
import numpy as np
import pandas as pd
import geopandas as gpd
import rasterio
import requests
from rasterio.features import geometry_mask
from rasterio.windows import from_bounds, Window
from shapely.geometry import box, mapping
from global_fish_river_month_acquire import url as modern_url
from legacy_monthly import tile_url, validate as validate_legacy
from fish_water_remeasurement_frame import seed

MONTHS = [f"{y}_{m:02}" for y in range(2019,2025) for m in range(1,13)]
OCC_ROOT = "https://s3.waw4-1.cloudferro.com/swift/v1/global-surface-water/"
SESSION = requests.Session()

def download(uri, path, cap):
    for attempt in range(3):
        try:
            h = hashlib.sha256(); n = 0
            with SESSION.get(uri,stream=True,timeout=(30,120)) as r:
                r.raise_for_status()
                with path.open("wb") as f:
                    for c in r.iter_content(2<<20):
                        n += len(c)
                        if n > cap: raise ValueError("Source size exceeds budget")
                        h.update(c); f.write(c)
            return {"bytes":n,"sha256":h.hexdigest()}
        except (requests.ConnectionError,requests.Timeout,requests.HTTPError):
            path.unlink(missing_ok=True)
            if attempt==2: raise
            time.sleep(2**attempt)

def select(src, g, basins):
    out = []
    for (basin,cell), h in g.groupby(["basin","cell"]):
        x,y = h.xmin.iloc[0],h.ymin.iloc[0]
        geom = basins.loc[basin,"geometry"].intersection(box(x,y,x+.01,y+.01))
        if geom.is_empty: continue
        w = from_bounds(x,y,x+.01,y+.01,src.transform)
        r0=max(0,int(math.floor(w.row_off))); r1=min(src.height,int(math.ceil(w.row_off+w.height)))
        c0=max(0,int(math.floor(w.col_off))); c1=min(src.width,int(math.ceil(w.col_off+w.width)))
        if r1<=r0 or c1<=c0: continue
        win=Window(c0,r0,c1-c0,r1-r0); a=src.read(1,window=win); tr=src.window_transform(win)
        inside=geometry_mask([mapping(geom)],a.shape,tr,invert=True)
        iy,ix=np.nonzero(inside & (src.read_masks(1,window=win)>0) & (a>0) & (a<=100))
        if not len(iy): continue
        cy=tr.f+tr.e*(iy+.5); w=np.cos(np.deg2rad(cy))
        for v in h.itertuples():
            ns = "habitat_pixel_v1" if v.draw<24 else "habitat_pixel_remeasure_v1"
            draw = v.draw if v.draw<24 else v.draw-24
            j=np.random.default_rng(seed(f"{ns}:{basin}:{draw}")).choice(len(iy),p=w/w.sum())
            lon=tr.c+tr.a*(ix[j]+.5);lat=cy[j]
            out.append((basin,v.draw,float(lon),float(lat),int(a[iy[j],ix[j]])))
    return pd.DataFrame(out,columns=["basin","draw","lon","lat","long_occurrence"])

def sample(src,g,tile,legacy):
    if legacy:
        validate_legacy(src,tile)
    else:
        assert src.count==1 and src.crs.to_epsg()==4326 and src.dtypes[0]=="uint8"
        assert .00020<=src.transform.a<=.00035 and .00020<=-src.transform.e<=.00035
    r,c = rasterio.transform.rowcol(src.transform,g.lon.to_numpy(),g.lat.to_numpy())
    r=np.asarray(r); c=np.asarray(c)
    ok=(r>=0)&(r<src.height)&(c>=0)&(c<src.width)
    assert ok.all()
    assert np.all(np.abs(src.transform.c+src.transform.a*(c+.5)-g.lon.to_numpy())<1e-6)
    assert np.all(np.abs(src.transform.f+src.transform.e*(r+.5)-g.lat.to_numpy())<1e-6)
    bh,bw=src.block_shapes[0]; v=np.full(len(g),255,np.uint8)
    f=pd.DataFrame({"r":r,"c":c,"i":np.arange(len(g))})
    for (br,bc),h in f.groupby([f.r//bh,f.c//bw],sort=False):
        y=int(br*bh);x=int(bc*bw)
        a=src.read(1,window=Window(x,y,min(bw,src.width-x),min(bh,src.height-y)))
        v[h.i]=a[h.r-y,h.c-x]
    assert np.isin(v,[0,1,2,255]).all()
    return v

def month_get(tile,m,g):
    y,mm=map(int,m.split("_")); legacy=y<=2021
    uri=tile_url(tile,y,mm) if legacy else modern_url(tile,m)
    edition="VER5-0" if legacy else "v1.5"
    try:
        # COG range access, verified grid; whole-file fallback only for bounded files.
        with SESSION.get(uri,headers={"Range":"bytes=0-1023"},stream=True,timeout=(25,60)) as r:
            if r.status_code==404:return None,{"status":"NOT_FOUND","url":uri,"edition":edition}
            r.raise_for_status(); status=r.status_code
            if status==206:
                assert "Content-Range" in r.headers
            else:
                assert status==200 and 0<int(r.headers.get("Content-Length",0))<=200_000_000
        with rasterio.Env(GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR",GDAL_HTTP_TIMEOUT="60",GDAL_HTTP_MAX_RETRY="2",CPL_VSIL_CURL_ALLOWED_EXTENSIONS=".tif"):
            if status==206:
                with rasterio.open("/vsicurl/"+uri) as src:v=sample(src,g,tile,legacy)
                meta={"mode":"range"}
            else:
                with tempfile.TemporaryDirectory() as td:
                    f=Path(td)/"month.tif";meta={"mode":"download",**download(uri,f,200_000_000)}
                    with rasterio.open(f) as src:v=sample(src,g,tile,legacy)
        return v,{"status":"OK","url":uri,"edition":edition,"observed":int(np.isin(v,[1,2]).sum()),**meta}
    except Exception as e:
        return None,{"status":"ERROR","url":uri,"edition":edition,"error":repr(e)[:300]}

def main():
    p=argparse.ArgumentParser();p.add_argument("--shard",type=int,required=True);a=p.parse_args()
    o=Path("remeasure_shard");o.mkdir(exist_ok=True)
    draws=pd.read_csv("remeasure_frame/draws.csv")
    draws=draws[draws.shard.eq(a.shard)]
    f=Path("raw_fish/figshare/5245072/data to Figshare.zip")
    with f.open("rb") as h:assert hashlib.file_digest(h,"sha256").hexdigest()=="27a98c143876a446136c7dbeb9d091981ad5b9ad14de16bcf350746c3e47ffba"
    with zipfile.ZipFile(f) as z:z.extractall("fish_original")
    basins=gpd.read_file("fish_original/Basin042017_3119.shp").rename(columns={"BasinName":"basin"}).set_index("basin")
    assert basins.index.is_unique and basins.crs.to_epsg()==4326
    for key,g in draws.groupby("key"):
        match=re.search(r"occurrence_([^_]+_[^_]+)_v1_5_2024\.tif$",key);assert match,key
        tile=match.group(1); receipt=[];path=o/f"{tile}.json"
        try:
            f=o/"occ.tif";meta=download(OCC_ROOT+quote(key,safe="/"),f,700_000_000)
            with rasterio.open(f) as src:
                assert src.count==1 and src.crs.to_epsg()==4326 and src.dtypes[0]=="uint8"
                s=select(src,g,basins)
            f.unlink(missing_ok=True)
            receipt.append({"tile":tile,"status":"SELECTED","draws":len(g),"selected":len(s),**meta})
        except Exception as e:
            receipt.append({"tile":tile,"status":"SELECT_ERROR","draws":len(g),"error":repr(e)[:300]})
            path.write_text(json.dumps(receipt,indent=2));continue
        path.write_text(json.dumps(receipt,indent=2))
        if not len(s):continue
        mat=np.full((len(s),len(MONTHS)),255,np.uint8)
        def save():
            np.savez_compressed(o/f"{tile}.npz",basin=s.basin.to_numpy(dtype=str),draw=s.draw.to_numpy(dtype=np.int16),
                lon=s.lon.to_numpy(),lat=s.lat.to_numpy(),occurrence=s.long_occurrence.to_numpy(dtype=np.uint8),
                months=np.array(MONTHS),state=mat)
            path.write_text(json.dumps(receipt,indent=2))
        # Flush every month; partial artifacts and all failure receipts remain auditable.
        for j,m in enumerate(MONTHS):
            v,meta=month_get(tile,m,s)
            if v is not None:mat[:,j]=v
            receipt.append({"tile":tile,"month":m,**meta})
            if (j+1)%6==0:save()
            if (j+1)%12==0:print("REMEASUREMENT_TILE",tile,m,len(s),meta["status"],flush=True)
        save()
    print("REMEASUREMENT_SHARD",a.shard, draws.key.nunique(),len(list(o.glob("*.npz"))),flush=True)

if __name__=="__main__":main()
