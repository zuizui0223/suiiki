"""Legacy JRC VER5-0 (2017–2021), documented native-pixel-offset filenames."""
import hashlib
import math
import re
from contextlib import ExitStack
import numpy as np
import rasterio
from rasterio.windows import Window, from_bounds

ROOT="https://data.source.coop/epoch/jrc-global-surface-water-monthly/tiles"
PRODUCT="JRC Monthly History VER5-0 (Landsat Collection 1)"
PIX=1/4000
SIZE=40000

def tile_origin(tile):
    m=re.fullmatch(r"(\d+)([EW])_(\d+)([NS])",tile)
    if not m:raise ValueError(f"Bad tile ID: {tile}")
    x=int(m[1])*(-1 if m[2]=="W" else 1)
    y=int(m[3])*(-1 if m[4]=="S" else 1)
    if x%10 or y%10 or not -180<=x<180 or not -50<=y<=80:raise ValueError(f"Tile outside legacy domain: {tile}")
    return x,y

def tile_url(tile,year,month):
    if not 2017<=year<=2021 or not 1<=month<=12:raise ValueError("Date outside legacy mirror")
    x,y=tile_origin(tile)
    yoff=(80-y)*4000;xoff=(180+x)*4000
    ym=f"{year}_{month:02d}"
    prefix=f"{ym}-" if year<=2020 else ""
    return f"{ROOT}/{year}/{ym}/{prefix}{yoff:010d}-{xoff:010d}.tif"

def validate(ds,tile):
    x,y=tile_origin(tile)
    if ds.crs is None or ds.crs.to_epsg()!=4326:raise ValueError("Unexpected legacy CRS")
    if (ds.width,ds.height)!=(SIZE,SIZE) or ds.count!=1 or ds.dtypes[0]!="uint8":
        raise ValueError(f"Unexpected legacy raster dimensions or dtype: {ds.shape}, {ds.dtypes}")
    if not np.allclose(tuple(ds.transform)[:6],[PIX,0,x,0,-PIX,y],rtol=0,atol=1e-9):
        raise ValueError(f"Unexpected legacy transform: {tuple(ds.transform)[:6]}")

def decode(raw,ds):
    q=raw.astype(np.uint8,copy=True)
    if ds.nodata==255:q[q==255]=0
    if not np.isin(q,[0,1,2]).all():raise ValueError(f"Unexpected legacy classes: {np.unique(q)}")
    return q

def read(tiles,bbox,year,month):
    if not tiles:raise ValueError("Empty tile list")
    with rasterio.Env(GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR",GDAL_HTTP_MAX_RETRY="2",
                      GDAL_HTTP_TIMEOUT="45",CPL_VSIL_CURL_ALLOWED_EXTENSIONS=".tif"), ExitStack() as ctx:
        sources=[]
        for tile in tiles:
            url=tile_url(tile,year,month)
            ds=ctx.enter_context(rasterio.open(url));validate(ds,tile)
            sources.append((tile,url,ds))
        if len(sources)==1:
            tile,url,ds=sources[0]
            if ds.bounds.left>bbox[0]+1e-9 or ds.bounds.right<bbox[2]-1e-9 or ds.bounds.top<bbox[3]-1e-9 or ds.bounds.bottom>bbox[1]+1e-9:
                raise ValueError("Single-tile AOI outside legacy tile")
            w=from_bounds(*bbox,ds.transform).round_offsets().round_lengths()
            raw=ds.read(1,window=w,masked=False);arr=decode(raw,ds)
            if not arr.size or arr.shape!=(int(w.height),int(w.width)):raise ValueError("Unexpected AOI shape")
            t=tuple(ds.window_transform(w))[:6]
            return arr,t,[{"edition":PRODUCT,"tile":tile,"url":url,"window":[int(w.col_off),int(w.row_off),int(w.width),int(w.height)],
                "raw_sha256":hashlib.sha256(raw.tobytes()).hexdigest(),"shape":list(raw.shape),"transform":list(t),"nodata":ds.nodata}]
        a,b,c,d,e,f=tuple(sources[0][2].transform)[:6]
        west,south,east,north=bbox
        x0=math.ceil((west-c)/a-.5-1e-8);x1=math.ceil((east-c)/a-.5-1e-8)
        y0=math.ceil((north-f)/e-.5-1e-8);y1=math.ceil((south-f)/e-.5-1e-8)
        if x1<=x0 or y1<=y0:raise ValueError("Empty mosaic")
        arr=np.zeros((y1-y0,x1-x0),np.uint8);covered=np.zeros(arr.shape,bool);meta=[]
        for tile,url,ds in sources:
            aa,bb,cc,dd,ee,ff=tuple(ds.transform)[:6]
            if not np.allclose([aa,bb,dd,ee],[a,0,0,e],rtol=0,atol=1e-12):raise ValueError("Pixel grid mismatch")
            cf=(cc-c)/a;rf=(ff-f)/e;cx,ry=round(cf),round(rf)
            if abs(cx-cf)>1e-5 or abs(ry-rf)>1e-5:raise ValueError("Tile origin off grid")
            l=max(cx,x0);r=min(cx+ds.width,x1);t=max(ry,y0);bottom=min(ry+ds.height,y1)
            if l>=r or t>=bottom:continue
            w=Window(l-cx,t-ry,r-l,bottom-t)
            raw=ds.read(1,window=w,masked=False);q=decode(raw,ds)
            sl=np.s_[t-y0:bottom-y0,l-x0:r-x0]
            if covered[sl].any() or q.shape!=arr[sl].shape:raise ValueError("Mosaic overlap or shape mismatch")
            arr[sl]=q;covered[sl]=True
            meta.append({"edition":PRODUCT,"tile":tile,"url":url,"window":[int(w.col_off),int(w.row_off),int(w.width),int(w.height)],
                         "raw_sha256":hashlib.sha256(raw.tobytes()).hexdigest()})
        if not covered.all():raise ValueError("Mosaic uncovered pixels")
        return arr,(a,0.,c+a*x0,0.,e,f+e*y0),meta

def tests():
    assert tile_url("180W_80N",2018,1).endswith("/2018/2018_01/2018_01-0000000000-0000000000.tif")
    assert tile_url("0E_0N",2020,2).endswith("/2020/2020_02/2020_02-0000320000-0000720000.tif")
    assert tile_url("10W_10S",2021,12).endswith("/2021/2021_12/0000360000-0000680000.tif")
    assert tile_origin("100E_20N")== (100,20)
    print("Legacy tile URL and grid mapping tests passed",flush=True)
