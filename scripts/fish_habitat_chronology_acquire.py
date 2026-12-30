"""Fixed native pixels drawn within area-weighted GSW water cells; 36 monthly JRC states.
No-data stays unknown; no replacement after monthly responses observed."""
import argparse,hashlib,json,math,re,tempfile,time,zipfile
from pathlib import Path
from urllib.parse import quote
import geopandas as gpd,numpy as np,pandas as pd,requests,rasterio
from rasterio.features import geometry_mask
from rasterio.windows import from_bounds,Window
from shapely.geometry import box,mapping
from global_fish_river_month_acquire import url,MONTHS
pa=argparse.ArgumentParser();pa.add_argument("--shard",type=int,required=True);pa.add_argument("--shards",type=int,default=24);args=pa.parse_args()
o=Path("chronology_shard");o.mkdir(exist_ok=True)
p=pd.read_csv("chronology_frame/draws.csv")
keys=sorted(p.key.unique())[args.shard::args.shards]
f=Path("raw_fish/figshare/5245072/data to Figshare.zip")
with f.open("rb") as h:assert hashlib.file_digest(h,"sha256").hexdigest()=="27a98c143876a446136c7dbeb9d091981ad5b9ad14de16bcf350746c3e47ffba"
with zipfile.ZipFile(f) as z:z.extractall("fish_original")
b=gpd.read_file("fish_original/Basin042017_3119.shp").rename(columns={"BasinName":"basin"}).set_index("basin")
assert b.index.is_unique and b.crs.to_epsg()==4326
session=requests.Session()
def download(uri,path,cap):
    for attempt in range(3):
        h=hashlib.sha256();n=0
        try:
            with session.get(uri,stream=True,timeout=(30,120)) as r:
                r.raise_for_status()
                with path.open("wb") as out:
                    for c in r.iter_content(2<<20):
                        n+=len(c);assert n<=cap;h.update(c);out.write(c)
            return {"bytes":n,"sha256":h.hexdigest()}
        except (requests.ConnectionError,requests.Timeout,requests.HTTPError):
            path.unlink(missing_ok=True)
            if attempt==2:raise
            time.sleep(2**attempt)
def select(src,g):
    out=[]
    for (basin,cell),h in g.groupby(["basin","cell"]):
        x,y=h.xmin.iloc[0],h.ymin.iloc[0];geom=b.loc[basin,"geometry"].intersection(box(x,y,x+.01,y+.01))
        if geom.is_empty:continue
        w=from_bounds(x,y,x+.01,y+.01,src.transform)
        r0=max(0,int(math.floor(w.row_off)));r1=min(src.height,int(math.ceil(w.row_off+w.height)))
        c0=max(0,int(math.floor(w.col_off)));c1=min(src.width,int(math.ceil(w.col_off+w.width)))
        if r1<=r0 or c1<=c0:continue
        win=Window(c0,r0,c1-c0,r1-r0);a=src.read(1,window=win);tr=src.window_transform(win)
        inside=geometry_mask([mapping(geom)],a.shape,tr,invert=True)
        iy,ix=np.nonzero(inside&(src.read_masks(1,window=win)>0)&(a>0)&(a<=100))
        if len(iy)==0:continue
        cy=tr.f+tr.e*(iy+.5);w=np.cos(np.deg2rad(cy))
        for v in h.itertuples():
            seed=int(hashlib.sha256(f"habitat_pixel_v1:{basin}:{v.draw}".encode()).hexdigest()[:16],16)
            j=np.random.default_rng(seed).choice(len(iy),p=w/w.sum())
            lon=tr.c+tr.a*(ix[j]+.5);lat=cy[j]
            out.append((basin,v.draw,float(lon),float(lat),int(a[iy[j],ix[j]])))
    return pd.DataFrame(out,columns=["basin","draw","lon","lat","long_occurrence"])
def sample(src,g):
    assert src.count==1 and src.crs.to_epsg()==4326 and src.dtypes[0]=="uint8"
    assert .00020<=src.transform.a<=.00035 and .00020<=-src.transform.e<=.00035
    r,c=rasterio.transform.rowcol(src.transform,g.lon.to_numpy(),g.lat.to_numpy());r=np.asarray(r);c=np.asarray(c)
    ok=(r>=0)&(r<src.height)&(c>=0)&(c<src.width)
    # GSW aggregate and monthly grids must sample the same geographic native cell.
    assert np.all(np.abs(src.transform.c+src.transform.a*(c[ok]+.5)-g.lon.to_numpy()[ok])<1e-6)
    assert np.all(np.abs(src.transform.f+src.transform.e*(r[ok]+.5)-g.lat.to_numpy()[ok])<1e-6)
    bh,bw=src.block_shapes[0];v=np.full(len(g),255,np.uint8)
    f=pd.DataFrame({"r":r,"c":c,"i":np.arange(len(g))})[ok]
    for (br,bc),h in f.groupby([f.r//bh,f.c//bw],sort=False):
        y=int(br*bh);x=int(bc*bw)
        a=src.read(1,window=Window(x,y,min(bw,src.width-x),min(bh,src.height-y)))
        v[h.i]=a[h.r-y,h.c-x]
    assert np.isin(v,[0,1,2,255]).all()
    q=g[["basin","draw"]].copy();q["state"]=v;return q
def month_get(tile,m,g):
    uri=url(tile,m)
    with session.get(uri,headers={"Range":"bytes=0-1023"},stream=True,timeout=(20,60)) as r:
        if r.status_code==404:return None,{"status":"NOT_FOUND"}
        r.raise_for_status();status=r.status_code
        if status==206:
            assert "Content-Range" in r.headers
        else:
            assert status==200 and 0<int(r.headers.get("Content-Length",0))<=100_000_000
    with rasterio.Env(GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR",GDAL_HTTP_TIMEOUT="60",GDAL_HTTP_MAX_RETRY="2"):
        if status==206:
            with rasterio.open("/vsicurl/"+uri) as src:q=sample(src,g)
            return q,{"status":"OK","mode":"range"}
        with tempfile.TemporaryDirectory() as td:
            f=Path(td)/"month.tif";meta=download(uri,f,100_000_000)
            with rasterio.open(f) as src:q=sample(src,g)
            return q,{"status":"OK","mode":"download",**meta}
ledger=[];selected=[];rows=[]
for key in keys:
    g=p[p.key.eq(key)]
    match=re.search(r"occurrence_([^_]+_[^_]+)_v1_5_2024\.tif$",key)
    assert match,key;tile=match.group(1)
    try:
        f=o/"occ.tif";meta=download("https://s3.waw4-1.cloudferro.com/swift/v1/global-surface-water/"+quote(key,safe="/"),f,700_000_000)
        with rasterio.open(f) as src:
            assert src.count==1 and src.crs.to_epsg()==4326 and src.dtypes[0]=="uint8"
            s=select(src,g)
        f.unlink(missing_ok=True);s["tile"]=tile;selected.append(s)
        ledger.append({"tile":tile,"status":"SELECTED","draws":len(g),"selected":len(s),**meta})
    except Exception as e:
        ledger.append({"tile":tile,"status":"SELECT_ERROR","error":repr(e)[:300]});continue
    if not len(s):continue
    for m in MONTHS:
        try:
            q,meta=month_get(tile,m,s)
            if q is not None:q["month"]=m;rows.append(q)
        except Exception as e:meta={"status":"ERROR","error":repr(e)[:300]}
        ledger.append({"tile":tile,"month":m,**meta})
        if len(ledger)%50==0:print("CHRONOLOGY_PROGRESS "+json.dumps({"shard":args.shard,"ledger":len(ledger),"last":ledger[-1]}),flush=True)
    pd.concat(selected,ignore_index=True).to_csv(o/"selected.csv",index=False)
    if rows:pd.concat(rows,ignore_index=True).to_csv(o/"monthly.csv",index=False)
    (o/"ledger.json").write_text(json.dumps(ledger,indent=2))
pd.DataFrame(ledger).to_csv(o/"ledger.csv",index=False)
if selected:pd.concat(selected,ignore_index=True).to_csv(o/"selected.csv",index=False)
if rows:pd.concat(rows,ignore_index=True).to_csv(o/"monthly.csv",index=False)
print("CHRONOLOGY_SHARD "+json.dumps({"shard":args.shard,"tiles":len(keys),"status":pd.Series([x["status"] for x in ledger]).value_counts().to_dict(),"rows":sum(len(x) for x in rows)}),flush=True)
