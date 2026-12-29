"""Native-resolution GSW v1.5 occurrence water-refuge proximity grid tally across expanded native fish basin frame.
Per-tile manifests, exact coverage bookkeeping, no outcomes opened.
"""
import argparse,hashlib,json,math,zipfile,time
from pathlib import Path
from urllib.parse import quote
import geopandas as gpd,numpy as np,pandas as pd,requests,rasterio
from rasterio.features import geometry_mask
from rasterio.windows import from_bounds,Window
from shapely.geometry import box,mapping
from pyproj import CRS
a=argparse.ArgumentParser();a.add_argument("--shard",type=int,required=True);a.add_argument("--shards",type=int,default=24);args=a.parse_args()
assert 0<=args.shard<args.shards
o=Path("gsw_parts");o.mkdir(exist_ok=True)
m=pd.read_csv("gsw_all_manifest/basin_tile_manifest.csv")
q0=pd.read_csv("gsw_all/basin_water_occurrence.csv");q0=q0[q0.status.eq("QUALIFIED")]
assert len(q0)==3103
m=m[m.basin.isin(q0.basin)].copy()
assert m.basin.nunique()==3103
basin_id={k:i for i,k in enumerate(sorted(m.basin.unique()))}
cell_dir=o/"cells";cell_dir.mkdir(exist_ok=True)
catalog=set(Path("preflight/surface_water/aggregated_catalog.txt").read_text().splitlines())
assert set(m.key)<=catalog and not m.duplicated(["basin","key"]).any()
f=Path("raw_fish/figshare/5245072/data to Figshare.zip")
with f.open("rb") as h:assert hashlib.file_digest(h,"sha256").hexdigest()=="27a98c143876a446136c7dbeb9d091981ad5b9ad14de16bcf350746c3e47ffba"
with zipfile.ZipFile(f) as z:z.extractall("fish_original")
b=gpd.read_file("fish_original/Basin042017_3119.shp").rename(columns={"BasinName":"basin"})
assert len(b)==3119 and b.basin.is_unique and CRS(b.crs).equals(CRS("EPSG:4326"))
b=b[b.basin.isin(m.basin)].set_index("basin")
b["basin_area_km2"]=b.to_crs("EPSG:6933").area/1e6
keys=sorted(m.key.unique())[args.shard::args.shards]
assert len(keys)>0
session=requests.Session();rows=[];tiles=[]
def checkpoint():
    pd.DataFrame(rows).to_csv(o/"parts.csv",index=False)
    (o/"tiles.json").write_text(json.dumps({"shard":args.shard,"expected_tiles":keys,"processed":tiles},indent=2,allow_nan=False)+"\n")
def tally(src,g,cell_path):
    w=from_bounds(*g.bounds,transform=src.transform)
    c0=max(0,int(math.floor(w.col_off)));c1=min(src.width,int(math.ceil(w.col_off+w.width)))
    r0=max(0,int(math.floor(w.row_off)));r1=min(src.height,int(math.ceil(w.row_off+w.height)))
    out=dict.fromkeys(["total_area","detected","stable","dynamic","occ_sum","invalid"],0.)
    if c1<=c0 or r1<=r0:
        np.savez_compressed(cell_path,ids=np.zeros(0,np.int64),stable=np.zeros(0),dynamic=np.zeros(0))
        return out
    # Global 0.01 degree bins by native pixel centers; all area sums from native pixels.
    col=np.floor((src.transform.c+src.transform.a*(np.arange(c0,c1)+.5)+180)*100).astype(np.int64)
    row=np.floor((src.transform.f+src.transform.e*(np.arange(r0,r1)+.5)+90)*100).astype(np.int64)
    assert col.min()>=0 and col.max()<36000 and row.min()>=0 and row.max()<18000
    xmin=col.min();ymin=row.min();nx=int(col.max()-xmin+1);ny=int(row.max()-ymin+1)
    stable=np.zeros(nx*ny);dynamic=np.zeros(nx*ny)
    for rr in range(r0,r1,128):
        win=Window(c0,rr,c1-c0,min(128,r1-rr));tr=src.window_transform(win)
        a=src.read(1,window=win);valid=(src.read_masks(1,window=win)>0)&(a!=255)
        assert a.dtype==np.uint8
        inside=geometry_mask([mapping(g)],a.shape,tr,invert=True)
        assert not np.any(inside&valid&(a>100))
        top=tr.f+tr.e*np.arange(a.shape[0])
        rowarea=6371.00718**2*np.deg2rad(tr.a)*(np.sin(np.deg2rad(top))-np.sin(np.deg2rad(top+tr.e)))
        wt=np.broadcast_to(rowarea[:,None],a.shape)
        wet=inside&valid&(a>0);hi=wet&(a>=90);lo=wet&(a<90)
        for k,ix in [("total_area",inside),("detected",wet),("stable",hi),("dynamic",lo),("invalid",inside&~valid)]:
            out[k]+=float(wt[ix].sum())
        out["occ_sum"]+=float((wt[wet]*a[wet]).sum()/100)
        ir=row[rr-r0:rr-r0+a.shape[0]]-ymin;ic=col-xmin
        rmin=int(ir.min());nr=int(ir.max()-rmin+1)
        for dst,mask in [(stable,hi),(dynamic,lo)]:
            if mask.any():
                iy,ix=np.nonzero(mask);ids=(ir[iy]-rmin)*nx+ic[ix]
                dst[rmin*nx:(rmin+nr)*nx]+=np.bincount(ids,weights=wt[iy,ix],minlength=nr*nx)
    assert np.isclose(stable.sum(),out["stable"],rtol=1e-8,atol=1e-8)
    assert np.isclose(dynamic.sum(),out["dynamic"],rtol=1e-8,atol=1e-8)
    q=np.flatnonzero((stable+dynamic)>0)
    ids=(q//nx+ymin)*36000+(q%nx+xmin)
    np.savez_compressed(cell_path,ids=ids,stable=stable[q],dynamic=dynamic[q])
    return out
def download_once(key,path):
    url="https://s3.waw4-1.cloudferro.com/swift/v1/global-surface-water/"+quote(key,safe="/")
    with session.get(url,stream=True,timeout=(30,120)) as r:
        r.raise_for_status();h=hashlib.sha256();n=0
        with path.open("wb") as f:
            for c in r.iter_content(1<<20):
                n+=len(c)
                if n>700_000_000:raise RuntimeError("Per-tile download budget exceeded")
                h.update(c);f.write(c)
    return {"key":key,"bytes":n,"sha256":h.hexdigest()}
def download(key,path):
    for attempt in range(3):
        try:return download_once(key,path)
        except (requests.ConnectionError,requests.Timeout,requests.HTTPError) as e:
            if isinstance(e,requests.HTTPError) and e.response is not None and e.response.status_code not in (408,429,500,502,503,504):raise
            if attempt==2:raise
            path.unlink(missing_ok=True);time.sleep(2**attempt*5)
for key in keys:
    q=m[m.key.eq(key)];x=int(q.lon.iloc[0]);y=int(q.lat.iloc[0]);gbox=box(x,y-10,x+10,y)
    assert q.lon.nunique()==q.lat.nunique()==1
    t={"key":key,"basins":len(q)};path=o/"occ.tif"
    done=set()
    try:
        t["occurrence"]=download(key,path)
        with rasterio.Env(GDAL_CACHEMAX=64*1024*1024):
            with rasterio.open(path) as src:
                assert src.count==1 and src.crs==rasterio.crs.CRS.from_epsg(4326)
                assert np.max(np.abs(np.array(src.bounds)-np.array(gbox.bounds)))<.001
                assert src.transform.b==0 and src.transform.d==0 and src.transform.a>0 and src.transform.e<0
                for v in q.itertuples():
                    row={"basin":v.basin,"region":v.region,"key":key,"basin_area_km2":float(b.loc[v.basin,"basin_area_km2"])}
                    try:
                        g=b.loc[v.basin,"geometry"].intersection(gbox)
                        assert not g.is_empty and g.is_valid
                        cell_path=cell_dir/f"{basin_id[v.basin]}_{x}_{y}.npz"
                        vals=tally(src,g,cell_path)
                        row.update(status="OK",cell_file=cell_path.name,**vals)
                    except Exception as e:row.update(status="ERROR",error=repr(e))
                    rows.append(row);done.add(v.basin)
        t["status"]="PROCESSED"
    except Exception as e:t.update(status="ERROR",error=repr(e))
    finally:
        for v in q.itertuples():
            if v.basin not in done:rows.append({"basin":v.basin,"region":v.region,"key":key,"basin_area_km2":float(b.loc[v.basin,"basin_area_km2"]),"status":"ERROR","error":t.get("error","Tile not processed")})
        path.unlink(missing_ok=True);tiles.append(t);checkpoint()
    print("GSW_REFUGE_TILE "+json.dumps(t,allow_nan=False),flush=True)
print("GSW_REFUGE_SHARD "+json.dumps({"shard":args.shard,"tiles":len(tiles),"parts":len(rows),"qualified_parts":sum(x["status"]=="OK" for x in rows)}),flush=True)
