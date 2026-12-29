"""Native-resolution GSW v1.5 paired occurrence and recurrence area tally across expanded native fish basin frame.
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
m["rec_key"]=m.key.str.replace("/occurrence/occurrence_","/recurrence/recurrence_",regex=False)
catalog=set(Path("preflight/surface_water/aggregated_catalog.txt").read_text().splitlines())
assert (set(m.key)|set(m.rec_key))<=catalog and not m.duplicated(["basin","key"]).any()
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
def tally(src,rec,g):
    w=from_bounds(*g.bounds,transform=src.transform)
    c0=max(0,int(math.floor(w.col_off)));c1=min(src.width,int(math.ceil(w.col_off+w.width)))
    r0=max(0,int(math.floor(w.row_off)));r1=min(src.height,int(math.ceil(w.row_off+w.height)))
    names=["total_area","occ_water","rec_water","paired_water","occ_sum","rec_sum","low_occ_high_rec","low_occ_low_rec","occ_total_sum","oc_invalid","rec_invalid"]
    out=dict.fromkeys(names,0.)
    if c1<=c0 or r1<=r0:return out
    for rr in range(r0,r1,128):
        win=Window(c0,rr,c1-c0,min(128,r1-rr));tr=src.window_transform(win)
        a=src.read(1,window=win);b=rec.read(1,window=win)
        va=(src.read_masks(1,window=win)>0)&(a!=255);vb=(rec.read_masks(1,window=win)>0)&(b!=255)
        assert a.dtype==b.dtype==np.uint8
        inside=geometry_mask([mapping(g)],a.shape,tr,invert=True)
        assert not np.any(inside&va&(a>100)) and not np.any(inside&vb&(b>100))
        top=tr.f+tr.e*np.arange(a.shape[0])
        rowarea=6371.00718**2*np.deg2rad(tr.a)*(np.sin(np.deg2rad(top))-np.sin(np.deg2rad(top+tr.e)))
        wt=np.broadcast_to(rowarea[:,None],a.shape)
        oa=inside&va&(a>0);rb=inside&vb&(b>0);pair=oa&rb
        for k,ix in [("total_area",inside),("occ_water",oa),("rec_water",rb),("paired_water",pair),("oc_invalid",inside&~va),("rec_invalid",inside&~vb),("low_occ_high_rec",pair&(a<50)&(b>=90)),("low_occ_low_rec",pair&(a<50)&(b<90))]:
            out[k]+=float(wt[ix].sum())
        out["occ_sum"]+=float((wt[pair]*a[pair]).sum()/100)
        out["rec_sum"]+=float((wt[pair]*b[pair]).sum()/100)
        out["occ_total_sum"]+=float((wt[oa]*a[oa]).sum()/100)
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
    t={"key":key,"basins":len(q)};path=o/"occ.tif";path2=o/"rec.tif"
    done=set()
    try:
        assert q.rec_key.nunique()==1
        t["occurrence"]=download(key,path);t["recurrence"]=download(q.rec_key.iloc[0],path2)
        with rasterio.Env(GDAL_CACHEMAX=64*1024*1024):
            with rasterio.open(path) as src,rasterio.open(path2) as rec:
                assert rec.count==1 and rec.crs==src.crs and rec.transform==src.transform and rec.shape==src.shape
                assert src.count==1 and src.crs==rasterio.crs.CRS.from_epsg(4326)
                assert np.max(np.abs(np.array(src.bounds)-np.array(gbox.bounds)))<.001
                assert src.transform.b==0 and src.transform.d==0 and src.transform.a>0 and src.transform.e<0
                for v in q.itertuples():
                    row={"basin":v.basin,"region":v.region,"key":key,"basin_area_km2":float(b.loc[v.basin,"basin_area_km2"])}
                    try:
                        g=b.loc[v.basin,"geometry"].intersection(gbox)
                        assert not g.is_empty and g.is_valid
                        vals=tally(src,rec,g)
                        row.update(status="OK",**vals)
                    except Exception as e:row.update(status="ERROR",error=repr(e))
                    rows.append(row);done.add(v.basin)
        t["status"]="PROCESSED"
    except Exception as e:t.update(status="ERROR",error=repr(e))
    finally:
        for v in q.itertuples():
            if v.basin not in done:rows.append({"basin":v.basin,"region":v.region,"key":key,"basin_area_km2":float(b.loc[v.basin,"basin_area_km2"]),"status":"ERROR","error":t.get("error","Tile not processed")})
        path.unlink(missing_ok=True);path2.unlink(missing_ok=True);tiles.append(t);checkpoint()
    print("GSW_RECURRENCE_TILE "+json.dumps(t,allow_nan=False),flush=True)
print("GSW_RECURRENCE_SHARD "+json.dumps({"shard":args.shard,"tiles":len(tiles),"parts":len(rows),"qualified_parts":sum(x["status"]=="OK" for x in rows)}),flush=True)
