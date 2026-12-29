"""Actual Landsat-derived monthly water percentage pilot for 6 regions.
Four prespecified snapshots (January/July 2000 and 2010) within gauge reference period.
Not a full seasonality estimate and not a fish-association test.
"""
import hashlib,json,math,re,zipfile
from pathlib import Path
from urllib.parse import quote
import geopandas as gpd,numpy as np,pandas as pd,requests,rasterio
from rasterio.features import geometry_mask
from rasterio.windows import from_bounds,Window
from shapely.geometry import box,mapping
from pyproj import CRS
o=Path("glad_monthly");o.mkdir(exist_ok=True)
api="https://storage.googleapis.com/storage/v1/b/earthenginepartners-hansen/o"
session=requests.Session()
report={"source":"https://glad.umd.edu/dataset/global-surface-water-dynamics/","scope":"Four fixed months, 2000-01/07 and 2010-01/07; observation-weighted wet fraction, not instantaneous wetted area; no fish outcomes opened.","selected":[],"results":[]}
def save():
    (o/"summary.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
def listing(prefix,delimiter=None):
    args={"prefix":prefix,"maxResults":1000}
    if delimiter:args["delimiter"]=delimiter
    out={"prefixes":[],"items":[]};seen=set()
    for page in range(30):
        r=session.get(api,params=args,timeout=60);r.raise_for_status()
        j=r.json();out["prefixes"].extend(j.get("prefixes",[]));out["items"].extend(j.get("items",[]))
        token=j.get("nextPageToken")
        if not token:
            out["prefixes"]=sorted(set(out["prefixes"]))
            out["items"]=list({x["name"]:x for x in out["items"]}.values())
            return out
        if token in seen:raise RuntimeError("Repeated GLAD catalog continuation token")
        seen.add(token);args["pageToken"]=token
    raise RuntimeError("GLAD catalog exceeds 30 pages")
try:
    f=Path("raw_fish/figshare/5245072/data to Figshare.zip")
    with f.open("rb") as h:assert hashlib.file_digest(h,"sha256").hexdigest()=="27a98c143876a446136c7dbeb9d091981ad5b9ad14de16bcf350746c3e47ffba"
    with zipfile.ZipFile(f) as z:z.extractall("fish_original")
    b=gpd.read_file("fish_original/Basin042017_3119.shp").rename(columns={"BasinName":"basin","Ecoregion":"region"})
    assert len(b)==3119 and b.basin.is_unique and CRS(b.crs).equals(CRS("EPSG:4326"))
    d=pd.read_csv("macro_spatial/basin_macro_panel.csv",usecols=["basin","basin_coverage"])
    b=b.merge(d,on="basin",validate="one_to_one");assert len(b)==331
    b["area_km2"]=b.to_crs("EPSG:6933").area/1e6
    tiles={}
    for prefix in listing("water/individualMonthMaps/","/").get("prefixes",[]):
        m=re.fullmatch(r"water/individualMonthMaps/(\d+)([NS])_(\d+)([EW])/",prefix)
        if not m:continue
        y=int(m[1])*(-1 if m[2]=="S" else 1);x=int(m[3])*(-1 if m[4]=="W" else 1)
        tiles[prefix]=box(x,y-10,x+10,y)
    assert len(tiles)>0
    report["catalog_tiles"]=len(tiles)
    # Same area-based rule as GSW; if GSW pilot chosen, prioritize the exact same basin.
    gsw=Path("preflight/surface_water/summary.json")
    prefer=set()
    if gsw.exists():prefer={x["basin"] for x in json.loads(gsw.read_text()).get("selected_pilots",[])}
    p=[]
    for region,g in b[b.basin_coverage.ge(.5)].groupby("region"):
        g=g.assign(preferred=g.basin.isin(prefer))
        for v in g.sort_values(["preferred","area_km2","basin"],ascending=[False,True,True]).itertuples():
            matches=[k for k,t in tiles.items() if t.covers(v.geometry)]
            if len(matches)==1:
                p.append((v,matches[0]));break
    report["selected"]=[{"basin":v.basin,"region":v.region,"area_km2":float(v.area_km2),"prefix":k,"gsw_paired":v.basin in prefer} for v,k in p];save()
    downloaded=0
    for v,k in p:
        objects={x["name"]:x for x in listing(k).get("items",[])}
        for date in ["2000_01","2000_07","2010_01","2010_07"]:
            name=k+date+"_percent.tif"
            row={"basin":v.basin,"region":v.region,"month":date,"key":name,"area_km2":float(v.area_km2)}
            path=o/"tmp.tif"
            try:
                if name not in objects:raise RuntimeError("Missing actual catalog object")
                item=objects[name];row["generation"]=item.get("generation")
                size=int(item["size"])
                if size>250_000_000 or downloaded+size>2_000_000_000:raise RuntimeError("Prespecified pilot download budget exceeded")
                url="https://storage.googleapis.com/earthenginepartners-hansen/"+quote(name,safe="/")
                with session.get(url,params={"generation":item["generation"]},stream=True,timeout=(30,90)) as r:
                    r.raise_for_status();h=hashlib.sha256();n=0
                    with path.open("wb") as f:
                        for c in r.iter_content(1<<20):
                            n+=len(c);downloaded+=len(c)
                            if n>size or downloaded>2_000_000_000:raise RuntimeError("Unexpected response size")
                            h.update(c);f.write(c)
                assert n==size;row.update(bytes=n,sha256=h.hexdigest())
                with rasterio.open(path) as src:
                    assert src.count==1 and src.crs==rasterio.crs.CRS.from_epsg(4326)
                    assert np.max(np.abs(np.array(src.bounds)-np.array(tiles[k].bounds)))<.001,(src.bounds,tiles[k].bounds)
                    assert src.transform.b==0 and src.transform.d==0 and src.transform.a>0 and src.transform.e<0
                    w=from_bounds(*v.geometry.bounds,transform=src.transform)
                    c0=max(0,int(math.floor(w.col_off)));c1=min(src.width,int(math.ceil(w.col_off+w.width)))
                    r0=max(0,int(math.floor(w.row_off)));r1=min(src.height,int(math.ceil(w.row_off+w.height)))
                    total=0.;valid_area=0.;wet=0.;detected=0.
                    for rr in range(r0,r1,256):
                        win=Window(c0,rr,c1-c0,min(256,r1-rr));tr=src.window_transform(win)
                        a=src.read(1,window=win);inside=geometry_mask([mapping(v.geometry)],a.shape,tr,invert=True)
                        valid=inside&(src.read_masks(1,window=win)>0)&(a!=255)
                        assert np.all((a[valid]>=0)&(a[valid]<=100)),np.unique(a[valid])
                        top=tr.f+tr.e*np.arange(a.shape[0])
                        area=6371.00718**2*np.deg2rad(tr.a)*(np.sin(np.deg2rad(top))-np.sin(np.deg2rad(top+tr.e)))
                        wt=np.broadcast_to(area[:,None],a.shape)
                        total+=float(wt[inside].sum());valid_area+=float(wt[valid].sum())
                        wet+=float((wt[valid]*a[valid]/100).sum());detected+=float(wt[valid&(a>0)].sum())
                    coverage=valid_area/total if total>0 else 0
                    row.update(status="QUALIFIED" if coverage>=.8 else "LOW_OBSERVED_COVERAGE",pixel_center_area_km2=total,observed_area_km2=valid_area,observed_fraction=coverage,water_percent_weighted_km2=wet,any_water_detection_km2=detected,wet_fraction_observed=wet/valid_area if valid_area else None,pixel_size=list(src.res))
            except Exception as e:row.update(status="ERROR",error=repr(e))
            finally:path.unlink(missing_ok=True);report["results"].append(row);save()
            print("GLAD_MONTHLY "+json.dumps(row,allow_nan=False),flush=True)
    report["qualified_months"]=sum(x["status"]=="QUALIFIED" for x in report["results"])
    report["complete_pilot_basins"]=len({x["basin"] for x in report["results"] if x["status"]=="QUALIFIED" and sum(y["basin"]==x["basin"] and y["status"]=="QUALIFIED" for y in report["results"])==4})
except Exception as e:report["error"]=repr(e)
finally:save();print("GLAD_MONTHLY_SUMMARY "+json.dumps({k:v for k,v in report.items() if k!="results"},allow_nan=False),flush=True)
if not report.get("qualified_months"):raise SystemExit(1)
