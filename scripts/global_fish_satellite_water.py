"""Public GSW v1.5 occurrence preflight; frozen fish basins, no biological outcomes opened.
Exact native-pixel center zonal tally on six deterministic pilot basins; full tile manifest.
"""
import hashlib,json,math,re,zipfile
from pathlib import Path
from urllib.parse import quote
import geopandas as gpd,numpy as np,pandas as pd,requests,rasterio
from rasterio.features import geometry_mask
from rasterio.windows import from_bounds,Window
from shapely.geometry import box,mapping
from pyproj import CRS
O=Path("surface_water");O.mkdir(exist_ok=True)
URL="https://s3.waw4-1.cloudferro.com/swift/v1/global-surface-water/"
session=requests.Session()
def save():
    (O/"summary.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
report={"source":URL,"product":"GSW v1.5 corrected water occurrence 1984–2024; 30 m Landsat, EC JRC/Google","source_page":"https://global-surface-water.appspot.com/download","citation":"Pekel et al. 2016 doi:10.1038/nature20584","scope":"Qualification only, not fish inference; occurrence is observation frequency, not duration or measured wetted area. Period does not exactly match GSIM 1981–2010.","listing":[],"tiles":[],"pilot":[]}
try:
    f=Path("raw_fish/figshare/5245072/data to Figshare.zip")
    with f.open("rb") as h:assert hashlib.file_digest(h,"sha256").hexdigest()=="27a98c143876a446136c7dbeb9d091981ad5b9ad14de16bcf350746c3e47ffba"
    with zipfile.ZipFile(f) as z:z.extractall("fish_original")
    b=gpd.read_file("fish_original/Basin042017_3119.shp").rename(columns={"BasinName":"basin","Ecoregion":"region"})
    assert len(b)==3119 and b.basin.is_unique and CRS(b.crs).equals(CRS("EPSG:4326"))
    d=pd.read_csv("macro_spatial/basin_macro_panel.csv",usecols=["basin","basin_coverage"])
    b=b.merge(d,on="basin",validate="one_to_one");assert len(b)==331
    # The source listing is authoritative: discover actual file names, no fabricated tile URLs.
    keys=[]
    pat=re.compile(r"(?i)occurrence_\d+[EW]_\d+[NS]_v1_5(?:_2024)?\.tif$")
    # Root listing is documented by JRC. The earlier guessed prefixes returned HTTP 204,
    # which says nothing about the dataset itself. Enumerate actual object keys with marker.
    marker=""
    for page in range(20):
        params={"limit":10000,"prefix":"download2024/Aggregated/VER1-5/"}
        if marker:params["marker"]=marker
        r=session.get(URL,params=params,timeout=90)
        lines=[v.strip() for v in r.text.splitlines() if v.strip()] if r.ok else []
        report["listing"].append({"page":page,"marker":marker,"status":r.status_code,"bytes":len(r.content),"count":len(lines),"head":lines[:2],"tail":lines[-2:]})
        save()
        if not r.ok or not lines:break
        with (O/"aggregated_catalog.txt").open("a") as fh:fh.write("\n".join(lines)+"\n")
        keys.extend(k for k in lines if pat.search(k))
        if lines[-1]==marker or (marker and lines[-1]<=marker):raise RuntimeError("Nonadvancing source pagination")
        marker=lines[-1]
    (O/"occurrence_keys.txt").write_text("\n".join(sorted(set(keys)))+"\n")
    # Inspect the publisher's official downloader for endpoint documentation only,
    # never run externally downloaded code. Record if the occurrence objects are elsewhere.
    if not keys:
        url="https://storage.googleapis.com/water-world/downloads_ancillary/Download_WaterData_Python3.zip"
        try:
            import io
            r=session.get(url,timeout=60);r.raise_for_status()
            assert len(r.content)<10_000_000
            report["official_downloader"]={"sha256":hashlib.sha256(r.content).hexdigest(),"bytes":len(r.content)}
            with zipfile.ZipFile(io.BytesIO(r.content)) as z:
                report["official_downloader"]["members"]=z.namelist()
                for name in z.namelist():
                    if name.endswith((".py",".txt",".md")) and z.getinfo(name).file_size<500000:
                        txt=z.read(name).decode("utf-8",errors="replace")
                        (O/("official_"+Path(name).name)).write_text(txt)
                        report["official_downloader"].setdefault("relevant_lines",[]).extend([line[:500] for line in txt.splitlines() if re.search(r"occurrence|https://|cloudferro",line,re.I)][:30])
        except Exception as e:report["official_downloader_error"]=repr(e)
        save()
    tiles={}
    for k in sorted(set(keys)):
        m=re.search(r"(?i)occurrence_(\d+)([EW])_(\d+)([NS])_v1_5(?:_2024)?\.tif$",k)
        x=int(m[1])*(-1 if m[2].upper()=="W" else 1)
        y=int(m[3])*(-1 if m[4].upper()=="S" else 1)
        assert (x,y) not in tiles
        tiles[x,y]=k
    report["listed_tiles"]=len(tiles);save()
    if not tiles:raise RuntimeError("No v1.5 occurrence keys in source prefix listing")
    # Tile names use the northwest corner. Validate against raster bounds before any tally.
    tilebox={k:box(k[0],k[1]-10,k[0]+10,k[1]) for k in tiles}
    rows=[]
    for v in b.itertuples():
        for xy,g in tilebox.items():
            if v.geometry.intersects(g) and v.geometry.intersection(g).area>0:
                rows.append({"basin":v.basin,"region":v.region,"lon":xy[0],"lat":xy[1],"key":tiles[xy]})
    mm=pd.DataFrame(rows);mm.to_csv(O/"basin_tile_manifest.csv",index=False)
    report["manifest"]={"pairs":len(mm),"basins":int(mm.basin.nunique()),"tiles":int(mm.key.nunique())}
    b["area_km2"]=b.to_crs("EPSG:6933").area/1e6
    p=[]
    # Deterministic largest-coverage frame; choose smallest whole-tile basin per region,
    # avoiding outcome-based sample choices and limiting the initial native-resolution cost.
    for region,g in b[b.basin_coverage.ge(.5)].groupby("region"):
        for v in g.sort_values(["area_km2","basin"]).itertuples():
            cand=mm[mm.basin.eq(v.basin)]
            if len(cand)!=1:continue
            row=cand.iloc[0];xy=(int(row.lon),int(row.lat))
            if tilebox[xy].covers(v.geometry):
                p.append((v,xy));break
    report["selected_pilots"]=[{"basin":v.basin,"region":v.region,"area_km2":float(v.area_km2),"key":tiles[xy]} for v,xy in p]
    save()
    if not p:raise RuntimeError("No whole-tile pilot basins")
    downloaded=0
    for v,xy in p:
        key=tiles[xy];url=URL+quote(key,safe="/")
        path=O/"tmp.tif"
        result={"basin":v.basin,"region":v.region,"key":key,"area_km2":float(v.area_km2)}
        try:
            with session.get(url,stream=True,timeout=(30,90)) as r:
                r.raise_for_status();h=hashlib.sha256();n=0
                with path.open("wb") as f:
                    for c in r.iter_content(1<<20):
                        n+=len(c);downloaded+=len(c)
                        if n>400_000_000 or downloaded>1_500_000_000:raise RuntimeError("Pilot download budget exceeded")
                        h.update(c);f.write(c)
            result.update(bytes=n,sha256=h.hexdigest())
            with rasterio.open(path) as src:
                assert src.count==1 and src.crs==rasterio.crs.CRS.from_epsg(4326)
                assert np.max(np.abs(np.array(src.bounds)-np.array(tilebox[xy].bounds)))<.001,(src.bounds,tilebox[xy].bounds)
                assert src.transform.b==0 and src.transform.d==0 and src.transform.a>0 and src.transform.e<0
                assert .0001<src.transform.a<.001
                w=from_bounds(*v.geometry.bounds,transform=src.transform)
                c0=max(0,int(math.floor(w.col_off)));c1=min(src.width,int(math.ceil(w.col_off+w.width)))
                r0=max(0,int(math.floor(w.row_off)));r1=min(src.height,int(math.ceil(w.row_off+w.height)))
                counts=np.zeros(256,dtype=np.int64);areas=np.zeros(256,float);masked_area=0.;total_area=0.
                # Pixel-center assignment, exact raster values; authalic-sphere geographic pixel areas.
                for rr in range(r0,r1,256):
                    win=Window(c0,rr,c1-c0,min(256,r1-rr));tr=src.window_transform(win)
                    a=src.read(1,window=win);valid=src.read_masks(1,window=win)>0
                    inside=geometry_mask([mapping(v.geometry)],a.shape,tr,invert=True)
                    assert a.dtype==np.uint8
                    top=tr.f+tr.e*np.arange(a.shape[0])
                    rowarea=(6371.00718**2)*np.deg2rad(tr.a)*(np.sin(np.deg2rad(top))-np.sin(np.deg2rad(top+tr.e)))
                    wt=np.broadcast_to(rowarea[:,None],a.shape)
                    total_area+=float(wt[inside].sum());masked_area+=float(wt[inside&~valid].sum())
                    ix=inside&valid
                    counts+=np.bincount(a[ix],minlength=256)
                    areas+=np.bincount(a[ix],weights=wt[ix],minlength=256)
                weird=int(counts[101:255].sum());assert weird==0,"Occurrence values >100"
                water=float(areas[1:101].sum())
                result.update(status="QUALIFIED" if water>0 else "NO_DETECTED_WATER",raster_bounds=list(src.bounds),pixel_size=list(src.res),nodata=src.nodata,pixel_center_area_km2=total_area,masked_area_km2=masked_area,code255_area_km2=float(areas[255]),water_detected_km2=water,occurrence_1_89_km2=float(areas[1:90].sum()),occurrence_90_100_km2=float(areas[90:101].sum()),occurrence_1_89_fraction=float(areas[1:90].sum()/water) if water>0 else None,occurrence_weighted_mean=float(np.arange(1,101)@areas[1:101]/water) if water>0 else None,area_histogram_km2=areas.tolist())
        except Exception as e:result.update(status="ERROR",error=repr(e))
        finally:
            path.unlink(missing_ok=True);report["pilot"].append(result);save()
        print("SURFACE_WATER_PILOT "+json.dumps({k:x for k,x in result.items() if k!="area_histogram_km2"},allow_nan=False),flush=True)
    report["qualified_pilots"]=sum(x["status"]=="QUALIFIED" for x in report["pilot"])
except Exception as e:
    report["error"]=repr(e)
finally:
    save();print("SURFACE_WATER_PREFLIGHT "+json.dumps({k:v for k,v in report.items() if k!="pilot"},allow_nan=False),flush=True)
if report.get("qualified_pilots",0)==0:raise SystemExit(1)
