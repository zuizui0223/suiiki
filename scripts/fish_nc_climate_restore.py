"""Recreate the exact WorldClim covariates locally from their publishers.

Neither downloaded raster/polygon archives nor extracted climate values belong
in a distributable reproduction kit. The expected SHA-256 comes from the
original run 52453879845, not from the newly downloaded archive.
"""
from pathlib import Path
import argparse, hashlib, json, tempfile, zipfile, time
import requests
import numpy as np
import pandas as pd
import geopandas as gpd
import rasterio
from rasterio.mask import mask

POLYGON_URL="https://ndownloader.figshare.com/files/8964583"
POLYGON_SHA="27a98c143876a446136c7dbeb9d091981ad5b9ad14de16bcf350746c3e47ffba"
CLIMATE_URL="https://geodata.ucdavis.edu/climate/worldclim/2_1/base/wc2.1_10m_bio.zip"
BIO=[1,4,12,15]

def sha(path):
    with Path(path).open("rb") as handle:
        return hashlib.file_digest(handle,"sha256").hexdigest()

def download(url,path,expected):
    assert len(expected)==64 and all(c in "0123456789abcdef" for c in expected), "Missing original digest"
    for i in range(3):
        try:
            with requests.get(url,stream=True,timeout=(30,180)) as response:
                response.raise_for_status()
                with path.open("wb") as handle:
                    for chunk in response.iter_content(1024*1024):
                        if chunk: handle.write(chunk)
            break
        except (requests.RequestException,OSError):
            if i==2: raise
            time.sleep(2**i)
    actual=sha(path)
    if actual!=expected:
        raise ValueError(f"Archive does not match original SHA-256: {url}; {actual}")
    return {"url":url,"bytes":path.stat().st_size,"sha256":actual}

def restore(basin_csv,source_receipt,out,receipt):
    target=pd.read_csv(basin_csv,usecols=["basin"])
    assert len(target)==361 and target.basin.is_unique
    expected=json.loads(source_receipt.read_text())
    assert expected["url"]==CLIMATE_URL
    with tempfile.TemporaryDirectory(prefix="suiiki-climate-") as tmp:
        tmp=Path(tmp); bp=tmp/"basins.zip"; cp=tmp/"climate.zip"
        sources={"basins":download(POLYGON_URL,bp,POLYGON_SHA),
                 "climate":download(CLIMATE_URL,cp,expected["sha256"])}
        with zipfile.ZipFile(bp) as z:
            for ext in ["shp","shx","dbf","prj","cpg"]:
                name="Basin042017_3119."+ext
                (tmp/name).write_bytes(z.read(name))
        g=gpd.read_file(tmp/"Basin042017_3119.shp")
        assert len(g)==3119 and g.BasinName.is_unique and g.crs.to_epsg()==4326
        g=g.set_index("BasinName").loc[target.basin].reset_index()
        rows=[{"basin":v} for v in g.BasinName]
        with zipfile.ZipFile(cp) as z:
            names=[n for n in z.namelist() if n.endswith(".tif")]
            assert len(names)==19 and set(names)==set(expected["members"])
            for k in BIO:
                name=next(n for n in names if n.endswith("_"+str(k)+".tif"))
                raster=tmp/Path(name).name
                raster.write_bytes(z.read(name))
                with rasterio.open(raster) as ds:
                    assert ds.crs.to_epsg()==4326 and abs(ds.res[0]-1/6)<1e-5
                    for i,gg in enumerate(g.geometry):
                        if gg.is_empty or not gg.is_valid or gg.bounds[2]-gg.bounds[0]>=180: continue
                        try: ar,tf=mask(ds,[gg],crop=True,filled=False,indexes=1)
                        except ValueError: continue
                        y,x=np.where(~np.ma.getmaskarray(ar)&np.isfinite(ar.data))
                        if not len(y): continue
                        lat=tf.f+(y+.5)*tf.e
                        rows[i]["bio"+str(k)]=float(np.average(ar.data[y,x],weights=np.cos(np.deg2rad(lat))))
                        rows[i]["bio"+str(k)+"_cells"]=len(y)
                raster.unlink()
        d=pd.DataFrame(rows)
        assert d[["bio"+str(x) for x in BIO]].notna().all().all()
        d["low_precip"]=-np.log1p(d.bio12)
        out.parent.mkdir(parents=True,exist_ok=True)
        d.to_csv(out,index=False)
        result={"status":"passed","basins":len(d),"sources":sources,
                "method":"Original WorldClim 2.1 10-arcmin raster centre-in-polygon, cosine latitude weighting; same original archives; 361-basin subset",
                "source_restoration_only":True}
        receipt.write_text(json.dumps(result,indent=2)+"\n")
        print("CLIMATE_RESTORED",json.dumps(result),flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--basins",type=Path,required=True)
    p.add_argument("--source-receipt",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--receipt",type=Path,required=True)
    a=p.parse_args();restore(a.basins,a.source_receipt,a.output,a.receipt)
