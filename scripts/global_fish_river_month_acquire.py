"""Retrieve official JRC monthly history windows; no-observation stays unknown."""
import argparse,json,tempfile,os
from pathlib import Path
import numpy as np,pandas as pd,requests,rasterio
from rasterio.windows import Window
BASE="https://s3.waw4-1.cloudferro.com/swift/v1/global-surface-water/download2024/monthlyhistory/VER1-5"
MONTHS=[f"{y}_{m:02}" for y in [2022,2023,2024] for m in range(1,13)]
def url(tile,month):
    return f"{BASE}/{month[:4]}/{month}/monthlyhistory_{tile}_v1_5_{month}.tif"
def read(src,g,tile):
    assert src.count==1 and src.crs.to_epsg()==4326 and src.dtypes[0]=="uint8"
    assert .00020<=src.transform.a<=.00035 and .00020<=-src.transform.e<=.00035 and src.transform.b==0 and src.transform.d==0
    r,c=rasterio.transform.rowcol(src.transform,g.lon.to_numpy(),g.lat.to_numpy())
    r=np.array(r);c=np.array(c)
    assert ((r>=-1)&(r<=src.height)&(c>=-1)&(c<=src.width)).all()
    r=np.clip(r,0,src.height-1);c=np.clip(c,0,src.width-1)
    idf=g[["basin","node"]].reset_index(drop=True)
    rr=[];cc=[];ii=[]
    for dr in [-1,0,1]:
        for dc in [-1,0,1]:
            y=r+dr;x=c+dc;ok=(y>=0)&(y<src.height)&(x>=0)&(x<src.width)
            rr.append(y[ok]);cc.append(x[ok]);ii.append(np.flatnonzero(ok))
    ix=np.concatenate(ii);q=idf.iloc[ix].reset_index(drop=True);q["row"]=np.concatenate(rr);q["col"]=np.concatenate(cc)
    q=q.drop_duplicates(["basin","node","row","col"]).reset_index(drop=True)
    bh,bw=src.block_shapes[0];q["br"]=q.row//bh;q["bc"]=q.col//bw
    val=np.empty(len(q),np.uint8)
    for (br,bc),v in q.groupby(["br","bc"],sort=False):
        y=int(br*bh);x=int(bc*bw);w=Window(x,y,min(bw,src.width-x),min(bh,src.height-y))
        a=src.read(1,window=w);z=a[v.row.to_numpy()-y,v.col.to_numpy()-x]
        assert np.isin(z,[0,1,2,255]).all()
        val[v.index.to_numpy()]=z
    q["valid"]=np.isin(val,[1,2]);q["wet"]=val==2;q["total"]=1
    out=q.groupby(["basin","node"],as_index=False)[["total","valid","wet"]].sum()
    return out,{"shape":list(src.shape),"block_shape":[bh,bw],"counts":{str(k):int(v) for k,v in zip(*np.unique(val,return_counts=True))}}
def get(tile,month,g):
    u=url(tile,month)
    with requests.get(u,headers={"Range":"bytes=0-1023"},stream=True,timeout=(20,60)) as r:
        status=r.status_code
        if status==404:return None,{"status":"NOT_FOUND","http":404}
        r.raise_for_status()
        if status==206:
            assert "Content-Range" in r.headers
            mode="range"
        elif status==200:
            size=int(r.headers.get("Content-Length",0));assert 0<size<=100_000_000,"Nonrange file exceeds 100MB budget"
            mode="download"
        else:raise RuntimeError(f"Unexpected status {status}")
    with rasterio.Env(GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR",CPL_VSIL_CURL_ALLOWED_EXTENSIONS=".tif",GDAL_HTTP_TIMEOUT="90",GDAL_HTTP_MAX_RETRY="2"):
        if mode=="range":
            with rasterio.open("/vsicurl/"+u) as src:out,meta=read(src,g,tile)
        else:
            with tempfile.TemporaryDirectory() as td:
                f=Path(td)/"source.tif";n=0
                with requests.get(u,stream=True,timeout=(30,90)) as r:
                    r.raise_for_status()
                    with f.open("wb") as h:
                        for ch in r.iter_content(1<<20):
                            n+=len(ch);assert n<=100_000_000;h.write(ch)
                with rasterio.open(f) as src:out,meta=read(src,g,tile)
    return out,{"status":"OK","mode":mode,**meta}
def main():
    pa=argparse.ArgumentParser();pa.add_argument("--shard",type=int,default=0);pa.add_argument("--shards",type=int,default=24);pa.add_argument("--preflight",action="store_true");a=pa.parse_args()
    o=Path("monthly_shard");o.mkdir(exist_ok=True)
    if a.preflight:
        p=pd.DataFrame([("test",0,0,12.,48.,"10E_50N"),("test",1,0,75.,18.,"70E_20N"),("test",2,0,-75.,-3.,"80W_0N")],columns=["basin","node","point","lon","lat","tile"])
        months=["2023_06","2023_12","2024_06"]
    else:p=pd.read_csv("monthly_points/points.csv");months=MONTHS
    selected=sorted(p.tile.unique()) if a.preflight else sorted(p.tile.unique())[a.shard::a.shards]
    ledger=[]
    for tile in selected:
        g=p[p.tile.eq(tile)];rows=[]
        for month in months:
            try:
                out,meta=get(tile,month,g)
                if out is not None:out["tile"]=tile;out["month"]=month;rows.append(out)
            except Exception as e:meta={"status":"ERROR","error":repr(e)[:400]}
            ledger.append({"tile":tile,"month":month,"url":url(tile,month),**meta})
            print("JRC_MONTHLY_FILE "+json.dumps(ledger[-1]),flush=True)
        if rows:pd.concat(rows,ignore_index=True).to_csv(o/f"{tile}.csv",index=False)
        (o/"ledger.json").write_text(json.dumps(ledger,indent=2)+"\n")
    (o/"ledger.json").write_text(json.dumps(ledger,indent=2)+"\n")
    summary={"tiles":len(selected),"requested":len(ledger),"ok":sum(x["status"]=="OK" for x in ledger),"statuses":pd.Series([x["status"] for x in ledger]).value_counts().to_dict()}
    print("JRC_MONTHLY_SHARD "+json.dumps(summary),flush=True)
    if a.preflight:assert summary["ok"]>0,"No official monthly raster opened; inspect receipt"
if __name__=="__main__":main()
