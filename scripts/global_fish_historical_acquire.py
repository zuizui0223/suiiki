"""Selective GLAD historical observed water-percent block requests, with missingness retained."""
import argparse,json,re
from pathlib import Path
import numpy as np,pandas as pd,requests,rasterio
from rasterio.windows import Window
from urllib.parse import quote
pa=argparse.ArgumentParser();pa.add_argument("--shard",type=int,required=True);a=pa.parse_args()
o=Path("historical_obs");o.mkdir(exist_ok=True)
p=pd.read_csv("historical_frame/requests.csv");tiles=sorted(p.tile.unique())[a.shard::24];session=requests.Session()
rows=[];ledger=[];prefixes={}
r=session.get("https://storage.googleapis.com/storage/v1/b/earthenginepartners-hansen/o",params={"prefix":"water/individualMonthMaps/","delimiter":"/","maxResults":1000},timeout=60);r.raise_for_status();j=r.json();assert not j.get("nextPageToken")
for k in j.get("prefixes",[]):
    m=re.fullmatch(r"water/individualMonthMaps/(\d+)([NS])_(\d+)([EW])/",k)
    if m:
        y=int(m[1])*(-1 if m[2]=="S" else 1);x=int(m[3])*(-1 if m[4]=="W" else 1)
        key=f"{abs(y)}{'N' if y>=0 else 'S'}_{abs(x)}{'E' if x>=0 else 'W'}"
        assert key not in prefixes;prefixes[key]=k
assert prefixes
for tile in tiles:
    q=p[p.tile.eq(tile)];prefix=prefixes.get(tile)
    if prefix is None:
        ledger.extend({"tile":tile,"month":m,"status":"NO_TILE"} for m in q.month.unique());continue
    args={"prefix":prefix,"maxResults":1000};objects={}
    try:
        while True:
            r=session.get("https://storage.googleapis.com/storage/v1/b/earthenginepartners-hansen/o",params=args,timeout=60);r.raise_for_status();v=r.json()
            objects.update({z["name"]:z for z in v.get("items",[])})
            token=v.get("nextPageToken")
            if not token:break
            args["pageToken"]=token
    except Exception as e:
        ledger.extend({"tile":tile,"month":m,"status":"CATALOG_ERROR","error":repr(e)[:240]} for m in q.month.unique());continue
    for month,g in q.groupby("month"):
        key=prefix+month+"_percent.tif";z=objects.get(key)
        if z is None:ledger.append({"tile":tile,"month":month,"status":"NOT_FOUND"});continue
        uri="https://storage.googleapis.com/earthenginepartners-hansen/"+quote(key,safe="/")+"?generation="+z["generation"]
        try:
            with rasterio.Env(GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR",GDAL_HTTP_TIMEOUT="60",GDAL_HTTP_MAX_RETRY="2"):
                with rasterio.open("/vsicurl/"+uri) as src:
                    assert src.count==1 and src.crs.to_epsg()==4326 and src.dtypes[0]=="uint8"
                    assert .0001<src.transform.a<.001 and .0001<-src.transform.e<.001
                    rr,cc=src.index(g.lon.to_numpy(),g.lat.to_numpy());rh=[]
                    for k,(i,j) in enumerate(zip(rr,cc)):
                        rec={"series":g.iloc[k].series,"month":month,"tile":tile}
                        for radius in [5,15]:
                            if i-radius<0 or j-radius<0 or i+radius>=src.height or j+radius>=src.width:
                                rec[f"coverage_{radius}"]=0.;rec[f"water_{radius}"]=None;continue
                            v=src.read(1,window=Window(j-radius,i-radius,2*radius+1,2*radius+1));assert np.isin(v,np.r_[0:101,255]).all()
                            known=v!=255;rec[f"coverage_{radius}"]=float(known.mean());rec[f"water_{radius}"]=float(v[known].mean()/100) if known.any() else None
                        rh.append(rec)
                    rows.extend(rh)
            ledger.append({"tile":tile,"month":month,"status":"OK","generation":z["generation"],"rows":len(rh)})
        except Exception as e:ledger.append({"tile":tile,"month":month,"status":"ERROR","error":repr(e)[:240]})
        if len(ledger)%100==0:print("HISTORICAL_WATER_PROGRESS "+json.dumps({"shard":a.shard,"files":len(ledger),"rows":len(rows)}),flush=True)
    pd.DataFrame(rows,columns=["series","month","tile","coverage_5","water_5","coverage_15","water_15"]).to_csv(o/"observations.csv",index=False)
    (o/"ledger.json").write_text(json.dumps(ledger))
pd.DataFrame(rows,columns=["series","month","tile","coverage_5","water_5","coverage_15","water_15"]).to_csv(o/"observations.csv",index=False)
(o/"ledger.json").write_text(json.dumps(ledger));print("HISTORICAL_WATER_SHARD "+json.dumps({"shard":a.shard,"files":len(ledger),"ok":sum(v["status"]=="OK" for v in ledger),"rows":len(rows)}),flush=True)
