"""GLAD historical Landsat water percentages on actual RiverATLAS reach samples."""
import argparse,json,re
from pathlib import Path
from urllib.parse import quote
import numpy as np,pandas as pd,requests,rasterio
from rasterio.windows import Window
pa=argparse.ArgumentParser();pa.add_argument("--shard",type=int,default=0);pa.add_argument("--preflight",action="store_true");pa.add_argument("--part",type=int,required=True);pa.add_argument("--parts",type=int,default=16);a=pa.parse_args();assert 0<=a.part<a.parts and not a.preflight and a.shard==12
o=Path("net_obs");o.mkdir(exist_ok=True);p=pd.read_csv("network_frame/requests.csv");points=pd.read_csv("network_frame/reach_points.csv")
session=requests.Session();api="https://storage.googleapis.com/storage/v1/b/earthenginepartners-hansen/o"
def listing(args):
    args=dict(args);items=[];folders=[];seen=set()
    for _ in range(60):
        r=session.get(api,params=args,timeout=60);r.raise_for_status();j=r.json();items.extend(j.get("items",[]));folders.extend(j.get("prefixes",[]))
        token=j.get("nextPageToken")
        if not token:return items,sorted(set(folders))
        assert token not in seen;seen.add(token);args["pageToken"]=token
    raise RuntimeError("Catalog page budget exceeded")
_,folders=listing({"prefix":"water/individualMonthMaps/","delimiter":"/","maxResults":1000});prefixes={}
for k in folders:
    m=re.fullmatch(r"water/individualMonthMaps/(\d+)([NS])_(\d+)([EW])/",k)
    if m:
        y=int(m[1])*(-1 if m[2]=="S" else 1);x=int(m[3])*(-1 if m[4]=="W" else 1);key=f"{abs(y)}{'N' if y>=0 else 'S'}_{abs(x)}{'E' if x>=0 else 'W'}";assert key not in prefixes;prefixes[key]=k
tiles=sorted(p.tile.unique())[a.shard::24] if not a.preflight else sorted(set(p.tile)&set(prefixes))[:3];ledger=[];rows=[]
for tile in tiles:
    q=p[p.tile.eq(tile)];months=sorted(q.month.unique())[a.part::a.parts];q=q[q.month.isin(months)];prefix=prefixes.get(tile)
    if not prefix:
        ledger.extend({"tile":tile,"month":m,"status":"NO_TILE"} for m in q.month.unique());continue
    try:objects={z["name"]:z for z in listing({"prefix":prefix,"maxResults":1000})[0]}
    except Exception as e:
        ledger.extend({"tile":tile,"month":m,"status":"CATALOG_ERROR","error":repr(e)[:240]} for m in q.month.unique());continue
    mg=list(q.groupby("month"))
    if a.preflight:mg=[(m,g.head(50)) for m,g in mg if prefix+m+"_percent.tif" in objects][:2]
    for month,g in mg:
        key=prefix+month+"_percent.tif";z=objects.get(key)
        if z is None:ledger.append({"tile":tile,"month":month,"status":"NOT_FOUND"});continue
        uri="https://storage.googleapis.com/earthenginepartners-hansen/"+quote(key,safe="/")+"?generation="+z["generation"]
        try:
            w=points[points.tile.eq(tile)&points.reach_id.isin(g.reach_id)].copy()
            with rasterio.Env(GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR",GDAL_HTTP_TIMEOUT="60",GDAL_HTTP_MAX_RETRY="2"):
                with rasterio.open("/vsicurl/"+uri) as src:
                    assert src.count==1 and src.crs.to_epsg()==4326 and src.dtypes[0]=="uint8"
                    rr,cc=rasterio.transform.rowcol(src.transform,w.lon.to_numpy(),w.lat.to_numpy());rr=np.asarray(rr,int);cc=np.asarray(cc,int)
                    pix=[]
                    for dr in [-1,0,1]:
                        for dc in [-1,0,1]:
                            z0=pd.DataFrame({"reach_id":w.reach_id.to_numpy(),"row":rr+dr,"col":cc+dc})
                            pix.append(z0)
                    v=pd.concat(pix,ignore_index=True).drop_duplicates(["reach_id","row","col"])
                    bh,bw=src.block_shapes[0];v["val"]=255
                    ok=v.row.between(0,src.height-1)&v.col.between(0,src.width-1)
                    for (br,bc),h in v[ok].groupby([v.loc[ok,"row"]//bh,v.loc[ok,"col"]//bw],sort=False):
                        r0=int(br*bh);c0=int(bc*bw)
                        z1=src.read(1,window=Window(c0,r0,min(bw,src.width-c0),min(bh,src.height-r0)))
                        values=z1[h.row.to_numpy()-r0,h.col.to_numpy()-c0];assert ((values<=100)|(values==255)).all()
                        v.loc[h.index,"val"]=values
                    # tile-boundary pixels outside the raster remain unknown.
                    v["valid"]=v.val.ne(255);v["wet"]=v.valid&v.val.gt(0);v["total"]=1
                    r=v.groupby("reach_id")[["valid","wet","total"]].sum().reset_index();r["tile"]=tile;r["month"]=month
                    rows.extend(r.to_dict("records"))
            ledger.append({"tile":tile,"month":month,"status":"OK","generation":z["generation"],"rows":len(r)})
        except Exception as e:ledger.append({"tile":tile,"month":month,"status":"ERROR","error":repr(e)[:240]})
        if len(ledger)%1==0:print("NETWORK_WATER_PROGRESS "+json.dumps({"shard":a.shard,"files":len(ledger),"rows":len(rows)}),flush=True)
    pd.DataFrame(rows,columns=["reach_id","valid","wet","total","tile","month"]).to_csv(o/"observations.csv",index=False);(o/"ledger.json").write_text(json.dumps(ledger))
pd.DataFrame(rows,columns=["reach_id","valid","wet","total","tile","month"]).to_csv(o/"observations.csv",index=False);(o/"ledger.json").write_text(json.dumps(ledger))
summary={"shard":a.shard,"files":len(ledger),"ok":sum(z["status"]=="OK" for z in ledger),"rows":len(rows)};print("NETWORK_WATER_SHARD "+json.dumps(summary),flush=True)
if a.preflight:assert summary["ok"]>0 and summary["rows"]>0
