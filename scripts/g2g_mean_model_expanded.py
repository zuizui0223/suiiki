"""Extract 2001–2021 daily G2G mean-anthropogenic model at frozen cells."""
import hashlib,json,urllib.request
from pathlib import Path
import numpy as np,pandas as pd,xarray as xr
from nfpd_age_proxy import fold,SPECIES
out=Path("model");out.mkdir(exist_ok=True)
rc=json.loads(Path("evidence/g2g_source_preflight_20261228.json").read_text())["result"]
f=next(v for v in rc["large_probes"] if "Mean_Anthropogenic" in v["file"])
url="https://catalogue.ceh.ac.uk/datastore/eidchub/d0588746-9632-4c75-94f2-67e20ba34cad/"+f["file"]
p=Path(f["file"]);sha=hashlib.sha256();n=0
with urllib.request.urlopen(urllib.request.Request(url,headers={"User-Agent":"suiiki-research G2G flow audit"}),timeout=120) as r,p.open("wb") as w:
    assert r.status==200 and int(r.headers["Content-Length"])==int(f["bytes"]) and r.headers.get("Last-Modified")==f["last_modified"]
    while block:=r.read(16*1024*1024):
        w.write(block);sha.update(block);n+=len(block)
    assert n==int(f["bytes"])
download={"file":f["file"],"bytes":n,"sha256_observed":sha.hexdigest()}
assert sha.hexdigest()=="c71b1524540665cb34156845ad6533768dac3f1564d7a93632181b9ef3b8d2d3","source differs from verified mean forcing"
(out/"download_receipt.json").write_text(json.dumps(download,indent=2)+"\n")
print("G2G_MODEL_DOWNLOAD "+json.dumps(download),flush=True)
g=pd.read_csv("grid/gauge_grid.csv");g=g[g.chosen]
fish=pd.read_csv("grid/fish_grid.csv");fish=fish[fish.noncoastal_area1_through2021&fish.SITE_ID.map(fold).ge(4)&fish.LATIN_NAME.isin(SPECIES)]
cells=pd.concat([g[["cell_e","cell_n"]],fish[["cell_e","cell_n"]]]).drop_duplicates().sort_values(["cell_n","cell_e"]).reset_index(drop=True)
cells["cell_id"]=np.arange(len(cells))
with xr.open_dataset(p,decode_times=True) as ds:
    print("G2G_MODEL_SCHEMA "+json.dumps({"dims":dict(ds.sizes),"variables":{k:{"dims":list(v.dims),"units":str(v.attrs.get("units",""))} for k,v in ds.variables.items()}}),flush=True)
    choices=[k for k,v in ds.data_vars.items() if set(v.dims)=={"time","y","x"} and len(v.dims)==3]
    assert len(choices)==1
    da=ds[choices[0]].transpose("time","y","x");unit=str(da.attrs.get("units","")).lower().replace(" ","").replace("^","")
    assert unit in ("m3s-1","m3/s","m3sec-1","m3s**-1","m3.s-1"),unit
    dates=pd.DatetimeIndex([pd.Timestamp(str(v)[:10]) for v in ds.time.values]);assert dates.is_unique
    idx=np.flatnonzero((dates>=pd.Timestamp("2001-01-01"))&(dates<=pd.Timestamp("2021-12-31")))
    assert np.array_equal(dates[idx],pd.date_range("2001-01-01","2021-12-31"))
    xx=pd.Index(ds.x.values).get_indexer(cells.cell_e);yy=pd.Index(ds.y.values).get_indexer(cells.cell_n)
    valid=(xx>=0)&(yy>=0);cells["model_grid_exists"]=valid
    vals=np.full((len(idx),len(cells)),np.nan,dtype="float32")
    vx=xx[valid];vy=yy[valid];xmin,xmax=int(vx.min()),int(vx.max());ymin,ymax=int(vy.min()),int(vy.max())
    for i in range(0,len(idx),30):
        ti=idx[i:i+30]
        a=da.isel(time=slice(int(ti[0]),int(ti[-1])+1),y=slice(ymin,ymax+1),x=slice(xmin,xmax+1)).values
        v=np.asarray(a[:,vy-ymin,vx-xmin],dtype="float32");v[(~np.isfinite(v))|(v<0)]=np.nan
        vals[i:i+len(ti),valid]=v
        if i%600==0:print("G2G_EXTRACT_DAY",i,flush=True)
    old=pd.read_csv("old_model/cells.csv");prior=np.load("old_model/daily.npz")
    ix=cells.merge(old[["cell_e","cell_n","cell_id"]],on=["cell_e","cell_n"],suffixes=("","_old"),validate="one_to_one")
    assert len(ix)==len(old)
    assert np.array_equal(prior["dates"],dates[idx].strftime("%Y-%m-%d").to_numpy(dtype="U10"))
    assert np.array_equal(vals[:,ix.cell_id],prior["flow"][:,ix.cell_id_old],equal_nan=True),"old model replay mismatch"
    cells["finite_fraction"]=np.isfinite(vals).mean(axis=0)
    cells.to_csv(out/"cells.csv",index=False);np.savez_compressed(out/"daily.npz",flow=vals,dates=dates[idx].strftime("%Y-%m-%d").to_numpy(dtype="U10"))
    g=g.merge(cells,on=["cell_e","cell_n"],validate="many_to_one")
    g[["NRFA_Gauging_Station_ID","cell_id","area_km2","area_stratum","finite_fraction"]].to_csv(out/"gauges.csv",index=False)
result={"file":f["file"],"bytes":n,"sha256_observed":sha.hexdigest(),"model_variable":choices[0],"model_units":unit,"days":len(idx),"cells":len(cells),"cells_95pct":int(cells.finite_fraction.ge(.95).sum()),"selected_gauges":len(g),"gauges_95pct":int(g.finite_fraction.ge(.95).sum()),"scope":"G2G model output only, no local flow identity or biological fit."}
(out/"receipt.json").write_text(json.dumps(result,indent=2)+"\n");print("G2G_MODEL "+json.dumps(result),flush=True)
