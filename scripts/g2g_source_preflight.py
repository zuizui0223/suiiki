"""Acquire small G2G grid metadata and probe large model file access, no biological data."""
import hashlib,json,urllib.request,urllib.parse,re
from pathlib import Path
import xarray as xr
import pandas as pd
base="https://catalogue.ceh.ac.uk/datastore/eidchub/d0588746-9632-4c75-94f2-67e20ba34cad/"
out=Path("g2g");out.mkdir(exist_ok=True)
def get(url,method="GET",headers=None):
    return urllib.request.urlopen(urllib.request.Request(url,method=method,headers={"User-Agent":"suiiki-research G2G source audit",**(headers or {})}),timeout=120)
small=["G2G_626_NRFA_Station_ID_Grid.csv","G2G_Catchment_Area_Grid_1km.nc","G2G_Coastal_Cell_Grid_1km.nc","G2G_Drainage_Direction_Grid_1km.nc"]
receipt={"doi":"10.5285/d0588746-9632-4c75-94f2-67e20ba34cad","license":"Open Government Licence","citation":"Rameshwaran, Bell, Davies & Rhodes-Smith (2026), NERC EDS EIDC","files":[],"large_probes":[]}
with get(base) as r:listing=r.read(1000000).decode("utf8");receipt["index_status"]=r.status
(out/"index.html").write_text(listing)
names=[urllib.parse.unquote(h.split("/")[-1]) for h in re.findall(r'href=["\']([^"\']+)["\']',listing)]
print("G2G_INDEX "+json.dumps(names),flush=True)
for name in small:
    p=out/name
    try:
        with get(base+name) as r:
            data=r.read(20000000)
            assert r.status==200 and len(data)<20000000
            if r.headers.get("Content-Length"):assert len(data)==int(r.headers["Content-Length"])
            p.write_bytes(data)
            v={"file":name,"bytes":len(data),"sha256_observed":hashlib.sha256(data).hexdigest(),"content_type":r.headers.get("Content-Type"),"last_modified":r.headers.get("Last-Modified")}
        if name.endswith(".nc"):
            assert data.startswith(b"\x89HDF\r\n\x1a\n") or data.startswith(b"CDF")
            with xr.open_dataset(p,decode_times=False) as ds:
                v["schema"]={"dims":dict(ds.sizes),"variables":{k:{"dims":list(a.dims),"dtype":str(a.dtype),"attrs":{kk:str(vv) for kk,vv in a.attrs.items()}} for k,a in ds.variables.items()}}
        else:
            c=pd.read_csv(p);v["schema"]={"rows":len(c),"columns":list(c.columns),"sample":c.head(2).to_dict("records")}
        v["status"]="VERIFIED"
    except Exception as ex:
        v={"file":name,"status":"FAILED","error":repr(ex)}
    receipt["files"].append(v)
for name in sorted(set(n for n in names if n.startswith("G2G_DailyRiverFlow_") and n.endswith(".nc"))):
    v={"file":name}
    try:
        with get(base+urllib.parse.quote(name),"HEAD") as r:v.update(http_status=r.status,bytes=r.headers.get("Content-Length"),accept_ranges=r.headers.get("Accept-Ranges"),last_modified=r.headers.get("Last-Modified"))
        with get(base+urllib.parse.quote(name),headers={"Range":"bytes=0-4095"}) as r:
            v["range_status"]=r.status;v["content_range"]=r.headers.get("Content-Range")
            data=r.read(4096);v["prefix_hdf_or_cdf"]=bool(data.startswith(b"\x89HDF\r\n\x1a\n") or data.startswith(b"CDF"))
    except Exception as ex:v["error"]=repr(ex)
    receipt["large_probes"].append(v)
(out/"receipt.json").write_text(json.dumps(receipt,indent=2,default=str)+"\n")
print("G2G_SOURCE "+json.dumps(receipt,default=str),flush=True)
assert all(v["status"]=="VERIFIED" for v in receipt["files"]),"small grid source not fully verified"
