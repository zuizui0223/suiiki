"""Acquire official NRFA station inventory; no flow or biological fit."""
import urllib.request, urllib.parse, hashlib,json
from pathlib import Path
root=Path("nrfa");root.mkdir(exist_ok=True)
url="https://nrfaapps.ceh.ac.uk/nrfa/ws/station-info?"+urllib.parse.urlencode({"station":"*","format":"json-object","fields":"id,name,grid-reference,lat-long,catchment-area,data-summary,river,location"})
with urllib.request.urlopen(urllib.request.Request(url,headers={"User-Agent":"suiiki-research/1.0; NRFA inventory audit"}),timeout=120) as r:
    data=r.read();headers=dict(r.headers);status=r.status
(root/"station_info.json").write_bytes(data)
v=json.loads(data)
def structure(x,depth=0):
    if depth>=3:return type(x).__name__
    if isinstance(x,dict):return {k:structure(y,depth+1) for k,y in list(x.items())[:20]}
    if isinstance(x,list):return {"length":len(x),"first":structure(x[0],depth+1) if x else None}
    return type(x).__name__
receipt={"url":url,"http_status":status,"bytes":len(data),"sha256":hashlib.sha256(data).hexdigest(),"last_modified":headers.get("Last-Modified"),"content_type":headers.get("Content-Type"),"structure":structure(v),"acknowledgement":"Data from the UK National River Flow Archive","scope":"Raw official metadata only; no station qualification or outcome analysis."}
(root/"receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
print("NRFA_SOURCE "+json.dumps(receipt),flush=True)
