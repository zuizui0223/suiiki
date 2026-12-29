"""Acquire published Neotropical ecological traits, including seasonal aquatic habitat use."""
import json,hashlib,io
from pathlib import Path
import requests,pandas as pd
o=Path("neotropic_source");o.mkdir(exist_ok=True)
api="https://dataverse.harvard.edu/api"
doi="doi:10.7910/DVN/SBU82J"
r=requests.get(api+"/datasets/:persistentId/",params={"persistentId":doi},timeout=90);r.raise_for_status()
data=r.json()["data"];v=data["latestVersion"];files=v["files"]
(o/"metadata.json").write_text(json.dumps(data,indent=2))
print("NEOTROPIC_METADATA "+json.dumps({"doi":doi,"version":str(v["versionNumber"])+"."+str(v["versionMinorNumber"]),"files":[{"id":f["dataFile"]["id"],"name":f["dataFile"]["filename"],"mime":f["dataFile"]["contentType"],"size":f["dataFile"]["filesize"],"restricted":f.get("restricted")} for f in files]}),flush=True)
summary=[]
for f in files:
    d=f["dataFile"];fid=d["id"];name=Path(d["filename"]).name
    if f.get("restricted"):continue
    url=api+"/access/datafile/"+str(fid)
    rr=requests.get(url,timeout=180);rr.raise_for_status()
    raw=rr.content;p=o/name;p.write_bytes(raw)
    checksum=d.get("checksum",{});alg=checksum.get("type","").lower().replace("-","")
    if alg in hashlib.algorithms_available:
        observed=hashlib.new(alg,raw).hexdigest()
        assert observed==checksum["value"],(name,observed,checksum)
    rec={"name":name,"id":fid,"url":url,"bytes":len(raw),"sha256":hashlib.sha256(raw).hexdigest(),"publisher_checksum":checksum}
    try:
        if name.lower().endswith((".xlsx",".xls")):
            sheets=pd.read_excel(io.BytesIO(raw),sheet_name=None,header=None)
        elif name.lower().endswith((".csv",".tab",".tsv")):
            sheets={"table":pd.read_csv(io.BytesIO(raw),sep="\t" if name.endswith((".tab",".tsv")) else ",",header=None,encoding_errors="replace",low_memory=False)}
        else:sheets={}
        rec["sheets"]={k:{"shape":list(t.shape),"first_rows":json.loads(t.head(8).to_json(orient="values"))} for k,t in sheets.items()}
    except Exception as e:rec["inspection_error"]=repr(e)
    summary.append(rec);print("NEOTROPIC_FILE "+json.dumps(rec,default=str),flush=True)
(o/"summary.json").write_text(json.dumps(summary,indent=2,default=str))
assert summary
