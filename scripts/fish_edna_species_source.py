"""Recover compact version-pinned Dryad matrices before same-trait FDis analysis."""
import hashlib,io,json,zipfile
from pathlib import Path
import requests
import pandas as pd
ROOT="https://datadryad.org/api/v2/files/"
FILES={
"1_Info.zip":(4718814,12477,"5147c5cca52d85e661d7839c7b94d805543ef76cc9238200be20cab3faa33d9e"),
"3_Data.zip":(4718812,2540157,"c4dbf01c90d742186ee3f6ef3b245a1f0b835c921aef21eb96f53421b2ba5a5a"),
"README.md":(4718840,25954,"b708d23cbefed1874f0fa3d2740d90ead0f627fa0b4c05488a91b65e349e4203")}
out=Path("edna_species_source");out.mkdir(exist_ok=True)
records=[]
for name,(fid,n,sha) in FILES.items():
    attempts=[];b=None
    for url in [ROOT+str(fid)+"/download",f"https://datadryad.org/stash/downloads/file_stream/{fid}"]:
        try:
            r=requests.get(url,timeout=(20,90));data=r.content
            h=hashlib.sha256(data).hexdigest()
            attempts.append({"url":url,"status":r.status_code,"bytes":len(data),"sha256":h})
            if r.ok and len(data)==n and h==sha:b=data;break
        except Exception as ex:attempts.append({"url":url,"error":repr(ex)[:180]})
    if b is None:
        records.append({"name":name,"status":"UNAVAILABLE","attempts":attempts});continue
    (out/name).write_bytes(b)
    item={"name":name,"status":"VERIFIED","file_id":fid,"bytes":n,"sha256":sha,"contents":[],"attempts":attempts}
    if name.endswith(".zip"):
        with zipfile.ZipFile(io.BytesIO(b)) as z:
            assert sum(v.file_size for v in z.infolist())<100_000_000
            for v in z.infolist():
                if v.is_dir():continue
                assert not Path(v.filename).is_absolute() and ".." not in Path(v.filename).parts
                q={"path":v.filename,"bytes":v.file_size}
                if v.filename.lower().endswith((".csv",".tsv",".txt")):
                    try:
                        t=pd.read_csv(io.BytesIO(z.read(v)),sep="\t" if v.filename.lower().endswith(".tsv") else ",",nrows=3,low_memory=False)
                        q["columns"]=list(t.columns[:20]);q["ncols"]=len(t.columns)
                        q["first_values"]=[str(x)[:120] for x in t.iloc[0,:min(6,len(t.columns))]] if len(t) else []
                    except Exception as e:q["schema_error"]=repr(e)[:150]
                item["contents"].append(q)
    records.append(item)
(out/"receipt.json").write_text(json.dumps(records,indent=2))
print("EDNA_DRYAD_COMPACT "+json.dumps(records),flush=True)

assert any(x.get("status")=="VERIFIED" and x["name"]=="3_Data.zip" for x in records), "Source compact matrix archive not recovered"
