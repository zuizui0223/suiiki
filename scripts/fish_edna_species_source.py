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
    r=requests.get(ROOT+str(fid)+"/download",timeout=(20,90))
    r.raise_for_status();b=r.content
    assert len(b)==n and hashlib.sha256(b).hexdigest()==sha,(name,len(b),hashlib.sha256(b).hexdigest())
    (out/name).write_bytes(b)
    item={"name":name,"file_id":fid,"bytes":n,"sha256":sha,"contents":[]}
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
