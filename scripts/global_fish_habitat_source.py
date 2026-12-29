"""Public source fallback: documented Dataverse bundle endpoint and global FishBase habitat table."""
import json,hashlib,io,zipfile
from pathlib import Path
import requests,pandas as pd
o=Path("habitat_sources");o.mkdir(exist_ok=True)
doi="10.7910/DVN/SBU82J";records=[]
def get(url,params=None):
    r=requests.get(url,params=params,timeout=(30,120));print("HABITAT_HTTP "+json.dumps({"url":url,"status":r.status_code,"content_type":r.headers.get("Content-Type"),"bytes":len(r.content)}),flush=True)
    return r
# DataCite metadata is a separate public registry, not a proxy around access controls.
try:
    r=get("https://api.datacite.org/dois/"+doi)
    if r.ok:
        a=r.json()["data"]["attributes"];(o/"datacite.json").write_text(json.dumps(a,indent=2))
        print("DATACITE_LINKS "+json.dumps({k:a.get(k) for k in ["url","relatedIdentifiers","contentUrl","titles","version"]}),flush=True)
except Exception as e:print("DATACITE_ERROR",repr(e),flush=True)
# Public dataset ZIP endpoint documented by Dataverse; no credentials or access workarounds.
try:
    r=get("https://dataverse.harvard.edu/api/access/dataset/:persistentId/",{"persistentId":"doi:"+doi})
    if r.ok and zipfile.is_zipfile(io.BytesIO(r.content)):
        z=zipfile.ZipFile(io.BytesIO(r.content));assert z.testzip() is None
        (o/"neotropic_dataset.zip").write_bytes(r.content)
        rr={"status":"ACQUIRED","sha256":hashlib.sha256(r.content).hexdigest(),"files":z.namelist()}
    else:rr={"status":"NOT_ACQUIRED","http":r.status_code}
except Exception as e:rr={"status":"NOT_ACQUIRED","error":repr(e)}
records.append({"source":"Neotropical Dataverse bundle",**rr});print("NEOTROPIC_FALLBACK "+json.dumps(rr),flush=True)
url="https://data.source.coop/cboettig/fishbase/fb/v26.06/parquet/ecology.parquet"
r=get(url);r.raise_for_status();raw=r.content;f=o/"ecology.parquet";f.write_bytes(raw)
d=pd.read_parquet(f)
p=pd.read_csv("fish_panel/native_basin_species_traits.csv",low_memory=False)
ids=set(pd.to_numeric(p.code,errors="coerce").dropna().astype(int))
idcol=next(k for k in d.columns if k.lower()=="speccode")
q=d[pd.to_numeric(d[idcol],errors="coerce").isin(ids)]
cols=[k for k in d.columns if any(x in k.lower() for x in ["stream","lake","river","cave","fresh","habitat","ref","feeding","troph","depth","season","flood","drought"])]
rec={"source":"FishBase ecology v26.06","url":url,"sha256":hashlib.sha256(raw).hexdigest(),"rows":len(d),"columns":list(d.columns),"matched_native_ids":int(q[idcol].nunique()),"field_support":{k:{"nonmissing":int(q[k].notna().sum()),"values":q[k].fillna("<NA>").astype(str).value_counts().head(12).astype(int).to_dict()} for k in cols}}
records.append(rec);print("FISHBASE_ECOLOGY "+json.dumps(rec),flush=True)
# Reproductive and migration traits from previously downloaded snapshot, inspect coding/support only.
for t,fields in [("reproduc",["ReproMode","Fertilization","RepGuild1","RepGuild2","ParentalCare","ParentalCareQ","Spawning","BatchSpawner","ReproducRefNo","ParentalCareRef"]),("species",["AnaCat","MigratRef","AirBreathing","AirBreathingRef","DemersPelag"])]:
    a=pd.read_parquet("fishbase_extension/"+t+".parquet")
    i=next(k for k in a.columns if k.lower()=="speccode")
    q=a[pd.to_numeric(a[i],errors="coerce").isin(ids)]
    rec={"source":t,"rows":len(a),"matched_native_ids":int(q[i].nunique()),"fields":{k:{"nonmissing":int(q[k].notna().sum()),"values":q[k].fillna("<NA>").astype(str).value_counts().head(25).astype(int).to_dict()} for k in fields}}
    records.append(rec);print("FISHBASE_HABITAT_TRAITS "+json.dumps(rec),flush=True)
(o/"summary.json").write_text(json.dumps(records,indent=2))
