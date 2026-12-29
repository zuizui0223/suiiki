"""Acquire pinned FishBase raw source tables and audit field support, before trait harmonization."""
import hashlib,json,re,xml.etree.ElementTree as ET
from pathlib import Path
import requests,pandas as pd,pyarrow.parquet as pq
o=Path("fishbase_extension");o.mkdir(exist_ok=True)
bucket="https://s3.us-west-2.amazonaws.com/us-west-2.opendata.source.coop"
base="cboettig/fishbase/fb/"
ns={"s":"http://s3.amazonaws.com/doc/2006-03-01/"}
def list_page(prefix,delimiter=None):
    params={"list-type":"2","prefix":prefix}
    if delimiter:params["delimiter"]=delimiter
    while True:
        r=requests.get(bucket,params=params,timeout=90);r.raise_for_status()
        x=ET.fromstring(r.content);yield x
        t=x.findtext("s:NextContinuationToken",namespaces=ns)
        if not t:break
        params["continuation-token"]=t
versions=[]
for x in list_page(base,"/"):
    for v in x.findall("s:CommonPrefixes/s:Prefix",ns):
        if re.fullmatch(re.escape(base)+r"v\d{2}\.\d{2}/",v.text):versions.append(v.text)
assert versions
version=max(versions)
keys={}
for x in list_page(version+"parquet/"):
    for v in x.findall("s:Contents",ns):
        k=v.findtext("s:Key",namespaces=ns)
        if k.endswith(".parquet"):keys[Path(k).stem]={"key":k,"size":int(v.findtext("s:Size",namespaces=ns)),"etag":v.findtext("s:ETag",namespaces=ns)}
print("FISHBASE_INVENTORY "+json.dumps({"version":version,"tables":sorted(keys)}),flush=True)
wanted=["species","maturity","fecundity","popgrowth","popchar","reproduc","stocks","synonyms","refs"]
assert {"species","maturity","fecundity","popgrowth"}<=set(keys)
summary={"version":version,"available_versions":sorted(versions),"tables":{}}
panel=pd.read_csv("fish_panel/native_basin_species_traits.csv",low_memory=False)
ids=set(pd.to_numeric(panel.code,errors="coerce").dropna().astype(int))
for t in wanted:
    if t not in keys:continue
    m=keys[t];url="https://data.source.coop/"+m["key"]
    f=o/(t+".parquet")
    with requests.get(url,stream=True,timeout=(30,180)) as r:
        r.raise_for_status()
        with f.open("wb") as w:
            for ck in r.iter_content(1024*1024):w.write(ck)
    assert f.stat().st_size==m["size"]
    with f.open("rb") as ff:sha=hashlib.file_digest(ff,"sha256").hexdigest()
    a=pq.read_table(f).to_pandas()
    cols=list(a.columns);coverage={}
    idcol=next((k for k in cols if k.lower()=="speccode"),None)
    relevant=[k for k in cols if re.search("age|longev|fec|matur|ref|method|length|type|sex|stock|remark|comment|repro|genus|species",k,re.I)]
    if idcol:
        matched=a[pd.to_numeric(a[idcol],errors="coerce").isin(ids)]
        for k in relevant:
            sel=matched[k].notna() & matched[k].astype(str).str.strip().ne("")
            coverage[k]={"nonmissing_rows":int(sel.sum()),"unique_native_ids":int(matched.loc[sel,idcol].nunique())}
    rr={"url":url,"size":m["size"],"etag":m["etag"],"sha256":sha,"rows":len(a),"columns":cols,"native_field_support":coverage,"sample":json.loads(a[relevant[:25]].head(2).to_json(orient="records"))}
    summary["tables"][t]=rr
    print("FISHBASE_TABLE "+json.dumps({"table":t,**rr},default=str),flush=True)
(o/"summary.json").write_text(json.dumps(summary,indent=2,default=str)+"\n")
print("FISHBASE_EXTENSION_SUMMARY "+json.dumps({"version":version,"tables":{k:{"rows":v["rows"],"sha256":v["sha256"]} for k,v in summary["tables"].items()}}),flush=True)
