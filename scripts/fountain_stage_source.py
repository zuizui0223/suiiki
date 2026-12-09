"""Fountain Creek independent fish-size / observed-flow source inventory.
Verify each advertised file independently; XML failure must not block CSV.
No guessed age definitions, no outcome fitting at source gate.
"""
import argparse,hashlib,io,json,math,re,zipfile,xml.etree.ElementTree as ET
from pathlib import Path,PurePosixPath
from urllib.parse import urlparse
import numpy as np
import pandas as pd
import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry
SOURCES={"monitoring":{"id":"61b798a3d34e78124560f89b","doi":"10.5066/P9PUY4FC","title":"fish data collected within the greater fountain creek basin"},
         "report":{"id":"6596e740d34e3265ab158ca9","doi":"10.5066/P91QQ6GT","title":"fish datasets for evaluation and review of ecology-focused stream studies"}}
API="https://www.sciencebase.gov/catalog"
CAP=64*1024**2
S=requests.Session()
S.mount("https://",HTTPAdapter(max_retries=Retry(total=1,connect=1,read=1,backoff_factor=.5,status_forcelist=[429,500,502,503,504],allowed_methods={"GET"},raise_on_status=False)))
def req(b,msg):
    if not b:raise ValueError(msg)
def clean(x):return json.loads(json.dumps(x,allow_nan=False,default=lambda z:z.item() if isinstance(z,np.generic) else str(z)))
def emit(t,x):print(t+" "+json.dumps(clean(x),ensure_ascii=False),flush=True)
def save(p,x):p.write_text(json.dumps(clean(x),indent=2,ensure_ascii=False)+"\n")
def fetch(url,params=None,cap=CAP):
    b=bytearray()
    with S.get(url,params=params,timeout=(15,80),stream=True) as r:
        emit("FOUNTAIN_HTTP",{"host":urlparse(r.url).hostname,"path":urlparse(r.url).path,"status":r.status_code})
        r.raise_for_status()
        req(urlparse(r.url).scheme=="https" and urlparse(r.url).hostname in ("www.sciencebase.gov","sciencebase.gov","prod-is-usgs-sb-prod-publish.s3.amazonaws.com","data.usgs.gov"),"Unexpected source redirect")
        for c in r.iter_content(65536):
            b.extend(c);req(len(b)<=cap,"Byte cap")
    return bytes(b)
def table(d):
    cols=list(map(str,d.columns))
    # Exact site, date, species, survey and stage field examples only.
    # No ecological effect estimate at this gate.
    return {"rows":len(d),"columns":cols,"dtypes":{str(k):str(v) for k,v in d.dtypes.items()},
        "missing":{str(k):int(v) for k,v in d.isna().sum().items()},
        "distinct":{str(k):int(d[k].nunique(dropna=True)) for k in d.columns},
        "identity_examples":{str(k):[str(v)[:100] for v in d[k].dropna().unique()[:15]] for k in d.columns if re.search(r"site|station|gage|date|year|species|taxon|method|gear|stage|age|unit|sample|visit|length|effort|common|scientific",str(k),re.I)}}
def inspect(name,b,depth=0):
    ext=Path(name).suffix.lower()
    if ext in (".csv",".tsv",".txt"):
        if ext==".txt":return {"kind":"text","text":b.decode("utf-8-sig",errors="replace")[:12000]}
        for enc in ("utf-8-sig","cp1252"):
            try:
                d=pd.read_csv(io.BytesIO(b),encoding=enc,sep="\t" if ext==".tsv" else ",",low_memory=False)
                return {"kind":"table","encoding":enc,"schema":table(d)}
            except UnicodeError:continue
        raise ValueError("Table encoding")
    if ext==".xlsx":
        with zipfile.ZipFile(io.BytesIO(b)) as z:req(sum(i.file_size for i in z.infolist())<=180*1024**2,"Workbook expansion")
        x=pd.ExcelFile(io.BytesIO(b));req(len(x.sheet_names)<=40,"Sheet cap")
        return {"kind":"workbook","sheets":{s:table(pd.read_excel(x,sheet_name=s)) for s in x.sheet_names}}
    if ext==".xml":
        x=ET.fromstring(b)
        return {"kind":"metadata","title":x.findtext(".//citeinfo/title"),"methods":[v.text for v in x.iter("procdesc") if v.text],
            "fields":[{"name":v.findtext("attrlabl"),"definition":v.findtext("attrdef"),
                       "units":v.findtext(".//attrunit"),"codes":[{"code":e.findtext("edomv"),"meaning":e.findtext("edomvd")} for e in v.iter("edom")]} for v in x.iter("attr")]}
    if ext==".zip" and depth==0:
        with zipfile.ZipFile(io.BytesIO(b)) as z:
            fs=[i for i in z.infolist() if not i.is_dir()]
            req(len(fs)<=100 and sum(i.file_size for i in fs)<=180*1024**2,"ZIP inventory cap")
            req(all(not PurePosixPath(i.filename).is_absolute() and ".." not in PurePosixPath(i.filename).parts for i in fs),"Unsafe member")
            return {"kind":"archive","members":[{"name":i.filename,"bytes":i.file_size,
                "inspection":inspect(i.filename,z.read(i),1) if i.file_size<=24*1024**2 and Path(i.filename).suffix.lower() in (".csv",".tsv",".xlsx",".xml",".txt") else None} for i in fs]}
    return {"kind":"unparsed"}
def run(source,out,raw):
    spec=SOURCES[source];out.mkdir(parents=True,exist_ok=True);raw.mkdir(parents=True,exist_ok=True)
    m=json.loads(fetch(API+"/item/"+spec["id"],{"format":"json"},cap=4*1024**2))
    req(m.get("id")==spec["id"] and spec["title"] in str(m.get("title","")).lower(),"Official item identity")
    req(spec["doi"].lower() in json.dumps(m).lower(),"DOI missing from official child record")
    files=[];seen=set()
    for origin,fs in [("root",m.get("files") or [])]+[(str(f.get("className")),f.get("files") or []) for f in (m.get("facets") or [])]:
        for f in fs:
            x={k:f.get(k) for k in ("name","url","size","checksum","contentType")}
            if (x["name"],x["url"]) in seen:continue
            seen.add((x["name"],x["url"]));files.append({**x,"origin":origin})
    result={"source":source,"id":spec["id"],"doi":spec["doi"],"title":m["title"],"summary":m.get("summary"),"dates":m.get("dates"),"manifest":files,"files":[]}
    emit("FOUNTAIN_MANIFEST",result);save(out/"source_receipt.json",result)
    req(0<len(files)<=40,"Attachment inventory")
    budget=0
    for f in files:
        name=f["name"];size=f["size"];ext=Path(name).suffix.lower()
        if ext not in (".csv",".tsv",".xlsx",".xml",".txt",".zip"):continue
        r={"name":name,"declared_size":size,"checksum":f["checksum"],"status":"UNKNOWN"}
        try:
            req(Path(name).name==name and isinstance(size,int) and 0<size<=CAP and budget+size<=CAP,"Size or name cap")
            req(isinstance(f["url"],str) and urlparse(f["url"]).hostname in ("www.sciencebase.gov","sciencebase.gov","prod-is-usgs-sb-prod-publish.s3.amazonaws.com"),"Nonofficial link")
            b=fetch(f["url"],cap=size);budget+=len(b)
            r.update({"bytes":len(b),"sha256":hashlib.sha256(b).hexdigest()})
            ck=f.get("checksum") or {};alg=str(ck.get("type","")).lower().replace("-","")
            req(alg in ("md5","sha1","sha256") and ck.get("value"),"No published checksum")
            r["actual_checksum"]=hashlib.new(alg,b).hexdigest()
            req(len(b)==size and r["actual_checksum"].lower()==str(ck["value"]).lower(),"Published size/checksum mismatch")
            (raw/name).write_bytes(b)
            r["status"]="VERIFIED"
            try:r["inspection"]=inspect(name,b)
            except (ValueError,KeyError,UnicodeError,ET.ParseError,zipfile.BadZipFile,pd.errors.ParserError) as e:r["inspection_error"]=str(e)[:500]
        except (requests.RequestException,ValueError,KeyError,TypeError) as e:r["status"]="UNVERIFIED";r["error"]=str(e)[:500]
        result["files"].append(r);save(out/"source_receipt.json",result)
        # Full definitions in artifact; log concise verified definitions
        # and table schema for review without outcome fitting.
        emit("FOUNTAIN_FILE",r)
    ok=[r for r in result["files"] if r["status"]=="VERIFIED"]
    emit("FOUNTAIN_SOURCE_GATE",{"source":source,"verified":len(ok),"unverified":len(result["files"])-len(ok),"verified_tabular":[r["name"] for r in ok if Path(r["name"]).suffix.lower() in (".csv",".tsv",".xlsx",".zip")],"metadata_verified":[r["name"] for r in ok if r["name"].lower().endswith(".xml")]})
    req(any(Path(r["name"]).suffix.lower() in (".csv",".tsv",".xlsx",".zip") for r in ok),"No verified tabular source")
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--source",choices=SOURCES,required=True);p.add_argument("--raw",type=Path,required=True);p.add_argument("--out",type=Path,required=True)
    a=p.parse_args();run(a.source,a.out,a.raw)
