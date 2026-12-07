"""Pinned public Mahardja et al. estuary drought time-series source audit.
No author code execution, no raw data committed, no guessed data schema.
"""
import argparse,hashlib,io,json,re,zipfile,xml.etree.ElementTree as ET
from pathlib import Path,PurePosixPath
from urllib.parse import urlparse
import pandas as pd
import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

ID=12855581;VERSION=3;DOI="10.6084/m9.figshare.12855581.v3"
URL=f"https://api.figshare.com/v2/articles/{ID}/versions/{VERSION}"
CAP=32*1024**2
PINNED={"DroughtCycleTimeSeries_1967thru2017_20180828.xlsx":[24432287,19784,"4c6dda8bb117cc0595905b14672e5bc6"],"DJFMP Beach Seine Survey - EDI dataset.zip":[24433778,6673230,"aefbaa1edc4a48bb359b4c35fa1029bb"],"Mahardja_et_al_2020_Drought_Resiliency.R":[24435062,73931,"68c22e7a6ae65972ce98b761093cc1ee"],"Mahardja_et_al_2020_Drought_ANOVA.R":[24435065,7451,"ad3b937f2557a9768d087e625bcff71b"],"FMWT 1967-2017 Dataset.zip":[24435194,24042929,"c5281d2365c85b4d1fd8ce95e0285477"],"MetadataS1-DataS1.docx":[24435350,16957,"fd31dd3761b591ac3c52b7fbecc89fc1"]}
MAX_ARCHIVE_DECLARED=1024**3
S=requests.Session()
S.mount("https://",HTTPAdapter(max_retries=Retry(total=2,backoff_factor=.5,status_forcelist=[429,500,502,503,504],allowed_methods={"GET"},raise_on_status=False)))
def require(b,msg):
    if not b:raise ValueError(msg)
def record(p,v):p.write_text(json.dumps(v,indent=2,ensure_ascii=False,allow_nan=False)+"\n")
def emit(k,v):print(k+" "+json.dumps(v,ensure_ascii=False,allow_nan=False),flush=True)
def digest(b):return hashlib.sha256(b).hexdigest()
def schema(d):
    return {"rows":len(d),"columns":[str(c) for c in d.columns],
        "dtypes":{str(k):str(v) for k,v in d.dtypes.items()},
        "missing":{str(k):int(v) for k,v in d.isna().sum().items()},
        "unique_nonmissing":{str(k):int(d[k].nunique(dropna=True)) for k in d.columns},
        "examples":{str(k):[str(v)[:200] for v in d[k].dropna().unique()[:8]] for k in d.columns}}
def inspect(name,b,depth=0):
    suffix=Path(name).suffix.lower()
    if suffix==".zip" and depth==0:
        with zipfile.ZipFile(io.BytesIO(b)) as z:
            files=[i for i in z.infolist() if not i.is_dir()]
            require(len(files)<=250 and sum(i.file_size for i in files)<=MAX_ARCHIVE_DECLARED,"Archive declared size/count cap")
            require(all(not PurePosixPath(i.filename).is_absolute() and ".." not in PurePosixPath(i.filename).parts for i in files),"Unsafe archive paths")
            require(len({x.filename for x in files})==len(files),"Duplicate archive member")
            rr=[]
            for x in files:
                a={"name":x.filename,"bytes":x.file_size,"compressed_bytes":x.compress_size,"crc32":f"{x.CRC:08x}"}
                suff=Path(x.filename).suffix.lower()
                # Inspect only bounded text bytes or first 100 rows. The
                # archive is hashed in full; no large member is extracted
                # or materialized, and no author code is executed.
                if suff in (".csv",".tsv",".tab"):
                    # Byte-level checksum is unaffected by text decoding.
                    # Probe explicit encodings and preserve any parse failure.
                    errors=[]
                    for enc in ("utf-8-sig","cp1252","latin-1"):
                        try:
                            with z.open(x) as f:
                                d=pd.read_csv(f,sep="," if suff==".csv" else "\t",nrows=100,encoding=enc,low_memory=False)
                            a["inspection"]={"kind":"table_preview","encoding":enc,"first_100_rows_schema":schema(d)}
                            break
                        except (UnicodeError,pd.errors.ParserError,ValueError) as exc:
                            errors.append({"encoding":enc,"error":str(exc)[:400]})
                    else:
                        a["inspection"]={"kind":"schema_requires_review","errors":errors}
                elif suff in (".txt",".md",".r",".rmd"):
                    with z.open(x) as f:v=f.read(16000)
                    a["inspection"]={"kind":"text_preview","text":v.decode("utf-8",errors="replace")[:6000]}
                rr.append(a)
            return {"kind":"archive_inventory","declared_uncompressed_bytes":sum(i.file_size for i in files),"members":rr}
    if suffix==".docx":
        with zipfile.ZipFile(io.BytesIO(b)) as z:
            x=z.getinfo("word/document.xml");require(x.file_size<2*1024**2,"Metadata document cap")
            rt=ET.fromstring(z.read(x));ns="{http://schemas.openxmlformats.org/wordprocessingml/2006/main}"
            txt="\n".join("".join(t.text or "" for t in p.iter(ns+"t")) for p in rt.iter(ns+"p"))
            return {"kind":"metadata_docx","text":txt[:20000]}
    if suffix in (".csv",".tsv",".tab"):
        d=pd.read_csv(io.BytesIO(b),sep="," if suffix==".csv" else "\t",encoding="utf-8-sig",low_memory=False)
        require(len(set(d.columns))==len(d.columns),"Duplicate table names")
        return {"kind":"table","schema":schema(d)}
    if suffix==".xlsx":
        with zipfile.ZipFile(io.BytesIO(b)) as z:require(sum(i.file_size for i in z.infolist())<=CAP,"Workbook expanded cap")
        x=pd.ExcelFile(io.BytesIO(b));require(len(x.sheet_names)<=40,"Workbook sheet cap")
        return {"kind":"workbook","sheets":{s:schema(pd.read_excel(x,sheet_name=s)) for s in x.sheet_names}}
    if suffix in (".txt",".md",".r",".rmd",".py"):
        # Author scripts are treated as metadata only; never executed.
        t=b.decode("utf-8-sig",errors="replace")
        return {"kind":"text","first_lines":"\n".join(t.splitlines()[:100])[:10000],"relevant_lines":[x[:300] for x in t.splitlines() if re.search(r"read\.|read_|load\(|\.csv|\.xlsx|group_by|aggregate\(|CPUE|Drought|Recovery|Species|Station",x,re.I)][:160]}
    return {"kind":"unparsed","suffix":suffix}
def main(out,raw):
    out.mkdir(parents=True,exist_ok=True);raw.mkdir(parents=True,exist_ok=True)
    r=S.get(URL,timeout=(15,45));emit("ESTUARY_API",{"status":r.status_code,"url":URL});r.raise_for_status()
    m=r.json()
    require(m.get("id")==ID and m.get("version")==VERSION and str(m.get("doi")).lower()==DOI,"Version identity")
    require("drought" in str(m.get("title","")).lower() and "fish" in str(m.get("title","")).lower(),"Dataset title mismatch")
    manifest=[];seen=set();total=0
    for f in m.get("files",[]):
        name=f.get("name");size=f.get("size");md5=f.get("computed_md5") or f.get("supplied_md5");url=f.get("download_url") or f.get("downloadUrl")
        emit("ESTUARY_FILE_LINK_SCHEMA",{"name":name,"keys":sorted(f),"download_host":urlparse(url).hostname if isinstance(url,str) else None})
        require(isinstance(name,str) and name==Path(name).name and name not in seen,"File name")
        seen.add(name)
        require(isinstance(size,int) and 0<size<=CAP,"File size");total+=size
        require(total<=CAP,"Total size cap")
        require(isinstance(md5,str) and re.fullmatch("[0-9a-fA-F]{32}",md5),"No MD5")
        require(isinstance(url,str) and urlparse(url).scheme=="https" and urlparse(url).hostname in ("api.figshare.com","figshare.com","ndownloader.figshare.com","s3-eu-west-1.amazonaws.com"),"Unexpected download link")
        manifest.append({"id":f.get("id"),"name":name,"size":size,"md5":md5.lower(),"url":url})
    require({f["name"]:[f["id"],f["size"],f["md5"]] for f in manifest}==PINNED,"Exact six-file manifest changed")
    result={"doi":DOI,"version":VERSION,"title":m["title"],"license":m.get("license"),"description":str(m.get("description",""))[:10000],"manifest":manifest,"files":[]}
    record(out/"source_receipt.json",result);emit("ESTUARY_MANIFEST",{k:v for k,v in result.items() if k!="description"})
    for f in manifest:
        b=bytearray()
        with S.get(f["url"],timeout=(15,90),stream=True) as r:
            emit("ESTUARY_FILE_HTTP",{"name":f["name"],"status":r.status_code})
            r.raise_for_status()
            for c in r.iter_content(65536):
                b.extend(c);require(len(b)<=f["size"],"Download size exceeded")
        b=bytes(b)
        require(len(b)==f["size"] and hashlib.md5(b).hexdigest()==f["md5"],"File identity")
        (raw/f["name"]).write_bytes(b)
        rc={"name":f["name"],"size":len(b),"sha256":digest(b),"md5_verified":True,"inspection":{"kind":"not_inspected"}}
        result["files"].append(rc);record(out/"source_receipt.json",result)
        try:rc["inspection"]=inspect(f["name"],b)
        except (UnicodeError,pd.errors.ParserError,ValueError,KeyError,zipfile.BadZipFile) as exc:
            rc["inspection"]={"kind":"schema_requires_review","error_type":type(exc).__name__,"error":str(exc)[:500]}
        record(out/"source_receipt.json",result);emit("ESTUARY_FILE",rc)
    emit("ESTUARY_ACQUIRED",{"files":len(result["files"]),"scope":"Source verification only. No biological model estimated."})
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path,required=True);p.add_argument("--raw",type=Path,required=True)
    a=p.parse_args();main(a.out,a.raw)
