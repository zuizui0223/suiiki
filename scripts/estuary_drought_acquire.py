"""Pinned public Mahardja et al. estuary drought time-series source audit.
No author code execution, no raw data committed, no guessed data schema.
"""
import argparse,hashlib,io,json,re,zipfile
from pathlib import Path,PurePosixPath
from urllib.parse import urlparse
import pandas as pd
import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

ID=12855581;VERSION=3;DOI="10.6084/m9.figshare.12855581.v3"
URL=f"https://api.figshare.com/v2/articles/{ID}/versions/{VERSION}"
CAP=32*1024**2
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
            require(len(files)<=100 and sum(i.file_size for i in files)<=CAP,"Archive expanded byte cap")
            require(all(not PurePosixPath(i.filename).is_absolute() and ".." not in PurePosixPath(i.filename).parts for i in files),"Unsafe archive paths")
            rr=[]
            for x in files:
                v=z.read(x);rr.append({"name":x.filename,"bytes":len(v),"sha256":digest(v),"inspection":inspect(x.filename,v,1)})
            return {"kind":"archive","members":rr}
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
        return {"kind":"text","first_lines":"\n".join(t.splitlines()[:100])[:10000]}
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
    require(0<len(manifest)<=20,"Missing/oversize manifest")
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
        rc={"name":f["name"],"size":len(b),"sha256":digest(b),"md5_verified":True,"inspection":inspect(f["name"],b)}
        result["files"].append(rc);record(out/"source_receipt.json",result);emit("ESTUARY_FILE",rc)
    emit("ESTUARY_ACQUIRED",{"files":len(result["files"]),"scope":"Source verification only. No biological model estimated."})
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path,required=True);p.add_argument("--raw",type=Path,required=True)
    a=p.parse_args();main(a.out,a.raw)
