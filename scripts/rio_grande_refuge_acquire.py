"""Acquire exact published Rio Grande data v3 and inspect before fitting.
No guessing column roles; no study effect estimated from schema or raw counts.
"""
import argparse, hashlib, io, json, re, zipfile
from pathlib import Path, PurePosixPath
from urllib.parse import urlparse
import pandas as pd
import requests

ID="y8fnbz9j2x"; VERSION=3; DOI="10.17632/y8fnbz9j2x.3"
BASE="https://data.mendeley.com/public-api/datasets/"+ID
MAX_BYTES=64*1024**2
MAX_FILES=80
SESSION=requests.Session()
SESSION.headers.update({"User-Agent":"suiiki-public-research-data/1.0","Accept":"application/json"})
def require(ok,msg):
    if not ok:raise ValueError(msg)
def sha(b):return hashlib.sha256(b).hexdigest()
def write(p,x):p.write_text(json.dumps(x,indent=2,ensure_ascii=False,allow_nan=False)+"\n")
def get(url,params=None):
    r=SESSION.get(url,params=params,timeout=(15,40))
    print("SOURCE_HTTP",r.status_code,url,flush=True)
    r.raise_for_status()
    return r.json()
def flatten(x):
    if isinstance(x,list):return x
    if isinstance(x,dict):
        for k in ("files","results","items"):
            if isinstance(x.get(k),list):return x[k]
    raise ValueError("Unexpected public file manifest")
def safe_name(v):
    n=PurePosixPath(str(v).replace("\\","/")).name
    require(n not in ("",".","..") and len(n)<=200,"Unsafe file name")
    return n
def scalar(x):
    if pd.isna(x):return None
    return str(x)[:250]
def frame_receipt(d):
    require(len(d.columns)<=500,"Too many columns")
    return {"rows":len(d),"columns":[str(c) for c in d.columns],
       "dtypes":{str(c):str(d[c].dtype) for c in d.columns},
       "missing":{str(c):int(d[c].isna().sum()) for c in d.columns},
       "unique_nonmissing":{str(c):int(d[c].nunique(dropna=True)) for c in d.columns},
       "examples":{str(c):[scalar(v) for v in d[c].dropna().drop_duplicates().head(5)] for c in d.columns}}
def inspect_bytes(name,b,depth=0):
    suffix=Path(name).suffix.lower()
    if suffix in (".csv",".tsv",".txt"):
        if suffix==".txt":
            return {"status":"TEXT_PREVIEW","text":b.decode("utf-8",errors="replace")[:12000]}
        d=pd.read_csv(io.BytesIO(b),sep="\t" if suffix==".tsv" else ",",encoding="utf-8-sig",low_memory=False)
        return {"status":"TABLE","schema":frame_receipt(d)}
    if suffix in (".xlsx",".xls"):
        # XLSX can contain highly compressed ZIP members; bound expansion.
        if suffix==".xlsx":
            with zipfile.ZipFile(io.BytesIO(b)) as z:
                require(sum(x.file_size for x in z.infolist())<=128*1024**2,"Workbook expansion")
        book=pd.ExcelFile(io.BytesIO(b))
        require(len(book.sheet_names)<=80,"Sheet count")
        return {"status":"WORKBOOK","sheets":{s:frame_receipt(pd.read_excel(book,sheet_name=s)) for s in book.sheet_names}}
    if suffix==".zip" and depth==0:
        with zipfile.ZipFile(io.BytesIO(b)) as z:
            files=[i for i in z.infolist() if not i.is_dir()]
            require(len(files)<=MAX_FILES and sum(i.file_size for i in files)<=MAX_BYTES,"Archive budget")
            require(all(not PurePosixPath(i.filename).is_absolute() and ".." not in PurePosixPath(i.filename).parts for i in files),"Unsafe archive")
            return {"status":"ARCHIVE","members":[{"name":i.filename,"bytes":i.file_size,"sha256":sha(v),"inspection":inspect_bytes(i.filename,v,1)} for i in files for v in [z.read(i)]]}
    return {"status":"UNPARSED_FORMAT"}
def main(out,work):
    out.mkdir(parents=True,exist_ok=True);work.mkdir(parents=True,exist_ok=True)
    m=get(BASE,{"version":VERSION})
    # Current public metadata can include DOI as string or object.
    if isinstance(m.get("dataset"),dict):m=m["dataset"]
    require(str(m.get("id"))==ID and str(m.get("version"))==str(VERSION),"Dataset version mismatch")
    require(DOI in json.dumps(m).lower(),"Version-specific DOI missing")
    # Root manifest may be embedded or returned by the public files endpoint.
    files=m.get("files")
    if not isinstance(files,list) or not files:
        files=flatten(get(BASE+"/files",{"version":VERSION}))
    folders=m.get("folders",[])
    require(not folders,"Folder inventory requires explicit review")
    require(0<len(files)<=MAX_FILES,"Empty/oversize file manifest")
    manifest=[];total=0;names=set()
    for v in files:
        c=v.get("content_details") or {};name=safe_name(v.get("filename") or v.get("name"))
        require(name not in names,"Duplicate file names");names.add(name)
        url=c.get("download_url") or v.get("download_url")
        size=c.get("size",v.get("size"));digest=c.get("sha256_hash")
        require(isinstance(url,str) and urlparse(url).scheme=="https" and not urlparse(url).username,"Missing public download URL")
        require(size is not None and 0<=int(size)<=MAX_BYTES,"Undeclared file size")
        total+=int(size);require(total<=MAX_BYTES,"Total file budget")
        manifest.append({"name":name,"id":v.get("id"),"size":int(size),"sha256_expected":digest,"download_url":url})
    # Save public metadata but not ephemeral signed URLs.
    write(out/"manifest.json",{"doi":DOI,"version":VERSION,"title":m.get("name") or m.get("title"),"files":[{k:v for k,v in x.items() if k!="download_url"} for x in manifest]})
    print("RIO_MANIFEST "+json.dumps([{k:v for k,v in x.items() if k!="download_url"} for x in manifest]),flush=True)
    results=[]
    for v in manifest:
        b=bytearray()
        with SESSION.get(v["download_url"],stream=True,timeout=(20,90)) as r:
            print("FILE_HTTP",v["name"],r.status_code,flush=True);r.raise_for_status()
            for chunk in r.iter_content(65536):
                b.extend(chunk);require(len(b)<=v["size"],"File larger than manifest")
        b=bytes(b);require(len(b)==v["size"],"File size mismatch")
        h=sha(b)
        if v["sha256_expected"]:require(h.lower()==v["sha256_expected"].lower(),"File checksum mismatch")
        (work/v["name"]).write_bytes(b)
        try:info=inspect_bytes(v["name"],b)
        except Exception as e:info={"status":"SCHEMA_REQUIRES_REVIEW","error_type":type(e).__name__,"message":str(e)[:500]}
        result={"name":v["name"],"bytes":len(b),"sha256":h,"checksum_verified":bool(v["sha256_expected"]),"inspection":info}
        results.append(result)
        print("RIO_FILE "+json.dumps(result,ensure_ascii=False,allow_nan=False),flush=True)
        write(out/"source_receipt.json",{"doi":DOI,"version":VERSION,"files":results,"complete":len(results)==len(manifest),"scope":"Source schema only; no ecological model or independent replication claim."})
    print("RIO_ACQUIRED",len(results),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path,required=True);p.add_argument("--work",type=Path,required=True)
    a=p.parse_args();main(a.out,a.work)
