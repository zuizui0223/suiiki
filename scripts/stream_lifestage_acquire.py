"""Independent stage-resolved stream fish source gate.
Resolve the official DOI metadata and ScienceBase attachment inventories.
No author code execution, no guessed site or stage mappings.
"""
import argparse,hashlib,io,json,re,zipfile
from pathlib import Path,PurePosixPath
from urllib.parse import urlparse
import requests,pandas as pd
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry
SOURCES={
    "duck":{"doi":"10.5066/P1WUVM5S","title_parts":["trout","duck creek"],"sciencebase_id":None},
    "appalachian":{"doi":"10.5066/P9DQID6G","title_parts":["brook trout"],"sciencebase_id":"6439af5dd34ee8d4ade231f8"}
}
API="https://www.sciencebase.gov/catalog"
CAP=48*1024**2
S=requests.Session()
S.mount("https://",HTTPAdapter(max_retries=Retry(total=1,connect=1,read=1,backoff_factor=.5,status_forcelist=[429,500,502,503,504],allowed_methods={"GET"},raise_on_status=False)))
def require(b,msg):
    if not b:raise ValueError(msg)
def emit(k,v):print(k+" "+json.dumps(v,allow_nan=False,ensure_ascii=False),flush=True)
def save(p,v):p.write_text(json.dumps(v,indent=2,allow_nan=False,ensure_ascii=False)+"\n")
def get_json(url,params=None):
    r=S.get(url,params=params,timeout=(12,35),headers={"Accept":"application/json"})
    emit("STAGE_HTTP",{"url":url,"status":r.status_code})
    r.raise_for_status();return r.json()
def item_id(url):
    m=re.search(r"/catalog/item/([a-f0-9]{24})(?:[/?#]|$)",url,re.I)
    return m.group(1).lower() if m else None
def resolve(spec):
    # DataCite is the DOI registry, not a substitute for source content.
    if spec["sciencebase_id"]:return spec["sciencebase_id"],None
    errors=[]
    try:
        j=get_json("https://api.datacite.org/dois/"+spec["doi"])
        a=j["data"]["attributes"]
        require(str(a["doi"]).lower()==spec["doi"].lower(),"DOI metadata identity")
        u=a.get("url","");i=item_id(u)
        emit("STAGE_DATACITE",{"doi":a["doi"],"url":u,"titles":a.get("titles"),"version":a.get("version")})
        if i:return i,u
    except (requests.RequestException,ValueError,KeyError) as ex:errors.append(str(ex)[:400])
    # Public DOI redirect is also authoritative; do not guess item ID.
    try:
        r=S.get("https://doi.org/"+spec["doi"],timeout=(12,35))
        emit("STAGE_DOI_REDIRECT",{"url":r.url,"status":r.status_code})
        i=item_id(r.url)
        if i:return i,r.url
    except requests.RequestException as ex:errors.append(str(ex)[:400])
    raise ValueError("DOI could not resolve to ScienceBase: "+str(errors))
def schema(d):
    return {"preview_rows":len(d),"columns":list(map(str,d.columns)),
        "dtypes":{str(k):str(v) for k,v in d.dtypes.items()},
        "missing_preview":{str(k):int(v) for k,v in d.isna().sum().items()},
        "examples":{str(k):[str(v)[:160] for v in d[k].dropna().unique()[:6]] for k in d.columns}}
def inspect(name,b,depth=0):
    suf=Path(name).suffix.lower()
    if suf in (".csv",".tsv",".tab"):
        errors=[]
        for enc in ("utf-8-sig","cp1252"):
            try:
                return {"kind":"table_preview","encoding":enc,"schema":schema(pd.read_csv(io.BytesIO(b),sep="," if suf==".csv" else "\t",nrows=150,encoding=enc))}
            except (UnicodeError,pd.errors.ParserError,ValueError) as e:errors.append(str(e)[:200])
        return {"kind":"needs_review","errors":errors}
    if suf==".xlsx":
        with zipfile.ZipFile(io.BytesIO(b)) as z:
            require(sum(i.file_size for i in z.infolist())<128*1024**2,"Workbook expansion")
        x=pd.ExcelFile(io.BytesIO(b));require(len(x.sheet_names)<=40,"Workbook sheet count")
        return {"kind":"workbook_preview","sheets":{s:schema(pd.read_excel(x,sheet_name=s,nrows=150)) for s in x.sheet_names}}
    if suf==".zip" and depth==0:
        with zipfile.ZipFile(io.BytesIO(b)) as z:
            ff=[i for i in z.infolist() if not i.is_dir()]
            require(len(ff)<=300 and sum(i.file_size for i in ff)<=512*1024**2,"Archive declared inventory")
            require(all(not PurePosixPath(i.filename).is_absolute() and ".." not in PurePosixPath(i.filename).parts for i in ff),"Unsafe member path")
            return {"kind":"archive","members":[{"name":i.filename,"bytes":i.file_size,"crc32":f"{i.CRC:08x}",
                "preview":inspect(i.filename,z.read(i),1) if i.file_size<=5*1024**2 and Path(i.filename).suffix.lower() in (".csv",".tsv",".xlsx",".txt",".md",".xml") else None} for i in ff]}
    if suf in (".txt",".md",".xml",".json",".r",".py"):
        return {"kind":"text_preview","text":b.decode("utf-8-sig",errors="replace")[:16000]}
    return {"kind":"unparsed"}
def download(url,size):
    b=bytearray()
    with S.get(url,timeout=(12,70),stream=True) as r:
        emit("STAGE_DOWNLOAD",{"url_host":urlparse(url).hostname,"status":r.status_code})
        r.raise_for_status()
        for c in r.iter_content(65536):
            b.extend(c);require(len(b)<=CAP and (size is None or len(b)<=size),"File byte cap")
    return bytes(b)
def run(which,out,raw):
    spec=SOURCES[which];out.mkdir(parents=True,exist_ok=True);raw.mkdir(parents=True,exist_ok=True)
    i,url=resolve(spec)
    root=get_json(API+"/item/"+i,{"format":"json"})
    require(root.get("id")==i and all(t in str(root.get("title","")).lower() for t in spec["title_parts"]),"Root item identity/title")
    # DOI link/identifier must be recorded on the official root or from
    # the DOI resolver. Explicit known article-linked Appalachian ID.
    require(spec["doi"].lower() in json.dumps(root).lower() or url is not None or spec["sciencebase_id"]==i,"Root DOI identity")
    queue=[root];seen=set();items=[];manifest=[]
    while queue:
        m=queue.pop(0);ident=m["id"]
        require(ident not in seen and len(seen)<12,"Child inventory cap/duplicate");seen.add(ident)
        item={"id":ident,"title":m.get("title"),"summary":str(m.get("summary",""))[:15000],"has_children":m.get("hasChildren"),"files":[]}
        for f in m.get("files",[]):
            name=f.get("name");u=f.get("url");size=f.get("size");checksum=f.get("checksum")
            require(isinstance(name,str) and Path(name).name==name,"Unexpected file name")
            rec={"item":ident,"name":name,"size":size,"checksum":checksum,"url":u,"contentType":f.get("contentType")}
            manifest.append(rec);item["files"].append(rec)
        items.append(item)
        if m.get("hasChildren"):
            child=get_json(API+"/items",{"parentId":ident,"format":"json","max":20})
            rr=child.get("items",[]);require(len(rr)<=12,"Too many children")
            for v in rr:
                if v["id"] not in seen:queue.append(get_json(API+"/item/"+v["id"],{"format":"json"}))
    result={"source":which,"doi":spec["doi"],"root_id":i,"items":items,"manifest":manifest,"files":[]}
    save(out/"source_receipt.json",result);emit("STAGE_MANIFEST",result)
    require(len(manifest)>0 and len(manifest)<=60,"No/oversize attachment manifest")
    budget=0
    for f in manifest:
        name=f["name"];size=f["size"];u=f["url"];ext=Path(name).suffix.lower()
        if ext not in (".csv",".tsv",".tab",".xlsx",".txt",".md",".xml",".json",".zip",".r",".py",".rds",".rdata"):continue
        if not isinstance(size,int) or not 0<size<=CAP or budget+size>CAP:
            emit("STAGE_SKIP",{"name":name,"reason":"size/budget"});continue
        require(isinstance(u,str) and urlparse(u).scheme=="https" and urlparse(u).hostname in ("www.sciencebase.gov","sciencebase.gov","prod-is-usgs-sb-prod-publish.s3.amazonaws.com","data.usgs.gov"),"Nonofficial attachment link")
        b=download(u,size);require(len(b)==size,"Declared file size mismatch")
        ck=f.get("checksum") or {};verified=None
        if isinstance(ck,dict):
            alg=str(ck.get("type","")).lower().replace("-","");v=ck.get("value")
            if alg in ("md5","sha1","sha256") and v:
                require(hashlib.new(alg,b).hexdigest().lower()==str(v).lower(),"Declared checksum mismatch")
                verified=alg
        p=raw/f["item"];p.mkdir(exist_ok=True);(p/name).write_bytes(b)
        rc={"item":f["item"],"name":name,"size":len(b),"sha256":hashlib.sha256(b).hexdigest(),"published_checksum_verified":verified}
        result["files"].append(rc);budget+=len(b);save(out/"source_receipt.json",result)
        try:rc["inspection"]=inspect(name,b)
        except (ValueError,UnicodeError,KeyError,zipfile.BadZipFile,pd.errors.ParserError) as e:rc["inspection"]={"kind":"needs_review","error":str(e)[:500]}
        save(out/"source_receipt.json",result);emit("STAGE_FILE",rc)
    emit("STAGE_ACQUIRED",{"source":which,"files":len(result["files"]),"bytes":budget})
    require(bool(result["files"]),"No verified data attachments")
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--source",choices=SOURCES,required=True);p.add_argument("--out",type=Path,required=True);p.add_argument("--raw",type=Path,required=True)
    a=p.parse_args();run(a.source,a.out,a.raw)
