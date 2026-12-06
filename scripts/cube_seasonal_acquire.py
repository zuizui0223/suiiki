"""Fetch published Cube River seasonal fish data, validate identities, inspect schema.
Two seasons, one basin: independent comparison, not a movement experiment.
"""
import argparse,hashlib,io,json
from pathlib import Path
from urllib.parse import quote,urljoin,urlparse
from html.parser import HTMLParser
import pandas as pd
import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry
DOI="10.5061/dryad.3tx95x6rj"
EXPECTED={"Cube_fish_env_2021.csv","Cube_fish_spp_2021.csv","README.md"}
BASE="https://datadryad.org"
MAX=1024**2
S=requests.Session()
S.mount("https://",HTTPAdapter(max_retries=Retry(total=2,backoff_factor=1,status_forcelist=[429,500,502,503,504],allowed_methods={"GET"},raise_on_status=False)))
def require(b,msg):
    if not b:raise ValueError(msg)
def get_json(u):
    r=S.get(u,timeout=(15,45),headers={"Accept":"application/json"})
    print("CUBE_HTTP",r.status_code,urlparse(u).path,flush=True);r.raise_for_status()
    return r.json()
def link(j,k):
    v=j.get("_links",{}).get(k,{}).get("href")
    require(isinstance(v,str) and v,"Missing API link "+k)
    u=urljoin(BASE,v);require(urlparse(u).scheme=="https" and urlparse(u).hostname=="datadryad.org","Unexpected API link host")
    return u
class PublicLinks(HTMLParser):
    def __init__(self):
        super().__init__();self.links=[]
    def handle_starttag(self,tag,attrs):
        if tag=="a":
            h=dict(attrs).get("href")
            if h:self.links.append(h)
def public_download_links():
    # Use only an actual public href listed by the official dataset page.
    page=BASE+"/dataset/"+quote("doi:"+DOI,safe=":")
    r=S.get(page,timeout=(15,45))
    print("CUBE_PUBLIC_PAGE",r.status_code,urlparse(r.url).path,flush=True)
    if r.status_code!=200:return []
    p=PublicLinks();p.feed(r.text)
    return sorted({urljoin(r.url,h) for h in p.links if urlparse(urljoin(r.url,h)).scheme=="https"
        and urlparse(urljoin(r.url,h)).hostname=="datadryad.org"
        and "/stash/downloads/file_stream/" in urlparse(urljoin(r.url,h)).path})
def retrieve(u):
    b=bytearray()
    with S.get(u,timeout=(15,60),stream=True) as r:
        print("CUBE_DOWNLOAD_HTTP",r.status_code,urlparse(u).path,flush=True)
        if r.status_code in (401,403):return None,r.status_code
        r.raise_for_status()
        for chunk in r.iter_content(65536):
            b.extend(chunk);require(len(b)<=MAX,"Byte budget")
    return bytes(b),200
def shape(d):
    return {"rows":len(d),"columns":list(d.columns),"types":{k:str(v) for k,v in d.dtypes.items()},
        "missing":{k:int(v) for k,v in d.isna().sum().items()},
        "examples":{k:[str(v) for v in d[k].dropna().unique()[:5]] for k in d.columns}}
def main(out,raw):
    out.mkdir(parents=True,exist_ok=True);raw.mkdir(parents=True,exist_ok=True)
    j=get_json(BASE+"/api/v2/datasets/"+quote("doi:"+DOI,safe=""))
    require(DOI.lower() in str(j.get("identifier","")).lower(),"DOI mismatch")
    print("CUBE_DATASET",json.dumps({k:j.get(k) for k in ("identifier","title","publicationDate","lastModificationDate","versionNumber","license")},ensure_ascii=False),flush=True)
    v=get_json(link(j,"stash:versions"))
    vs=v.get("_embedded",{}).get("stash:versions",[])
    require(isinstance(vs,list) and vs,"No version inventory")
    versions=[{k:x.get(k) for k in ("versionNumber","version","publicationDate","lastModificationDate","id")} for x in vs]
    print("CUBE_VERSIONS",json.dumps(versions),flush=True)
    # Source landing page identifies the published 2026-01-06 release.
    # Do not silently choose a newer data version.
    require(len(vs)==1 and vs[0].get("versionNumber")==4,"Pinned publicly listed version 4 changed")
    v=vs[0];f=get_json(link(v,"stash:files"))
    fs=f.get("_embedded",{}).get("stash:files",[])
    names={Path(str(x.get("path",""))).name for x in fs}
    require(len(fs)==3 and names==EXPECTED,"Published three-file inventory mismatch")
    manifest=[{"path":x.get("path"),"size":x.get("size"),"digest":x.get("digest"),"digestType":x.get("digestType"),
        "api_download_path":urlparse(link(x,"stash:download")).path} for x in fs]
    print("CUBE_MANIFEST",json.dumps(manifest),flush=True)
    receipt={"doi":DOI,"versions":versions,"manifest":manifest,"files":[]}
    (out/"cube_source_receipt.json").write_text(json.dumps(receipt,indent=2,ensure_ascii=False)+"\n")
    public_links=None
    for x in fs:
        name=Path(x["path"]).name
        size=x.get("size");require(isinstance(size,int) and 0<size<MAX,"Invalid file size")
        u=link(x,"stash:download")
        b,status=retrieve(u)
        if status in (401,403):
            # API may require a token even though the article links a public
            # data download. Only use the repository's advertised public
            # hyperlink for the same file; never invent a path or use auth.
            if public_links is None:public_links=public_download_links()
            file_id=urlparse(u).path.rstrip("/").split("/")[-2]
            matching=[v for v in public_links if urlparse(v).path.rstrip("/").split("/")[-1]==file_id]
            print("CUBE_PUBLIC_FILE_MATCH",name,file_id,len(matching),flush=True)
            require(len(matching)==1,"API access denied and no unique advertised public download for "+name)
            b,status=retrieve(matching[0])
        require(b is not None and status==200,"Public source access denied")
        require(len(b)==size,"File size mismatch")
        digest=x.get("digest");dtype=str(x.get("digestType","")).lower().replace("-","")
        if digest and dtype in ("sha256","md5","sha1"):
            require(hashlib.new(dtype,b).hexdigest().lower()==str(digest).lower(),"Published digest mismatch")
        (raw/name).write_bytes(b)
        rc={"name":name,"size":size,"sha256":hashlib.sha256(b).hexdigest(),"published_digest":digest,"digest_type":dtype}
        if name.endswith(".csv"):
            rc["schema"]=shape(pd.read_csv(io.BytesIO(b),encoding="utf-8-sig"))
        else:rc["readme"]=b.decode("utf-8-sig")[:12000]
        receipt["files"].append(rc);print("CUBE_FILE",json.dumps(rc,ensure_ascii=False),flush=True)
        (out/"cube_source_receipt.json").write_text(json.dumps(receipt,indent=2,ensure_ascii=False)+"\n")
    print("CUBE_ACQUIRED",len(receipt["files"]),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path,required=True);p.add_argument("--raw",type=Path,required=True)
    a=p.parse_args();main(a.out,a.raw)
