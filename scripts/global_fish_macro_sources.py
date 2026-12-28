"""Original public source acquisition for global basin-level fish macroecology.
No trait/outcome association. Preserve provider metadata, checksums and ZIP inventory.
"""
import hashlib,json,os,zipfile
from pathlib import Path
import requests
o=Path("global_sources");o.mkdir(exist_ok=True)
ses=requests.Session();ses.headers["User-Agent"]="suiiki-research global freshwater macroecology"
records=[]
def write(name,x):
    (o/name).write_text(json.dumps(x,indent=2,ensure_ascii=False)+"\n")
def get_json(url,name):
    r=ses.get(url,timeout=(30,90));r.raise_for_status();v=r.json();write(name,v);return v
def acquire(label,url,path,md5=None,size=None,limit=1100000000):
    rec={"label":label,"url":url,"file":str(path.relative_to(o))}
    try:
        path.parent.mkdir(parents=True,exist_ok=True);h=hashlib.sha256();m=hashlib.md5();n=0
        with ses.get(url,stream=True,timeout=(30,180)) as r:
            rec.update(http_status=r.status_code,final_url=r.url,content_type=r.headers.get("Content-Type"),last_modified=r.headers.get("Last-Modified"))
            r.raise_for_status()
            if int(r.headers.get("Content-Length") or 0)>limit:raise ValueError("file exceeds fixed budget")
            with path.open("wb") as f:
                for block in r.iter_content(8*1024*1024):
                    n+=len(block)
                    if n>limit:raise ValueError("file exceeds fixed budget")
                    f.write(block);h.update(block);m.update(block)
        if size is not None:assert n==size,"publisher byte count mismatch"
        if md5:assert m.hexdigest()==md5,"publisher MD5 mismatch"
        assert n>0
        rec.update(bytes=n,sha256_observed=h.hexdigest(),md5_observed=m.hexdigest(),publisher_md5=md5)
        if path.suffix.lower() in [".zip",".xlsx"]:
            with zipfile.ZipFile(path) as z:
                info=z.infolist();rec.update(zip_members=len(info),zip_uncompressed=sum(x.file_size for x in info),zip_first_members=[{"name":x.filename,"size":x.file_size,"crc":x.CRC} for x in info[:25]])
                write(str(path.relative_to(o)).replace("/","_")+".inventory.json", [{"name":x.filename,"size":x.file_size,"crc":x.CRC} for x in info])
                if "GSIM" in label:
                    from collections import Counter
                    rec["suffix_counts"]=dict(Counter(Path(x.filename).suffix for x in info if not x.is_dir()))
                    matches=[x for x in info if x.filename.lower().endswith((".mon",".csv",".txt")) and x.file_size>0]
                    if matches:
                        v=matches[0];rec["first_text_member"]=v.filename;rec["first_text_header"]=z.open(v).read(1500).decode("utf-8",errors="replace")
        rec["status"]="ACQUIRED"
    except Exception as e:
        rec.update(status="FAILED",error=repr(e))
        if path.exists():path.unlink()
    records.append(rec);print("GLOBAL_SOURCE_FILE "+json.dumps(rec,ensure_ascii=True),flush=True)
def fig_article(v):
    aid=v["id"]
    version=v.get("version")
    url=f"https://api.figshare.com/v2/articles/{aid}"+(f"/versions/{version}" if version else "")
    obj=get_json(url,f"figshare_{aid}_metadata.json")
    for f in obj.get("files",[]):
        name=Path(f["name"]).name;assert name==f["name"]
        acquire("figshare:"+str(aid),f["downloadUrl"],o/"figshare"/str(aid)/name,md5=f.get("computed_md5") or f.get("supplied_md5"),size=f.get("size"),limit=600000000)
try:
    v=get_json("https://api.figshare.com/v2/articles/24316816/versions/1","trait_record.json")
    fig_article(v)
except Exception as e:records.append({"label":"trait_metadata","status":"FAILED","error":repr(e)})
try:
    v=get_json("https://api.figshare.com/v2/collections/3739145/articles?page_size=100","basin_collection_articles.json")
    assert isinstance(v,list) and 1<=len(v)<100
    for a in v:fig_article(a)
except Exception as e:records.append({"label":"basin_metadata","status":"FAILED","error":repr(e)})
acquire("GSIM_metadata","https://store.pangaea.de/Publications/DoH-etal_2018/GSIM_metadata.zip",o/"GSIM_metadata.zip")
acquire("GSIM_indices","https://store.pangaea.de/Publications/GudmundssonL-etal_2018/GSIM_indices.zip",o/"GSIM_indices.zip")
result={"source_dois":["10.6084/m9.figshare.24316816.v1","10.6084/m9.figshare.c.3739145","10.1594/PANGAEA.887477","10.1594/PANGAEA.887470"],"records":records,"scope":"Source acquisition and archive inventory only; no biological association or basin-flow equivalence established. GSIM CC-BY-SA-3.0, consult provider metadata for other licenses."}
write("receipt.json",result);print("GLOBAL_SOURCE_RECEIPT "+json.dumps(result,ensure_ascii=True),flush=True)
