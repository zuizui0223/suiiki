"""Validate fixed package and derive an auditable matrix receipt."""
import argparse,csv,hashlib,json
from pathlib import Path
import requests
ARTICLE=24938607
FILE=44641630
MD5="225741ac5ca5017ba4cefc8ae8cbb66a"
SIZE=30990913
def main(mode,out):
    out.mkdir(parents=True,exist_ok=True)
    p=out/"finsyncR_1.0.0.tar.gz"
    if mode=="download":
        r=requests.get(f"https://api.figshare.com/v2/articles/{ARTICLE}/versions/1",timeout=(20,45))
        r.raise_for_status();meta=r.json()
        if meta.get("version")!=1 or meta.get("id")!=ARTICLE:raise ValueError("Archive version mismatch")
        f=[x for x in meta.get("files",[]) if x["id"]==FILE and x["name"]==p.name]
        if len(f)!=1 or f[0].get("size")!=SIZE or f[0].get("computed_md5")!=MD5:raise ValueError("Published file manifest mismatch")
        r=requests.get(f"https://api.figshare.com/v2/file/download/{FILE}",timeout=(20,120))
        r.raise_for_status();b=r.content
        if len(b)!=SIZE or hashlib.md5(b).hexdigest()!=MD5:raise ValueError("Frozen package hash mismatch")
        p.write_bytes(b)
        q={"article":ARTICLE,"version":1,"doi":meta.get("doi"),"file_id":FILE,
            "package_md5":MD5,"package_sha256":hashlib.sha256(b).hexdigest(),
            "package_bytes":len(b),"function":"getFishData(dataType='abun', taxonLevel='Species', agency=c('USGS','EPA'), standardize='CPUE', hybrids=FALSE, sharedTaxa=FALSE, boatableStreams=FALSE)",
            "source_note":"official package may download EPA source tables at run time; fingerprint of package does not pin every live upstream file"}
        (out/"package_receipt.json").write_text(json.dumps(q,indent=2)+"\n")
        print("FIN_SYNC_PACKAGE "+json.dumps(q),flush=True)
    else:
        q=json.loads((out/"package_receipt.json").read_text());p=out/"fish.csv"
        with p.open(encoding="utf-8-sig",newline="") as f:
            r=csv.reader(f);cols=next(r);n=sum(1 for _ in r)
        if n<=0 or len(cols)!=len(set(cols)):raise ValueError("Invalid derived matrix")
        q.update({"rows":n,"columns":len(cols),"csv_sha256":hashlib.sha256(p.read_bytes()).hexdigest()})
        (out/"fish_source.json").write_text(json.dumps(q,indent=2)+"\n")
        print("FIN_SYNC_MATRIX "+json.dumps(q),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--mode",choices=["download","receipt"],required=True);p.add_argument("--out",type=Path,required=True);a=p.parse_args();main(a.mode,a.out)
