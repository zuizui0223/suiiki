"""Inventory source archives only; no ecological outcomes or stage cutoffs."""
import argparse,csv,datetime,hashlib,io,json,re,time,urllib.request,zipfile
from pathlib import Path
EA="https://environment.data.gov.uk/ecology/explorer/downloads/"
CAM="https://catalogue.ceh.ac.uk/datastore/eidchub/9a46d428-958f-4ac1-86eb-94eee70c0955/"
FISH={"counts":"FW_Fish_Counts.zip","individual":"FW_Fish_Individual_Lengths.zip","banded":"FW_Fish_Banded_Measurements.zip","types":"FW_Fish_Data_Types.zip"}
CAMELS={"Catchment_Attributes/camels_gb_v2_topographic_attributes.csv":73887,
"Catchment_Attributes/camels_gb_v2_hydrometry_attributes.csv":180275,
"Catchment_Boundaries/camels_gb_v2_catchment_boundaries.dbf":27705,
"Catchment_Boundaries/camels_gb_v2_catchment_boundaries.prj":417,
"Catchment_Boundaries/camels_gb_v2_catchment_boundaries.shp":17592076,
"Catchment_Boundaries/camels_gb_v2_catchment_boundaries.shx":5468}
def norm(v):return re.sub(r"[^a-z0-9]","",v.lower())
def emit(r):print("NFPD_SOURCE_RECEIPT "+json.dumps(r,ensure_ascii=True),flush=True)
def get(url,p,expected=None):
    tmp=p.with_suffix(p.suffix+".part");errors=[]
    for attempt in range(3):
        try:
            h=hashlib.sha256();n=0
            with urllib.request.urlopen(urllib.request.Request(url,headers={"User-Agent":"suiiki-research-source-audit/1.0","Accept-Encoding":"identity"}),timeout=90) as r,tmp.open("wb") as f:
                meta={"http_status":r.status,"content_type":r.headers.get("Content-Type"),"etag":r.headers.get("ETag"),"last_modified":r.headers.get("Last-Modified"),"content_length":r.headers.get("Content-Length"),"final_host":urllib.parse.urlsplit(r.geturl()).hostname}
                while True:
                    b=r.read(2**20)
                    if not b:break
                    n+=len(b)
                    if n>2_000_000_000:raise ValueError("compressed byte budget exceeded")
                    h.update(b);f.write(b)
            if meta["content_length"] is not None and n!=int(meta["content_length"]):raise ValueError("Content-Length mismatch")
            if expected is not None and n!=expected:raise ValueError(f"catalog byte size mismatch: {n} != {expected}")
            if not n:raise ValueError("empty file")
            tmp.replace(p)
            return {"url":url,"file":p.name,"bytes":n,"sha256_observed":h.hexdigest(),"publisher_catalog_bytes":expected,**meta}
        except Exception as e:
            tmp.unlink(missing_ok=True);errors.append(repr(e))
            if attempt<2:time.sleep(3*(attempt+1))
    raise RuntimeError("; ".join(errors))
def scan_csv(z,info):
    for encoding in ("utf-8-sig","cp1252"):
        try:
            with z.open(info) as f,io.TextIOWrapper(f,encoding=encoding,newline="") as t:
                r=csv.reader(t);header=next(r);n=0;bad=0
                for row in r:
                    if not row:continue
                    n+=1
                    if len(row)!=len(header):bad+=1
            if n==0 or bad:raise ValueError(f"empty CSV or inconsistent row widths: {n}, {bad}")
            return {"member":info.filename,"rows":n,"columns":header,"encoding":encoding,"uncompressed_bytes":info.file_size,"crc32":f"{info.CRC:08x}"}
        except UnicodeDecodeError:continue
    raise ValueError("unsupported encoding")
def fish(kind,out):
    p=out/FISH[kind];r=get(EA+p.name,p)
    try:
        with zipfile.ZipFile(p) as z:
            infos=[i for i in z.infolist() if not i.is_dir()]
            if not infos or sum(i.file_size for i in infos)>12_000_000_000:raise ValueError("empty or excessive expanded archive")
            if z.testzip() is not None:raise ValueError("ZIP CRC failure")
            inv=[scan_csv(z,i) for i in infos if i.filename.lower().endswith(".csv")]
            if not inv:raise ValueError("no CSV")
            expected={"counts":{"surveyid","siteid","speciesid","run1"},"individual":{"surveyid","speciesrunid","fishlength"},"banded":{"surveyid","speciesrunid","bandfishcount"},"types":{"surveyid","speciesrunid","fishcount"}}[kind]
            if not all(expected.issubset(set(map(norm,v["columns"]))) for v in inv):raise ValueError("documented header mismatch: "+repr(inv))
        r.update({"status":"STRUCTURE_VERIFIED","zip_crc_verified":True,"csv":inv,"archive_members":[i.filename for i in infos]})
    except Exception as e:
        p.unlink(missing_ok=True);r.update({"status":"FAILED_SCHEMA_OR_INTEGRITY","error":repr(e)})
    return r
def camels(out):
    results=[]
    for path,size in CAMELS.items():
        p=out/Path(path).name
        try:
            r=get(CAM+path,p,size)
            if p.suffix==".csv":
                with p.open(newline="",encoding="utf-8-sig") as f:
                    reader=csv.reader(f);header=next(reader);n=sum(1 for line in reader if line)
                if n!=671:raise ValueError(f"expected 671 station rows, got {n}")
                r.update({"rows":n,"columns":header})
            elif p.suffix==".shp" or p.suffix==".shx":
                with p.open("rb") as f:
                    if f.read(4)!=b"\x00\x00\x27\x0a":raise ValueError("shapefile magic")
            r["status"]="CATALOG_BYTES_VERIFIED"
        except Exception as e:
            p.unlink(missing_ok=True);r={"url":CAM+path,"file":p.name,"status":"FAILED","error":repr(e)}
        results.append(r);emit(r)
    return results
def main():
    ap=argparse.ArgumentParser();ap.add_argument("--kind",choices=[*FISH,"camels"],required=True);ap.add_argument("--out",type=Path,required=True);a=ap.parse_args()
    a.out.mkdir(parents=True,exist_ok=True)
    try:files=camels(a.out) if a.kind=="camels" else [fish(a.kind,a.out)]
    except Exception as e:files=[{"status":"FAILED","kind":a.kind,"error":repr(e)}]
    result={"kind":a.kind,"retrieved_utc":datetime.datetime.now(datetime.timezone.utc).isoformat(),"files":files,"source_scope":"source inventory only; observed digest is not publisher checksum"}
    (a.out/"receipt.json").write_text(json.dumps(result,indent=2)+"\n")
    (a.out/"ATTRIBUTION.txt").write_text("Environment Agency: Freshwater fish surveys (NFPD), Open Government Licence. Contains Environment Agency information (c) Environment Agency.\nCAMELS-GB v2, Coxon et al. (2025), doi:10.5285/9a46d428-958f-4ac1-86eb-94eee70c0955, Open Government Licence. Contains data supplied by UK Centre for Ecology & Hydrology, British Geological Survey, Environment Agency, Natural Resources Wales and Scottish Environmental Protection Agency.\nContains Natural Resources Wales information (c) Natural Resources Wales and database right. All rights reserved. (c) UK Centre for Ecology & Hydrology; (c) University of Bristol; derived from UK bedrock hydrogeological mapping and UK superficial productivity mapping, BGS (c) UKRI.\n")
    emit(result)
    if not all(x["status"] in {"STRUCTURE_VERIFIED","CATALOG_BYTES_VERIFIED"} for x in files):raise SystemExit(2)
if __name__=="__main__":main()
