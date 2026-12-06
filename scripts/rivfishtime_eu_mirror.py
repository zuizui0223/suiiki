"""Use a separately published public GeoParquet edition, never retry the 403 host.
All original observation and model rules remain unchanged.
"""
import argparse,hashlib,json,math,re
from pathlib import Path
import requests
import numpy as np
import geopandas as gpd
import pyarrow.parquet as pq
import rivfishtime_eu_network as base
from rivfishtime_eu_network import FIELDS,integer

REPO="cassini-team-todo/hydro-rivers-europe"
REV="d43804121071d6693ec545fa43c27addbd686cad"
NAME="HydroRIVERS_v10_eu.geoparquet"
API=f"https://huggingface.co/api/datasets/{REPO}/tree/{REV}"
URL=f"https://huggingface.co/datasets/{REPO}/resolve/{REV}/{NAME}"
MAX_BYTES=100*1024**2

def mirror_download(out):
    r=requests.get(API,timeout=(15,45))
    r.raise_for_status()
    nodes=r.json()
    if not isinstance(nodes,list):raise ValueError("Unexpected public mirror metadata")
    files=[{"path":x.get("path"),"type":x.get("type"),"size":x.get("size")} for x in nodes]
    print("EU_MIRROR_MANIFEST "+json.dumps(files),flush=True)
    hits=[x for x in nodes if x.get("type")=="file" and x.get("path")==NAME]
    if len(hits)!=1:raise ValueError("Pinned public release lacks the documented GeoParquet file")
    rec=hits[0];n=int(rec["size"])
    if not 0<n<=MAX_BYTES:raise ValueError("Mirror byte cap")
    lfs=rec.get("lfs") or {}
    expected=lfs.get("oid") or lfs.get("sha256")
    if isinstance(expected,str):expected=expected.removeprefix("sha256:")
    if not expected or not re.fullmatch(r"[a-f0-9]{64}",expected):
        raise ValueError("No verifiable LFS SHA-256 in pinned file metadata")
    if "size" in lfs and int(lfs["size"])!=n:raise ValueError("LFS size mismatch")
    p=out/NAME;h=hashlib.sha256();size=0
    with requests.get(URL,stream=True,timeout=(20,90)) as resp:
        resp.raise_for_status()
        with p.open("wb") as f:
            for b in resp.iter_content(1024*1024):
                size+=len(b)
                if size>n:raise ValueError("Published file length exceeded")
                h.update(b);f.write(b)
    if size!=n or h.hexdigest()!=expected:raise ValueError("Pinned published file checksum/size mismatch")
    info={"repository":REPO,"revision":REV,"path":NAME,"url":URL,"manifest_url":API,
          "bytes":n,"sha256":expected,"source":"independently published public conversion, not publisher-verified byte identity"}
    base.write(out/"mirror_source_receipt.json",info)
    print("EU_MIRROR_SOURCE "+json.dumps(info),flush=True)
    return p,info

def load_parquet_network(path):
    pf=pq.ParquetFile(path)
    if not 100000<=pf.metadata.num_rows<=2000000:raise ValueError("Unexpected regional parquet row count")
    geo=json.loads(pf.schema_arrow.metadata[b"geo"])
    geometry=geo["primary_column"]
    if geometry in FIELDS or not set(FIELDS+[geometry])<=set(pf.schema_arrow.names):
        raise ValueError("Unexpected GeoParquet schema")
    g=gpd.read_parquet(path,columns=FIELDS+[geometry])
    if g.crs is None or g.crs.to_epsg()!=4326 or not set(FIELDS)<=set(g):raise ValueError("HydroRIVERS CRS/schema mismatch")
    ids=np.asarray(g.HYRIV_ID)
    if not np.isfinite(ids).all() or any(ids!=ids.astype(np.int64)) or g.HYRIV_ID.duplicated().any():raise ValueError("Invalid/duplicate reach IDs")
    nex={};length={};main={};basin={}
    for row in g[FIELDS].itertuples(index=False,name=None):
        i,j,m,L,b=row;i=integer(i);j=integer(j);m=integer(m);b=integer(b);L=float(L)
        if i<=0 or j<0 or not math.isfinite(L) or L<=0:raise ValueError("Invalid network attribute")
        nex[i]=j;length[i]=L;main[i]=m;basin[i]=b
    # This separately published copy is not byte-verified against official
    # HydroRIVERS. Require region-coded IDs and internally coherent routing.
    if any(i//10_000_000!=2 for i in nex):
        raise ValueError("Non-European HydroRIVERS region IDs")
    # MAIN_RIV describes the terminal reach. An inconsistent downstream
    # link or terminal identifier invalidates the graph, not fish records.
    disagreements=sum(main[i]!=main[j] for i,j in nex.items() if j in nex)
    terminals_bad=sum(main[i]!=i for i,j in nex.items() if j==0)
    missing_main=sum(m not in nex for m in main.values())
    graph_audit={"main_river_disagreements_on_links":disagreements,"inconsistent_terminal_main_river":terminals_bad,
                 "missing_main_river_ids":missing_main,"bounds":g.total_bounds.tolist(),"parquet_rows":pf.metadata.num_rows}
    print("EU_MIRROR_GRAPH_AUDIT "+json.dumps(graph_audit,allow_nan=False),flush=True)
    if disagreements or terminals_bad:raise ValueError("Inconsistent graph attributes in mirror")
    good=g.geometry.notna()&(~g.geometry.is_empty)&g.geometry.geom_type.isin(("LineString","MultiLineString"))&g.geometry.is_valid
    geom=g.geometry[good].to_numpy();gid=g.HYRIV_ID[good].to_numpy(dtype=np.int64)
    if not len(geom):raise ValueError("No usable river geometry")
    return nex,length,main,basin,geom,gid,{"network_reaches":len(g),"usable_geometries":len(geom),
        "invalid_geometry_rows":int((~good).sum()),"missing_downstream_references":sum(j!=0 and j not in nex for j in nex.values()),
        "terminal_reaches":sum(j==0 for j in nex.values()),"crs":str(g.crs),"graph_audit":graph_audit,"source_edition":"third-party converted GeoParquet, official equivalence unverified"}

def dynamic_inventory(out):
    # Inspect a distinct peer-reviewed dynamic model archive; metadata only.
    # The Döll et al. product uses a different reach delineation, not HYRIV_ID.
    url="https://api.figshare.com/v2/articles/24591807/versions/1"
    try:
        r=requests.get(url,timeout=(15,45));r.raise_for_status();j=r.json()
        z={"url":url,"status":"metadata_ok","title":j.get("title"),"doi":j.get("doi"),
           "version":j.get("version"),"license":j.get("license"),
           "files":[{"name":x.get("name"),"size":x.get("size"),"id":x.get("id"),"md5":x.get("supplied_md5"),"download_url":x.get("downloadUrl") or x.get("download_url")} for x in j.get("files",[])],
           "scope":"published monthly no-flow-class archive metadata only; distinct network, no reach crosswalk or data acquisition"}
    except Exception as e:z={"url":url,"status":"metadata_unavailable","reason":str(e)}
    base.write(out/"dynamic_archive_inventory.json",z)
    print("EU_DYNAMIC_ARCHIVE "+json.dumps(z,allow_nan=False),flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--source",type=Path);p.add_argument("--out",type=Path,required=True);p.add_argument("--inventory-only",action="store_true");a=p.parse_args()
    a.out.mkdir(parents=True,exist_ok=True)
    if a.inventory_only:dynamic_inventory(a.out)
    else:
        base.tests()
        # Substitute input reader only, not analysis rules or thresholds.
        base.download=mirror_download
        base.load_network=load_parquet_network
        base.run(a.source,a.out)
