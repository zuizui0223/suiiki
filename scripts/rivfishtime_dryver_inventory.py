"""Acquire the two fixed public DRYvER archives; inspect actual dynamic network schema.

Do not assign HYRIV_ID to DRYVER_RIV. No temporal path, class ordering or
biological model until the actual source schema and date coding are verified.
"""
import argparse,hashlib,json,math,re,zipfile
from collections import Counter
from pathlib import Path,PurePosixPath
import requests
import numpy as np
import pandas as pd
import pyogrio
from shapely import STRtree
from rivfishtime_eu_network import load_frame,snap,write

API="https://api.figshare.com/v2/articles/24591807/versions/1"
FILES={"Data.zip":(43538745,338707931,"c5fe3356e834fd1a76610ceb917e5750"),
       "results.zip":(43540353,274044860,"0c2cb3136a6f969b995bc533b6976716")}
MAX_TOTAL_DOWNLOAD=650*1024**2
MAX_EXTRACTED=4*1024**3
MAX_ENTRIES=100000
MAX_MEMBER=3*1024**3
EXPECTED_REACHES=1533471

def sha(p):
    h=hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda:f.read(1024*1024),b""):h.update(b)
    return h.hexdigest()
def acquire(root):
    root.mkdir(parents=True,exist_ok=True)
    r=requests.get(API,timeout=(15,45));r.raise_for_status();j=r.json()
    if j.get("doi")!="10.6084/m9.figshare.24591807.v1" or int(j.get("version",0))!=1:
        raise ValueError("Pinned public archive version mismatch")
    if sum(x[1] for x in FILES.values())>MAX_TOTAL_DOWNLOAD:raise ValueError("Total byte budget")
    rc={}
    for name,(fid,n,md5) in FILES.items():
        hits=[f for f in j["files"] if f["name"]==name]
        if len(hits)!=1:raise ValueError("Unexpected public release manifest")
        f=hits[0]
        if (int(f["id"]),int(f["size"]),f["supplied_md5"])!=(fid,n,md5):raise ValueError("File manifest changed")
        url=f"https://ndownloader.figshare.com/files/{fid}"
        p=root/name;h=hashlib.md5();hs=hashlib.sha256();size=0
        with requests.get(url,stream=True,timeout=(30,120)) as res:
            res.raise_for_status()
            with p.open("wb") as stream:
                for b in res.iter_content(1024*1024):
                    size+=len(b)
                    if size>n:raise ValueError("Declared file size exceeded")
                    h.update(b);hs.update(b);stream.write(b)
        if size!=n or h.hexdigest()!=md5:raise ValueError("Pinned archive checksum mismatch")
        rc[name]={"id":fid,"size":size,"md5":md5,"sha256":hs.hexdigest(),"download_url":url}
        print("DRYVER_ACQUIRED "+json.dumps({"name":name,**rc[name]}),flush=True)
    return {"doi":j["doi"],"title":j["title"],"license":j.get("license"),"archives":rc,
            "description":str(j.get("description",""))[:20000]}

def manifest(root):
    allfiles=[]
    for name in FILES:
        with zipfile.ZipFile(root/name) as z:
            info=z.infolist()
            if len(info)>MAX_ENTRIES:raise ValueError("Archive member count budget")
            for a in info:
                if a.is_dir():continue
                path=PurePosixPath(a.filename.replace("\\","/"))
                if path.is_absolute() or ".." in path.parts:raise ValueError("Unsafe archive member name")
                allfiles.append({"archive":name,"member":a.filename,"path":str(path),"bytes":a.file_size,
                                 "compressed_bytes":a.compress_size,"crc32":f"{a.CRC:08x}"})
    return allfiles

def choose(files):
    # Known geometry and matrix names from the original modeling code,
    # not guesses based on which data produce favorable biological results.
    g=[v for v in files if PurePosixPath(v["path"]).name.lower()=="01_dryver_net_eu.shp"]
    f=[v for v in files if PurePosixPath(v["path"]).name.lower()=="res_nets_mat_dt.fst"]
    if len(g)>1 or len(f)>1:raise ValueError("Ambiguous original geometry/matrix filenames")
    selected=[];geometry=None;fst=None
    if g:
        x=g[0];stem=x["path"][:-4];geometry=x
        selected.extend(v for v in files if v["archive"]==x["archive"] and v["path"] in {stem+e for e in (".shp",".shx",".dbf",".prj",".cpg")})
        if not {".shp",".shx",".dbf",".prj"}<={PurePosixPath(v["path"]).suffix for v in selected}:
            raise ValueError("Missing geometry companion")
    if f:fst=f[0];selected.append(fst)
    # When released as geodatabase rather than FST, inspect candidate
    # container names; leave layer/field interpretation to actual metadata.
    gd=set()
    for v in files:
        parts=PurePosixPath(v["path"]).parts
        for i,k in enumerate(parts):
            if k.lower().endswith(".gdb"):gd.add((v["archive"],"/".join(parts[:i+1])))
    # Only a single full-result geodatabase, if unambiguous by its name.
    candidates=[x for x in gd if "intermitt" in x[1].lower() or "class" in x[1].lower()]
    database=None
    if not fst and len(candidates)==1:
        name,prefix=candidates[0]
        selected.extend(v for v in files if v["archive"]==name and v["path"].startswith(prefix+"/"))
        database={"archive":name,"path":prefix}
    return selected,geometry,fst,database,sorted([list(x) for x in gd])

def extract(root,work,selected):
    if sum(v["bytes"] for v in selected)>MAX_EXTRACTED or any(v["bytes"]>MAX_MEMBER for v in selected):
        raise ValueError("Selected-member extraction budget")
    paths={}
    for name in FILES:
        with zipfile.ZipFile(root/name) as z:
            for v in selected:
                if v["archive"]!=name:continue
                # Prefix by source archive to retain unambiguous origin.
                target=work/Path(name).stem/v["path"]
                target.parent.mkdir(parents=True,exist_ok=True)
                with z.open(v["member"]) as a,target.open("wb") as b:
                    for chunk in iter(lambda:a.read(1024*1024),b""):b.write(chunk)
                if target.stat().st_size!=v["bytes"]:raise ValueError("Archive member length mismatch")
                paths[(name,v["path"])]=target
    return paths

def info(path,layer=None):
    r=pyogrio.read_info(path,layer=layer)
    return {"features":int(r["features"]),"crs":str(r["crs"]),"geometry_type":str(r["geometry_type"]),
            "fields":list(map(str,r["fields"])),"dtypes":list(map(str,r["dtypes"])),
            "bounds":[float(x) for x in r["total_bounds"]] if r["total_bounds"] is not None else None}

def snap_dynamic(path,src,out):
    r=info(path);print("DRYVER_GEOMETRY_SCHEMA "+json.dumps(r),flush=True)
    required={"DRYVER_RIV","from_node","to_node"}
    if not required<=set(r["fields"]):
        return {"status":"SCHEMA_REQUIRES_REVIEW","metadata":r}
    if r["features"]!=EXPECTED_REACHES:
        return {"status":"REACH_COUNT_REQUIRES_REVIEW","metadata":r}
    # The documented node fields are inspected, not assumed directed
    # until the author documentation or coordinate topology confirms it.
    g=pyogrio.read_dataframe(path,columns=sorted(required))
    if g.crs is None:raise ValueError("Missing source CRS")
    orig=g.crs.to_string()
    if g.crs.to_epsg()!=4326:g=g.to_crs(4326)
    # Native IDs and node IDs must be integer; no forced row-number mapping.
    ids={}
    for name in required:
        x=pd.to_numeric(g[name],errors="raise").to_numpy(float)
        if not np.isfinite(x).all() or not np.equal(x,np.trunc(x)).all():raise ValueError("Noninteger geometry IDs")
        ids[name]=x.astype(np.int64)
    if len(set(ids["DRYVER_RIV"]))!=len(g):raise ValueError("Duplicate native reach ID")
    good=g.geometry.notna()&(~g.geometry.is_empty)&g.geometry.geom_type.isin(("LineString","MultiLineString"))&g.geometry.is_valid
    geoms=g.geometry[good].to_numpy();gid=ids["DRYVER_RIV"][good.to_numpy()]
    if not len(geoms):raise ValueError("No usable geometry")
    _,edges,md=load_frame(src);tree=STRtree(geoms);cache={};snaps={}
    # Same endpoint snapping rules as frozen static network branch.
    for k,v in md.items():
        key=(v["Latitude"],v["Longitude"])
        if key not in cache:cache[key]=snap(v,geoms,gid,tree)
        snaps[k]=dict(cache[key])
    p=out/"dryver_endpoint_snaps.json";write(p,snaps)
    fn,tn=ids["from_node"],ids["to_node"];fc=Counter(map(int,fn));tc=Counter(map(int,tn))
    pairs=set(tuple(sorted((a,b))) for a,b in zip(edges.source_series,edges.target_series))
    # Summarize mapped endpoint coverage without making any path claim.
    both=sum(all(snaps[k]["status"]=="unique_nearby_reach" for k in pair) for pair in pairs)
    result={"status":"NATIVE_GEOMETRY_SNAP_COMPLETE","metadata":r,"original_crs":orig,
        "usable_geometries":len(geoms),"invalid_geometry_rows":int((~good).sum()),
        "native_id_min":int(ids["DRYVER_RIV"].min()),"native_id_max":int(ids["DRYVER_RIV"].max()),
        "node_diagnostic":{"distinct_from_nodes":len(fc),"distinct_to_nodes":len(tc),
            "from_node_with_multiple_reaches":sum(n>1 for n in fc.values()),
            "to_node_with_multiple_reaches":sum(n>1 for n in tc.values()),
            "self_loop_rows":int(np.equal(fn,tn).sum()),
            "nonpositive_from_node_rows":int((fn<=0).sum()),"nonpositive_to_node_rows":int((tn<=0).sum())},
        "candidate_series":len(md),"snap_status":dict(Counter(v["status"] for v in snaps.values())),
        "candidate_static_pairs":len(pairs),"pairs_both_unique_native_snaps":both,
        "endpoint_snaps_sha256":sha(p),
        "scope":"native geometry proximity only, no HYRIV_ID crosswalk, directed path or flow-state claim"}
    print("DRYVER_NATIVE_SNAP "+json.dumps(result,allow_nan=False),flush=True)
    return result

def run(src,out,work):
    out.mkdir(parents=True,exist_ok=True);work.mkdir(parents=True,exist_ok=True)
    raw=work/"archives";source=acquire(raw);files=manifest(raw)
    write(out/"dryver_archive_manifest.json",files)
    selected,g,f,d,dbs=choose(files)
    receipt={"source":source,"member_count":len(files),
       "archive_uncompressed_bytes":sum(v["bytes"] for v in files),
       "selected_members":selected,"native_geometry_member":g,"monthly_fst_member":f,
       "geodatabases":dbs,"selected_geodatabase":d,
       "nested_archives":[v for v in files if v["path"].lower().endswith((".zip",".7z",".tar",".gz"))][:100],
       "manifest_sha256":sha(out/"dryver_archive_manifest.json"),
       "scope":"archive/schema and native endpoint feasibility; no monthly prediction decoding or biological effect"}
    write(out/"dryver_inventory.json",receipt)
    print("DRYVER_INVENTORY "+json.dumps({k:v for k,v in receipt.items() if k!="source"},allow_nan=False),flush=True)
    paths=extract(raw,work/"extracted",selected)
    if g:
        path=paths[(g["archive"],g["path"])]
        receipt["native_geometry"]=snap_dynamic(path,src,out)
    if f:
        path=paths[(f["archive"],f["path"])]
        receipt["monthly_fst"]={"status":"ACQUIRED_NOT_DECODED","bytes":path.stat().st_size,"sha256":sha(path)}
        # The wrapper inspects metadata and small first/last rows with
        # the author's fst reader if that file actually exists.
        (work/"fst_path.txt").write_text(str(path))
    if d:
        path=work/"extracted"/Path(d["archive"]).stem/d["path"]
        layers=pyogrio.list_layers(path)
        receipt["gdb_layers"]=[{"layer":str(row[0]),**info(path,str(row[0]))} for row in layers]
        print("DRYVER_GDB_SCHEMA "+json.dumps(receipt["gdb_layers"],allow_nan=False),flush=True)
    write(out/"dryver_inventory.json",receipt)
    print("DRYVER_SUMMARY "+json.dumps(receipt,allow_nan=False),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("source","out","work"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args();run(a.source,a.out,a.work)
