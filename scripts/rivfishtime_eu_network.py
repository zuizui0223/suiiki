"""RivFishTIME European static river-network and biological support pilot.
No temporal wetness, no verified movement, no inference from unknown routes.
"""
import argparse,csv,gzip,hashlib,json,math,re
from collections import Counter,defaultdict
from functools import lru_cache
from pathlib import Path
import numpy as np
import pandas as pd
import requests
import geopandas as gpd
from shapely import Point,box,STRtree
from shapely.affinity import scale
from sklearn.compose import ColumnTransformer
from sklearn.impute import SimpleImputer
from sklearn.preprocessing import OneHotEncoder,StandardScaler
from sklearn.pipeline import make_pipeline
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import GroupKFold
from rivfishtime_frame import acquire,readcsv,prepare,write,digest
import zipfile

URL="https://data.hydrosheds.org/file/HydroRIVERS/HydroRIVERS_v10_eu_shp.zip"
COUNTRIES=frozenset(("BEL","ESP","FIN","FRA","GBR","HUN","NOR","SWE"))
EXPECTED_FRAME="ad5aac9394f64f6555915c5bd650fbdf339eb208083d569e00ca97332eb65432"
EXPECTED_ENDPOINTS="8a59be6d44a3f34fc2385c561fe0f2bd7abdc5fb7ece85f3d4c653500fa31310"
MAX_ARCHIVE=100*1024**2
MAX_EXPANDED=1024**3
SNAP_M=1000.
MARGIN_M=250.
MAX_HOPS=20000
DEG_M=math.pi*6371008.8/180
KNOWN={"same_reach","mapped_path","different_terminal_outlets"}
FIELDS=["HYRIV_ID","NEXT_DOWN","MAIN_RIV","LENGTH_KM","HYBAS_L12"]

def read(p):return json.loads(p.read_text())
def hash_file(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def download(out):
    p=out/"HydroRIVERS_v10_eu_shp.zip";h=hashlib.sha256();n=0
    with requests.get(URL,stream=True,timeout=(20,120)) as r:
        r.raise_for_status()
        with p.open("wb") as f:
            for b in r.iter_content(1024*1024):
                n+=len(b)
                if n>MAX_ARCHIVE:raise ValueError("Archive byte cap")
                h.update(b);f.write(b)
        receipt={"url":r.url,"bytes":n,"sha256":h.hexdigest(),"etag":r.headers.get("ETag"),"last_modified":r.headers.get("Last-Modified")}
    with zipfile.ZipFile(p) as z:
        entries=z.infolist()
        if sum(v.file_size for v in entries)>MAX_EXPANDED:raise ValueError("Expanded byte cap")
        shp=[v for v in entries if v.filename.lower().endswith(".shp")]
        if len(shp)!=1:raise ValueError("Unexpected HydroRIVERS shapefile layout")
        prefix=shp[0].filename[:-4]
        if not all(any(v.filename==prefix+ext for v in entries) for ext in (".shp",".shx",".dbf",".prj")):
            raise ValueError("Missing shapefile companion")
        for v in entries:
            if v.filename not in {prefix+e for e in (".shp",".shx",".dbf",".prj",".cpg")}:continue
            path=out/Path(v.filename).name
            with z.open(v) as s,path.open("wb") as f:
                for b in iter(lambda:s.read(1024*1024),b""):f.write(b)
    return out/Path(shp[0].filename).name,receipt

def integer(v):
    if not np.isfinite(v) or float(v)!=int(v):raise ValueError("Noninteger reach ID")
    return int(v)

def load_network(path):
    g=gpd.read_file(path,columns=FIELDS,engine="pyogrio")
    if g.crs is None or g.crs.to_epsg()!=4326 or not set(FIELDS)<=set(g):raise ValueError("HydroRIVERS CRS/schema mismatch")
    ids=np.asarray(g.HYRIV_ID)
    if not np.isfinite(ids).all() or any(ids!=ids.astype(np.int64)) or g.HYRIV_ID.duplicated().any():raise ValueError("Invalid/duplicate reach IDs")
    nex={};length={};main={};basin={}
    for row in g[FIELDS].itertuples(index=False,name=None):
        i,j,m,L,b=row;i=integer(i);j=integer(j);m=integer(m);b=integer(b);L=float(L)
        if i<=0 or j<0 or not math.isfinite(L) or L<=0:raise ValueError("Invalid network attribute")
        nex[i]=j;length[i]=L;main[i]=m;basin[i]=b
    good=g.geometry.notna()&(~g.geometry.is_empty)&g.geometry.geom_type.isin(("LineString","MultiLineString"))&g.geometry.is_valid
    geom=g.geometry[good].to_numpy();gid=g.HYRIV_ID[good].to_numpy(dtype=np.int64)
    if not len(geom):raise ValueError("No usable river geometry")
    return nex,length,main,basin,geom,gid,{"network_reaches":len(g),"usable_geometries":len(geom),
        "invalid_geometry_rows":int((~good).sum()),"missing_downstream_references":sum(j!=0 and j not in nex for j in nex.values()),
        "terminal_reaches":sum(j==0 for j in nex.values()),"crs":str(g.crs)}

def snap(md,geom,gid,tree):
    lon,lat=float(md["Longitude"]),float(md["Latitude"])
    # Local metric approximation for the <=1.25 km search. European
    # coordinates only; this is not field-validated station identity.
    xscale=DEG_M*math.cos(math.radians(lat));yscale=DEG_M
    if xscale<=0 or abs(lat)>=85:return {"status":"unsupported_latitude"}
    rr=(SNAP_M+MARGIN_M+10)
    inds=tree.query(box(lon-rr/xscale,lat-rr/yscale,lon+rr/xscale,lat+rr/yscale))
    p=Point(lon,lat);dist=[]
    for i in inds:
        v=scale(geom[int(i)],xfact=xscale,yfact=yscale,origin=(lon,lat))
        d=float(p.distance(v))
        if math.isfinite(d) and d<=rr:dist.append((d,int(gid[int(i)])))
    dist.sort()
    if not dist or dist[0][0]>SNAP_M:return {"status":"no_reach_within_1km"}
    d,k=dist[0];second=dist[1][0] if len(dist)>1 else None
    z={"nearest_reach":k,"snap_distance_m":d,"second_distance_m":second}
    if second is not None and second-d<MARGIN_M:return {"status":"ambiguous_reach",**z}
    return {"status":"unique_nearby_reach",**z}

def network_functions(nex,length):
    @lru_cache(maxsize=12000)
    def trace(i):
        path=[];seen=set()
        while i!=0:
            if i in seen:return tuple(path),"cycle"
            if i not in nex:return tuple(path),"missing_downstream"
            if len(path)>=MAX_HOPS:return tuple(path),"hop_cap"
            path.append(i);seen.add(i);i=nex[i]
        return tuple(path),"terminal"
    def route(a,b):
        if a==b:return {"status":"same_reach","path":[a],"direction":"within_reach","route_lower_km":0.,"route_upper_km":length[a]}
        A,sa=trace(a);B,sb=trace(b);ix={x:i for i,x in enumerate(A)}
        for j,x in enumerate(B):
            if x not in ix:continue
            i=ix[x]
            path=list(A[:i+1])+list(reversed(B[:j]))
            if len(set(path))!=len(path):return {"status":"unknown_path","reason":"duplicate_reach"}
            interior=set(path)-{a,b,x}
            return {"status":"mapped_path","path":path,"direction":"downstream" if x==b else ("upstream" if x==a else "via_confluence"),
                    "common_downstream_reach":x,"route_lower_km":sum(length[k] for k in sorted(interior)),
                    "route_upper_km":sum(length[k] for k in path)}
        if sa==sb=="terminal":return {"status":"different_terminal_outlets","terminal_a":A[-1],"terminal_b":B[-1]}
        return {"status":"unknown_path","trace_a":sa,"trace_b":sb}
    return route

def load_frame(src):
    rec=read(src/"rivfishtime_frame_receipt.json")
    if rec["frame"]["counts"]["candidate_species_intervals"]!=123422 or rec["frame"]["candidate_frame_sha256"]!=EXPECTED_FRAME or rec["frame"]["candidate_endpoint_metadata_sha256"]!=EXPECTED_ENDPOINTS:
        raise ValueError("Frozen frame receipt mismatch")
    if hash_file(src/"candidate_edges.csv.gz")!=EXPECTED_FRAME or hash_file(src/"candidate_endpoint_metadata.json")!=EXPECTED_ENDPOINTS:
        raise ValueError("Frame artifact hash mismatch")
    edges=pd.read_csv(src/"candidate_edges.csv.gz",dtype=str,keep_default_na=False)
    md={z["TimeSeriesID"]:z for z in read(src/"candidate_endpoint_metadata.json")}
    if len(edges)!=227161 or len(md)!=7654:raise ValueError("Frame counts mismatch")
    key=["source_series","target_series","year0","quarter"]
    if edges.duplicated(key).any():raise ValueError("Duplicate candidate triplets")
    eu=edges[edges.source_country.isin(COUNTRIES)&edges.target_country.isin(COUNTRIES)].copy()
    if eu.empty:raise ValueError("No European candidate edges")
    endpoints=set(eu.source_series)|set(eu.target_series)
    if not endpoints<=set(md):raise ValueError("Candidate endpoint metadata missing")
    return rec,eu,{k:md[k] for k in sorted(endpoints)}

def rebuild_events(rec,out):
    files=out/"fish_source";rc=acquire(files)
    if rc!=rec["source_files"]:raise ValueError("Original source identity mismatch")
    with zipfile.ZipFile(files/"RivFishTIME_SurveyTable.csv.zip") as z:
        names=[v for v in z.infolist() if Path(v.filename).name.lower()=="rivfishtime_surveytable.csv"]
        if len(names)!=1 or names[0].file_size>100*1024**2:raise ValueError("Source zip layout")
        b=z.read(names[0])
    if digest(b)!=rec["survey_csv_sha256"]:raise ValueError("Survey CSV changed")
    a,_=readcsv(b);b,_=readcsv((files/"RivFishTIME_TimeseriesTable.csv").read_bytes())
    md,ev,p=prepare(a,b)
    if p!=rec["preparation"]:raise ValueError("Original event filtering not reproduced")
    return md,ev

def biological(edges,md,ev,routes,out):
    stats=defaultdict(lambda:{"n":0,"linked":0,"different":0,"unknown":0,"min_geo":math.inf,"lo":math.inf,"hi":math.inf})
    target_intervals=set();trip=Counter()
    for e in edges.itertuples(index=False):
        a,b=e.source_series,e.target_series;y,q,y1=int(e.year0),int(e.quarter),int(e.year1)
        if y1!=y+1:raise ValueError("Survey year alignment")
        src,t0,t1=ev[(a,y,q)],ev[(b,y,q)],ev[(b,y1,q)]
        if len({src["unit"],t0["unit"],t1["unit"]})!=1:raise ValueError("Unit mismatch")
        if (md[a]["SourceID"],md[a]["HydroBasin"],md[a]["Protocol"])!=(md[b]["SourceID"],md[b]["HydroBasin"],md[b]["Protocol"]):
            raise ValueError("Source group mismatch")
        risk=src["species"]-t0["species"]
        if len(risk)!=int(e.source_only_species_count):raise ValueError("Original source-only risk count mismatch")
        p=routes[tuple(sorted((a,b)))];st=p["status"];dist=float(e.distance_km)
        trip[st]+=1
        for s in risk:
            k=(b,y,q,s);v=stats[k];v["n"]+=1;v["min_geo"]=min(v["min_geo"],dist)
            if st in ("same_reach","mapped_path"):
                v["linked"]+=1;v["lo"]=min(v["lo"],p["route_lower_km"]);v["hi"]=min(v["hi"],p["route_upper_km"])
            elif st=="different_terminal_outlets":v["different"]+=1
            else:v["unknown"]+=1
        if risk:target_intervals.add((b,y,q))
    prev=defaultdict(list)
    for (ts,y,q),e in ev.items():prev[(ts,q,e["unit"])].append((y,e["species"]))
    rows=[];support=defaultdict(lambda:{"rows":0,"later_detected":0,"sites":set(),"basins":set(),"species":set()})
    for (ts,y,q,s),z in sorted(stats.items()):
        m=md[ts];a=ev[(ts,y,q)];b=ev[(ts,y+1,q)]
        if z["n"]!=z["linked"]+z["different"]+z["unknown"]:raise ValueError("Donor accounting")
        n=z["n"];prior=[v for yy,v in prev[(ts,q,a["unit"])] if yy<y]
        row={"target_series":ts,"target_site":m["SiteID"],"target_interval":f"{ts}|{y}|{q}","year":y,"quarter":q,"species":s,
            "source_id":m["SourceID"],"basin":m["HydroBasin"],"country":m["Country"],"protocol":m["Protocol"],"unit":a["unit"],
            "latitude":m["Latitude"],"longitude":m["Longitude"],"richness0":len(a["species"]),
            "donors":n,"linked_donors":z["linked"],"different_terminal_donors":z["different"],"unknown_donors":z["unknown"],
            "min_geographic_km":z["min_geo"],"min_route_lower_km":z["lo"] if math.isfinite(z["lo"]) else None,
            "min_route_upper_km":z["hi"] if math.isfinite(z["hi"]) else None,
            "prior_target_surveys":len(prior),"prior_target_detection_fraction":sum(s in v for v in prior)/len(prior) if prior else None,
            "later_detected":int(s in b["species"])}
        rows.append(row)
        lab=("all_donors_resolved_linked" if z["unknown"]==0 and z["linked"] else
             "all_donors_resolved_distinct_outlets_only" if z["unknown"]==0 else
             "unresolved_with_mapped_path" if z["linked"] else "unresolved_no_mapped_path")
        for k in ("all",lab):
            p=support[k];p["rows"]+=1;p["later_detected"]+=row["later_detected"];p["sites"].add(m["SiteID"]);p["basins"].add(m["HydroBasin"]);p["species"].add(s)
    if not rows:raise ValueError("No European species risk rows")
    d=pd.DataFrame(rows);d.to_csv(out/"species_network_candidates.csv.gz",index=False,compression={"method":"gzip","mtime":0})
    q={k:{**{a:v[a] for a in ("rows","later_detected")},"sites":len(v["sites"]),"basins":len(v["basins"]),"species":len(v["species"])}
       for k,v in support.items()}
    return d,{"target_intervals":len(target_intervals),"triplets_by_route":dict(trip),"risk_support":q,
        "species_network_candidates_sha256":hash_file(out/"species_network_candidates.csv.gz")}

def fit(d,split):
    # Complete donor topology only: never assign unknown as absent path.
    d=d[d.unknown_donors.eq(0)].copy().reset_index(drop=True)
    g=d[split].to_numpy();y=d.later_detected.to_numpy(int)
    info={"rows":len(d),"sites":d.target_site.nunique(),"basins":d.basin.nunique(),"species":d.species.nunique(),
          "source_datasets":d.source_id.nunique(),"later_detected":int(y.sum()),"split":split}
    if len(d)<1000 or info["basins"]<20 or len(set(g))<5 or min(int(y.sum()),int((1-y).sum()))<100:
        return {**info,"status":"NOT_EVALUABLE_SUPPORT"}
    # A site assigned to different groups would leak site-specific detection
    # histories. Stop, rather than change the split after seeing scores.
    if (d.groupby("target_site")[split].nunique()>1).any():return {**info,"status":"NOT_EVALUABLE_CROSS_GROUP_SITE"}
    for k in ("donors","min_geographic_km","richness0","prior_target_surveys","min_route_lower_km","min_route_upper_km"):
        d["log_"+k]=np.log1p(pd.to_numeric(d[k],errors="coerce"))
    d["linked_fraction"]=d.linked_donors/d.donors
    nets=["linked_fraction","log_min_route_lower_km","log_min_route_upper_km"]
    if all(d[k].nunique(dropna=True)<=1 for k in nets):return {**info,"status":"NOT_EVALUABLE_TOPOLOGY_CONTRAST"}
    num=["log_donors","log_min_geographic_km","log_richness0","log_prior_target_surveys",
         "prior_target_detection_fraction","latitude","longitude","year","quarter"]
    cat=["species","country","source_id","protocol","unit"]
    folds=list(GroupKFold(5).split(d,y,g))
    if any(len(set(y[tr]))<2 or len(set(y[te]))<2 for tr,te in folds):return {**info,"status":"NOT_EVALUABLE_FOLD_CLASSES"}
    def weights(x):
        return 1/(x.groupby("target_interval").later_detected.transform("size").to_numpy(float)*
                  x.groupby("target_site").target_interval.transform("nunique").to_numpy(float))
    w=weights(d);scores={}
    for name,cols in (("geographic",num),("network",num+nets)):
        p=np.full(len(d),np.nan)
        for tr,te in folds:
            if set(g[tr])&set(g[te]):raise ValueError("Group leakage")
            x=d.iloc[tr];wt=weights(x)
            pre=ColumnTransformer([("num",make_pipeline(SimpleImputer(strategy="median",add_indicator=True,keep_empty_features=True),StandardScaler()),cols),
                                   ("cat",OneHotEncoder(handle_unknown="ignore"),cat)])
            m=make_pipeline(pre,LogisticRegression(C=1.,max_iter=2500,solver="lbfgs"))
            m.fit(x,y[tr],logisticregression__sample_weight=wt*len(tr)/wt.sum())
            p[te]=m.predict_proba(d.iloc[te])[:,1]
        if not np.isfinite(p).all():raise ValueError("Incomplete predictions")
        p=np.clip(p,1e-8,1-1e-8);loss=-y*np.log(p)-(1-y)*np.log1p(-p)
        scores[name]={"log_loss":float(np.average(loss,weights=w)),"brier":float(np.average((y-p)**2,weights=w)),
             "fold_log_loss":{str(i):float(np.average(loss[te],weights=w[te])) for i,(tr,te) in enumerate(folds,1)}}
    a,b=scores["network"],scores["geographic"];rel=100*(1-a["log_loss"]/b["log_loss"])
    n=sum(a["fold_log_loss"][k]<b["fold_log_loss"][k] for k in a["fold_log_loss"])
    return {**info,"status":"EXPLORATORY_STATIC_NETWORK","scores":scores,"network_improvement_pct":rel,"folds_improved":n,
            "descriptive_gate":bool(rel>=.5 and n>=4),"scope":"static mapped topology only; not a chronology, movement, or causality test"}

def run(src,out):
    out.mkdir(parents=True,exist_ok=True)
    rec,edges,md=load_frame(src)
    path,source=download(out)
    nex,L,main,basin,geom,gid,network=load_network(path);tree=STRtree(geom)
    # Cache identical coordinates while retaining all source series.
    cache={};snaps={}
    for k,v in md.items():
        key=(v["Latitude"],v["Longitude"])
        if key not in cache:cache[key]=snap(v,geom,gid,tree)
        z=dict(cache[key])
        if z["status"]=="unique_nearby_reach":
            i=z["nearest_reach"];z.update({"main_river":main[i],"hybas_l12":basin[i]})
        snaps[k]=z
    write(out/"endpoint_snaps.json",snaps)
    print("EU_NETWORK_SNAPS "+json.dumps({"source":source,"network":network,"candidate_series":len(md),
           "snap_status":dict(Counter(z["status"] for z in snaps.values()))},allow_nan=False),flush=True)
    route=network_functions(nex,L);routes={};dists={}
    for e in edges.itertuples(index=False):
        k=tuple(sorted((e.source_series,e.target_series)));d=float(e.distance_km)
        if k in dists and abs(d-dists[k])>1e-6:raise ValueError("Static distance mismatch")
        dists[k]=d
    for k,d in sorted(dists.items()):
        a,b=(snaps[x] for x in k)
        if a["status"]!=b["status"] or a["status"]!="unique_nearby_reach":
            routes[k]={"status":"unresolved_endpoint","endpoint_a":a["status"],"endpoint_b":b["status"]}
        else:routes[k]=route(a["nearest_reach"],b["nearest_reach"])
    with gzip.open(out/"mapped_paths.jsonl.gz","wt",encoding="utf-8") as f:
        for k,v in sorted(routes.items()):
            f.write(json.dumps({"series_a":k[0],"series_b":k[1],"geographic_km":dists[k],**v},allow_nan=False)+"\n")
    path_pairs=[(k,z) for k,z in routes.items() if z["status"] in ("same_reach","mapped_path")]
    info={"candidate_static_pairs":len(routes),"route_status":dict(Counter(z["status"] for z in routes.values())),
          "mapped_route_lower_exceeds_geographic_plus_2km":sum(z["route_lower_km"]>dists[k]+2 for k,z in path_pairs),
          "mapped_route_lower_km_quantiles":np.quantile([z["route_lower_km"] for k,z in path_pairs],[0,.25,.5,.75,1]).tolist() if path_pairs else [],
          "mapped_route_upper_km_quantiles":np.quantile([z["route_upper_km"] for k,z in path_pairs],[0,.25,.5,.75,1]).tolist() if path_pairs else [],
          "mapped_paths_sha256":hash_file(out/"mapped_paths.jsonl.gz"),"endpoint_snaps_sha256":hash_file(out/"endpoint_snaps.json")}
    print("EU_NETWORK_PATHS "+json.dumps(info,allow_nan=False),flush=True)
    allmd,ev=rebuild_events(rec,out)
    if any(allmd[k]!=v for k,v in md.items()):raise ValueError("Endpoint metadata mismatch")
    d,bio=biological(edges,allmd,ev,routes,out)
    result={"source":source,"network":network,"countries":sorted(COUNTRIES),
         "candidate_series":len(md),"snap_status":dict(Counter(z["status"] for z in snaps.values())),
         "paths":info,"biological":bio,"models":{k:fit(d,k) for k in ("basin","source_id")},
         "scope":"European static mapped river network pilot; no time-varying passability, confirmed colonization, or movement claim"}
    write(out/"eu_network_summary.json",result)
    print("EU_NETWORK_SUMMARY "+json.dumps(result,allow_nan=False),flush=True)

def tests():
    r=network_functions({1:3,2:3,3:4,4:0,5:0,6:7},{i:float(i) for i in range(1,7)})
    a=r(1,2);assert a["status"]=="mapped_path" and a["path"]==[1,3,2] and a["route_lower_km"]==0 and a["route_upper_km"]==6
    a=r(1,4);assert a["path"]==[1,3,4] and a["route_lower_km"]==3
    assert r(1,5)["status"]=="different_terminal_outlets" and r(1,6)["status"]=="unknown_path"
    assert r(1,1)["status"]=="same_reach"
    print("Mapped confluence, upstream/downstream, unknown and distinct terminal tests passed",flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--source",type=Path);p.add_argument("--out",type=Path);p.add_argument("--self-test",action="store_true");a=p.parse_args()
    if a.self_test:tests()
    else:run(a.source,a.out)
