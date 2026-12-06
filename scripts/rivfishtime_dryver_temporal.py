"""Native DRYvER geometry/ID audit and fixed monthly-flow path opportunity.

No assumed crosswalk to HydroRIVERS. Class 0 is modeled continuous flow,
not proof of passage. Other classes are excluded under this deliberately
restrictive proxy, not interpreted as observed dry or physically blocked.
"""
import argparse,csv,gzip,hashlib,json,math
from collections import Counter,defaultdict
from functools import lru_cache
from pathlib import Path
import numpy as np
import pandas as pd
import pyogrio
import shapely
from shapely import STRtree
from rivfishtime_dryver_inventory import acquire,manifest,choose,extract,sha
from rivfishtime_eu_network import load_frame,snap,rebuild_events,write,MAX_HOPS

GEOM_N=1533690
FST_N=1533471
MONTHS=468
NATIVE_SHA="53957e7a422fe8940ef454c4e38afd0971cb03f2e1956dcae771c883d965e54c"
ARCHIVE_SHA={"Data.zip":"8672f60f29058763efce32a0c03d48ed6e57230bfd87166553c6cb02c2899f7e",
"results.zip":"1bdab95d77a21be61abe3e0b5b74fe170c20b348fe1206db1b946898e26c5b48"}
NODE_TOL_M=50.
DEG_M=math.pi*6371008.8/180
MAX_SELECTED=750000
MODES={"same_reach","mapped_path"}
def read(p):return json.loads(p.read_text())
def emit(m,z):print(m+" "+json.dumps(z,allow_nan=False),flush=True)

def prepare(work,out):
    work.mkdir(parents=True,exist_ok=True);out.mkdir(parents=True,exist_ok=True)
    rc=acquire(work/"archives")
    if {k:v["sha256"] for k,v in rc["archives"].items()}!=ARCHIVE_SHA:
        raise ValueError("Source archive SHA differs from inventory")
    files=manifest(work/"archives")
    selected,g,f,d,_=choose(files)
    if not g or not f or d:raise ValueError("Previously confirmed source member absent")
    paths=extract(work/"archives",work/"extracted",selected)
    geom=paths[(g["archive"],g["path"])];fst=paths[(f["archive"],f["path"])]
    if sha(fst)!=NATIVE_SHA:raise ValueError("FST fingerprint mismatch")
    (work/"geom_path.txt").write_text(str(geom))
    (work/"fst_path.txt").write_text(str(fst))
    write(out/"source_receipt.json",{"archives":rc["archives"],"geometry_member":g,"fst_member":f,
                                    "fst_sha256":NATIVE_SHA,"scope":"source data retained only within runner"})

def integer_array(a,label):
    x=pd.to_numeric(a,errors="raise").to_numpy(float)
    if not np.isfinite(x).all() or not np.equal(x,np.trunc(x)).all() or np.max(np.abs(x))>2**31-1:
        raise ValueError("Invalid integer field "+label)
    return x.astype(np.int64)

def node_audit(fi,ti,good,first,last,n,rev=False):
    # Check whether node IDs really refer to a common geometric endpoint.
    # Choose global line orientation solely on this geometric diagnostic.
    a,b=(last,first) if rev else (first,last)
    ix=np.r_[fi,ti];pts=np.concatenate((a,b),axis=0)
    valid=np.r_[good,good]&np.isfinite(pts).all(axis=1)
    xmin=np.full(n,np.inf);xmax=np.full(n,-np.inf);ymin=xmin.copy();ymax=xmax.copy()
    np.minimum.at(xmin,ix[valid],pts[valid,0]);np.maximum.at(xmax,ix[valid],pts[valid,0])
    np.minimum.at(ymin,ix[valid],pts[valid,1]);np.maximum.at(ymax,ix[valid],pts[valid,1])
    total=np.bincount(ix,minlength=n);known=np.bincount(ix[valid],minlength=n)
    # Conservative longitude/latitude bbox upper approximation; do not
    # silently join nodes with unknown or geographically incompatible ends.
    span=np.zeros(n,float);ok=known>0
    span[ok]=DEG_M*np.hypot(xmax[ok]-xmin[ok],ymax[ok]-ymin[ok])
    bad=(known!=total)|(span>NODE_TOL_M)
    return bad,{"reversed_line_orientation":rev,"shared_nodes":int((total>=2).sum()),
                "shared_nodes_with_inconsistent_or_unknown_coordinates":int((bad&(total>=2)).sum()),
                "coordinate_span_m_max":float(span.max())}

def graph(g,ids,fn,tn,good):
    nodes,inv=np.unique(np.r_[fn,tn],return_inverse=True)
    n=len(nodes);N=len(ids);fi,ti=inv[:N],inv[N:]
    fcount=np.bincount(fi,minlength=n);tcount=np.bincount(ti,minlength=n)
    geoms=g.geometry.to_numpy()
    first=shapely.get_point(geoms,0);last=shapely.get_point(geoms,-1)
    a=np.column_stack((shapely.get_x(first),shapely.get_y(first)))
    b=np.column_stack((shapely.get_x(last),shapely.get_y(last)))
    bad0,z0=node_audit(fi,ti,good,a,b,n)
    bad1,z1=node_audit(fi,ti,good,a,b,n,True)
    use_rev=z1["shared_nodes_with_inconsistent_or_unknown_coordinates"]<z0["shared_nodes_with_inconsistent_or_unknown_coordinates"]
    bad=bad1 if use_rev else bad0
    bad|=nodes<=0
    out=np.full(n,-1,dtype=np.int64)
    single=(fcount[fi]==1)&good&(~bad[fi])
    out[fi[single]]=np.flatnonzero(single)
    nxt=np.full(N,-1,dtype=np.int64)
    valid=good&(~bad[ti])&(fn!=tn)
    terminal=valid&(fcount[ti]==0)
    nxt[terminal]=0
    link=valid&(out[ti]>=0)&(out[ti]!=np.arange(N))
    nxt[link]=ids[out[ti[link]]]
    # If the edge itself starts at an inconsistent node, its geometry
    # still exists but no traversal through that node is asserted.
    next_by=dict(zip(map(int,ids),map(int,nxt)))
    terminal_by={int(ids[i]):int(tn[i]) for i in np.flatnonzero(terminal)}
    rc={"nodes":n,"nonpositive_from_nodes":int((fn<=0).sum()),"nonpositive_to_nodes":int((tn<=0).sum()),
        "multiple_outgoing_node_ids":int((fcount>1).sum()),"multiple_incoming_node_ids":int((tcount>1).sum()),
        "self_loop_rows":int((fn==tn).sum()),"orientation_diagnostics":[z0,z1],
        "chosen_reversed_line_orientation":use_rev,"node_coordinate_tolerance_m":NODE_TOL_M,
        "confirmed_oriented_links":int((nxt>0).sum()),"trace_terminal_reaches":int((nxt==0).sum()),
        "unresolved_successor_reaches":int((nxt<0).sum()),
        "scope":"orientation of source node labels checked geometrically; not validated flow direction, passability or full graph connectivity"}
    return next_by,terminal_by,rc

def route_fn(next_by,terminal_by):
    @lru_cache(maxsize=16000)
    def trace(i):
        p=[];seen=set()
        while i>0:
            if i in seen:return tuple(p),"cycle",None
            if i not in next_by:return tuple(p),"missing_reach",None
            if len(p)>=MAX_HOPS:return tuple(p),"hop_cap",None
            p.append(i);seen.add(i);i=next_by[i]
        if i==0:return tuple(p),"terminal",terminal_by.get(p[-1])
        return tuple(p),"unknown_successor",None
    def route(a,b):
        if a==b:return {"status":"same_reach","path":[a]}
        A,sa,ta=trace(a);B,sb,tb=trace(b)
        ix={v:i for i,v in enumerate(A)}
        for j,k in enumerate(B):
            if k in ix:
                p=list(A[:ix[k]+1])+list(reversed(B[:j]))
                if len(set(p))!=len(p):return {"status":"unresolved_path","reason":"repeated_reach"}
                return {"status":"mapped_path","path":p,"junction":"common_reach"}
        if sa==sb=="terminal" and ta is not None and ta==tb:
            p=list(A)+list(reversed(B))
            return {"status":"mapped_path","path":p,"junction":"common_terminal_node"}
        if sa==sb=="terminal":
            return {"status":"different_trace_terminals","terminal_a":ta,"terminal_b":tb}
        return {"status":"unresolved_path","trace_a":sa,"trace_b":sb}
    return route

def native(src,work,out):
    _,edges,md=load_frame(src)
    geom=Path((work/"geom_path.txt").read_text())
    pids=np.fromfile(work/"fst_ids.i32",dtype="<i4").astype(np.int64)
    rawids=np.fromfile(work/"fst_all_ids.i32",dtype="<i4").astype(np.int64)
    pred_audit=read(out/"fst_id_audit.json")
    if rawids.size!=FST_N or len(pids)!=pred_audit["usable_unique_ids"] or len(np.unique(pids))!=len(pids) or (pids<=0).any():
        raise ValueError("FST ID audit mismatch")
    g=pyogrio.read_dataframe(geom,columns=["DRYVER_RIV","from_node","to_node"])
    if len(g)!=GEOM_N or g.crs is None or g.crs.to_epsg()!=4326:
        raise ValueError("Verified native geometry schema changed")
    rawg=integer_array(g.DRYVER_RIV,"DRYVER_RIV")
    if (rawg<=0).any():raise ValueError("Nonpositive geometry ID")
    rawfn=integer_array(g.from_node,"from_node");rawtn=integer_array(g.to_node,"to_node")
    # Geometry duplicate IDs may not denote a unique reach. Keep every
    # geometry in the snap search to prevent substitution with a farther
    # line. For routing, represent all ambiguous geometries by distinct
    # synthetic IDs outside the native ID range, never use a forecast
    # with ambiguous geometry.
    gu,gc=np.unique(rawg,return_counts=True)
    duplicates=gu[gc>1]
    ambiguous=np.isin(rawg,duplicates)
    if rawg.max()+int(ambiguous.sum())>np.iinfo(np.int32).max:
        raise ValueError("Synthetic geometry key overflow")
    ids=rawg.copy()
    ids[ambiguous]=np.arange(rawg.max()+1,rawg.max()+1+ambiguous.sum(),dtype=np.int64)
    if len(np.unique(ids))!=GEOM_N:raise ValueError("Geometry routing keys not unique")
    fn,tn=rawfn,rawtn
    only_geom=np.setdiff1d(rawg,rawids);only_pred=np.setdiff1d(rawids,rawg)
    matched=len(np.intersect1d(rawg,rawids))
    usable_native=np.intersect1d(gu[gc==1],pids)
    id_rc={"geometry_rows":len(rawg),"geometry_unique_ids":len(gu),"prediction_rows":len(rawids),
        "prediction_unique_ids":len(np.unique(rawids)),"exact_matched_ids":matched,
        "geometry_only_ids":len(only_geom),"prediction_only_ids":len(only_pred),
        "geometry_duplicate_ids":len(duplicates),"geometry_rows_in_duplicate_groups":int(ambiguous.sum()),
        "geometry_duplicate_examples":duplicates[:20].tolist(),
        "prediction_discordant_ids":pred_audit["discordant_history_duplicate_ids"],
        "usable_unambiguous_geometry_prediction_ids":len(usable_native),
        "geometry_only_examples":only_geom[:20].tolist(),"prediction_only_examples":only_pred[:20].tolist(),
        "geometry_only_id_sha256":hashlib.sha256(only_geom.astype("<i8").tobytes()).hexdigest(),
        "prediction_only_id_sha256":hashlib.sha256(only_pred.astype("<i8").tobytes()).hexdigest(),
        "fst_id_file_sha256":sha(work/"fst_ids.i32"),
        "scope":"synthetic keys for duplicate geometry rows preserve spatial ambiguity; no temporal state assigned to any duplicate geometry ID"}
    emit("DRYVER_EXACT_ID_JOIN",id_rc)
    good=(g.geometry.notna()&(~g.geometry.is_empty)&g.geometry.geom_type.eq("LineString")&g.geometry.is_valid).to_numpy()
    next_by,terminal_by,gr=graph(g,ids,fn,tn,good)
    emit("DRYVER_NODE_AUDIT",gr)
    geoms=g.geometry[good].to_numpy();gid=ids[good];tree=STRtree(geoms);cache={};snaps={}
    predicted=set(map(int,usable_native))
    for k,v in md.items():
        key=(v["Latitude"],v["Longitude"])
        if key not in cache:cache[key]=snap(v,geoms,gid,tree)
        q=dict(cache[key])
        if q["status"]=="unique_nearby_reach":
            if q["nearest_reach"]>int(rawg.max()):q["status"]="duplicate_geometry_id"
            else:q["has_monthly_prediction"]=q["nearest_reach"] in predicted
        snaps[k]=q
    write(out/"native_endpoint_snaps.json",snaps)
    pairs={tuple(sorted((a,b))) for a,b in zip(edges.source_series,edges.target_series)}
    routes={};needed=set();path_rc=Counter()
    route=route_fn(next_by,terminal_by)
    for k in sorted(pairs):
        a,b=(snaps[i] for i in k)
        if any(x["status"]!="unique_nearby_reach" for x in (a,b)):
            z={"status":"unresolved_endpoint","endpoint_a":a["status"],"endpoint_b":b["status"]}
        else:
            z=route(a["nearest_reach"],b["nearest_reach"])
            if z["status"] in MODES:
                miss=sum(v not in predicted for v in z["path"])
                z["missing_prediction_reaches"]=miss
                if miss==0:needed.update(z["path"])
                else:path_rc["mapped_with_missing_predictions"]+=1
        routes[k]=z;path_rc[z["status"]]+=1
    if len(pairs)!=38710:raise ValueError("Original European candidate pairs changed")
    p=out/"native_paths.jsonl.gz"
    with gzip.open(p,"wt",encoding="utf-8") as f:
        for k,z in sorted(routes.items()):f.write(json.dumps({"series_a":k[0],"series_b":k[1],**z},allow_nan=False)+"\n")
    rc={"id_join":id_rc,"graph":gr,"usable_geometries":int(good.sum()),"invalid_geometries":int((~good).sum()),
        "snap_status":dict(Counter(v["status"] for v in snaps.values())),
        "unique_snaps_without_prediction":sum(v.get("has_monthly_prediction") is False for v in snaps.values()),
        "candidate_series":len(snaps),"candidate_pairs":len(pairs),"path_status":dict(path_rc),
        "required_prediction_reaches":len(needed),"native_paths_sha256":sha(p),
        "native_snaps_sha256":sha(out/"native_endpoint_snaps.json"),
        "scope":"paths in native mapped network only; no HYRIV_ID mapping or observed movement"}
    write(out/"native_network_receipt.json",rc);emit("DRYVER_NATIVE_NETWORK",rc)
    if not 0<len(needed)<=MAX_SELECTED:raise ValueError("Selected reach-state budget or empty path support")
    np.asarray(sorted(needed),dtype="<i4").tofile(work/"needed_ids.i32")

def monthly_index(y,q):
    if q not in (1,2,3,4):raise ValueError("Quarter out of range")
    start=(y-1981)*12+q*3
    return start if 0<=start and start+9<=MONTHS else None

def reachable(wet):
    """Monotonic movement along a fixed path; unlimited within a month.
    Must start on source in month 1, end on target in month 9; waiting
    only on a reach eligible in both successive months.
    """
    if wet.ndim!=2 or not wet.size:raise ValueError("Empty wet path")
    n=len(wet);idx=np.arange(n);prev=np.zeros(n,bool);prev[0]=True
    for col in wet.T:
        seed=prev&col
        barrier=np.maximum.accumulate(np.where(col,-1,idx))
        last_seed=np.maximum.accumulate(np.where(seed,idx,-1))
        prev=col&(last_seed>barrier)
    return bool(prev[-1])

def exposure(states):
    if states.shape[1]!=9 or np.any(states>4):raise ValueError("Unknown or invalid class")
    wet=states==0
    # Fixed endpoints; reverse seven interior months for a statistical
    # same-inventory reference, not a realistic hydrological forcing.
    reverse=wet[:,[0,7,6,5,4,3,2,1,8]]
    return {"actual":reachable(wet),"reverse":reachable(reverse),
        "pooled":bool(wet.any(axis=1).all()),"simultaneous":bool(wet.all(axis=0).any()),
        "class0_fraction":float(wet.mean()),"intermittent_reaches":int((~wet.all(axis=1)).sum())}

def temporal(src,work,out):
    rec,edges,md=load_frame(src)
    rc=read(out/"native_network_receipt.json")
    if sha(out/"native_paths.jsonl.gz")!=rc["native_paths_sha256"]:raise ValueError("Native paths artifact mismatch")
    states_receipt=read(out/"monthly_state_receipt.json")
    if not states_receipt["published_class_totals_match"]:raise ValueError("FST class totals differ from published table")
    ids=np.fromfile(work/"needed_ids.i32",dtype="<i4")
    if len(ids)!=rc["required_prediction_reaches"] or len(np.unique(ids))!=len(ids):
        raise ValueError("Requested ID inventory mismatch")
    x=np.fromfile(work/"monthly_subset.u8",dtype=np.uint8)
    if x.size!=len(ids)*MONTHS or np.any(x>4):raise ValueError("Monthly subset shape/class mismatch")
    data=x.reshape(MONTHS,len(ids)).T;index={int(v):i for i,v in enumerate(ids)}
    routes={}
    with gzip.open(out/"native_paths.jsonl.gz","rt",encoding="utf-8") as f:
        for line in f:
            z=json.loads(line);k=(z["series_a"],z["series_b"])
            if k in routes:raise ValueError("Duplicate native pair")
            routes[k]=z
    if len(routes)!=38710:raise ValueError("Native pair inventory mismatch")
    # Rebuild exact source detections using the fixed source identity,
    # without recomputing/selecting the candidate geographic pairs.
    allmd,ev=rebuild_events(rec,work)
    if any(allmd[k]!=v for k,v in md.items()):raise ValueError("Fish endpoint identity mismatch")
    stat=Counter();risk=defaultdict(lambda:{"n":0,"unknown":0,"actual":False,"reverse":False,"pooled":False})
    known_pairs=set();known_reaches=set();contrast_pairs=set()
    # Aggregate every donor species to its original unique target row.
    # Unknown donors are not assigned a blocked state. Different trace
    # terminals also remain unknown for temporal opportunity because the
    # original map may omit paths or alternative connections.
    for e in edges.itertuples(index=False):
        a,b=e.source_series,e.target_series;y,q=int(e.year0),int(e.quarter);k=tuple(sorted((a,b)))
        z=routes[k];t=monthly_index(y,q);h=None
        if t is None:why="outside_monthly_period"
        elif z["status"] not in MODES:why=z["status"]
        elif z["missing_prediction_reaches"]:why="missing_path_prediction"
        else:
            path=z["path"] if a==k[0] else list(reversed(z["path"]))
            values=data[[index[v] for v in path],t:t+9]
            h=exposure(values);why="evaluated"
            known_pairs.add(k);known_reaches.update(path)
            stat["pooled_supported_triplets"]+=h["pooled"]
            stat["simultaneous_class0_triplets"]+=h["simultaneous"]
            stat["actual_supported_triplets"]+=h["actual"]
            stat["reverse_supported_triplets"]+=h["reverse"]
            stat["actual_only_triplets"]+=h["actual"] and not h["reverse"]
            stat["reverse_only_triplets"]+=h["reverse"] and not h["actual"]
            stat["temporally_variable_triplets"]+=h["intermittent_reaches"]>0
            if h["actual"]!=h["reverse"]:contrast_pairs.add(k)
        stat["triplets_"+why]+=1
        src0,t0,t1=ev[(a,y,q)],ev[(b,y,q)],ev[(b,y+1,q)]
        species=src0["species"]-t0["species"]
        if len(species)!=int(e.source_only_species_count) or int(e.year1)!=y+1 or len({src0["unit"],t0["unit"],t1["unit"]})!=1:
            raise ValueError("Frozen candidate event mismatch")
        for s in species:
            v=risk[(b,y,q,s)];v["n"]+=1
            if h is None:v["unknown"]+=1
            else:
                for name in ("actual","reverse","pooled"):v[name]|=h[name]
    if len(risk)!=93830:raise ValueError("Frozen European risk set changed")
    support=defaultdict(lambda:{"rows":0,"later_detected":0,"sites":set(),"basins":set(),"sources":set(),"species":set(),"intervals":set()})
    observed=0
    # Evaluate bounds on *known candidate donor paths*, not the animal's
    # real dispersal. A certified contrast needs all donors which could
    # invalidate the contrast to be resolved. No outcome used for selection.
    with gzip.open(out/"temporal_risk_support.csv.gz","wt",encoding="utf-8",newline="") as f:
        w=csv.writer(f);w.writerow(["target_series","year","quarter","species","donors","unknown_donors","actual_lower","actual_upper","reverse_lower","reverse_upper","pooled_lower","pooled_upper","later_detected"])
        for (b,y,q,s),v in sorted(risk.items()):
            z=allmd[b];outcome=int(s in ev[(b,y+1,q)]["species"]);observed+=outcome
            U={k:bool(v[k] or v["unknown"]) for k in ("actual","reverse","pooled")}
            labs=["all"]
            if v["unknown"]==0:labs.append("all_donors_temporally_evaluated")
            else:labs.append("unknown_donors_present")
            if v["actual"] and not U["reverse"]:labs.append("actual_only_certified_in_proxy")
            if v["reverse"] and not U["actual"]:labs.append("reverse_only_certified_in_proxy")
            if v["pooled"] and not U["actual"]:labs.append("pooled_only_certified_in_proxy")
            if v["unknown"]==0 and v["actual"]==v["reverse"]:labs.append("resolved_order_tie")
            for lab in labs:
                u=support[lab];u["rows"]+=1;u["later_detected"]+=outcome
                u["sites"].add(z["SiteID"]);u["basins"].add(z["HydroBasin"]);u["sources"].add(z["SourceID"])
                u["species"].add(s);u["intervals"].add((b,y,q))
            w.writerow([b,y,q,s,v["n"],v["unknown"],int(v["actual"]),int(U["actual"]),int(v["reverse"]),int(U["reverse"]),int(v["pooled"]),int(U["pooled"]),outcome])
    if observed!=12501:raise ValueError("Original European detection outcomes changed")
    bio={k:{a:(len(v) if isinstance(v,set) else v) for a,v in z.items()} for k,z in support.items()}
    result={"source_doi":"10.6084/m9.figshare.24591807.v1","native_id_join":rc["id_join"],
        "monthly_class_counts":states_receipt["class_counts"],"triplet_counts":dict(stat),
        "static_pairs_with_evaluable_months":len(known_pairs),"reaches_used_in_evaluated_paths":len(known_reaches),
        "static_pairs_with_actual_reverse_difference":len(contrast_pairs),"biological_support":bio,
        "risk_support_sha256":sha(out/"temporal_risk_support.csv.gz"),
        "scope":"descriptive feasibility of monotonic class-0 flow opportunity along fixed native mapped paths; not physical wetness, realized movement, or ecological effect fit"}
    write(out/"dryver_temporal_receipt.json",result);emit("DRYVER_TEMPORAL_SUPPORT",result)

def tests():
    assert reachable(np.ones((5,9),bool))
    assert not reachable(np.zeros((5,9),bool))
    # Source remains wet, middle opens before downstream; reversed
    # interior makes the earlier middle opening arrive too late.
    w=np.zeros((3,9),bool);w[0,:]=True;w[1,1:4]=True;w[2,3:]=True
    assert reachable(w)
    # Hand-off uses same reach in two successive months, no dry waiting.
    a=np.zeros((3,9),bool);a[0,0:2]=True;a[1,2:4]=True;a[2,3:]=True
    assert not reachable(a)
    assert monthly_index(1981,1)==3 and monthly_index(1980,4)==0 and monthly_index(2019,4) is None
    r=route_fn({1:3,2:3,3:0,4:0,5:-1},{3:9,4:9})
    assert r(1,2)["path"]==[1,3,2] and r(1,4)["path"]==[1,3,4]
    assert r(1,5)["status"]=="unresolved_path"
    print("Monthly window, fixed-path handoff and native terminal tests passed",flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--mode",choices=["test","prepare","native","temporal"],required=True)
    for k in ("source","work","out"):p.add_argument("--"+k,type=Path)
    a=p.parse_args()
    if a.mode=="test":tests()
    elif a.mode=="prepare":prepare(a.work,a.out)
    elif a.mode=="native":native(a.source,a.work,a.out)
    else:temporal(a.source,a.work,a.out)
