"""Frozen second-wave test: complete six-layer order reference, all-cell handoffs.
Exploration in 54 sites informs this design; the remaining 126 IDs are unopened.
A lake-outlet window is a landscape sample, not a focal lake polygon.
"""
import argparse
import csv
import hashlib
import itertools
import json
import math
import traceback
from collections import defaultdict
from pathlib import Path
import numpy as np
import rasterio
from rasterio.windows import Window
from affine import Affine
from handoff_sensitivity import Landscape
from schedule_macro import BLOCK, coarse, anchors_from_training, graph_dist, chain, pooled, med
from global_wave import read_window, turnover, area_rows
from pilot import MIRROR, OFFICIAL

CAP=4.0 # km per abstract monthly layer; not a biological speed
EPS=1e-8
ORDERS=[(0,*p,5) for p in itertools.permutations(range(1,5))]
OBS=tuple(range(6))
ALT=[p for p in ORDERS if p!=OBS]
BLOCK_ALT=[(0,3,4,1,2,5)]
MATCH_TOL=np.array([.05,.025,.05]) # adjacent mean Jaccard, net component, joint coverage
MIN_MATCH=4

def seam_month(tiles,bbox,year,month):
    # Single canonical integer window on the first tile's native grid;
    # intersect integer extents, not floating-point tile bounds.
    if not tiles:raise ValueError("Dateline mosaic unsupported")
    from contextlib import ExitStack
    ym=f"{year}_{month:02d}"
    with rasterio.Env(GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR",
                      GDAL_HTTP_MAX_RETRY="2",GDAL_HTTP_TIMEOUT="45",
                      CPL_VSIL_CURL_ALLOWED_EXTENSIONS=".tif"), ExitStack() as ctx:
        sources=[]
        for tile in tiles:
            name=f"monthlyhistory_{tile}_v1_5_{ym}.tif"
            ds=None;errors=[]
            for root in (MIRROR,OFFICIAL):
                url=f"{root}/{year}/{ym}/{name}"
                try:ds=ctx.enter_context(rasterio.open(url));break
                except Exception as ex:errors.append(str(ex))
            if ds is None:raise RuntimeError("; ".join(errors))
            if ds.crs is None or ds.crs.to_epsg()!=4326:raise ValueError("Unexpected CRS")
            sources.append((tile,url,ds))
        a,b,c,d,e,f=tuple(sources[0][2].transform)[:6]
        if a<=0 or e>=0 or b or d:raise ValueError("Unexpected grid orientation")
        # include centers within requested AOI (half-open east/south).
        west,south,east,north=bbox
        x0=math.ceil((west-c)/a-.5-1e-8);x1=math.ceil((east-c)/a-.5-1e-8)
        y0=math.ceil((north-f)/e-.5-1e-8);y1=math.ceil((south-f)/e-.5-1e-8)
        if x1<=x0 or y1<=y0:raise ValueError("Empty AOI")
        arr=np.zeros((y1-y0,x1-x0),np.uint8);covered=np.zeros(arr.shape,bool)
        meta=[]
        for tile,url,ds in sources:
            aa,bb,cc,dd,ee,ff=tuple(ds.transform)[:6]
            if not np.allclose([aa,bb,dd,ee],[a,0,0,e],rtol=0,atol=1e-12):
                raise ValueError("Native pixel size mismatch")
            cf=(cc-c)/a;rf=(ff-f)/e;cx,ry=round(cf),round(rf)
            if abs(cx-cf)>1e-5 or abs(ry-rf)>1e-5:raise ValueError("Native tile origin off common grid")
            l=max(cx,x0);r=min(cx+ds.width,x1);t=max(ry,y0);bottom=min(ry+ds.height,y1)
            if l>=r or t>=bottom:continue
            raw=ds.read(1,window=Window(l-cx,t-ry,r-l,bottom-t),masked=False)
            q=raw.copy()
            if ds.nodata==255:q[q==255]=0
            if not np.isin(q,[0,1,2]).all():raise ValueError("Unexpected classes")
            sl=np.s_[t-y0:bottom-y0,l-x0:r-x0]
            if covered[sl].any():raise ValueError("Native overlap")
            arr[sl]=q;covered[sl]=True
            meta.append({"tile":tile,"url":url,"window":[l-cx,t-ry,r-l,bottom-t],
                         "raw_sha256":hashlib.sha256(raw.tobytes()).hexdigest()})
        if not covered.all():raise ValueError("Native gap in requested AOI")
        return arr,(a,0.,c+a*x0,0.,e,f+e*y0),meta

def read(tiles,bbox,y,m):
    if len(tiles)==1:
        return read_window(tiles,bbox,y,m)
    return seam_month(tiles,bbox,y,m)

def load(row):
    low=[];high=[];ref=None;manifest=[]
    for y in (2022,2023,2024):
        for m in range(1,13):
            a,t,parts=read(row["tiles"],row["bbox"],y,m)
            if ref is None:ref=(a.shape,t)
            if a.shape!=ref[0] or not np.allclose(t,ref[1],rtol=0,atol=1e-10):
                raise ValueError("Monthly grids differ")
            l,h=coarse(a,t);low.append(l);high.append(h)
            manifest.append({"year":y,"month":m,"parts":parts,
                "mosaic_sha256":hashlib.sha256(a.tobytes()).hexdigest()})
    return np.asarray(low),np.asarray(high),ref[1],manifest

def descriptors(lo,hi,tr):
    t=(tr[0]*BLOCK,0,tr[2],0,tr[4]*BLOCK,tr[5])
    weights=area_rows(lo.shape[1:],t)
    x=np.where(lo,2,np.where(hi,0,1)).astype(np.uint8)
    out=np.full((6,6,3),np.nan)
    for i,j in itertools.combinations(range(6),2):
        z=turnover(x[i],x[j],weights)
        v=[z["known_jaccard_dissimilarity"],z["known_net_component"],z["common_valid_fraction"]]
        out[i,j]=out[j,i]=[np.nan if q is None else q for q in v]
    return {p:np.mean([out[i,j] for i,j in zip(p[:-1],p[1:])],axis=0) for p in ORDERS}

def ref_sets(desc):
    obs=desc[OBS]
    matched=[p for p in ALT if np.isfinite(obs).all() and np.isfinite(desc[p]).all()
             and (np.abs(desc[p]-obs)<=MATCH_TOL+EPS).all()]
    return {"all_23":ALT,"block_1":BLOCK_ALT,"matched":matched if len(matched)>=MIN_MATCH else []},len(matched)

def counts(x):return int(np.count_nonzero(x))
def stat(L,H,refs,off):
    ol=L[OBS]&off;oh=H[OBS]&off
    if not refs:return None
    # Compare the same endpoints under each complete landscape sequence.
    l=np.asarray([L[p]&off for p in refs]);h=np.asarray([H[p]&off for p in refs])
    n=counts(off)
    if (ol&~oh).any() or (l&~h).any():raise AssertionError("Nonnested reachability")
    # Pairwise certificates: observed order can facilitate or inhibit some
    # reference sequences even when net site-level effects cancel.
    fac=ol&(~h).any(axis=0)
    inh=(~oh)&l.any(axis=0)&off
    possible_fac=oh&(~l).any(axis=0)
    possible_inh=(~ol)&h.any(axis=0)&off
    delta_low=(counts(ol)-h.sum(axis=(1,2)).mean())/n
    delta_high=(counts(oh)-l.sum(axis=(1,2)).mean())/n
    # Strong per-pair sign versus mean reference availability.
    return {"ref_n":len(refs),"known_delta":float((counts(ol)-l.sum(axis=(1,2)).mean())/n),
            "delta_lower":float(delta_low),"delta_upper":float(delta_high),
            "facilitated_pairs_lower":counts(fac),"inhibited_pairs_lower":counts(inh),
            "facilitated_pairs_upper":counts(possible_fac),"inhibited_pairs_upper":counts(possible_inh),
            "ref_reach_lower_mean":float(l.sum(axis=(1,2)).mean()),
            "ref_reach_upper_mean":float(h.sum(axis=(1,2)).mean()),
            "pair_ref_facilitation_lower":int((ol[None,:,:]&~h).sum()),
            "pair_ref_inhibition_lower":int((~oh[None,:,:]&l&off[None,:,:]).sum())}

def capped_all(land,uncapped,off,cap=CAP):
    # Exact finite-distance decisions at fixed budget. Cache intermediate
    # reachable cell sets by order prefix for each source. If no unlimited
    # off-diagonal target is reachable in a sequence, its capped count is zero.
    from scipy.sparse.csgraph import dijkstra
    out={p:np.zeros(off.shape,bool) for p in ORDERS}
    for s in range(len(land.ids)):
        active=[p for p in ORDERS if (uncapped[p][s]&off[s]).any()]
        if not active:continue
        memo={():np.array([land.ids[s]],dtype=int)}
        def advance(prefix):
            if prefix not in memo:
                i=prefix[-1];v=advance(prefix[:-1])
                v=v[land.flat[i,v]]
                if len(v):
                    d=dijkstra(land.graph(i),directed=False,indices=v,min_only=True,limit=cap)
                    v=np.flatnonzero(np.isfinite(d)&land.flat[i])
                memo[prefix]=v
            return memo[prefix]
        for p in active:
            out[p][s]=np.isin(land.ids,advance(p))&off[s]
            if (out[p][s]&~uncapped[p][s]).any():raise AssertionError("Budget reach outside unlimited")
    return out

def study(lo,hi,an,tr,training_pair):
    off=~np.eye(len(an),dtype=bool)
    L=Landscape(lo,an,tr);H=Landscape(hi,an,tr)
    l={p:L.reachable(p)&off for p in ORDERS}
    h={p:H.reachable(p)&off for p in ORDERS}
    for p in ORDERS:
        if (l[p]&~h[p]).any():raise AssertionError("Water bounds nonnested")
    # same union baseline as EOG, endpoint restriction is unchanged across orders
    U=graph_dist(np.logical_or.reduce(lo),an,tr);u=graph_dist(np.logical_or.reduce(hi),an,tr)
    end_l=lo[0,an[:,0],an[:,1]][:,None]&lo[-1,an[:,0],an[:,1]][None,:]
    end_h=hi[0,an[:,0],an[:,1]][:,None]&hi[-1,an[:,0],an[:,1]][None,:]
    ul=np.isfinite(U)&end_l&off;uh=np.isfinite(u)&end_h&off
    if (l[OBS]&~ul).any() or (h[OBS]&~uh).any():raise AssertionError("Ordered reach outside pooled")
    desc=descriptors(lo,hi,tr);refs,nmatch=ref_sets(desc)
    # Budget fixed before any held-out results. It is a structural proxy only.
    cl=capped_all(L,l,off);ch=capped_all(H,h,off)
    for p in ORDERS:
        if (cl[p]&~ch[p]).any():raise AssertionError("Capped bounds nonnested")
    result={"directed_pairs":counts(off),"training_panel_pairs":counts(training_pair),
            "pooled_lower":counts(ul),"pooled_upper":counts(uh),
            "ordered_lower":counts(l[OBS]),"ordered_upper":counts(h[OBS]),
            "ordered_gap_lower":counts(ul&~h[OBS]),"ordered_gap_upper":counts(uh&~l[OBS]),
            "capped_ordered_lower":counts(cl[OBS]),"capped_ordered_upper":counts(ch[OBS]),
            "observed_descriptors":[float(z) if np.isfinite(z) else None for z in desc[OBS]],
            "n_matched_candidate":nmatch,"references":{}}
    # Conditional subset is based on 2022 pooled known water only, not test outcomes.
    for panel,mask in [("all",off),("training_connected",training_pair&off)]:
        if not counts(mask):continue
        result["references"][panel]={k:{"unlimited":stat(l,h,v,mask),
                  "capacity_4km":stat(cl,ch,v,mask)} for k,v in refs.items()}
    result["order_records"]=[{"order":list(p),
        "descriptor":[float(z) if np.isfinite(z) else None for z in desc[p]],
        "reach_known":counts(l[p]),"reach_possible":counts(h[p]),
        "reach_cap_known":counts(cl[p]),"reach_cap_possible":counts(ch[p]),
        "known_pairs":np.argwhere(l[p]).tolist(),"possible_pairs":np.argwhere(h[p]).tolist(),
        "cap_known_pairs":np.argwhere(cl[p]).tolist(),"cap_possible_pairs":np.argwhere(ch[p]).tolist()} for p in ORDERS]
    return result

def tests():
    from handoff_sensitivity import tests as previous_tests
    previous_tests()
    assert len(set(ORDERS))==24 and len(ALT)==23 and OBS not in ALT
    a=np.array([[0,1],[0,0]],bool);zero=np.zeros_like(a);off=~np.eye(2,dtype=bool)
    r=stat({OBS:a,ALT[0]:zero},{OBS:a,ALT[0]:zero},[ALT[0]],off)
    assert r["facilitated_pairs_lower"]==1 and r["inhibited_pairs_lower"]==0 and r["delta_lower"]==.5
    r=stat({OBS:zero,ALT[0]:a},{OBS:zero,ALT[0]:a},[ALT[0]],off)
    assert r["inhibited_pairs_lower"]==1 and r["delta_upper"]==-.5
    r=stat({OBS:zero,ALT[0]:zero},{OBS:a,ALT[0]:a},[ALT[0]],off)
    assert r["facilitated_pairs_lower"]==r["inhibited_pairs_lower"]==0
    # Independent capacity oracle checks all order prefixes in a small graph.
    rng=np.random.default_rng(722);tr=(.01,0,0,0,-.01,1)
    for _ in range(4):
        m=rng.random((6,3,4))>.2;an=np.array([[0,0],[1,1],[2,3]])
        G=Landscape(m,an,tr,1);off=~np.eye(3,dtype=bool)
        q={p:G.reachable(p)&off for p in ORDERS}
        a=capped_all(G,q,off,cap=1.5)
        for p in ORDERS:
            for s in range(3):
                assert np.array_equal(a[p][s],G.budget(p,s,1.5)&off[s])
    print("Holdout order, interval sign and capped-prefix oracle tests passed",flush=True)

def process(row):
    lo,hi,tr,manifest=load(row)
    an=anchors_from_training(lo[:12]);a,_,c,_,e,f=tr
    result={"selection":row,"status":"ok" if len(an)>=2 else "insufficient_anchors",
            "anchors_n":len(an),"manifest":manifest,"windows":{},
            "anchor_lonlat":[[float(c+(j+.5)*BLOCK*a),float(f+(i+.5)*BLOCK*e)] for i,j in an]}
    if len(an)<2:return result
    training_pair=np.isfinite(graph_dist(np.logical_or.reduce(lo[:12]),an,tr))&~np.eye(len(an),dtype=bool)
    for start in (12,18,24,30):
        k=f"{2022+start//12}-{start%12+1:02d}"
        result["windows"][k]=study(lo[start:start+6],hi[start:start+6],an,tr,training_pair)
        print(f"{row['site']} {k} complete",flush=True)
    return result

def sample_rows(path,shard):
    with path.open() as f:rows=list(csv.DictReader(f))
    if len(rows)!=180 or len({r["lake_id"] for r in rows})!=180:raise ValueError("Unexpected frame")
    held=[r for r in rows if not r["first_wave"].lower()=="true"]
    if len(held)!=126:raise ValueError("Holdout count mismatch")
    return [{"site":r["lake_id"],"tiles":r["tiles"].split(";") if r["tiles"] else [],
             "bbox":[float(r[k]) for k in ("west","south","east","north")],"sample":r}
            for r in held[int(shard)::42]]

def run(args):
    tests();args.out.mkdir(parents=True,exist_ok=True);statuses=[]
    for row in sample_rows(args.sample,args.shard):
        try:r=process(row)
        except Exception as ex:
            traceback.print_exc();r={"selection":row,"status":"error","reason":str(ex),"windows":{}}
        (args.out/f"holdout_{row['site']}.json").write_text(json.dumps(r,indent=2,allow_nan=False)+"\n")
        s={k:v for k,v in r.items() if k not in ("manifest","anchor_lonlat")}
        s["windows"]={k:{z:v for z,v in w.items() if z!="order_records"} for k,w in r["windows"].items()}
        statuses.append(s);print("HOLDOUT_SITE "+json.dumps(s,allow_nan=False),flush=True)
    (args.out/f"status_{args.shard}.json").write_text(json.dumps(statuses,indent=2,allow_nan=False)+"\n")

def summarize(folder):
    rows=[r for p in sorted(folder.glob("**/status_*.json")) for r in json.loads(p.read_text())]
    if len({r["selection"]["site"] for r in rows})!=len(rows):raise ValueError("Duplicate IDs")
    ok=[r for r in rows if r["status"]=="ok"]
    W=[(r["selection"]["site"],w) for r in ok for w in r["windows"].values()]
    s={"expected_sites":126,"reported_sites":len(rows),"success_sites":len(ok),
       "failure_rows":[{"site":r["selection"]["site"],"status":r["status"],"reason":r.get("reason")} for r in rows if r["status"]!="ok"],
       "windows":len(W),"sites_with_guaranteed_ordered_reach":len({i for i,w in W if w["ordered_lower"]>0}),
       "sites_with_guaranteed_pooled_reach":len({i for i,w in W if w["pooled_lower"]>0}),
       "sites_with_robust_pooled_ordered_gap":len({i for i,w in W if w["ordered_gap_lower"]>0}),
       "windows_with_robust_pooled_ordered_gap":sum(w["ordered_gap_lower"]>0 for i,w in W),
       "paired_reference":{},"strata":{}}
    for panel in ("all","training_connected"):
        s["paired_reference"][panel]={}
        for ref in ("all_23","block_1","matched"):
            s["paired_reference"][panel][ref]={}
            for kind in ("unlimited","capacity_4km"):
                q=[(i,w["references"].get(panel,{}).get(ref,{}).get(kind)) for i,w in W]
                q=[(i,v) for i,v in q if v is not None]
                fac={i for i,v in q if v["facilitated_pairs_lower"]>0}
                inh={i for i,v in q if v["inhibited_pairs_lower"]>0}
                possfac={i for i,v in q if v["facilitated_pairs_upper"]>0}
                possinh={i for i,v in q if v["inhibited_pairs_upper"]>0}
                s["paired_reference"][panel][ref][kind]={
                    "eligible_windows":len(q),"eligible_sites":len({i for i,v in q}),
                    "facilitated_sites_lower":len(fac),"inhibited_sites_lower":len(inh),
                    "both_sites_lower":len(fac&inh),"facilitated_sites_upper":len(possfac),"inhibited_sites_upper":len(possinh),
                    "facilitated_pair_windows_lower":sum(v["facilitated_pairs_lower"] for i,v in q),
                    "inhibited_pair_windows_lower":sum(v["inhibited_pairs_lower"] for i,v in q),
                    "net_positive_windows_lower":sum(v["delta_lower"]>EPS for i,v in q),
                    "net_negative_windows_lower":sum(v["delta_upper"]< -EPS for i,v in q),
                    "median_known_net_delta":med([v["known_delta"] for i,v in q]),
                    "facilitated_ids":sorted(fac),"inhibited_ids":sorted(inh)}
    for c in sorted({r["selection"]["sample"]["continent"] for r in rows}):
        v=[r for r in rows if r["selection"]["sample"]["continent"]==c]
        s["strata"][c]={"reported":len(v),"success":sum(r["status"]=="ok" for r in v)}
    (folder/"holdout_summary.json").write_text(json.dumps(s,indent=2,allow_nan=False)+"\n")
    print("HOLDOUT_SUMMARY "+json.dumps(s,allow_nan=False),flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--sample",type=Path);p.add_argument("--shard",default="0")
    p.add_argument("--out",type=Path,default=Path("holdout"));p.add_argument("--self-test",action="store_true");p.add_argument("--summarize",action="store_true")
    a=p.parse_args()
    if a.self_test:tests()
    elif a.summarize:summarize(a.out)
    else:run(a)
