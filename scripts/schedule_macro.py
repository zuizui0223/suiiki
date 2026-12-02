"""EOG-aligned fixed-duration temporal water graph, exploratory first wave.

No continuous-duration robust certificate, hydraulic continuity, or animal speeds.
Distances are exact for the declared coarse-cell graph and fixed anchor handoffs.
"""
import argparse
import csv
import copy
import hashlib
import json
import math
import traceback
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import dijkstra

from global_wave import read_window, area_rows, turnover, SITES

BLOCK=10
THRESHOLD=.5
SEED=20261202
N_SHUFFLE=49
R=6371.0088


def coarse(a, transform, block=BLOCK):
    # Full native blocks only, no partial block resampling. Area-weighted threshold.
    h,w=(a.shape[0]//block)*block,(a.shape[1]//block)*block
    if h<block or w<block:
        raise ValueError("Window too small")
    a=a[:h,:w]
    weight=area_rows(a.shape,transform).reshape(h//block,block,1,1)
    shape=(h//block,block,w//block,block)
    total=weight.sum(axis=1).reshape(-1,1)*block
    low=((a==2).reshape(shape)*weight).sum(axis=(1,3))/total
    high=((a!=1).reshape(shape)*weight).sum(axis=(1,3))/total
    if (low>high+1e-12).any():
        raise AssertionError("Coarse bounds nonnested")
    return low>=THRESHOLD,high>=THRESHOLD


def anchors_from_training(lower):
    wet=np.sum(lower,axis=0)
    # Frozen 4x4 bins, at least 2 lower-wet training snapshots. Highest count,
    # then distance to bin center, row, column. Includes intermittent water.
    h,w=wet.shape
    anchors=[]
    for rr in np.array_split(np.arange(h),4):
        for cc in np.array_split(np.arange(w),4):
            if not len(rr) or not len(cc):
                continue
            i,j=np.where(wet[np.ix_(rr,cc)]>=2)
            if len(i):
                r,c=rr[i],cc[j]
                q=np.lexsort((c,r,(r-rr.mean())**2+(c-cc.mean())**2,-wet[r,c]))[0]
                anchors.append((int(r[q]),int(c[q])))
    return np.asarray(anchors,dtype=int).reshape(-1,2)


def graph_dist(mask, anchors, transform, block=BLOCK):
    """Undirected 4-neighbor shortest paths in km; dry endpoints unavailable."""
    h,w=mask.shape
    n=h*w
    a,_,c,_,e,f=transform
    dx=abs(a)*block*math.pi/180
    dy=abs(e)*block*math.pi/180
    lat=np.radians(f+e*block*(np.arange(h)+.5))
    dxkm=2*R*np.arcsin(np.clip(np.cos(lat)*np.sin(dx/2),0,1))
    dykm=R*dy
    idx=np.arange(n).reshape(h,w)
    er,ec=np.where(mask[:,:-1]&mask[:,1:])
    sr,sc=np.where(mask[:-1,:]&mask[1:,:])
    aa=np.concatenate((idx[er,ec],idx[sr,sc]))
    bb=np.concatenate((idx[er,ec+1],idx[sr+1,sc]))
    ww=np.concatenate((dxkm[er],np.full(len(sr),dykm)))
    if not np.all(ww>0):
        raise ValueError("Nonpositive edge distance")
    mat=coo_matrix((np.r_[ww,ww],(np.r_[aa,bb],np.r_[bb,aa])),shape=(n,n)).tocsr()
    ids=idx[anchors[:,0],anchors[:,1]]
    dist=dijkstra(mat,directed=False,indices=ids)[:,ids]
    available=mask[anchors[:,0],anchors[:,1]]
    dist[~(available[:,None]&available[None,:])]=np.inf
    return dist


def chain(mats):
    """D=min total length, v*=min maximal layer length per unit duration."""
    D=mats[0].copy()
    V=mats[0].copy()
    for M in mats[1:]:
        D=np.min(D[:,:,None]+M[None,:,:],axis=1)
        V=np.min(np.maximum(V[:,:,None],M[None,:,:]),axis=1)
    return D,V


def pooled(masks,anchors,transform,mats):
    U=graph_dist(np.logical_or.reduce(masks),anchors,transform)
    U[~(np.isfinite(np.diag(mats[0]))[:,None]&np.isfinite(np.diag(mats[-1]))[None,:])]=np.inf
    return U


def check(U,D,V,n):
    finite=np.isfinite(D)
    if not np.array_equal(finite,np.isfinite(V)):
        raise AssertionError("Distance/capacity reach differs")
    if np.any(finite&~np.isfinite(U)) or np.any(D[finite]+1e-8<U[finite]):
        raise AssertionError("D>=U violated")
    if np.any(n*V[finite]+1e-8<D[finite]):
        raise AssertionError("v*T>=D violated")


def med(x):
    x=np.asarray(x)
    return float(np.median(x)) if x.size else None


def ratios(U,D,V,off,n):
    good=off&np.isfinite(U)&np.isfinite(D)&(U>0)&(D>0)
    return {"finite_positive_pair_n":int(good.sum()),
            "D_over_U_median":med(D[good]/U[good]),
            "vT_over_D_median":med(n*V[good]/D[good]),
            "vT_over_U_median":med(n*V[good]/U[good])}


def paired_cost(ol,oh,pl,ph,off):
    # ol/pl known-water distances: upper cost bounds;
    # oh/ph permissive distances: lower cost bounds. Restrict to pairs
    # guaranteed finite in BOTH schedules. No silent conditional denominator.
    g=off&np.isfinite(ol)&np.isfinite(pl)
    lower=oh[g]-pl[g]
    upper=ol[g]-ph[g]
    return np.array([g.sum(),(upper < -1e-8).sum(),(lower > 1e-8).sum(),
                     (np.abs(lower)<1e-8).sum() if np.array_equal(lower,upper) else
                     ((np.abs(lower)<1e-8)&(np.abs(upper)<1e-8)).sum()],dtype=np.int64)


def summarize_order(lo,hi,loU,hiU,perms,stats):
    n=len(lo)
    D,V=chain(lo); d,v=chain(hi)
    check(loU,D,V,n);check(hiU,d,v,n)
    if np.any(d>D+1e-8) or np.any(v>V+1e-8) or np.any(hiU>loU+1e-8):
        raise AssertionError("Distance nesting violated")
    off=~np.eye(len(D),dtype=bool)
    denom=int(off.sum())
    ol=np.isfinite(D)&off; oh=np.isfinite(d)&off
    ul=np.isfinite(loU)&off; uh=np.isfinite(hiU)&off
    result={"directed_pairs":denom,
            "pooled_reach_lower":int(ul.sum()),"pooled_reach_upper":int(uh.sum()),
            "ordered_reach_lower":int(ol.sum()),"ordered_reach_upper":int(oh.sum()),
            "pooled_but_not_ordered_lower":int((ul&~oh).sum()),
            "pooled_but_not_ordered_upper":int((uh&~ol).sum()),
            "known_water_ratios":ratios(loU,D,V,off,n),
            "permissive_ratios":ratios(hiU,d,v,off,n),
            "shuffle":{}}
    for label,orders in perms.items():
        reach_lo=[];reach_hi=[];reach_known=[];reference_known=[]
        costD=np.zeros(4,np.int64);costV=np.zeros(4,np.int64)
        records=[]
        for order in orders:
            P,Q=chain(lo[order]);p,q=chain(hi[order])
            check(loU,P,Q,n);check(hiU,p,q,n)
            pl=np.isfinite(P)&off; ph=np.isfinite(p)&off
            reach_lo.append(int((ol&~ph).sum())-int((ph&~ol).sum()))
            reach_hi.append(int((oh&~pl).sum())-int((pl&~oh).sum()))
            reach_known.append(int(ol.sum())-int(pl.sum()))
            reference_known.append(int(pl.sum()))
            cD=paired_cost(D,d,P,p,off);cV=paired_cost(V,v,Q,q,off)
            costD+=cD;costV+=cV
            adj=[stats[i,j] for i,j in zip(order[:-1],order[1:])]
            records.append({"order":order.tolist(),"known_reachable_pairs":int(pl.sum()),
               "median_adjacent_observed_jaccard":med([x[0] for x in adj if np.isfinite(x[0])]),
               "median_adjacent_net_water_change":med([x[1] for x in adj if np.isfinite(x[1])]),
               "D_pair_counts":cD.tolist(),"v_pair_counts":cV.tolist()})
        result["shuffle"][label]={"n":len(orders),
           "observed_minus_shuffle_reach_known":float(np.mean(reach_known)/denom),
           "observed_minus_shuffle_reach_lower":float(np.mean(reach_lo)/denom),
           "observed_minus_shuffle_reach_upper":float(np.mean(reach_hi)/denom),
           "shuffle_reach_known_mean":float(np.mean(reference_known)/denom),
           "D_paired_counts":costD.tolist(),"v_paired_counts":costV.tolist(),
           "pair_count_order":["guaranteed_finite_both","observed_lower","observed_higher","equal_certified"],
           "reference_orders":records}
    return result


def orders(n):
    rng=np.random.default_rng(SEED)
    x=np.arange(1,n-1)
    whole=[np.r_[0,rng.permutation(x),n-1] for _ in range(N_SHUFFLE)]
    blocks=x.reshape(-1,2)
    blocked=[np.r_[0,blocks[rng.permutation(len(blocks))].ravel(),n-1] for _ in range(N_SHUFFLE)]
    return {"whole":whole,"two_month_blocks":blocked}


def transitions(stack,weights):
    n=len(stack)
    out=np.full((n,n,2),np.nan)
    for i in range(n):
        for j in range(i+1,n):
            r=turnover(stack[i],stack[j],weights)
            for k,key in enumerate(("known_jaccard_dissimilarity","known_net_component")):
                if r[key] is not None:
                    out[i,j,k]=out[j,i,k]=r[key]
    return out


def tests():
    I=np.inf
    a=np.array([[0,1,I],[1,0,I],[I,I,0.]])
    b=np.array([[0,I,I],[I,0,3],[I,3,0.]])
    D,V=chain(np.array([a,b]))
    assert D[0,2]==4 and V[0,2]==3
    assert np.isinf(chain(np.array([b,a]))[0][0,2])
    # Exhaustive handoff oracle.
    import itertools
    mats=np.array([a,b,a])
    DD,VV=chain(mats)
    for s,t in itertools.product(range(3),repeat=2):
        paths=[[mats[i,p[i],p[i+1]] for i in range(3)]
               for mid in itertools.product(range(3),repeat=2) for p in [(s,*mid,t)]]
        assert DD[s,t]==min(sum(p) for p in paths)
        assert VV[s,t]==min(max(p) for p in paths)
    z=np.array([[1,0,1],[1,1,1]],bool)
    an=np.array([[0,0],[0,2]])
    tr=(.01,0,0,0,-.01,1)
    dist=graph_dist(z,an,tr,1)
    assert 4<dist[0,1]<5
    assert np.isinf(graph_dist(np.array([[1,0,1],[0,0,0]],bool),an,tr,1)[0,1])
    dry=graph_dist(np.zeros((2,3),bool),an,tr,1)
    assert np.isinf(dry).all()
    x=np.array([[2,0],[1,1]],np.uint8)
    l,h=coarse(x,tr,2)
    assert not l[0,0] and not h[0,0] # top row at positive latitude has smaller area
    # Verify all monthly orders preserve first/last and every intermediate snapshot.
    for seq in orders(12).values():
        assert all(a[0]==0 and a[-1]==11 and sorted(a.tolist())==list(range(12)) for a in seq)
    print("EOG schedule self-tests passed",flush=True)


def process(site,tiles,bbox):
    lows=[];highs=[];ref=None;manifest=[]
    for year in (2022,2023,2024):
        for month in range(1,13):
            a,t,parts=read_window(tiles,bbox,year,month)
            if ref is None:ref=(a.shape,t)
            if ref[0]!=a.shape or not np.allclose(ref[1],t,rtol=0,atol=1e-10):
                raise ValueError("Grid mismatch")
            l,h=coarse(a,t)
            lows.append(l);highs.append(h)
            manifest.append({"year":year,"month":month,"parts":parts,
                             "mosaic_sha256":hashlib.sha256(a.tobytes()).hexdigest()})
        print(f"{site} {year}: 12 months read",flush=True)
    lo,hi=np.stack(lows),np.stack(highs)
    an=anchors_from_training(lo[:12])
    a,_,c,_,e,f=ref[1]
    result={"site":site,"status":"ok" if len(an)>=2 else "insufficient_anchors",
            "anchors_n":len(an),"coarse_shape":list(lo.shape[1:]),"manifest":manifest,
            "anchor_lonlat":[[float(c+(j+.5)*BLOCK*a),float(f+(i+.5)*BLOCK*e)] for i,j in an],
            "windows":{}}
    if len(an)<2:return result
    for start,n in [(12,12),(24,12),(12,6),(18,6),(24,6),(30,6)]:
        end=start+n
        low,high=lo[start:end],hi[start:end]
        L=np.array([graph_dist(x,an,ref[1]) for x in low])
        H=np.array([graph_dist(x,an,ref[1]) for x in high])
        U=pooled(low,an,ref[1],L);u=pooled(high,an,ref[1],H)
        # On the coarsened cell landscape, use same lower/upper masks for
        # diagnostics. Known dry=1, known wet=2, ambiguous=0.
        stack=np.where(low,2,np.where(high,0,1)).astype(np.uint8)
        t=ref[1];ct=(t[0]*BLOCK,0,t[2],0,t[4]*BLOCK,t[5])
        stat=transitions(stack,area_rows(stack.shape[1:],ct))
        name=f"{2022+start//12}-{start%12+1:02d}_{n}m"
        out=summarize_order(L,H,U,u,orders(n),stat)
        adjacent=[stat[i,i+1] for i in range(n-1)]
        out["observed_median_adjacent_jaccard"]=med([x[0] for x in adjacent if np.isfinite(x[0])])
        out["observed_median_adjacent_net_change"]=med([x[1] for x in adjacent if np.isfinite(x[1])])
        result["windows"][name]=out
    return result


def run(args):
    tests()
    args.out.mkdir(parents=True,exist_ok=True)
    if args.shard=="pilot":
        rows=[{"site":n,"tiles":[t],"bbox":b,"pilot":True} for n,(t,b) in SITES.items()]
    else:
        with args.sample.open() as f: records=[r for r in csv.DictReader(f) if r["first_wave"].lower()=="true"]
        if len(records)!=54:raise ValueError("Frozen sample mismatch")
        rows=[{"site":r["lake_id"],"tiles":r["tiles"].split(";") if r["tiles"] else [],
               "bbox":[float(r[k]) for k in ("west","south","east","north")],"sample":r,"pilot":False}
              for r in records[int(args.shard)::18]]
    statuses=[]
    for row in rows:
        try: result=process(row["site"],row["tiles"],row["bbox"])
        except Exception as e:
            traceback.print_exc()
            result={"site":row["site"],"status":"error","reason":str(e),"windows":{}}
        result["selection"]=row
        status=copy.deepcopy({k:v for k,v in result.items() if k not in ("manifest","anchor_lonlat")})
        for w in status["windows"].values():
            for s in w["shuffle"].values(): s.pop("reference_orders",None)
            (args.out/f"schedule_{row['site']}.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
        statuses.append(status)
        print("SCHEDULE_SITE "+json.dumps(status,allow_nan=False),flush=True)
    (args.out/f"status_{args.shard}.json").write_text(json.dumps(statuses,indent=2,allow_nan=False)+"\n")


def summarize(folder):
    rows=[r for p in sorted(folder.glob("**/status_*.json")) for r in json.loads(p.read_text())]
    rows=[r for r in rows if not r["selection"]["pilot"]]
    if len({r["site"] for r in rows})!=len(rows):raise ValueError("duplicate sample")
    ok=[r for r in rows if r["status"]=="ok"]
    summary={"expected":54,"reported":len(rows),"ok":len(ok),
             "errors":[{"site":r["site"],"status":r["status"],"reason":r.get("reason")} for r in rows if r["status"]!="ok"],
             "by_continent":{c:sum(r["selection"]["sample"]["continent"]==c for r in ok)
                             for c in sorted({r["selection"]["sample"]["continent"] for r in rows})},
             "results":{}}
    for length in (12,6):
        windows=[w for r in ok for k,w in r["windows"].items() if k.endswith(f"_{length}m")]
        denom=sum(w["directed_pairs"] for w in windows)
        s={"windows":len(windows),"directed_pair_windows":denom,
           "windows_with_pooled_but_ordered_gap_lower":sum(w["pooled_but_not_ordered_lower"]>0 for w in windows),
           "windows_with_guaranteed_ordered_reach":sum(w["ordered_reach_lower"]>0 for w in windows),
           "D_over_U_window_median":med([w["known_water_ratios"]["D_over_U_median"] for w in windows if w["known_water_ratios"]["D_over_U_median"] is not None]),
           "vT_over_D_window_median":med([w["known_water_ratios"]["vT_over_D_median"] for w in windows if w["known_water_ratios"]["vT_over_D_median"] is not None]),
           "shuffle":{}}
        for label in ("whole","two_month_blocks"):
            sh=[w["shuffle"][label] for w in windows]
            s["shuffle"][label]={
              "known_positive_windows":sum(x["observed_minus_shuffle_reach_known"]>1e-12 for x in sh),
              "known_negative_windows":sum(x["observed_minus_shuffle_reach_known"]< -1e-12 for x in sh),
              "certified_positive_windows":sum(x["observed_minus_shuffle_reach_lower"]>1e-12 for x in sh),
              "certified_negative_windows":sum(x["observed_minus_shuffle_reach_upper"]< -1e-12 for x in sh),
              "D_paired_counts":np.sum([x["D_paired_counts"] for x in sh],axis=0).tolist() if sh else [0]*4,
              "v_paired_counts":np.sum([x["v_paired_counts"] for x in sh],axis=0).tolist() if sh else [0]*4}
        summary["results"][str(length)]=s
    (folder/"schedule_summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False)+"\n")
    print("SCHEDULE_SUMMARY "+json.dumps(summary,allow_nan=False),flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--sample",type=Path)
    p.add_argument("--shard",default="0")
    p.add_argument("--out",type=Path,default=Path("schedule"))
    p.add_argument("--summarize",action="store_true")
    p.add_argument("--self-test",action="store_true")
    a=p.parse_args()
    if a.self_test:tests()
    elif a.summarize:summarize(a.out)
    else:run(a)
