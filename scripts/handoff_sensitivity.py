"""Post-first-wave sensitivity: arbitrary wet-cell handoffs, not anchor-only.
Exact reachability and total distance on the declared coarse graph; certified
capacity brackets by finite budget decisions (up to numerical tolerance).
Same 54 frozen sample and 4 diagnostic windows. Not independent confirmation.
"""
import argparse
import copy
import csv
import hashlib
import json
import math
import traceback
from pathlib import Path
import numpy as np
from scipy import ndimage
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import dijkstra
from schedule_macro import (BLOCK,R,SITES,coarse,anchors_from_training,graph_dist,
    chain,pooled,orders,med,read_window)

BUDGETS=.25*2**(np.arange(15)/2)
EPS=1e-8

class Landscape:
    def __init__(self,masks,anchors,transform,block=BLOCK):
        self.masks=np.asarray(masks,bool)
        self.anchors=anchors
        self.t=transform
        self.block=block
        self.h,self.w=self.masks.shape[1:]
        self.n=self.h*self.w
        self.flat=self.masks.reshape(len(masks),self.n)
        self.ids=np.ravel_multi_index(anchors.T,(self.h,self.w))
        self.labels=[];self.counts=[];self.links={};self.graphs={}
        for m in self.masks:
            l,n=ndimage.label(m,structure=ndimage.generate_binary_structure(2,1))
            self.labels.append(l.ravel());self.counts.append(n)
        self.labels=np.asarray(self.labels)
    def link(self,i,j):
        key=(i,j)
        if key not in self.links:
            g=self.flat[i]&self.flat[j]
            a=self.labels[i,g];b=self.labels[j,g]
            v=np.unique(a.astype(np.int64)*(self.counts[j]+1)+b)
            self.links[key]=(v//(self.counts[j]+1),v%(self.counts[j]+1))
        return self.links[key]
    def reachable(self,order):
        i=order[0]
        bits=np.zeros(self.counts[i]+1,np.uint64)
        for k,c in enumerate(self.labels[i,self.ids]):
            if c: bits[c]|=np.uint64(1)<<np.uint64(k)
        for j in order[1:]:
            a,b=self.link(i,j)
            new=np.zeros(self.counts[j]+1,np.uint64)
            np.bitwise_or.at(new,b,bits[a])
            bits=new;i=j
        targets=bits[self.labels[i,self.ids]]
        return ((targets[None,:]>>np.arange(len(self.ids),dtype=np.uint64)[:,None])&1).astype(bool)
    def graph(self,i):
        if i not in self.graphs:
            a,_,_,_,e,f=self.t
            dx=abs(a)*self.block*math.pi/180
            dy=abs(e)*self.block*math.pi/180
            lat=np.radians(f+e*self.block*(np.arange(self.h)+.5))
            dxkm=2*R*np.arcsin(np.clip(np.cos(lat)*np.sin(dx/2),0,1))
            m=self.masks[i]
            idx=np.arange(self.n).reshape(self.h,self.w)
            er,ec=np.where(m[:,:-1]&m[:,1:]);sr,sc=np.where(m[:-1,:]&m[1:,:])
            x=np.r_[idx[er,ec],idx[sr,sc]];y=np.r_[idx[er,ec+1],idx[sr+1,sc]]
            d=np.r_[dxkm[er],np.full(len(sr),R*dy)]
            self.graphs[i]=coo_matrix((np.r_[d,d],(np.r_[x,y],np.r_[y,x])),shape=(self.n,self.n)).tocsr()
        return self.graphs[i]
    def distance(self,order,reach,requested):
        # Explicit zeros in a sparse graph are real edges; no sparse addition
        # (which would eliminate them). Directed zero-length forward handoffs.
        rows=[];cols=[];vals=[]
        k=len(order);n=self.n
        for t,i in enumerate(order):
            g=self.graph(i).tocoo()
            rows.append(g.row+t*n);cols.append(g.col+t*n);vals.append(g.data)
            if t+1<k:
                common=np.flatnonzero(self.flat[i]&self.flat[order[t+1]])
                rows.append(common+t*n);cols.append(common+(t+1)*n)
                vals.append(np.zeros(len(common)))
        G=coo_matrix((np.concatenate(vals),(np.concatenate(rows),np.concatenate(cols))),
                     shape=(k*n,k*n)).tocsr()
        wanted=reach&requested
        src=np.flatnonzero(wanted.any(axis=1))
        out=np.full(wanted.shape,np.inf)
        if len(src):
            v=dijkstra(G,directed=True,indices=self.ids[src])[:,self.ids+(k-1)*n]
            out[src]=np.where(wanted[src],v,np.inf)
        if not np.array_equal(np.isfinite(out),wanted):
            raise AssertionError("Layered shortest path and component propagation disagree")
        return out
    def budget(self,order,source,cap):
        ids=np.array([self.ids[source]],dtype=int)
        for t,i in enumerate(order):
            ids=ids[self.flat[i,ids]]
            if not len(ids):return np.zeros(len(self.ids),bool)
            d=dijkstra(self.graph(i),directed=False,indices=ids,min_only=True,limit=cap)
            ids=np.flatnonzero(np.isfinite(d)&self.flat[i])
        return np.isin(self.ids,ids)
    def bracket(self,order,D,anchorV,requested):
        # D/T <= v* <= D. Anchor-only solution is another feasible upper
        # bound where finite. Every budget decision is on the same graph.
        wanted=requested&np.isfinite(D)
        lower=np.full(D.shape,np.inf);upper=lower.copy()
        lower[wanted]=D[wanted]/len(order)
        upper[wanted]=np.minimum(D[wanted],anchorV[wanted])
        for s in np.flatnonzero(wanted.any(axis=1)):
            for cap in BUDGETS:
                test=wanted[s]&(lower[s]+EPS<cap)&(cap+EPS<upper[s])
                if not test.any():continue
                got=self.budget(order,s,float(cap+EPS))
                lower[s,test&~got]=np.maximum(lower[s,test&~got],cap)
                upper[s,test&got]=np.minimum(upper[s,test&got],cap+EPS)
        if np.any(lower[wanted]>upper[wanted]+EPS):raise AssertionError("Capacity bracket reversed")
        return lower,upper

def n(x):return int(np.sum(x))
def median(x):return med(np.asarray(x))

def check_nested(a,b):
    if (a&~b).any():raise AssertionError("Nesting failed")

def match_stats(A_D,A_V,D,Vl,Vh,off,T):
    good=off&np.isfinite(A_D)&np.isfinite(D)&(A_D>0)&(D>0)
    if np.any(D[good]>A_D[good]+EPS) or np.any(Vh[good]>A_V[good]+EPS):
        raise AssertionError("All-cell path family must contain anchor path family")
    av=A_V[good]
    return {"n":n(good),
        "anchor_ratio_median":median(T*av/A_D[good]),
        "cell_ratio_lower_median":median(T*Vl[good]/D[good]),
        "cell_ratio_upper_median":median(T*Vh[good]/D[good]),
        "anchor_capacity_reduction_lower_median":median(1-Vh[good]/av),
        "anchor_capacity_reduction_upper_median":median(1-Vl[good]/av),
        "n_certified_capacity_drop":n(Vh[good]<av-EPS),
        "n_certified_capacity_drop_25pct":n(Vh[good]<=.75*av),
        "n_certified_distance_drop":n(D[good]<A_D[good]-EPS)}

def window(low,high,anchors,tr):
    T=len(low);seq=np.arange(T)
    off=~np.eye(len(anchors),dtype=bool)
    A=Landscape(low,anchors,tr);B=Landscape(high,anchors,tr)
    a=np.asarray([graph_dist(m,anchors,tr) for m in low])
    b=np.asarray([graph_dist(m,anchors,tr) for m in high])
    AD,AV=chain(a);BD,BV=chain(b)
    U=pooled(low,anchors,tr,a);u=pooled(high,anchors,tr,b)
    al=np.isfinite(AD)&off;ah=np.isfinite(BD)&off
    ol=A.reachable(seq)&off;oh=B.reachable(seq)&off
    ul=np.isfinite(U)&off;uh=np.isfinite(u)&off
    for x,y in [(al,ol),(ah,oh),(ol,oh),(ul,uh),(ol,ul),(oh,uh)]:check_nested(x,y)
    D=A.distance(seq,ol,off);d=B.distance(seq,oh,ol)
    gl,gh=A.bracket(seq,D,AV,ol)
    pl,ph=B.bracket(seq,d,BV,ol)
    if np.any(D[ol]+EPS<U[ol]) or np.any(d[ol]>D[ol]+EPS):
        raise AssertionError("All-cell distance inequalities failed")
    if np.any(pl[ol]>gh[ol]+EPS):raise AssertionError("Uncertainty capacity bracket failed")
    out={"directed_pairs":n(off),"anchor_ordered_lower":n(al),"anchor_ordered_upper":n(ah),
         "cell_ordered_lower":n(ol),"cell_ordered_upper":n(oh),
         "pooled_lower":n(ul),"pooled_upper":n(uh),
         "cell_pooled_not_ordered_lower":n(ul&~oh),
         "anchor_pooled_not_ordered_lower":n(ul&~ah),
         "cell_new_known_pairs":n(ol&~al),"cell_new_robust_vs_anchor_upper_pairs":n(ol&~ah),
         "cell_known_ratio_n":n(ol),
         "cell_known_D_over_U_median":median(D[ol]/U[ol]),
         "cell_known_vT_over_D_lower_median":median(T*gl[ol]/D[ol]),
         "cell_known_vT_over_D_upper_median":median(T*gh[ol]/D[ol]),
         "cell_completion_vT_over_D_lower_median":median(np.maximum(1,T*pl[ol]/D[ol])),
         "cell_completion_vT_over_D_upper_median":median(np.minimum(T,T*gh[ol]/d[ol])),
         "matched_anchor_vs_cell":match_stats(AD,AV,D,gl,gh,off,T),
         "shuffle":{}}
    for label,perm in orders(T).items():
        entries=[]
        for p in perm:
            q=A.reachable(p)&off;r=B.reachable(p)&off
            check_nested(q,r)
            pa,pv=chain(a[p]);pb,pw=chain(b[p])
            pL=np.isfinite(pa)&off;pH=np.isfinite(pb)&off
            check_nested(pL,q);check_nested(pH,r)
            entries.append([n(q),n(r),n(pL),n(pH)])
        E=np.asarray(entries)
        out["shuffle"][label]={"n":len(E),
            "cell_obs_minus_ref_known":float((n(ol)-E[:,0].mean())/n(off)),
            "cell_obs_minus_ref_lower":float((n(ol)-E[:,1].mean())/n(off)),
            "cell_obs_minus_ref_upper":float((n(oh)-E[:,0].mean())/n(off)),
            "anchor_obs_minus_ref_known":float((n(al)-E[:,2].mean())/n(off)),
            "reference_reach_counts":entries}
    return out

def tests():
    t=(.01,0,0,0,-.01,1)
    # Three consecutive snapshots with handoff at middle cell not an anchor.
    masks=np.array([[[1,1,0]],[[0,1,1]]],bool)
    an=np.array([[0,0],[0,2]])
    L=Landscape(masks,an,t,1);o=np.array([0,1])
    r=L.reachable(o)
    assert r[0,1] and not r[1,0]
    assert not L.reachable(o[::-1])[0,1]
    d=L.distance(o,r,r)
    assert 2<d[0,1]<3
    assert not L.budget(o,0,1.0)[1] and L.budget(o,0,1.2)[1]
    # Static graph, two layers, intermediate non-anchor halves capacity.
    M=np.ones((2,1,5),bool);an=np.array([[0,0],[0,4]])
    L=Landscape(M,an,t,1);r=L.reachable(o);off=~np.eye(2,dtype=bool)
    D=L.distance(o,r,off)
    assert np.allclose(D[off],4*R*np.arcsin(np.cos(np.radians(.995))*np.sin(np.radians(.01)/2))*2)
    assert not L.budget(o,0,2.0)[1] and L.budget(o,0,2.3)[1]
    v=np.where(off,D,np.inf)
    lo,hi=L.bracket(o,D,v,off)
    assert np.all(lo[off]<=D[off]/2+EPS) and np.all(hi[off]>=D[off]/2-EPS)
    assert np.all(hi[off]<D[off])
    # Exhaustive handoffs on a small real grid: direct comparison to min-plus DP
    # over every cell rather than component propagation.
    rng=np.random.default_rng(101)
    for _ in range(12):
        M=rng.random((3,3,3))>.25;an=np.array([[0,0],[1,1],[2,2]])
        L=Landscape(M,an,t,1);o=np.arange(3)
        mats=[]
        for i in o:
            Q=dijkstra(L.graph(i),directed=False)
            valid=L.flat[i]
            Q[~(valid[:,None]&valid[None,:])]=np.inf
            mats.append(Q)
        DD,VV=chain(np.array(mats))
        DD=DD[np.ix_(L.ids,L.ids)];VV=VV[np.ix_(L.ids,L.ids)]
        r=L.reachable(o);assert np.array_equal(r,np.isfinite(DD))
        got=L.distance(o,r,r)
        assert np.allclose(got,DD)
        vlo,vhi=L.bracket(o,got,np.full(got.shape,np.inf),r)
        assert np.all(vlo[r]<=VV[r]+EPS) and np.all(vhi[r]+EPS>=VV[r])
    print("All-cell reachability, zero-edge handoff, distance and capacity oracle tests passed",flush=True)

def process(row):
    lo=[];hi=[];ref=None;manifest=[]
    for year in (2022,2023,2024):
        for m in range(1,13):
            a,t,parts=read_window(row["tiles"],row["bbox"],year,m)
            if ref is None:ref=(a.shape,t)
            if a.shape!=ref[0] or not np.allclose(ref[1],t,rtol=0,atol=1e-10):raise ValueError("Grid mismatch")
            l,h=coarse(a,t);lo.append(l);hi.append(h)
            manifest.append({"year":year,"month":m,"parts":parts,"sha256":hashlib.sha256(a.tobytes()).hexdigest()})
    lo=np.asarray(lo);hi=np.asarray(hi);an=anchors_from_training(lo[:12])
    result={"selection":row,"status":"ok" if len(an)>=2 else "insufficient_anchors",
            "anchors_n":len(an),"manifest":manifest,"windows":{}}
    if len(an)<2:return result
    for start,T in [(12,12),(24,12),(12,6),(18,6),(24,6),(30,6)]:
        k=f"{2022+start//12}-{start%12+1:02d}_{T}m"
        result["windows"][k]=window(lo[start:start+T],hi[start:start+T],an,ref[1])
        print(f"{row['site']} {k} complete",flush=True)
    return result

def run(args):
    tests()
    if args.shard=="pilot":
        rows=[{"site":s,"tiles":[t],"bbox":b,"pilot":True} for s,(t,b) in SITES.items()]
    else:
        with args.sample.open() as f: rec=[r for r in csv.DictReader(f) if r["first_wave"].lower()=="true"]
        if len(rec)!=54:raise ValueError("Sample mismatch")
        rows=[{"site":r["lake_id"],"tiles":r["tiles"].split(";") if r["tiles"] else [],
               "bbox":[float(r[k]) for k in ("west","south","east","north")],"sample":r,"pilot":False}
              for r in rec[int(args.shard)::18]]
    args.out.mkdir(parents=True,exist_ok=True)
    statuses=[]
    for row in rows:
        try:r=process(row)
        except Exception as e:
            traceback.print_exc();r={"selection":row,"status":"error","reason":str(e),"windows":{}}
        (args.out/f"handoff_{row['site']}.json").write_text(json.dumps(r,indent=2,allow_nan=False)+"\n")
        s=copy.deepcopy({k:v for k,v in r.items() if k!="manifest"})
        for w in s["windows"].values():
            for p in w["shuffle"].values():p.pop("reference_reach_counts",None)
        statuses.append(s);print("HANDOFF_SITE "+json.dumps(s,allow_nan=False),flush=True)
    (args.out/f"status_{args.shard}.json").write_text(json.dumps(statuses,indent=2,allow_nan=False)+"\n")

def summarize(folder):
    rows=[r for p in sorted(folder.glob("**/status_*.json")) for r in json.loads(p.read_text())]
    sample=[r for r in rows if not r["selection"]["pilot"]]
    if len(set(r["selection"]["site"] for r in sample))!=len(sample):raise ValueError("Duplicate sample")
    ok=[r for r in sample if r["status"]=="ok"]
    out={"expected":54,"reported":len(sample),"ok":len(ok),
         "failures":[{"site":r["selection"]["site"],"status":r["status"],"reason":r.get("reason")} for r in sample if r["status"]!="ok"],
         "results":{}}
    for T in (12,6):
        W=[(r["selection"]["site"],w) for r in ok for k,w in r["windows"].items() if k.endswith(f"_{T}m")]
        wins=[w for _,w in W];matches=[w["matched_anchor_vs_cell"] for w in wins if w["matched_anchor_vs_cell"]["n"]]
        d={"windows":len(wins),"windows_anchor_reach":sum(w["anchor_ordered_lower"]>0 for w in wins),
           "windows_cell_reach":sum(w["cell_ordered_lower"]>0 for w in wins),
           "sites_cell_reach":len({s for s,w in W if w["cell_ordered_lower"]>0}),
           "windows_cell_robust_gap":sum(w["cell_pooled_not_ordered_lower"]>0 for w in wins),
           "windows_anchor_robust_gap":sum(w["anchor_pooled_not_ordered_lower"]>0 for w in wins),
           "cell_new_known_pairs":sum(w["cell_new_known_pairs"] for w in wins),
           "cell_new_robust_vs_anchor_upper_pairs":sum(w["cell_new_robust_vs_anchor_upper_pairs"] for w in wins),
           "known_cell_reach_pairs":sum(w["cell_ordered_lower"] for w in wins),
           "known_anchor_reach_pairs":sum(w["anchor_ordered_lower"] for w in wins),
           "matched_windows":len(matches),"matched_pairs":sum(w["n"] for w in matches),
           "matched_pairs_certified_capacity_drop":sum(w["n_certified_capacity_drop"] for w in matches),
           "matched_pairs_certified_capacity_drop_25pct":sum(w["n_certified_capacity_drop_25pct"] for w in matches),
           "matched_pairs_certified_distance_drop":sum(w["n_certified_distance_drop"] for w in matches),
           "shuffle":{}}
        for key in ("anchor_ratio_median","cell_ratio_lower_median","cell_ratio_upper_median",
                    "anchor_capacity_reduction_lower_median","anchor_capacity_reduction_upper_median"):
            d["matched_window_median_"+key]=med([w[key] for w in matches])
        for key in ("cell_known_D_over_U_median","cell_known_vT_over_D_lower_median","cell_known_vT_over_D_upper_median",
                    "cell_completion_vT_over_D_lower_median","cell_completion_vT_over_D_upper_median"):
            d["window_median_"+key]=med([w[key] for w in wins if w[key] is not None])
        for label in ("whole","two_month_blocks"):
            q=[w["shuffle"][label] for w in wins]
            d["shuffle"][label]={"positive_known":sum(x["cell_obs_minus_ref_known"]>EPS for x in q),
              "negative_known":sum(x["cell_obs_minus_ref_known"]< -EPS for x in q),
              "positive_certified":sum(x["cell_obs_minus_ref_lower"]>EPS for x in q),
              "negative_certified":sum(x["cell_obs_minus_ref_upper"]< -EPS for x in q)}
        out["results"][str(T)]=d
    out["pilot"]=[r for r in rows if r["selection"]["pilot"]]
    (folder/"handoff_summary.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print("HANDOFF_SUMMARY "+json.dumps({k:v for k,v in out.items() if k!="pilot"},allow_nan=False),flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--sample",type=Path);p.add_argument("--shard",default="0")
    p.add_argument("--out",type=Path,default=Path("handoff"));p.add_argument("--self-test",action="store_true");p.add_argument("--summarize",action="store_true")
    a=p.parse_args()
    if a.self_test:tests()
    elif a.summarize:summarize(a.out)
    else:run(a)
