"""Outcome-blind full-basin satellite adjacency census and fixed local landscape export.
All 2,951 prior qualified basins, no HDBSCAN eligibility gate.
"""
import json
from pathlib import Path
import numpy as np,pandas as pd
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components
o=Path("water_global");o.mkdir(exist_ok=True);d=o/"landscapes";d.mkdir(exist_ok=True)
a=pd.read_csv("water_refuge/refuge_integrated_panel.csv")
assert len(a)==2951 and a.basin.is_unique
p=pd.concat([pd.read_csv(f) for f in Path("water_shards").glob("**/parts.csv")],ignore_index=True)
assert len(p)==3980 and p.status.eq("OK").all() and not p.duplicated(["basin","key"]).any()
fs=list(Path("water_shards").glob("**/cells/*.npz"));lookup={f.name:f for f in fs};assert len(lookup)==len(fs)==len(p)
parts={k:g for k,g in p.groupby("basin")}
def cells(basin):
    ids=[];hi=[];lo=[]
    for v in parts[basin].itertuples():
        with np.load(lookup[v.cell_file],allow_pickle=False) as f:ids.append(f["ids"]);hi.append(f["stable"]);lo.append(f["dynamic"])
    ids=np.concatenate(ids);u,ix=np.unique(ids,return_inverse=True)
    return u,np.bincount(ix,weights=np.concatenate(hi)),np.bincount(ix,weights=np.concatenate(lo))


def components(u):
    n=len(u);x=u%36000;rows=[];cols=[]
    for target in [u+36000,u-x+(x+1)%36000]:
        j=np.searchsorted(u,target);j=np.minimum(j,n-1);ok=u[j]==target
        rows.append(np.flatnonzero(ok));cols.append(j[ok])
    ii=np.concatenate(rows);jj=np.concatenate(cols)
    graph=csr_matrix((np.ones(len(ii),dtype=np.uint8),(ii,jj)),shape=(n,n))
    nc,lab=connected_components(graph,directed=False)
    return nc,lab,len(ii)
def window(u,h,l):
    anchors=np.argsort(-l,kind="stable")[:20]
    for i in anchors:
        xx=u%36000;yy=u//36000;dx=(xx-xx[i]+18000)%36000-18000
        mask=(dx>=-16)&(dx<16)&(yy>=yy[i]-16)&(yy<yy[i]+16)
        v=u[mask];hi=h[mask];lo=l[mask]
        if len(v)<40 or (hi>0).sum()<10 or (hi==0).sum()<10:continue
        mp={int(k):j for j,k in enumerate(v)};aa=[];bb=[]
        for j,k in enumerate(v):
            k=int(k);q=k%36000
            for nbr in [k+36000,k-q+(q+1)%36000]:
                if nbr in mp:aa.append(j);bb.append(mp[nbr])
        graph=csr_matrix((np.ones(len(aa)),(np.asarray(aa,int),np.asarray(bb,int))),shape=(len(v),len(v)))
        nc,lab=connected_components(graph,directed=False)
        accessible=np.isin(lab,np.unique(lab[hi>0]))
        # Keep all components: do not discard fragmented or refuge-free patches.
        metrics={"components":int(nc),"dynamic_only_refuge_free_fraction":float(lo[(hi==0)&~accessible].sum()/lo[hi==0].sum())}
        return v,hi,lo,metrics
    return None

rows=[];selected=[]
for i,v in enumerate(a.sort_values("basin").itertuples()):
    u,h,l=cells(v.basin);assert len(u)>0 and h.sum()>0 and l.sum()>0
    nc,lab,edges=components(u)
    accessible=np.isin(lab,np.unique(lab[h>0]))
    r={"basin":v.basin,"wet_cells":len(u),"components":int(nc),"edges":int(edges),"refuge_free_dynamic_fraction":float(l[~accessible].sum()/l.sum()),"largest_component_water_share":float(np.bincount(lab,weights=h+l).max()/(h+l).sum())}
    w=window(u,h,l)
    r["window_eligible"]=w is not None;rows.append(r)
    if w is not None:
        ids,hi,lo,metrics=w;name=f"basin_{i}.npz";np.savez_compressed(d/name,ids=ids,stable=hi,dynamic=lo)
        selected.append({"basin":v.basin,"region":v.region,"file":name,"cells":len(ids),"stable_cells":int((hi>0).sum()),**metrics})
    if (i+1)%100==0:print("GLOBAL_GRAPH_PROGRESS "+json.dumps({"basins":i+1,"eligible_windows":len(selected)}),flush=True)
pd.DataFrame(rows).to_csv(o/"basin_graph_metrics.csv",index=False)
(d/"manifest.json").write_text(json.dumps({"scope":"All qualified basins, first eligible fixed window from 20 highest dynamic-area anchors; graph is four-neighbor ever-water satellite adjacency; not hydrological flow. Ineligible windows retained in basin census.","landscapes":selected},indent=2,allow_nan=False)+"\n")
print("GLOBAL_GRAPH_PREP "+json.dumps({"basins":len(rows),"eligible_windows":len(selected),"region_windows":pd.DataFrame(selected).region.value_counts().astype(int).to_dict() if selected else {}},allow_nan=False),flush=True)
