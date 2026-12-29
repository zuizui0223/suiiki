"""Response-blind HDBSCAN of observed GSW water regimes, then richness contrasts and landscape export."""
import json
from pathlib import Path
import numpy as np,pandas as pd,statsmodels.api as sm
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components
from sklearn.cluster import HDBSCAN
from sklearn.preprocessing import RobustScaler
from sklearn.metrics import adjusted_rand_score
o=Path("water_hdbscan");o.mkdir(exist_ok=True);d=o/"landscapes";d.mkdir(exist_ok=True)
a=pd.read_csv("water_refuge/refuge_integrated_panel.csv")
t=pd.read_csv("water_transitions/transition_integrated_panel.csv",usecols=["basin","ephemeral"])
assert len(a)==2951 and len(t)==3103 and a.basin.is_unique and t.basin.is_unique
a=a.merge(t,on="basin",validate="one_to_one")
features=["occurrence_instability","recurrence_instability","ephemeral","mean_log_distance"]
x=a.dropna(subset=features).copy().sort_values("basin").reset_index(drop=True)
x=x[np.isfinite(x[features]).all(axis=1)].reset_index(drop=True)
sc=RobustScaler().fit(x[features]);Z=sc.transform(x[features]);assert len(x)>100
def fit(z):return HDBSCAN(min_cluster_size=50,min_samples=15,cluster_selection_method="eom",allow_single_cluster=False).fit_predict(z)
labels=fit(Z);x["cluster"]=labels
rng=np.random.default_rng(20261229);stability=[]
for i in range(20):
    idx=np.sort(rng.choice(len(x),int(.8*len(x)),replace=False))
    zz=RobustScaler().fit_transform(x.iloc[idx][features]);lab=fit(zz)
    mask=(labels[idx]>=0)&(lab>=0)
    stability.append({"ari_all":float(adjusted_rand_score(labels[idx],lab)),"ari_nonnoise":float(adjusted_rand_score(labels[idx][mask],lab[mask])) if mask.sum()>=2 else None,"both_nonnoise":float(mask.mean())})
counts=x.cluster.value_counts().astype(int).to_dict()
profiles=x.groupby("cluster")[features+["log_water_fraction","dynamic_share"]].median().reset_index().to_dict("records")
# Select geometry without reading richness outcome; 2 eligible basins per top four nonnoise clusters.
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
def window(u,h,l):
    # Deterministic maximum dynamic-area anchors, at most 20; 32x32 cells around each.
    anchors=np.argsort(-l,kind="stable")[:20]
    for i in anchors:
        xx=u%36000;yy=u//36000;dx=(xx-xx[i]+18000)%36000-18000
        mask=(dx>=-16)&(dx<16)&(yy>=yy[i]-16)&(yy<yy[i]+16)
        v=u[mask];hi=h[mask];lo=l[mask]
        if len(v)<40:continue
        mp={int(k):j for j,k in enumerate(v)};aa=[];bb=[]
        for j,k in enumerate(v):
            k=int(k);q=k%36000
            for nbr in [k+36000,k-q+(q+1)%36000]:
                if nbr in mp:aa.append(j);bb.append(mp[nbr])
        graph=csr_matrix((np.ones(len(aa)),(np.asarray(aa,int),np.asarray(bb,int))),shape=(len(v),len(v)))
        nc,lab=connected_components(graph,directed=False)
        for c in np.argsort(-np.bincount(lab),kind="stable"):
            ix=lab==c
            if ix.sum()>=40 and (hi[ix]>0).sum()>=10 and (hi[ix]==0).sum()>=10:
                return v[ix],hi[ix],lo[ix]
    return None
selected=[];attempts=[]
for cl,n in sorted(((k,v) for k,v in counts.items() if k>=0),key=lambda q:(-q[1],q[0]))[:4]:
    ii=np.flatnonzero(labels==cl);center=np.median(Z[ii],axis=0)
    ordered=ii[np.argsort(np.linalg.norm(Z[ii]-center,axis=1),kind="stable")]
    done=0
    for j in ordered[:30]:
        basin=x.loc[j,"basin"];w=window(*cells(basin));attempts.append({"basin":basin,"cluster":int(cl),"eligible":w is not None})
        if w is None:continue
        u,h,l=w;fname=f"landscape_{cl}_{done}.npz";np.savez_compressed(d/fname,ids=u,stable=h,dynamic=l)
        selected.append({"basin":basin,"cluster":int(cl),"file":fname,"cells":len(u),"stable_cells":int((h>0).sum()),"dynamic_only_cells":int((h==0).sum()),"stable_km2":float(h.sum()),"dynamic_km2":float(l.sum())})
        done+=1
        if done==2:break
(d/"manifest.json").write_text(json.dumps({"scope":"Observed GSW 0.01-degree cell geometry, 4-neighbor ever-water adjacency, not observed hydrological connectivity. Selection based on environment only, not fish richness.","landscapes":selected,"attempts":attempts},indent=2)+"\n")
# Outcome comparison on same new-basin complete sample, no cluster selection by outcome.
y="log_native_species";ctrl=["log_area","abs_lat","bio1","bio4","bio12","bio15","log_water_fraction"]
z=x[~x.prior_gauge_frame].dropna(subset=ctrl+[y,"block","block_region"]).copy()
z=z[np.isfinite(z[ctrl+[y]]).all(axis=1)]
z=z[z.groupby("block_region").block_region.transform("size").ge(3)].copy()
result={"n":len(z),"blocks":int(z.block.nunique()),"status":"INSUFFICIENT","cluster_counts":z.cluster.value_counts().astype(int).to_dict()}
if len(z)>100 and z.cluster.nunique()>=2 and z.block.nunique()>=10:
    ref=int(z.cluster.value_counts().index[0]);labs=sorted(set(z.cluster)-{ref})
    # All labels retained including noise, no a posteriori merging.
    C=pd.DataFrame({f"cluster_{k}":z.cluster.eq(k).astype(float) for k in labs},index=z.index)
    B=sm.add_constant(pd.concat([(z[ctrl]-z[ctrl].mean())/z[ctrl].std(ddof=0),pd.get_dummies(z.block_region,drop_first=True,dtype=float)],axis=1),has_constant="add")
    D=pd.concat([B,C],axis=1);yy=(z[y]-z[y].mean())/z[y].std(ddof=0)
    if np.linalg.matrix_rank(D.to_numpy())==D.shape[1] and len(D)>=5*D.shape[1]:
        m=sm.OLS(yy,D).fit(cov_type="cluster",cov_kwds={"groups":z.block},use_t=True)
        R=np.zeros((len(labs),D.shape[1]));R[:,-len(labs):]=np.eye(len(labs))
        result.update(status="FIT",reference=ref,delta_r2=float(m.rsquared-sm.OLS(yy,B).fit().rsquared),joint_p=float(m.f_test(R).pvalue),terms={k:{"beta":float(m.params[k]),"ci95":[float(v) for v in m.conf_int().loc[k]],"p":float(m.pvalues[k])} for k in C})
summary={"scope":"Unsupervised water-regime HDBSCAN; 4 prespecified environment inputs robust-scaled, noise retained. No fish outcome in clustering or landscape selection; clusters descriptive, not causal. No river-network data (official endpoint 403). Repeated 80% subsamples test label stability via ARI. Richness contrast exploratory conditional on area/climate/water extent/block-region.","features":features,"n":len(x),"counts":counts,"profiles":profiles,"stability":stability,"richness":result,"selected_landscapes":selected,"selection_attempts":len(attempts)}
x[["basin","region","cluster"]+features].to_csv(o/"basin_clusters.csv",index=False)
(o/"summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False)+"\n")
print("WATER_HDBSCAN "+json.dumps(summary,allow_nan=False),flush=True)
