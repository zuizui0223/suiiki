"""Continuous environment-gradient analysis after response-blind HDBSCAN returned all noise.
Do not retune cluster parameters or treat median strata as natural groups.
"""
import json
from pathlib import Path
import numpy as np,pandas as pd,statsmodels.api as sm
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree
from statsmodels.stats.multitest import multipletests
from sklearn.preprocessing import RobustScaler
o=Path("water_gradient");o.mkdir(exist_ok=True);d=o/"landscapes";d.mkdir(exist_ok=True)
a=pd.read_csv("water_refuge/refuge_integrated_panel.csv")
t=pd.read_csv("water_transitions/transition_integrated_panel.csv",usecols=["basin","ephemeral"])
assert len(a)==2951 and len(t)==3103
a=a.merge(t,on="basin",validate="one_to_one")
features=["occurrence_instability","recurrence_instability","ephemeral","mean_log_distance"]
x=a.dropna(subset=features).copy().sort_values("basin").reset_index(drop=True)
x=x[np.isfinite(x[features]).all(axis=1)].reset_index(drop=True);assert len(x)==2796
# Two continuous axes; median split is solely an outcome-blind sampling design.
axes=["recurrence_instability","mean_log_distance"]
med=x[axes].median();x["stratum"]=2*(x[axes[0]]>=med.iloc[0]).astype(int)+(x[axes[1]]>=med.iloc[1]).astype(int)
Z=RobustScaler().fit_transform(x[axes])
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
selected=[];attempts=[]
for st in range(4):
    ii=np.flatnonzero(x.stratum.to_numpy()==st);assert len(ii)>0
    center=np.median(Z[ii],axis=0);ordered=ii[np.argsort(np.linalg.norm(Z[ii]-center,axis=1),kind="stable")]
    done=0;seen=set()
    # Try different biogeographic regions first; fallback to same-region only if needed.
    for distinct in [True,False]:
        for j in ordered[:80]:
            basin=x.loc[j,"basin"];region=x.loc[j,"region"]
            if basin in seen or (distinct and any(v["region"]==region and v["cluster"]==st for v in selected)):continue
            seen.add(basin);w=window(*cells(basin));attempts.append({"basin":basin,"stratum":st,"eligible":w is not None})
            if w is None:continue
            u,h,l,metrics=w;fname=f"landscape_{st}_{done}.npz";np.savez_compressed(d/fname,ids=u,stable=h,dynamic=l)
            selected.append({"basin":basin,"region":region,"cluster":st,"file":fname,"cells":len(u),"stable_cells":int((h>0).sum()),"dynamic_only_cells":int((h==0).sum()),"stable_km2":float(h.sum()),"dynamic_km2":float(l.sum()),**{k:float(x.loc[j,k]) for k in axes},**metrics})
            done+=1
            if done==2:break
        if done==2:break
(d/"manifest.json").write_text(json.dumps({"scope":"Four median gradient strata used for sampling, NOT clusters. Actual GSW aggregate geometry; all 4-neighbor components inside fixed 32x32 cell window retained; graph not observed hydrological connection.","landscapes":selected,"attempts":attempts},indent=2,allow_nan=False)+"\n")
def complete(x,y,cols):
    x=x.dropna(subset=cols+[y,"region","block","block_region"]).copy()
    return x[np.isfinite(x[cols+[y]]).all(axis=1)]
def model(x,y,predictors,controls,group="region"):
    cols=predictors+controls;x=complete(x,y,cols)
    if group=="block_region":x=x[x.groupby(group)[group].transform("size").ge(3)].copy()
    r={"n":len(x),"blocks":int(x.block.nunique()),"regions":x.region.value_counts().astype(int).to_dict(),"fixed_groups":int(x[group].nunique())}
    if len(x)<60 or x.block.nunique()<10:return {**r,"status":"INSUFFICIENT_SUPPORT"}
    sig=x[cols].std(ddof=0);act=[k for k in cols if sig[k]>1e-12]
    if any(k not in act for k in predictors) or x[y].std(ddof=0)<=1e-12:return {**r,"status":"CONSTANT"}
    X=sm.add_constant(pd.concat([(x[act]-x[act].mean())/sig[act],pd.get_dummies(x[group],drop_first=True,dtype=float)],axis=1),has_constant="add")
    yy=(x[y]-x[y].mean())/x[y].std(ddof=0)
    if len(x)<5*X.shape[1] or np.linalg.matrix_rank(X.to_numpy())<X.shape[1]:return {**r,"status":"INSUFFICIENT_OR_COLLINEAR_DESIGN","parameters":X.shape[1]}
    fit=sm.OLS(yy,X).fit(cov_type="cluster",cov_kwds={"groups":x.block,"use_correction":True,"df_correction":True},use_t=True)
    out={}
    for k in predictors:
        ci=fit.conf_int().loc[k];base=sm.OLS(yy,X.drop(columns=k)).fit()
        out[k]={"beta":float(fit.params[k]),"ci95":[float(ci.iloc[0]),float(ci.iloc[1])],"p":float(fit.pvalues[k]),"delta_r2":float(fit.rsquared-base.rsquared)}
    return {**r,"status":"FIT","parameters":X.shape[1],"terms":out,"r2":float(fit.rsquared)}

y="log_native_species"
ctrl=["log_area","abs_lat","bio1","bio4","bio12","bio15","log_water_fraction","occurrence_instability","dynamic_share","recurrence_instability","mean_log_distance"]
new=x[~x.prior_gauge_frame].copy();z=complete(new,y,ctrl)
z=z[z.groupby("block_region").block_region.transform("size").ge(3)].copy()
for k in ["recurrence_instability","mean_log_distance","dynamic_share"]:
    z["z_"+k]=(z[k]-z[k].mean())/z[k].std(ddof=0)
z["recurrence_x_distance"]=z.z_recurrence_instability*z.z_mean_log_distance
z["dynamic_x_distance"]=z.z_dynamic_share*z.z_mean_log_distance
terms=["recurrence_x_distance","dynamic_x_distance"]
result={"joint_interactions":model(z,y,terms,ctrl,"block_region"),"recurrence_interaction":model(z,y,terms[:1],ctrl,"block_region"),"dynamic_interaction":model(z,y,terms[1:],ctrl,"block_region")}
r=result["joint_interactions"]
if r["status"]=="FIT":
    for k,pv in zip(terms,multipletests([r["terms"][k]["p"] for k in terms],method="holm")[1]):r["terms"][k]["holm_p"]=float(pv)
summary={"scope":"HDBSCAN returned all noise; no retuning. Landscape sampling median strata of recurrence instability and refuge distance, not natural groups. Continuous interaction model on same new-basin cohort; both interactions jointly fitted with Holm adjustment, post-result exploratory; no causal claim.","n":len(x),"medians":med.to_dict(),"stratum_counts":x.stratum.value_counts().astype(int).to_dict(),"selected_landscapes":selected,"selection_attempts":len(attempts),"models":result}
x[["basin","region","stratum"]+features].to_csv(o/"basin_gradient.csv",index=False)
(o/"summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False)+"\n")
print("WATER_GRADIENT "+json.dumps(summary,allow_nan=False),flush=True)
