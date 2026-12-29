"""Within-basin high-occurrence water proximity: native pixel area on 0.01-degree cells, spherical nearest-neighbor across tiles."""
import json
from pathlib import Path
import numpy as np,pandas as pd,statsmodels.api as sm
from scipy.spatial import cKDTree
o=Path("water_refuge");o.mkdir(exist_ok=True)
a=pd.read_csv("water_range_results/range_composition_panel.csv")
rec=pd.read_csv("water_recurrence/recurrence_integrated_panel.csv",usecols=["basin","recurrence_instability"])
assert len(a)==3103 and a.basin.is_unique and rec.basin.is_unique
m=pd.read_csv("gsw_all_manifest/basin_tile_manifest.csv");m=m[m.basin.isin(a.basin)].copy()
files=list(Path("shards").glob("**/parts.csv"));assert files
p=pd.concat([pd.read_csv(f) for f in files],ignore_index=True)
assert not p.duplicated(["basin","key"]).any()
assert set(zip(p.basin,p.key))<=set(zip(m.basin,m.key))
p=m.merge(p,on=["basin","region","key"],how="left",validate="one_to_one");p["status"]=p.status.fillna("MISSING_PART")
p.to_csv(o/"tile_parts.csv",index=False)
cellfiles=list(Path("shards").glob("**/cells/*.npz"))
lookup={f.name:f for f in cellfiles};assert len(lookup)==len(cellfiles)
def sphere(ids):
    lon=np.deg2rad((ids%36000+.5)/100-180);lat=np.deg2rad((ids//36000+.5)/100-90)
    return np.column_stack((np.cos(lat)*np.cos(lon),np.cos(lat)*np.sin(lon),np.sin(lat)))
def proximity(z,hi,lo,minimum=0):
    h=(hi>0)&(hi>=minimum);l=lo>0
    if not h.any() or not l.any():return {}
    chord=cKDTree(z[h]).query(z[l],k=1,workers=1)[0]
    km=2*6371.00718*np.arcsin(np.clip(chord/2,0,1))
    w=lo[l]/lo[l].sum()
    return {"mean_log_distance":float(w@np.log1p(km)),"mean_distance":float(w@km),"far5":float(w[km>5].sum()),"far10":float(w[km>10].sum()),"far10_certain":float(w[km>11.6].sum()),"far10_possible":float(w[km>8.4].sum())}
rows=[]
for basin,g in p.groupby("basin"):
    r={"basin":basin,"n_parts":len(g),"n_complete":int(g.status.eq("OK").sum())}
    if not g.status.eq("OK").all():r["status"]="INCOMPLETE"
    else:
        for k in ["total_area","detected","stable","dynamic","occ_sum","invalid"]:r[k]=float(g[k].sum())
        r["closure"]=r["total_area"]/float(g.basin_area_km2.iloc[0])
        if not (.97<=r["closure"]<=1.03 and r["detected"]>0 and r["invalid"]/r["total_area"]<=.05):r["status"]="INSUFFICIENT"
        else:
            ids=[];hi=[];lo=[]
            for v in g.itertuples():
                with np.load(lookup[v.cell_file],allow_pickle=False) as q:
                    ids.append(q["ids"]);hi.append(q["stable"]);lo.append(q["dynamic"])
            ids=np.concatenate(ids);hi=np.concatenate(hi);lo=np.concatenate(lo)
            u,ix=np.unique(ids,return_inverse=True);hi=np.bincount(ix,weights=hi,minlength=len(u));lo=np.bincount(ix,weights=lo,minlength=len(u))
            assert np.isclose(hi.sum(),r["stable"],rtol=1e-7,atol=1e-8) and np.isclose(lo.sum(),r["dynamic"],rtol=1e-7,atol=1e-8)
            r["wet_cells"]=len(u);r["stable_cells"]=int((hi>0).sum());r["dynamic_cells"]=int((lo>0).sum())
            z=sphere(u);metrics=proximity(z,hi,lo)
            if metrics:
                r.update(metrics);r["status"]="QUALIFIED"
                r.update({k+"_min01":v for k,v in proximity(z,hi,lo,.01).items()})
            else:r["status"]="ONE_WATER_TYPE"
    rows.append(r)
s=pd.DataFrame(rows);s.to_csv(o/"basin_refuge_proximity.csv",index=False)
x=a.merge(s[s.status.eq("QUALIFIED")].drop(columns="status"),on="basin",validate="one_to_one").merge(rec,on="basin",how="left",validate="one_to_one")
x["replay_area_error"]=abs(x.detected-x.detected_water_km2)/x.detected_water_km2
x["replay_occ_error"]=abs(x.occ_sum/x.detected-(1-x.occurrence_instability))
x["replay_ok"]=(x.replay_area_error<.001)&(x.replay_occ_error<.001)
x[["basin","replay_area_error","replay_occ_error","replay_ok"]].to_csv(o/"occurrence_replay_audit.csv",index=False)
replay_failed=int((~x.replay_ok).sum());x=x[x.replay_ok].copy()
x["dynamic_share"]=x.dynamic/x.detected
x["isolated_share10"]=x.far10*x.dynamic_share
x["isolated_share5"]=x.far5*x.dynamic_share
ctrl=["log_area","abs_lat","bio1","bio4","bio12","bio15","log_water_fraction","occurrence_instability","dynamic_share"]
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

y="log_native_species";new=x[~x.prior_gauge_frame].copy()
common=complete(new,y,["mean_log_distance"]+ctrl)
common=common[common.groupby("block_region").block_region.transform("size").ge(3)].copy()
# Single primary contrast; secondary spatial thresholds and recurrence-controlled subset explicitly exploratory.
z=complete(common,y,["mean_log_distance","recurrence_instability"]+ctrl)
z=z[z.groupby("block_region").block_region.transform("size").ge(3)].copy()
for k in ["mean_log_distance","dynamic_share"]:
    common["z_"+k]=(common[k]-common[k].mean())/common[k].std(ddof=0)
common["distance_dynamic_interaction"]=common.z_mean_log_distance*common.z_dynamic_share
result={"primary_local":model(common,y,["mean_log_distance"],ctrl,"block_region"),"matched_region":model(common,y,["mean_log_distance"],ctrl),"far10_local":model(common,y,["isolated_share10"],ctrl,"block_region"),"far5_local":model(common,y,["isolated_share5"],ctrl,"block_region"),"min_area_local":model(common,y,["mean_log_distance_min01"],ctrl,"block_region"),"recurrence_controlled_local":model(z,y,["mean_log_distance"],ctrl+["recurrence_instability"],"block_region"),"recurrence_matched_local":model(z,y,["mean_log_distance"],ctrl,"block_region"),"interaction_local":model(common,y,["mean_log_distance","distance_dynamic_interaction"],ctrl,"block_region"),"regional":{str(k):model(g,y,["mean_log_distance"],ctrl) for k,g in new.groupby("region")}}
summary={"scope":"Exploratory spatial-configurational contrast, GSW occurrence 1984–2024. High-occurrence (>=90%) and dynamic (1–89%) classes are proxies, not observed perennity or migration routes. Area-weighted log(1+km) distance from dynamic water cells to nearest cell containing high-occurrence water, spherical centroid metric on global 0.01-degree grid and same basin; tiles joined before distance queries. Controls both water extent and dynamic share, mean occurrence, climate, and block-region fixed effects. Primary distance contrast; thresholds, minimum high-occurrence area of 0.01 km2, recurrence-controlled subset and interaction secondary. Not hydrological connectivity, causal or independent satellite replication.","expected_basins":len(a),"qualified":len(x),"new_qualified":len(new),"replay_failed":replay_failed,"parts":p.status.value_counts().astype(int).to_dict(),"basin_status":s.status.value_counts().astype(int).to_dict(),"distance_quantiles_km":{str(k):float(v) for k,v in x.mean_distance.quantile([0,.25,.5,.75,1]).items()},"models":result}
(o/"summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False)+"\n")
x.to_csv(o/"refuge_integrated_panel.csv",index=False)
print("WATER_REFUGE_MACRO "+json.dumps(summary,allow_nan=False),flush=True)
