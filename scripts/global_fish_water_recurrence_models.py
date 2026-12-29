"""Paired pixel recurrence, occurrence and macroecological contrasts. Outcomes opened only after raster tally."""
import json
from pathlib import Path
import numpy as np,pandas as pd,statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
o=Path("water_recurrence");o.mkdir(exist_ok=True)
m=pd.read_csv("gsw_all_manifest/basin_tile_manifest.csv")
a=pd.read_csv("water_transitions/transition_integrated_panel.csv")
assert len(a)==3103 and a.basin.is_unique
m=m[m.basin.isin(a.basin)].copy()
files=list(Path("shards").glob("**/parts.csv"));assert files
p=pd.concat([pd.read_csv(f) for f in files],ignore_index=True)
assert not p.duplicated(["basin","key"]).any()
assert set(zip(p.basin,p.key))<=set(zip(m.basin,m.key))
p=m.merge(p,on=["basin","region","key"],how="left",validate="one_to_one");p["status"]=p.status.fillna("MISSING_PART")
p.to_csv(o/"tile_parts.csv",index=False)
rows=[]
metrics=["total_area","occ_water","rec_water","paired_water","occ_sum","rec_sum","low_occ_high_rec","low_occ_low_rec","occ_total_sum","oc_invalid","rec_invalid"]
for basin,g in p.groupby("basin"):
    r={"basin":basin,"rec_parts":len(g),"rec_complete_parts":int(g.status.eq("OK").sum())}
    if not g.status.eq("OK").all():r["status"]="INCOMPLETE"
    else:
        ar=float(g.basin_area_km2.iloc[0])
        v=g[metrics].sum().astype(float).to_dict();r.update(v)
        total=v["total_area"];pair=v["paired_water"];ow=v["occ_water"];rw=v["rec_water"]
        assert pair<=min(ow,rw)+1e-7 and v["low_occ_high_rec"]+v["low_occ_low_rec"]<=pair+1e-7
        r.update(rec_closure=total/ar,occ_support=pair/max(ow,1e-12),rec_support=pair/max(rw,1e-12))
        r["status"]="QUALIFIED" if .97<=total/ar<=1.03 and pair>0 and min(r["occ_support"],r["rec_support"])>=.95 else "INSUFFICIENT"
    rows.append(r)
s=pd.DataFrame(rows);s.to_csv(o/"basin_recurrence_areas.csv",index=False)
x=a.merge(s[s.status.eq("QUALIFIED")].drop(columns="status"),on="basin",validate="one_to_one")
# Match the same pixel population for both predictors; confirm occurrence re-census.
x["occ_replay_rel_error"]=abs(x.occ_water-x.detected_water_km2)/x.detected_water_km2
x["occ_mean_replay_error"]=abs(x.occ_total_sum/x.occ_water-(1-x.occurrence_instability))
x["replay_ok"]=(x.occ_replay_rel_error<.001)&(x.occ_mean_replay_error<.001)
x[["basin","occ_replay_rel_error","occ_mean_replay_error","replay_ok"]].to_csv(o/"occurrence_replay_audit.csv",index=False)
replay_failed=int((~x.replay_ok).sum())
x=x[x.replay_ok].copy()
assert len(x)>0,"No paired basins passed occurrence replay"
x["paired_occ_instability"]=1-x.occ_sum/x.paired_water
x["recurrence_instability"]=1-x.rec_sum/x.paired_water
x["paired_log_extent"]=np.log(x.paired_water/x.area_km2)
x["low_occ_fraction"]=(x.low_occ_high_rec+x.low_occ_low_rec)/x.paired_water
x["low_occ_low_rec_fraction"]=x.low_occ_low_rec/x.paired_water
ctrl=["log_area","abs_lat","bio1","bio4","bio12","bio15","paired_log_extent"]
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

y="log_native_species";terms=["paired_occ_instability","recurrence_instability"]
new=x[~x.prior_gauge_frame].copy()
common=complete(new,y,terms+ctrl+["low_occ_fraction","low_occ_low_rec_fraction","ephemeral","seasonal","loss_like","gain_like","log_transition_extent"])
common=common[common.groupby("block_region").block_region.transform("size").ge(3)].copy()
result={"joint_local":model(common,y,terms,ctrl,"block_region"),"occ_only_local":model(common,y,terms[:1],ctrl,"block_region"),"rec_only_local":model(common,y,terms[1:],ctrl,"block_region"),"matched_region":model(common,y,terms,ctrl),"conditional_threshold_local":model(common,y,["low_occ_fraction","low_occ_low_rec_fraction"],ctrl,"block_region"),"joint_transition_local":model(common,y,terms+["ephemeral","seasonal","loss_like","gain_like"],ctrl+["log_transition_extent"],"block_region"),"regional":{str(k):model(g,y,terms,ctrl) for k,g in new.groupby("region")}}
r=result["joint_local"]
if r["status"]=="FIT":
    for k,pv in zip(terms,multipletests([r["terms"][k]["p"] for k in terms],method="holm")[1]):r["terms"][k]["holm_p"]=float(pv)
summary={"scope":"Post-result explanatory analysis; paired positive occurrence and recurrence pixels; recurrence is return frequency WITHIN each pixel's detected water period and observed water seasons, not annual persistence over whole archive or duration. Both predictors standardized and jointly fitted, 10-degree geographic block-by-region fixed effects, block-cluster SE. Threshold diagnostic contrasts lower vs higher recurrence within low occurrence (occurrence <50%, recurrence <90% vs >=90%) holding low occurrence fraction fixed. Same-source, not independent validation or causal estimate.","source_guide":"https://storage.googleapis.com/water-world/downloads_ancillary/DataUsersGuidev2024_v.5.pdf","expected_basins":len(a),"qualified":len(x),"replay_failed":replay_failed,"new_qualified":len(new),"parts":p.status.value_counts().astype(int).to_dict(),"basin_status":s.status.value_counts().astype(int).to_dict(),"occ_replay_max_relative_area_error":float(x.occ_replay_rel_error.max()),"occ_replay_max_mean_error":float(x.occ_mean_replay_error.max()),"predictor_corr":float(common[terms].corr().iloc[0,1]) if len(common)>1 and np.isfinite(common[terms].corr().iloc[0,1]) else None,"models":result}
(o/"summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False)+"\n")
x.to_csv(o/"recurrence_integrated_panel.csv",index=False)
print("WATER_RECURRENCE_MACRO "+json.dumps(summary,allow_nan=False),flush=True)
