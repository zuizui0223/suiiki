"""Follow up the continuous occurrence-richness association with local contrasts and range composition.
New basins are outside the original gauge-qualified frame, not necessarily unmonitored.
Observational, post-result exploratory mechanism test.
"""
import json
from pathlib import Path
import numpy as np,pandas as pd,statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
o=Path("water_range_results");o.mkdir(exist_ok=True)
a=pd.read_csv("macro_water_all_models/all_basin_analysis_panel.csv")
p=pd.read_csv("fish_panel/native_basin_species_traits.csv",low_memory=False,usecols=["basin","sp"])
assert len(a)==3103 and a.basin.is_unique
assert not p.duplicated(["basin","sp"]).any() and p.sp.notna().all()
# Occupancy count over the full native species-basin source, not just satellite-qualified basins.
p["range_basins"]=p.groupby("sp").basin.transform("nunique")
p["log_range"]=np.log(p.range_basins)
p["narrow"]=p.range_basins.le(5).astype(float)
p["inverse_range"]=1/p.range_basins
v=p.groupby("basin").agg(db_native_count=("sp","size"),mean_log_range=("log_range","mean"),narrow_fraction=("narrow","mean"),mean_inverse_range=("inverse_range","mean")).reset_index()
a=a.merge(v,on="basin",validate="one_to_one")
assert len(a)==3103 and a.db_native_count.eq(a.native_species).all()
# Algebraic decomposition of occurrence-weighted water area into detected extent and mean frequency.
a["mean_occurrence"]=1-a.occurrence_instability
assert a.mean_occurrence.gt(0).all() and a.mean_occurrence.le(1+1e-10).all()
a["log_mean_occurrence"]=np.log(a.mean_occurrence)
a["log_effective_water_fraction"]=np.log(a.occurrence_weighted_km2/a.area_km2)
assert np.allclose(a.log_effective_water_fraction,a.log_water_fraction+a.log_mean_occurrence,atol=1e-8)
a["block_region"]=a.region.astype(str)+":"+a.block.astype(str)
ctrl=["log_area","abs_lat","bio1","bio4","bio12","bio15"]
terms=["log_water_fraction","occurrence_instability"]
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
new=a[~a.prior_gauge_frame].copy();assert len(new)==2772
# Primary local contrast: richness and average species range size. The latter controls
# total richness, to describe composition conditional on number of recorded species.
specs={"log_native_species":ctrl,"mean_log_range":ctrl+["log_native_species"],"narrow_fraction":ctrl+["log_native_species"],"mean_inverse_range":ctrl+["log_native_species"]}
result={}
for outcome,controls in specs.items():
    z=complete(new,outcome,terms+controls)
    z=z[z.groupby("block_region").block_region.transform("size").ge(3)].copy()
    result[outcome]={"local":model(z,outcome,terms,controls,"block_region"),"matched_region":model(z,outcome,terms,controls),"full_region":model(new,outcome,terms,controls),"log_frequency_local":model(z,outcome,["log_water_fraction","log_mean_occurrence"],controls,"block_region")}
    result[outcome]["by_region"]={str(k):model(g,outcome,terms,controls) for k,g in new.groupby("region")}
tests=[(y,"occurrence_instability") for y in ["log_native_species","mean_log_range"]]
ps=[result[y]["local"].get("terms",{}).get(k,{}).get("p",1.) for y,k in tests]
for (y,k),pval in zip(tests,multipletests(ps,method="holm")[1]):
    if result[y]["local"]["status"]=="FIT":result[y]["local"]["terms"][k]["holm_p"]=float(pval)
summary={"scope":"Post-result follow-up. New geographically held-out basins; 10-degree block-by-region fixed effects and SE clustered by geographic block. Require >=3 basins per block-region and compare identical local cohort with region-only model. Mean species global basin occupancy reflects database range representation, not measured dispersal or endemic status; conditional on richness for composition. Low occurrence and average occurrence are not direct drying-duration or annual loss. Narrow species <=5 source basins, secondary only. Holm for two primary local instability tests.","species_ids":int(p.sp.nunique()),"source_species_basin_pairs":len(p),"source_basins":int(p.basin.nunique()),"new_basins":len(new),"results":result}
(o/"summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False)+"\n")
a.to_csv(o/"range_composition_panel.csv",index=False)
print("WATER_RANGE_MACRO "+json.dumps(summary,allow_nan=False),flush=True)
