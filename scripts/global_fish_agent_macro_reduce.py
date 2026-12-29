"""Aggregate full-basin structural metrics and per-window aquatic agent interventions."""
import json
from pathlib import Path
import numpy as np,pandas as pd,statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
o=Path("water_global_results");o.mkdir(exist_ok=True)
a=pd.read_csv("water_refuge/refuge_integrated_panel.csv")
g=pd.read_csv("water_global/basin_graph_metrics.csv")
assert len(a)==len(g)==2951 and a.basin.is_unique and g.basin.is_unique
a=a.merge(g.drop(columns="wet_cells"),on="basin",validate="one_to_one",suffixes=("","_graph"))
# Prior panel also has a 'components' field only if future source changes; fail rather than misinterpret.
assert "components_graph" not in a.columns
manifest=json.loads(Path("water_global/landscapes/manifest.json").read_text())
eligible={v["basin"] for v in manifest["landscapes"]}
files=list(Path("simulation_shards").glob("**/runs.csv"));assert len(files)==24
p=pd.concat([pd.read_csv(f) for f in files],ignore_index=True)
assert set(p.basin)<=eligible and not p.duplicated(["basin","seed","layout","persistence","policy"]).any()
assert p.groupby("basin").size().eq(24).all() and set(p.basin)==eligible
p.to_csv(o/"simulation_runs.csv",index=False)
metrics=["stranded","movement","individual_gain","clustered_fraction","heldout_gain_nats"]
rows=[]
for b,v in p.groupby("basin"):
    r={"basin":b}
    for m in metrics:
        z=v.pivot(index=["seed","persistence","policy"],columns="layout",values=m)
        delta=z.observed-z.permuted
        r["layout_delta_"+m]=float(delta.mean()) if delta.notna().any() else np.nan
        r["layout_delta_"+m+"_pairs"]=int(delta.notna().sum())
        # Difference of layout effects between memory+local imitation and neutral.
        z=delta.unstack("policy")
        r["policy_interaction_"+m]=float((z.both-z.neutral).mean()) if (z.both-z.neutral).notna().any() else np.nan
    rows.append(r)
sim=pd.DataFrame(rows)
if len(sim):a=a.merge(sim,on="basin",how="left",validate="one_to_one")
a.to_csv(o/"global_graph_agent_panel.csv",index=False)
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

ctrl=["log_area","abs_lat","bio1","bio4","bio12","bio15","log_water_fraction","occurrence_instability","dynamic_share","mean_log_distance","recurrence_instability"]
new=a[~a.prior_gauge_frame].copy()
result={"observed_richness_graph":model(new,"log_native_species",["refuge_free_dynamic_fraction"],ctrl,"block_region")}
if len(sim):
    for k in ["layout_delta_stranded","layout_delta_individual_gain","layout_delta_movement","layout_delta_clustered_fraction"]:
        result[k]=model(new,k,["refuge_free_dynamic_fraction"],ctrl,"block_region")
    z=complete(new,"log_native_species",ctrl+["refuge_free_dynamic_fraction","layout_delta_stranded","layout_delta_individual_gain"])
    result["richness_simulated_joint"]=model(z,"log_native_species",["refuge_free_dynamic_fraction","layout_delta_stranded","layout_delta_individual_gain"],ctrl,"block_region")
    result["richness_graph_matched"]=model(z,"log_native_species",["refuge_free_dynamic_fraction"],ctrl,"block_region")
keys=["layout_delta_stranded","layout_delta_individual_gain","layout_delta_movement","layout_delta_clustered_fraction"]
if all(k in result and result[k]["status"]=="FIT" for k in keys):
    for k,pv in zip(keys,multipletests([result[k]["terms"]["refuge_free_dynamic_fraction"]["p"] for k in keys],method="holm")[1]):result[k]["terms"]["refuge_free_dynamic_fraction"]["holm_p"]=float(pv)
by_region={}
if len(sim):
    for region,v in a[a.basin.isin(eligible)].groupby("region"):
        by_region[str(region)]={"basins":len(v),**{k:{"mean":float(v[k].mean()) if v[k].notna().any() else None,"positive":int(v[k].gt(0).sum()),"n":int(v[k].notna().sum())} for k in ["layout_delta_"+m for m in metrics]}}
summary={"scope":"Full 2,951-basin aggregate ever-water adjacency census; local fixed-window synthetic agents in every eligible basin, not actual fish movement. Observed vs permuted stable cell labels match cell count, not high-water area or hydrological paths. Three seeds, two hypothetical schedule persistence values, neutral vs memory/social combined. Results aggregate each basin before macro inference. HDBSCAN on first-half agent profiles, no macro cluster requirement. Outcome regressions exploratory, not biological validation.","basins":len(a),"eligible_windows":len(eligible),"simulated_basins":int(p.basin.nunique()),"runs":len(p),"by_region":by_region,"models":result}
(o/"summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False)+"\n")
print("GLOBAL_GRAPH_AGENT_MACRO "+json.dumps(summary,allow_nan=False),flush=True)
