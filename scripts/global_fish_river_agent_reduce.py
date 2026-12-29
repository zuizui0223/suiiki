"""Aggregate full-basin structural metrics and per-window aquatic agent interventions."""
import json
from pathlib import Path
import numpy as np,pandas as pd,statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
o=Path("river_agent_results");o.mkdir(exist_ok=True)
a=pd.read_csv("water_network/network_integrated_panel.csv")
g=pd.read_csv("river_agent/eligibility.csv")
assert len(a)==len(g)==2530 and a.basin.is_unique and g.basin.is_unique
a=a.merge(g[["basin","eligible","mapped_reaches","stable_mapped_reaches"]],on="basin",validate="one_to_one")
manifest=json.loads(Path("river_agent/landscapes/manifest.json").read_text())
eligible={v["basin"] for v in manifest["landscapes"]}
files=list(Path("simulation_shards").glob("**/runs.csv"));assert len(files)==24
p=pd.concat([pd.read_csv(f) for f in files],ignore_index=True)
assert set(p.basin)<=eligible and not p.duplicated(["basin","seed","layout","persistence","policy"]).any()
assert p.groupby("basin").size().eq(24).all() and set(p.basin)==eligible
p.to_csv(o/"simulation_runs.csv",index=False)
metrics=["stranded","movement","distance_km","individual_gain","clustered_fraction","heldout_gain_nats"]
rows=[]
for b,v in p.groupby("basin"):
    r={"basin":b}
    for m in metrics:
        z=v.pivot(index=["seed","persistence","policy"],columns="layout",values=m)
        delta=z.observed-z.permuted
        r["layout_delta_"+m]=float(delta.mean()) if delta.notna().any() else np.nan
        r["layout_delta_"+m+"_pairs"]=int(delta.notna().sum())
        # Difference of layout effects between memory+local imitation and neutral.
        vv=delta.unstack("persistence")
        r["schedule_interaction_"+m]=float((vv[.9]-vv[0.]).mean()) if (vv[.9]-vv[0.]).notna().any() else np.nan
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

ctrl=["log_area","abs_lat","bio1","bio4","bio12","bio15","log_water_fraction","occurrence_instability","dynamic_share","straight_far20","recurrence_instability","log_river_density","stable_snap_coverage","dynamic_snap_coverage"]
new=a[~a.prior_gauge_frame].copy()
result={"observed_richness_graph":model(new,"log_native_species",["graph_far20"],ctrl,"block_region")}
if len(sim):
    for k in ["layout_delta_stranded","layout_delta_individual_gain","layout_delta_distance_km","layout_delta_clustered_fraction","schedule_interaction_stranded","schedule_interaction_individual_gain"]:
        result[k]=model(new,k,["graph_far20"],ctrl,"block_region")
    z=complete(new,"log_native_species",ctrl+["graph_far20","layout_delta_stranded","layout_delta_individual_gain"])
    result["richness_simulated_joint"]=model(z,"log_native_species",["graph_far20","layout_delta_stranded","layout_delta_individual_gain"],ctrl,"block_region")
    result["richness_graph_matched"]=model(z,"log_native_species",["graph_far20"],ctrl,"block_region")
keys=["layout_delta_stranded","layout_delta_individual_gain","layout_delta_distance_km","layout_delta_clustered_fraction","schedule_interaction_stranded","schedule_interaction_individual_gain"]
if all(k in result and result[k]["status"]=="FIT" for k in keys):
    for k,pv in zip(keys,multipletests([result[k]["terms"]["graph_far20"]["p"] for k in keys],method="holm")[1]):result[k]["terms"]["graph_far20"]["holm_p"]=float(pv)
by_region={}
if len(sim):
    for region,v in a[a.basin.isin(eligible)].groupby("region"):
        by_region[str(region)]={"basins":len(v),**{k:{"mean":float(v[k].mean()) if v[k].notna().any() else None,"positive":int(v[k].gt(0).sum()),"n":int(v[k].notna().sum())} for k in ["layout_delta_"+m for m in metrics]}}
summary={"scope":"2,530 qualified RiverATLAS basins. Local induced graph of GSW-supported reaches, actual undirected NEXT_DOWN links, reach-center edge lengths, no inferred passability of unmapped reaches. Observed vs permuted stable reach labels match reach count, not stable water area or river length. Synthetic two schedule persistence values, neutral vs memory/social combined, three seeds. Distance per model step, no physical time calibration. Layout by schedule contrasts compare persistent minus independent schedule. HDBSCAN first-half profiles, same-agent holdout, no empirical fish movement. Basin-level macro regressions conditional on straight distance and water/climate controls, exploratory.","basins":len(a),"eligible_windows":len(eligible),"simulated_basins":int(p.basin.nunique()),"runs":len(p),"by_region":by_region,"models":result}
(o/"summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False)+"\n")
print("RIVER_AGENT_MACRO "+json.dumps(summary,allow_nan=False),flush=True)
