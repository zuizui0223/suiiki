"""Within-series annual turnover, independent water and simulated movement predictors."""
import json
from pathlib import Path
import numpy as np,pandas as pd,statsmodels.api as sm
o=Path("network_results");o.mkdir(exist_ok=True)
p=pd.read_csv("network_frame/survey_pairs.csv",dtype={"series":str})
q=pd.read_csv("network_frame/network_quarters.csv");keys=["network","quarter_months"]
def load(name):
    fs=list(Path("net_sim_shards").glob("**/"+name+".csv"));assert len(fs)==24
    return pd.concat([pd.read_csv(f) for f in fs],ignore_index=True)
c=load("coverage");v=load("runs")
assert not c.duplicated(keys).any()
assert set(map(tuple,c[keys].to_numpy()))==set(map(tuple,q[keys].to_numpy()))
assert not v.duplicated(keys+["seed","arm","policy"]).any()
assert len(v)==12*int(c.eligible.sum())
assert set(map(tuple,v[keys].drop_duplicates().to_numpy()))==set(map(tuple,c[c.eligible][keys].to_numpy()))
v.to_csv(o/"simulation_runs.csv",index=False);c.to_csv(o/"coverage.csv",index=False)
metrics=["movement","distance_per_month","stranded","root_visit_fraction","individual_gain","heldout_gain_nats","reach_final_lower","reach_final_upper","unknown"]
results=[];counts={}
for policy in sorted(v.policy.unique()):
    a=v[v.policy.eq(policy)].groupby(keys+["arm"])[metrics].mean().unstack("arm")
    w=pd.DataFrame(index=a.index)
    for m in metrics:
        w["actual_"+m]=a[m]["actual"]
        w["spatial_"+m]=a[m]["actual"]-a[m]["spatial"]
        w["temporal_"+m]=a[m]["actual"]-a[m]["temporal"]
    w=w.reset_index().merge(c[keys+["known_fraction","wet_fraction"]],on=keys,validate="one_to_one")
    d=p.copy()
    for i in [0,1]:
        z=w.rename(columns={n:f"{n}_{i}" for n in w.columns if n not in keys})
        d=d.merge(z,left_on=["file",f"before{i}"],right_on=keys,how="inner",validate="many_to_one").drop(columns=keys)
    d["gain_rate"]=d.gains/d.n0;d["loss_rate"]=d.losses/d.n0
    d["group"]=d.series.astype(str)+"_"+d.quarter.astype(str)
    d["water_delta"]=d.wet_fraction_1-d.wet_fraction_0;d["water_absdelta"]=d.water_delta.abs()
    d["coverage_delta"]=d.known_fraction_1-d.known_fraction_0
    for m in [n for n in w if n.startswith(("actual_","spatial_","temporal_"))]:
        d["delta_"+m]=d[m+"_1"]-d[m+"_0"];d["absdelta_"+m]=d["delta_"+m].abs()
    d.to_csv(o/(str(policy)+"_paired_surveys.csv"),index=False)
    counts[str(policy)]={"paired":len(d),"series":int(d.series.nunique()),"basins":int(d.basin.nunique()),"regions":d.region.value_counts().to_dict() if "region" in d else {}}
    for response,feature in [("jaccard","absdelta_actual_movement"),("jaccard","absdelta_actual_individual_gain"),("jaccard","absdelta_spatial_individual_gain"),("jaccard","absdelta_temporal_individual_gain"),("jaccard","absdelta_actual_heldout_gain_nats"),("jaccard","absdelta_actual_reach_final_lower"),("jaccard","absdelta_actual_reach_final_upper"),("gain_rate","delta_actual_root_visit_fraction"),("loss_rate","delta_actual_stranded")]:
        ctrl=["wet_fraction_0","water_absdelta" if response=="jaccard" else "water_delta","coverage_delta","known_fraction_0"]
        z=d[[response, feature,*ctrl,"group","basin","year"]].replace([np.inf,-np.inf],np.nan).dropna()
        z=z[z.groupby("group").group.transform("size").ge(3)].copy()
        rec={"policy":str(policy),"response":response,"predictor":feature,"n":len(z),"groups":int(z.group.nunique()),"basins":int(z.basin.nunique())}
        if len(z)<100 or z.basin.nunique()<15:results.append({**rec,"status":"INSUFFICIENT"});continue
        X=pd.concat([z[[feature,*ctrl]],pd.get_dummies(z.year,drop_first=True,dtype=float)],axis=1);X=X-X.groupby(z.group).transform("mean")
        y=z[response]-z.groupby("group")[response].transform("mean")
        X=X.loc[:,X.std()>1e-10]
        if feature not in X or y.std()<1e-10:results.append({**rec,"status":"CONSTANT"});continue
        X=X/X.std();y=y/y.std()
        if np.linalg.matrix_rank(X.to_numpy())<X.shape[1]:results.append({**rec,"status":"COLLINEAR"});continue
        fit=sm.OLS(y,X).fit(cov_type="cluster",cov_kwds={"groups":z.basin,"df_correction":True},use_t=True);ci=fit.conf_int().loc[feature]
        results.append({**rec,"status":"FIT","beta":float(fit.params[feature]),"ci95":ci.tolist(),"p":float(fit.pvalues[feature])})
summary={"network_quarters":len(c),"eligible_quarters":int(c.eligible.sum()),"simulation_runs":len(v),"paired":counts,"models":results,"interpretation":"Simulated individual space-use differentiation, not measured fish individual niches; satellite water detection, not proof of channel passability."}
(o/"summary.json").write_text(json.dumps(summary,indent=2));print("NETWORK_HISTORICAL_MACRO "+json.dumps(summary),flush=True)
