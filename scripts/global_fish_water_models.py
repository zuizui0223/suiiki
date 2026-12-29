"""Macroecology of satellite water extent and occurrence variability in frozen fish basins.
Exploratory observational associations; no causal or longitudinal community claims.
"""
import json
from pathlib import Path
import numpy as np,pandas as pd,statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
o=Path("macro_water_models");o.mkdir(exist_ok=True)
s=pd.read_csv("gsw_global/basin_water_occurrence.csv")
assert len(s)==331 and s.basin.is_unique
p=pd.read_csv("macro_results/analysis_panel.csv")
assert len(p)==331 and p.basin.is_unique
assert set(p.basin)==set(s.basin)
q=s[s.status.eq("QUALIFIED")].copy()
assert len(q)==330
assert q.detected_water_km2.gt(0).all() and q.water_area_fraction.gt(0).all()
q["log_water_fraction"]=np.log(q.water_area_fraction)
q["mean_water_occurrence"]=q.occurrence_weighted_km2/q.detected_water_km2
q["occurrence_instability"]=1-q.mean_water_occurrence
assert q.low_occurrence_fraction.between(0,1).all() and q.mean_water_occurrence.between(0,1).all()
a=p.merge(q.drop(columns="region"),on="basin",validate="one_to_one")
f=pd.read_csv("flow_regime/station_regimes.csv")
assert f.basin.is_unique and len(f)==331
a=a.merge(f[["basin","station","low_deficit","exit_flow_gain"]],on=["basin","station"],validate="one_to_one")
assert len(a)==330
a["log_native_species"]=np.log(a.native_species.where(a.native_species.gt(0)))
a["block"]=(np.floor(a.basin_lat/10).astype("Int64").astype(str)+":"+np.floor(a.basin_lon/10).astype("Int64").astype(str))
ctrl=["log_area","abs_lat","bio1","bio4","bio12","bio15"]
hydro=["low_persistence_excess","low_deficit","seasonal_cv","annual_cv","anomaly_cv","low_month_fraction","zero_month_fraction","log_specific_flow"]
primary=["log_water_fraction","low_occurrence_fraction"]
continuous=["log_water_fraction","occurrence_instability"]
traits=["native_species","MBL","AgeMatMin","Longevity","MaxFec"]
def support(x,t):
    if t=="native_species":return x[x.native_species.gt(0)].copy(),"log_native_species"
    return x[x[t+"_n"].ge(5)&x[t+"_coverage"].ge(.5)].copy(),t+"_log_median"
def complete(x,y,columns):
    x=x.dropna(subset=columns+["region","block",y]).copy()
    return x[np.isfinite(x[columns+[y]]).all(axis=1)]
def model(x,y,terms,controls):
    cols=terms+controls
    x=complete(x,y,cols)
    n=len(x);blocks=x.block.nunique()
    r={"n":n,"blocks":int(blocks),"regions":x.region.value_counts().astype(int).to_dict()}
    if n<60 or blocks<10 or x.region.nunique()<3:return {**r,"status":"INSUFFICIENT_SUPPORT"}
    sig=x[cols].std(ddof=0);act=[k for k in cols if sig[k]>1e-12]
    if not all(k in act for k in terms) or x[y].std(ddof=0)<=1e-12:return {**r,"status":"CONSTANT"}
    X=sm.add_constant(pd.concat([(x[act]-x[act].mean())/sig[act],pd.get_dummies(x.region,drop_first=True,dtype=float)],axis=1),has_constant="add")
    yy=(x[y]-x[y].mean())/x[y].std(ddof=0)
    if n<max(60,5*X.shape[1]) or np.linalg.matrix_rank(X.to_numpy())<X.shape[1]:return {**r,"status":"INSUFFICIENT_OR_COLLINEAR_DESIGN","parameters":X.shape[1]}
    fit=sm.OLS(yy,X).fit(cov_type="cluster",cov_kwds={"groups":x.block,"use_correction":True,"df_correction":True},use_t=True)
    vals={}
    for k in terms:
        ci=fit.conf_int().loc[k];base=sm.OLS(yy,X.drop(columns=k)).fit()
        vals[k]={"beta":float(fit.params[k]),"ci95":[float(ci.iloc[0]),float(ci.iloc[1])],"p":float(fit.pvalues[k]),"delta_r2":float(fit.rsquared-base.rsquared)}
    return {**r,"status":"FIT","parameters":X.shape[1],"terms":vals,"r2":float(fit.rsquared),"condition_number":float(fit.condition_number)}
def holm(models,terms):
    for pool in [["native_species","MBL"],["AgeMatMin","Longevity","MaxFec"]]:
        pairs=[(t,k) for t in pool for k in terms]
        ps=[models[t].get("terms",{}).get(k,{}).get("p",1.) for t,k in pairs]
        for (t,k),pv in zip(pairs,multipletests(ps,method="holm")[1]):
            if models[t]["status"]=="FIT":models[t]["terms"][k]["holm_p"]=float(pv)
allmodels={};alt={};joint={};matched={};loo={}
for t in traits:
    x,y=support(a,t)
    allmodels[t]=model(x,y,primary,ctrl)
    alt[t]=model(x,y,continuous,ctrl)
    # Identical common rows for matched satellite-only versus joint flow terms.
    h=complete(x[x.basin_coverage.ge(.5)],y,primary+ctrl+hydro)
    matched[t]=model(h,y,primary,ctrl)
    joint[t]=model(h,y,primary+["low_persistence_excess","low_deficit"],ctrl+hydro[2:])
    loo[t]={str(k):model(x[x.region.ne(k)],y,primary,ctrl) for k in sorted(x.region.unique())}
holm(allmodels,primary);holm(alt,continuous);holm(matched,primary);holm(joint,primary+["low_persistence_excess","low_deficit"])
corr={}
for cut in [0,.5]:
    x=a[a.basin_coverage.ge(cut)]
    ks=["log_water_fraction","low_occurrence_fraction","occurrence_instability","low_persistence_excess","low_deficit","zero_month_fraction","seasonal_cv"]
    corr[str(cut)]={"n":len(x),"spearman":json.loads(x[ks].corr(method="spearman").to_json())}
summary={"scope":"330 complete GSW basins; satellite surface occurrence 1984–2024 not directly a monthly area or necessarily freshwater-only; fish native richness and size primary, life histories exploratory; standardized OLS, 10-degree block clustered SE, region fixed effects, area and climate controls; primary two outcomes × two terms Holm; separately corrected secondary endpoints and sensitivity models. Joint flow analyses use >=50% gauge coverage and identical complete cases for satellite-only comparator. Flow 1981–2010, not temporally matched to GSW.","qualified_basins":len(a),"region_counts":a.region.value_counts().astype(int).to_dict(),"failed_parts":pd.read_csv("gsw_global/tile_basin_parts.csv").query("status != 'OK'").fillna("").to_dict("records"),"physical_correlations":corr,"models":{"satellite_primary":allmodels,"continuous_occurrence_sensitivity":alt,"matched_satellite_only":matched,"joint_flow_satellite":joint,"leave_region_out":loo}}
(o/"summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False)+"\n")
a.to_csv(o/"integrated_analysis_panel.csv",index=False)
print("GLOBAL_WATER_FISH "+json.dumps({k:v for k,v in summary.items() if k!="models"}|{"models":{k:v for k,v in summary["models"].items() if k!="leave_region_out"}},allow_nan=False),flush=True)
