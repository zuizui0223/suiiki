"""Exploratory global basin association, fixed support; no causal claim."""
import json
from pathlib import Path
import numpy as np,pandas as pd,statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
o=Path("macro_results");o.mkdir(exist_ok=True)
d=pd.read_csv("macro_spatial/basin_macro_panel.csv").merge(pd.read_csv("macro_climate/basin_climate.csv"),on="basin",how="left",validate="one_to_one")
d["log_area"]=np.log(d.basin_area_km2.where(d.basin_area_km2.gt(0)))
d["log_specific_flow"]=np.log(d.specific_flow.where(d.specific_flow.gt(0)))
d["abs_lat"]=d.basin_lat.abs()
d["log_dams"]=np.log1p(d.no_dams.where(d.no_dams.ge(0)))
d["block"]=(np.floor(d.basin_lat/10).astype("Int64").astype(str)+":"+np.floor(d.basin_lon/10).astype("Int64").astype(str))
target="low_persistence_excess"
controls=["seasonal_cv","annual_cv","anomaly_cv","low_month_fraction","zero_month_fraction","log_specific_flow","log_area","abs_lat","bio1","bio4","bio12","bio15"]
cats=["region","climate_type"]
def model(x,y,more=[],minn=60,cluster=True):
    cols=[target]+controls+more
    x=x.dropna(subset=cols+cats+[y,"block"]).copy()
    x=x[np.isfinite(x[cols+[y]]).all(axis=1)]
    n=len(x);blocks=x.block.nunique()
    r={"n":n,"blocks":int(blocks),"regions":x.region.value_counts().astype(int).to_dict()}
    if n<minn or blocks<10 or x.region.nunique()<3:return {**r,"status":"INSUFFICIENT_SUPPORT"}
    scales=x[cols].std(ddof=0);active=[k for k in cols if scales[k]>1e-12]
    if target not in active or x[y].std(ddof=0)<=1e-12:return {**r,"status":"CONSTANT"}
    cat=pd.get_dummies(x[cats].astype(str),drop_first=True,dtype=float)
    X=sm.add_constant(pd.concat([(x[active]-x[active].mean())/scales[active],cat],axis=1),has_constant="add")
    yy=(x[y]-x[y].mean())/x[y].std(ddof=0)
    if n<max(minn,5*X.shape[1]) or np.linalg.matrix_rank(X.to_numpy())<X.shape[1]:
        return {**r,"status":"INSUFFICIENT_OR_COLLINEAR_DESIGN","parameters":X.shape[1]}
    fit=sm.OLS(yy,X).fit(cov_type="cluster",cov_kwds={"groups":x.block,"use_correction":True,"df_correction":True},use_t=True)
    base=sm.OLS(yy,X.drop(columns=target)).fit()
    ci=fit.conf_int().loc[target]
    return {**r,"status":"FIT","parameters":X.shape[1],"constant_controls":[k for k in cols if k not in active],"beta":float(fit.params[target]),"se":float(fit.bse[target]),"ci95":[float(ci.iloc[0]),float(ci.iloc[1])],"p":float(fit.pvalues[target]),"delta_r2":float(fit.rsquared-base.rsquared),"r2":float(fit.rsquared),"condition_number":float(fit.condition_number)}
res={}
for trait in ["AgeMatMin","Longevity","MaxFec","MBL","MaxWeight"]:
    y=trait+"_log_median";support=d[d[trait+"_n"].ge(5)&d[trait+"_coverage"].ge(.5)]
    primary=support[support.basin_coverage.ge(.5)]
    rr={"primary":model(primary,y),"coverage20":model(support[support.basin_coverage.ge(.2)],y),"coverage80":model(support[support.basin_coverage.ge(.8)],y),"dam_elevation":model(primary,y,["log_dams","elevation_mean"]),"leave_region_out":{str(k):model(primary[primary.region.ne(k)],y) for k in sorted(primary.region.dropna().unique())}}
    if trait!="MBL":rr["body_size_adjusted"]=model(primary[primary.MBL_n.ge(5)&primary.MBL_coverage.ge(.5)],y,["MBL_log_median"])
    res[trait]=rr
primary=["AgeMatMin","Longevity","MaxFec"]
ps=[res[k]["primary"].get("p",1.) for k in primary]
adj=multipletests(ps,method="holm")[1]
for k,p in zip(primary,adj):
    if res[k]["primary"]["status"]=="FIT":res[k]["primary"]["holm_p"]=float(p)
summary={"merged_basins":len(d),"climate_complete":int(d[["bio1","bio4","bio12","bio15"]].notna().all(axis=1).sum()),"models":res,"scope":"exploratory basin-level association, standardized OLS, 10 degree spatial block cluster uncertainty, regional and climate controls, no phylogenetic adjustment or causal claim; Holm across three primary outcomes."}
(o/"summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False)+"\n")
d.to_csv(o/"analysis_panel.csv",index=False)
print("GLOBAL_FISH_MODELS "+json.dumps(summary,allow_nan=False),flush=True)
