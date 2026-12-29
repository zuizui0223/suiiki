"""Repeat frozen satellite terms on basins not selected by discharge gauge availability."""
import json
from pathlib import Path
import numpy as np,pandas as pd,statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
o=Path("macro_water_all_models");o.mkdir(exist_ok=True)
s=pd.read_csv("gsw_all/basin_water_occurrence.csv")
assert s.basin.is_unique
q=s[s.status.eq("QUALIFIED")].copy()
p=pd.read_csv("fish_panel/native_basin_trait_coverage.csv")
c=pd.read_csv("macro_climate/basin_climate.csv")
assert p.basin.is_unique and c.basin.is_unique
a=q.merge(p,on="basin",validate="one_to_one").merge(c,on="basin",how="left",validate="one_to_one")
assert len(a)==len(q)
a["log_water_fraction"]=np.log(a.water_area_fraction.where(a.water_area_fraction.gt(0)))
a["occurrence_instability"]=1-a.occurrence_weighted_km2/a.detected_water_km2
a["log_area"]=np.log(a.area_km2)
a["abs_lat"]=a.basin_lat.abs()
a["log_native_species"]=np.log(a.native_species.where(a.native_species.gt(0)))
a["block"]=(np.floor(a.basin_lat/10).astype("Int64").astype(str)+":"+np.floor(a.basin_lon/10).astype("Int64").astype(str))
ctrl=["log_area","abs_lat","bio1","bio4","bio12","bio15"]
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

res={}
for name,x in [("new_ungauged",a[~a.prior_gauge_frame]),("prior_gauge_frame",a[a.prior_gauge_frame]),("all",a)]:
    rr={};alt={}
    for t in traits:
        y,yname=support(x,t)
        rr[t]=model(y,yname,primary,ctrl)
        alt[t]=model(y,yname,continuous,ctrl)
    holm(rr,primary);holm(alt,continuous)
    res[name]={"basins":len(x),"region_counts":x.region.value_counts().astype(int).to_dict(),"primary":rr,"continuous":alt}
summary={"scope":"Exploratory geographic transfer on previously unexamined fish basins, not independent source or temporally independent test. Same primary two satellite predictors and adjusted model as prior analysis; no gauge selection among new basins. No change in interpretation of water occurrence as long-term observation frequency.","models":res}
(o/"summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False)+"\n")
a.to_csv(o/"all_basin_analysis_panel.csv",index=False)
print("GLOBAL_FISH_WATER_ALL "+json.dumps(summary,allow_nan=False),flush=True)
