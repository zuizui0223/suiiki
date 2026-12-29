"""Complete swath transition class census and local richness comparison."""
import json
from pathlib import Path
import numpy as np,pandas as pd,statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
o=Path("water_transitions");o.mkdir(exist_ok=True)
m=pd.read_csv("gsw_all_manifest/basin_tile_manifest.csv")
a=pd.read_csv("water_range_results/range_composition_panel.csv")
assert len(a)==3103 and a.basin.is_unique
m=m[m.basin.isin(a.basin)].copy()
m["key"]=m.key.str.replace("/occurrence/occurrence_","/transitions/transitions_",regex=False)
files=list(Path("shards").glob("**/parts.csv"));assert files
p=pd.concat([pd.read_csv(f) for f in files],ignore_index=True)
assert not p.duplicated(["basin","key"]).any()
assert set(zip(p.basin,p.key))<=set(zip(m.basin,m.key))
p=m.merge(p,on=["basin","region","key"],how="left",validate="one_to_one");p["status"]=p.status.fillna("MISSING_PART")
p.to_csv(o/"tile_parts.csv",index=False)
rows=[]
for basin,g in p.groupby("basin"):
    rec={"basin":basin,"parts":len(g),"complete_parts":int(g.status.eq("OK").sum())}
    if not g.status.eq("OK").all():rec["status"]="INCOMPLETE"
    else:
        ar=float(g.basin_area_km2.iloc[0]);total=float(g.pixel_center_area_km2.sum())
        valid=1-(float(g.masked_area_km2.sum())+float(g.code255_area_km2.sum()))/max(total,1e-12)
        vals=np.array([g[f"class_{i}_km2"].sum() for i in range(11)],float)
        wet=float(vals[1:].sum())
        rec.update({f"transition_{i}_km2":float(vals[i]) for i in range(11)})
        rec.update(closure=total/ar,valid_fraction=valid,transition_water_km2=wet)
        rec["status"]="QUALIFIED" if .97<=total/ar<=1.03 and valid>=.95 and wet>0 else "INSUFFICIENT"
    rows.append(rec)
s=pd.DataFrame(rows);s.to_csv(o/"basin_transition_areas.csv",index=False)
x=a.merge(s[s.status.eq("QUALIFIED")].drop(columns="status"),on="basin",validate="one_to_one")
# Permanent class 1 is omitted reference. Seasonal class 4; ephemeral 9,10;
# net-loss-like transition 3,6,8; gain-like transition 2,5,7. Endpoint categories,
# do not equate these to an observed transition rate or biological extirpation.
groups={"seasonal":[4],"ephemeral":[9,10],"loss_like":[3,6,8],"gain_like":[2,5,7]}
for k,cs in groups.items():x[k]=x[[f"transition_{i}_km2" for i in cs]].sum(axis=1)/x.transition_water_km2
x["permanent"]=x.transition_1_km2/x.transition_water_km2
assert np.allclose(x[list(groups)+["permanent"]].sum(axis=1),1)
x["log_transition_extent"]=np.log(x.transition_water_km2/x.area_km2)
x["block_region"]=x.region.astype(str)+":"+x.block.astype(str)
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

terms=list(groups)
new=x[~x.prior_gauge_frame].copy()
y="log_native_species"
controls=ctrl+["log_transition_extent"]
common=complete(new,y,terms+controls+["occurrence_instability","log_water_fraction"])
common=common[common.groupby("block_region").block_region.transform("size").ge(3)]
result={"local_classes":model(common,y,terms,controls,"block_region"),"matched_region_classes":model(common,y,terms,controls),"matched_local_occurrence":model(common,y,["log_water_fraction","occurrence_instability"],ctrl,"block_region"),"regional":{str(k):model(g,y,terms,controls) for k,g in new.groupby("region")}}
for key in ["local_classes","matched_region_classes"]:
    rr=result[key]
    if rr["status"]=="FIT":
        adj=multipletests([rr["terms"][k]["p"] for k in terms],method="holm")[1]
        for k,pv in zip(terms,adj):rr["terms"][k]["holm_p"]=float(pv)
summary={"scope":"Post-result explanatory decomposition of JRC GSW transition endpoint classes (1984–2024). Compositional shares replace stable permanent class at fixed total classified water extent; loss-like includes permanent-to-seasonal, gain-like includes seasonal-to-permanent. Observational, same satellite source, not direct event duration, or contemporaneous community loss.","source_guide":"https://global-surface-water.appspot.com/download","class_definitions":"https://storage.googleapis.com/global-surface-water/downloads_ancillary/DataUsersGuidev2021.pdf","expected_basins":len(a),"qualified":len(x),"new_qualified":len(new),"parts":p.status.value_counts().astype(int).to_dict(),"basin_status":s.status.value_counts().astype(int).to_dict(),"models":result}
(o/"summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False)+"\n")
x.to_csv(o/"transition_integrated_panel.csv",index=False)
print("WATER_TRANSITIONS_MACRO "+json.dumps(summary,allow_nan=False),flush=True)
