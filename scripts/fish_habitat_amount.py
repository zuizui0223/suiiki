"""Same-basin water amount definitions and conditional structure; no boids."""
from pathlib import Path
import json,hashlib
import numpy as np,pandas as pd,statsmodels.api as sm
from sklearn.linear_model import Ridge
from sklearn.preprocessing import StandardScaler,OneHotEncoder,SplineTransformer
from statsmodels.stats.multitest import multipletests
O=Path("habitat_amount");O.mkdir(exist_ok=True)
Y="log_native_species"
C=["log_area","abs_lat","bio1","bio4","bio12","bio15","log_river_density","stable_snap_coverage","dynamic_snap_coverage"]
A=["extent","mean_amount","persistent_amount"]
T=["recurrence","graph_far20"]
def safe(x):
    if isinstance(x,dict):return {str(k):safe(v) for k,v in x.items()}
    if isinstance(x,(list,tuple)):return [safe(v) for v in x]
    if isinstance(x,np.generic):return safe(x.item())
    if isinstance(x,float) and not np.isfinite(x):return None
    return x
def load_panel():
    a=pd.read_csv("water_network/network_integrated_panel.csv")
    b=pd.read_csv("gsw_all/basin_water_occurrence.csv")
    r=pd.read_csv("water_recurrence/recurrence_integrated_panel.csv",usecols=["basin","recurrence_instability","recurrence_water"] if False else ["basin","recurrence_instability","ephemeral","seasonal","permanent"])
    assert len(a)==2530 and a.basin.is_unique and b.basin.is_unique and r.basin.is_unique
    b=b[b.status.eq("QUALIFIED")][["basin","area_km2","detected_water_km2","occurrence_weighted_km2","high_occurrence_km2"]]
    z=a.merge(b,on="basin",validate="one_to_one",suffixes=("","_census"))
    for k in ["area_km2","detected_water_km2","occurrence_weighted_km2","high_occurrence_km2"]:
        if k+"_census" in z:assert np.allclose(z[k],z[k+"_census"],rtol=1e-8,atol=1e-8)
    assert (z.high_occurrence_km2<=z.occurrence_weighted_km2/0.9+1e-8).all()
    assert (z.occurrence_weighted_km2<=z.detected_water_km2+1e-8).all()
    for k,v in zip(A,["detected_water_km2","occurrence_weighted_km2","high_occurrence_km2"]):
        z[k]=np.log(z[v].where(z[v]>0)/z.area_km2)
    assert np.allclose(z.extent,z.log_water_fraction,rtol=1e-8,atol=1e-8)
    assert np.allclose(z.mean_amount-z.extent,np.log(1-z.occurrence_instability),atol=1e-8)
    z=z.drop(columns=["recurrence_instability","ephemeral","seasonal","permanent"],errors="ignore").merge(r,on="basin",validate="one_to_one")
    z["recurrence"]=1-z.recurrence_instability
    z["block_region"]=z.region.astype(str)+":"+z.block.astype(str)
    z["fold"]=z.block.map(lambda k:int(hashlib.sha256(("suiiki_matched_basin_v1:"+str(k)).encode()).hexdigest()[:12],16)%5)
    return z
def complete(z,cols):
    return z.dropna(subset=cols).loc[lambda g:np.isfinite(g[cols]).all(axis=1)].copy()
def fit(z,terms,control,group):
    z=z.reset_index(drop=True)
    r={"n":len(z),"blocks":int(z.block.nunique()),"regions":z.region.value_counts().to_dict(),"group":group}
    if len(z)<60 or r["blocks"]<10:return {**r,"status":"INSUFFICIENT"}
    cols=control+terms;x=z[cols];sd=x.std(ddof=0);x=(x-x.mean())/sd.where(sd>1e-12,1);x=x.loc[:,sd>1e-12]
    if group:x=pd.concat([x,pd.get_dummies(z[group],drop_first=True,dtype=float)],axis=1)
    x=sm.add_constant(x,has_constant="add")
    if not set(terms)<=set(x) or len(z)<5*x.shape[1] or np.linalg.matrix_rank(x.to_numpy())<x.shape[1] or z[Y].std(ddof=0)<1e-12:return {**r,"status":"DESIGN","parameters":x.shape[1]}
    yy=(z[Y]-z[Y].mean())/z[Y].std(ddof=0)
    f=sm.OLS(yy,x).fit(cov_type="cluster",cov_kwds={"groups":z.block,"df_correction":True,"use_correction":True},use_t=True)
    return {**r,"status":"FIT","r2":float(f.rsquared),"terms":{k:{"beta":float(f.params[k]),"ci95":f.conf_int().loc[k].tolist(),"p":float(f.pvalues[k]),"delta_r2":float(f.rsquared-sm.OLS(yy,x.drop(columns=k)).fit().rsquared)} for k in terms}}
def cv(z,spec,base=C):
    cols=list(dict.fromkeys(base+[k for v in spec.values() for k in v]))
    z=z.reset_index(drop=True);out=[];preds=[]
    def predict(tr,te,smooth=False):
        assert not set(tr.block)&set(te.block)
        scale=StandardScaler().fit(tr[cols]);enc=OneHotEncoder(handle_unknown="ignore",sparse_output=False).fit(tr[["region"]])
        x=pd.DataFrame(scale.transform(tr[cols]),columns=cols);t=pd.DataFrame(scale.transform(te[cols]),columns=cols)
        es,et=enc.transform(tr[["region"]]),enc.transform(te[["region"]])
        def arr(a,e,v):return np.column_stack([a[base+v],e])
        # smooth mean comparator, same mean main-effect basis in every augmented model containing mean.
        def design(v):
            if not smooth or "mean_amount" not in v:return arr(x,es,v),arr(t,et,v)
            spl=SplineTransformer(n_knots=4,degree=3,include_bias=False).fit(x[["mean_amount"]])
            others=[k for k in v if k!="mean_amount"]
            return np.column_stack([arr(x,es,others),spl.transform(x[["mean_amount"]])]),np.column_stack([arr(t,et,others),spl.transform(t[["mean_amount"]])])
        p={}
        for k,v in spec.items():
            a,b=design(v);p[k]=Ridge(alpha=10.).fit(a,tr[Y]).predict(b)
        return pd.DataFrame(p,index=te.index)
    def score(p,g,split,region,smooth):
        e=p.sub(g[Y],axis=0)**2;by=e.groupby(g.block).mean()
        contrasts=[("mean","extent"),("mean","persistent"),("three","mean"),("full","mean"),("full","three"),("full","without_persistent"),("full","without_recurrence"),("full","without_graph"),("full","without_graph_and_straight")]
        for a,b in contrasts:
            if a not in by or b not in by:continue
            d=(by[b]-by[a]).to_numpy()
            ci=np.quantile(np.random.default_rng(193).choice(d,(2000,len(d)),replace=True).mean(axis=1),[.025,.975]).tolist() if len(d)>=10 else [None,None]
            out.append({"split":split,"region":region,"smooth_mean":smooth,"n":len(g),"blocks":len(d),"candidate":a,"reference":b,"gain":float(d.mean()),"ci95":ci,"mse_candidate":float(by[a].mean()),"mse_reference":float(by[b].mean())})
    for smooth in [False,True]:
        p=[]
        for f in range(5):
            tr=z[z.fold.ne(f)];te=z[z.fold.eq(f)]
            if len(tr)<60 or len(te)<10:continue
            q=predict(tr,te,smooth);p.append(q)
            if f==0:score(q,te,"fixed_fold0","ALL",smooth)
        if len(p)==5:score(pd.concat(p).reindex(z.index),z,"block_cv","ALL",smooth)
        for realm,g in z.groupby("region"):
            tr=z[~z.region.eq(realm)&~z.block.isin(g.block)]
            if len(tr)>=60 and len(g)>=20:score(predict(tr,g,smooth),g,"leave_realm_out",realm,smooth)
    return out
def main():
    z=load_panel()
    full=A+T+["straight_far20"]
    spec={"extent":["extent"],"mean":["mean_amount"],"persistent":["persistent_amount"],"three":A,"full":full,"without_persistent":[k for k in full if k!="persistent_amount"],"without_recurrence":[k for k in full if k!="recurrence"],"without_graph":[k for k in full if k!="graph_far20"],"without_graph_and_straight":[k for k in full if k not in ["graph_far20","straight_far20"]]}
    z=complete(z,[Y]+C+full)
    z.to_csv(O/"common_panel.csv",index=False)
    results={};cvres=cv(z,spec)
    for name,g in [("all",z),("new_gauge_frame",z[~z.prior_gauge_frame]),("strict_snap",z[(z.stable_snap_coverage>=.75)&(z.dynamic_snap_coverage>=.75)])]:
        results[name]={}
        for group in ["region","block_region"]:
            h=g if group=="region" else g[g.groupby(group)[group].transform("size")>=3]
            ds={k:fit(h,v,C,group) for k,v in spec.items() if k in ["extent","mean","persistent","three","full"]}
            f=ds["full"]
            if f["status"]=="FIT":
                keys=["persistent_amount","recurrence","graph_far20"]
                for k,p in zip(keys,multipletests([f["terms"][k]["p"] for k in keys],method="holm")[1]):f["terms"][k]["holm_p"]=float(p)
            results[name][group]=ds
    reg={str(k):fit(g,full,C,None) for k,g in z.groupby("region")}
    tests=[(k,j) for k,v in reg.items() if v["status"]=="FIT" for j in ["persistent_amount","recurrence","graph_far20"]]
    if tests:
        for (k,j),p in zip(tests,multipletests([reg[k]["terms"][j]["p"] for k,j in tests],method="holm")[1]):reg[k]["terms"][j]["holm_p"]=float(p)
    # Test recurrence and graph beyond a flexible mean function, not simply missing mean curvature.
    h=z[z.groupby("block_region").block_region.transform("size")>=3].copy()
    x=(h.mean_amount-h.mean_amount.mean())/h.mean_amount.std(ddof=0)
    h["mean_sq"]=x*x;h["mean_cube"]=x*x*x
    nonlinear=fit(h,full,C+["mean_sq","mean_cube"],"block_region")
    report=safe({"scope":"same basin; extent=ever detected area, mean=occurrence-weighted area (not calendar mean if observations uneven), persistent=area with >=90% occurrence; recurrence within detected period and water seasons, not chronological continuity; graph isolation as existing RiverATLAS metric, no causal or prospective inference","n":len(z),"blocks":z.block.nunique(),"correlations":z[A+T].corr().to_dict(),"results":results,"regional":reg,"nonlinear_mean":nonlinear,"cv":cvres})
    (O/"summary.json").write_text(json.dumps(report,indent=2,allow_nan=False))
    for key in ["n","blocks","correlations","results","regional","nonlinear_mean","cv"]:print("HABITAT_"+key.upper()+" "+json.dumps(report[key],allow_nan=False),flush=True)
if __name__=="__main__":main()
