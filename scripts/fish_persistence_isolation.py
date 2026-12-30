"""Post-result audit of persistence x isolation on frozen basin cohort, no agents."""
import json
from pathlib import Path
import numpy as np,pandas as pd,statsmodels.api as sm
from sklearn.linear_model import Ridge
from sklearn.preprocessing import StandardScaler,OneHotEncoder,SplineTransformer
from statsmodels.stats.multitest import multipletests
from fish_matched_basin import C,F,I,finite,matrix
o=Path("persistence_isolation");o.mkdir(exist_ok=True)
y="log_native_species";target="persistence_x_isolation"
z=finite(pd.read_csv("prior/richness_panel.csv"),[y]+F+C).reset_index(drop=True)
assert len(z)==2214 and z.basin.is_unique and z.block.nunique()==204
def clean(d):
    if isinstance(d,dict):return {str(k):clean(v) for k,v in d.items()}
    if isinstance(d,(list,tuple)):return [clean(v) for v in d]
    if isinstance(d,np.generic):return clean(d.item())
    if isinstance(d,float) and not np.isfinite(d):return None
    return d
def cvfit(tr,te):
    assert not set(tr.block)&set(te.block)
    scale=StandardScaler().fit(tr[C+F])
    enc=OneHotEncoder(handle_unknown="ignore",sparse_output=False).fit(tr[["region"]])
    spl=SplineTransformer(n_knots=4,degree=3,knots="uniform",include_bias=False).fit(scale.transform(tr[C+F])[:,-3:])
    def design(g):
        a=scale.transform(g[C+F]);f=a[:,-3:]
        prod=np.column_stack([f[:,0]*f[:,1],f[:,0]*f[:,2],f[:,1]*f[:,2]])
        base=np.column_stack([a[:,:-3],enc.transform(g[["region"]])])
        s=spl.transform(f)
        return {"amount":np.column_stack([base,f[:,0]]),"linear":np.column_stack([base,f]),"linear_no_pi":np.column_stack([base,f,prod[:,:2]]),"linear_full":np.column_stack([base,f,prod]),"smooth":np.column_stack([base,s]),"smooth_no_pi":np.column_stack([base,s,prod[:,:2]]),"smooth_full":np.column_stack([base,s,prod])}
    a,b=design(tr),design(te)
    return pd.DataFrame({k:Ridge(alpha=10.).fit(a[k],tr[y]).predict(b[k]) for k in a},index=te.index)
pred=[];cv=[]
def score(g,p,split,region):
    e=p.sub(g[y],axis=0)**2;by=e.groupby(g.block).mean()
    for a,b in [("linear_full","linear_no_pi"),("smooth_full","smooth_no_pi"),("smooth","linear"),("smooth_full","smooth"),("smooth_full","amount"),("linear_full","amount")]:
        d=(by[b]-by[a]).to_numpy()
        ci=np.quantile(np.random.default_rng(193).choice(d,size=(3000,len(d)),replace=True).mean(axis=1),[.025,.975]).tolist() if len(d)>=10 else [None,None]
        cv.append({"split":split,"region":region,"candidate":a,"reference":b,"n":len(g),"blocks":len(d),"gain":float(d.mean()),"ci95":ci})
    p=p.copy();p["basin"]=g.basin;p["block"]=g.block;p["region"]=region;p["split"]=split;p["response"]=g[y];pred.append(p)
pp=[]
for f in range(5):
    tr=z[z.fold.ne(f)];te=z[z.fold.eq(f)];p=cvfit(tr,te);pp.append(p)
    if f==0:score(te,p,"fixed_fold0","ALL")
score(z,pd.concat(pp).reindex(z.index),"block_cv","ALL")
for realm,g in z.groupby("region"):
    tr=z[~z.region.eq(realm)&~z.block.isin(g.block)]
    if len(tr)>=60 and len(g)>=20:score(g,cvfit(tr,g),"leave_realm_out",realm)
pd.concat(pred).to_csv(o/"predictions.csv",index=False)
def infer(a,group,nonlinear=False):
    a=a.reset_index(drop=True)
    if group=="block_region":a=a[a.groupby(group)[group].transform("size")>=3].copy()
    X=matrix(a,C,F+I,group)
    f=a[F];mu=f.mean();sd=f.std(ddof=0);v=(f-mu)/sd
    if nonlinear:
        # Quadratic main terms allow curvature to compete with linear products.
        for k in F:X[k+"_sq"]=v[k]**2
    rec={"n":len(a),"blocks":int(a.block.nunique()),"parameters":X.shape[1],"group":group,"nonlinear":nonlinear}
    if rec["blocks"]<10 or len(a)<5*X.shape[1] or np.linalg.matrix_rank(X.to_numpy())<X.shape[1]:return {**rec,"status":"DESIGN"}
    fit=sm.OLS((a[y]-a[y].mean())/a[y].std(ddof=0),X).fit(cov_type="cluster",cov_kwds={"groups":a.block,"use_correction":True,"df_correction":True},use_t=True)
    def contrast(weights):
        w=np.zeros(X.shape[1])
        for k,t in weights.items():w[X.columns.get_loc(k)]=t
        q=fit.t_test(w);return {"estimate":float(q.effect.item()),"ci95":q.conf_int().ravel().tolist(),"p":float(q.pvalue)}
    vals=a.persistence.quantile([.25,.5,.75]);slopes=[]
    # Direct derivative at observed marginal quartiles; show joint support explicitly.
    for q,p in vals.items():
        near=a[(a.persistence>=a.persistence.quantile(max(0,q-.125)))&(a.persistence<=a.persistence.quantile(min(1,q+.125)))]
        w={"isolation":1,"amount_x_isolation":0,target:(p-mu.persistence)/sd.persistence}
        if nonlinear:w["isolation_sq"]=0
        slopes.append({"quantile":q,"persistence":p,"support_n":len(near),"support_blocks":int(near.block.nunique()),"isolation_q10":near.isolation.quantile(.1),"isolation_q90":near.isolation.quantile(.9),"median_isolation":a.isolation.median(),"slope_at_mean_amount_and_isolation":contrast(w)})
    lo,hi=vals.iloc[[0,2]]
    return {**rec,"status":"FIT","interaction":contrast({target:1}),"slope_high_minus_low":contrast({target:(hi-lo)/sd.persistence}),"slopes":slopes,"persistence_sd":sd.persistence,"isolation_sd":sd.isolation,"amount_mean":mu.amount,"isolation_mean":mu.isolation}
results={}
for name,a in [("all",z),("not_prior_gauge",z[~z.prior_gauge_frame]),("strict_snap",z[(z.stable_snap_coverage>=.75)&(z.dynamic_snap_coverage>=.75)])]:
    results[name]={}
    for group in ["region","block_region"]:
        for nonlinear in [False,True]:results[name][group+("_quadratic" if nonlinear else "_linear")]=infer(a,group,nonlinear)
regional={k:infer(g,None,False) for k,g in z.groupby("region")}
p=[v["interaction"]["p"] if v["status"]=="FIT" else 1 for v in regional.values()]
for v,adj in zip(regional.values(),multipletests(p,method="holm")[1]):
    if v["status"]=="FIT":v["interaction"]["holm_p"]=adj
# Joint support: observed low/high persistence and isolation quartile cells by region;
# not a dichotomized outcome analysis. Global bin edges fixed from full cohort.
bins=[]
pq=z.persistence.quantile([.25,.75]);iq=z.isolation.quantile([.25,.75])
for k,g in [("ALL",z)]+list(z.groupby("region")):
    for p,h in [("low",g.persistence<=pq.iloc[0]),("high",g.persistence>=pq.iloc[1])]:
        for i,j in [("low",g.isolation<=iq.iloc[0]),("high",g.isolation>=iq.iloc[1])]:
            a=g[h&j];bins.append({"region":k,"persistence":p,"isolation":i,"n":len(a),"blocks":int(a.block.nunique())})
summary=clean({"scope":"Post-result sensitivity, same cohort, not independent confirmation. Slopes conditional on mean amount and mean isolation; quartiles marginal, not extrapolation-free; support counts reported. Curvature models are secondary. Held blocks not historically untouched.","results":results,"regional":regional,"support":bins,"cv":cv})
(o/"summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False)+"\n")
for k in ["results","regional","support","cv"]:print("PI_"+k.upper()+" "+json.dumps(summary[k],allow_nan=False),flush=True)
