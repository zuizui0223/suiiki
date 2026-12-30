"""Direct chronology: fixed mean amount, pairwise interaction and spatial transfer."""
import argparse,hashlib,json,itertools
from pathlib import Path
import numpy as np,pandas as pd,statsmodels.api as sm
from sklearn.linear_model import Ridge
from sklearn.preprocessing import StandardScaler,OneHotEncoder,SplineTransformer
from statsmodels.stats.multitest import multipletests
from fish_habitat_amount import C,Y,safe
p=argparse.ArgumentParser();p.add_argument("panel");p.add_argument("out");p.add_argument("--stage",required=True);a=p.parse_args()
o=Path(a.out);o.mkdir(parents=True,exist_ok=True)
z=pd.read_csv(a.panel).reset_index(drop=True)
T=["recurrence","continuity","graph_far20"]
B=C+["within_pixel_variance","variable_draw_share","mean_amount","straight_far20"]+(["observed_fraction"] if "observed_fraction" in z else [])
P=list(itertools.combinations(T,2))
M=[("mean_amount",t) for t in T]
names=lambda pairs:[i+"*"+j for i,j in pairs]
K=names(P);J=names(M)
cols=B+T+["extent","persistent_amount"]
assert z.basin.is_unique and np.isfinite(z[cols+[Y]]).all().all()
R={"stage":a.stage,"n":len(z),"blocks":int(z.block.nunique()),"regions":z.region.value_counts().to_dict(),"status":"INSUFFICIENT","fit":{},"regional":{},"cv":[]}
def save():
    r=safe(R);(o/"summary.json").write_text(json.dumps(r,indent=2,allow_nan=False))
    print("INTERACTION_SUMMARY "+json.dumps({k:v for k,v in r.items() if k!="cv"},allow_nan=False),flush=True)
    print("INTERACTION_CV "+json.dumps([v for v in r["cv"] if v["split"]=="block_cv"],allow_nan=False),flush=True)
    print("INTERACTION_TRANSFER "+json.dumps([v for v in r["cv"] if v["split"]=="leave_realm_out" and (v["candidate"],v["reference"]) in [("additive","mean"),("interactions","additive")]],allow_nan=False),flush=True)
if len(z)<100 or z.block.nunique()<15:
    save();raise SystemExit()
# Global standardized terms, flexible mean and nonlinear additive adjustment;
# no outcome-dependent choice of interactions. Blocks are inferential clusters.
x=(z[cols]-z[cols].mean())/z[cols].std(ddof=0).replace(0,1)
y=(z[Y]-z[Y].mean())/z[Y].std(ddof=0)
for i,j in P+M:x[i+"*"+j]=x[i]*x[j]
for t in ["mean_amount"]+T:
    x[t+"^2"]=x[t]**2;x[t+"^3"]=x[t]**3
nonlin=[t+s for t in ["mean_amount"]+T for s in ["^2","^3"]]
def fit(g,terms,group):
    d=x.loc[g.index,terms].copy()
    if group:d=pd.concat([d,pd.get_dummies(g[group],prefix=group,drop_first=True,dtype=float)],axis=1)
    d=sm.add_constant(d,has_constant="add")
    if len(g)<3*d.shape[1] or g.block.nunique()<15 or np.linalg.matrix_rank(d)!=d.shape[1]:return None
    return sm.OLS(y.loc[g.index],d).fit(cov_type="cluster",cov_kwds={"groups":g.block,"use_correction":True,"df_correction":True},use_t=True)
def report(f,terms):
    if f is None:return {"status":"INSUFFICIENT_OR_RANK"}
    ci=f.conf_int()
    return {"status":"FIT","r2":float(f.rsquared),"terms":{t:{"beta":float(f.params[t]),"ci95":ci.loc[t].tolist(),"p":float(f.pvalues[t])} for t in terms}}
def joint(f,keys):
    if f is None:return None
    q=np.zeros((len(keys),len(f.params)))
    for i,t in enumerate(keys):q[i,f.params.index.get_loc(t)]=1
    w=f.wald_test(q,use_f=True,scalar=True)
    return {"F":float(w.statistic),"p":float(w.pvalue)}
for mode,extra in [("mean_fixed",[]),("three_amounts",["extent","persistent_amount"])]:
    for group in ["region","block_region"]:
        g=z if group=="region" else z[z.groupby(group)[group].transform("size")>=3]
        t=B+T+nonlin+extra
        f=fit(g,t,group);h=fit(g,t+K,group);m=fit(g,t+K+J,group)
        out={"n":len(g),"blocks":int(g.block.nunique()),"additive":report(f,T),"pairwise":report(h,T+K),"mean_moderation":report(m,J),"joint_pairwise":joint(h,K),"joint_mean_moderation":joint(m,J)}
        for label,keys in [("additive",T),("pairwise",K),("mean_moderation",J)]:
            q=out[label]
            if q["status"]=="FIT":
                for k,pv in zip(keys,multipletests([q["terms"][k]["p"] for k in keys],method="holm")[1]):q["terms"][k]["holm_p"]=float(pv)
        R["fit"][mode+":"+group]=out
# Regional heterogeneity: all region-specific coefficients, global SDs,
# allow regions with enough support only. Same full additive specification.
for label,terms,keys in [("additive",B+T+nonlin,T),("pairwise",B+T+nonlin+K,K)]:
    eligible=[];excluded={}
    for r,g in z.groupby("region"):
        d=sm.add_constant(x.loc[g.index,terms],has_constant="add")
        if len(g)>=3*d.shape[1] and g.block.nunique()>=10 and np.linalg.matrix_rank(d)==d.shape[1]:eligible.append(r)
        else:excluded[r]={"n":len(g),"blocks":int(g.block.nunique())}
    out={"eligible":eligible,"excluded":excluded,"tests":{}}
    if len(eligible)>=2:
        g=z[z.region.isin(eligible)];d=sm.add_constant(x.loc[g.index,terms],has_constant="add")
        d=pd.concat([d.mul(g.region.eq(r).astype(float),axis=0).add_prefix(str(i)+":") for i,r in enumerate(eligible)],axis=1)
        f=sm.OLS(y.loc[g.index],d).fit(cov_type="cluster",cov_kwds={"groups":g.block,"use_correction":True,"df_correction":True},use_t=True);ci=f.conf_int()
        for k in keys:
            q=np.zeros((len(eligible)-1,d.shape[1]))
            for i in range(1,len(eligible)):q[i-1,d.columns.get_loc(str(i)+":"+k)]=1;q[i-1,d.columns.get_loc("0:"+k)]=-1
            w=f.wald_test(q,use_f=True,scalar=True)
            out["tests"][k]={"p":float(w.pvalue),"slopes":{r:{"beta":float(f.params[str(i)+":"+k]),"ci95":ci.loc[str(i)+":"+k].tolist()} for i,r in enumerate(eligible)}}
        for k,pv in zip(keys,multipletests([out["tests"][k]["p"] for k in keys],method="holm")[1]):out["tests"][k]["holm_p"]=float(pv)
    R["regional"][label]=out
# All predictions matched; splines for each focal main effect, fold-specific scaling;
# products of standardized scalar terms, with hierarchy respected.
spec={"mean":[],"ordering":T[:2],"graph":[T[2]],"additive":T,"interactions":T+K,"moderation":T+K+J,"three_mean":["extent","persistent_amount"],"three_additive":["extent","persistent_amount"]+T,"three_interactions":["extent","persistent_amount"]+T+K}
spec.update({"without_"+k:[t for t in T if t!=k] for k in T})
contrasts=[("ordering","mean"),("graph","mean"),("additive","mean"),("interactions","additive"),("moderation","interactions"),("three_additive","three_mean"),("three_interactions","three_additive")]+[("additive","without_"+k) for k in T]
alphas=[.1,1,10,100]
def design(tr,te):
    enc=OneHotEncoder(handle_unknown="ignore",sparse_output=False).fit(tr[["region"]])
    e1,e2=enc.transform(tr[["region"]]),enc.transform(te[["region"]]);u,v={},{};raw1,raw2={},{}
    for k in cols:
        sc=StandardScaler().fit(tr[[k]]);h,l=sc.transform(tr[[k]]),sc.transform(te[[k]]);raw1[k],raw2[k]=h,l
        if k in T+["mean_amount","extent","persistent_amount","straight_far20"] and np.unique(h).size>=4:
            sp=SplineTransformer(n_knots=4,degree=3,include_bias=False).fit(h);h,l=sp.transform(h),sp.transform(l)
            sc=StandardScaler().fit(h);h,l=sc.transform(h),sc.transform(l)
        u[k],v[k]=h,l
    for i,j in P+M:
        k=i+"*"+j;h,l=raw1[i]*raw1[j],raw2[i]*raw2[j];sc=StandardScaler().fit(h);u[k],v[k]=sc.transform(h),sc.transform(l)
    return {k:(np.column_stack([e1]+[u[j] for j in B+t]),np.column_stack([e2]+[v[j] for j in B+t])) for k,t in spec.items()}
def predict(tr,te):
    assert not set(tr.block)&set(te.block)
    fold=tr.block.map(lambda k:int(hashlib.sha256(("chronology_interaction_inner:"+str(k)).encode()).hexdigest()[:12],16)%3)
    score={k:np.zeros(len(alphas)) for k in spec};n=0
    for i in range(3):
        u,v=tr[fold.ne(i)],tr[fold.eq(i)]
        if len(u)<30 or len(v)<5:continue
        n+=1
        for k,(h,l) in design(u,v).items():
            for j,alpha in enumerate(alphas):
                pred=Ridge(alpha=alpha).fit(h,u[Y]).predict(l)
                score[k][j]+=pd.Series((pred-v[Y].to_numpy())**2,index=v.index).groupby(v.block).mean().sum()
    if not n:raise ValueError("No eligible inner split")
    return pd.DataFrame({k:Ridge(alpha=alphas[int(np.argmin(score[k]))]).fit(h,tr[Y]).predict(l) for k,(h,l) in design(tr,te).items()},index=te.index)
preds=[]
def score(p,g,split,realm):
    e=p.sub(g[Y],axis=0)**2;by=e.groupby(g.block).mean()
    for c,b in contrasts:
        d=(by[b]-by[c]).to_numpy();ci=np.quantile(np.random.default_rng(193).choice(d,(2000,len(d)),replace=True).mean(axis=1),[.025,.975]).tolist() if len(d)>=10 else [None,None]
        R["cv"].append(dict(split=split,region=realm,n=len(g),blocks=len(d),candidate=c,reference=b,gain=float(d.mean()),ci95=ci,mse_candidate=float(by[c].mean()),mse_reference=float(by[b].mean())))
    q=p.copy();q["basin"]=g.basin;q["block"]=g.block;q["region"]=g.region;q["observed"]=g[Y];q["split"]=split;preds.append(q)
pp=[]
for f in range(5):
    tr,te=z[z.fold.ne(f)],z[z.fold.eq(f)]
    if len(tr)<60 or len(te)<10:continue
    q=predict(tr,te);pp.append(q)
    if f==0:score(q,te,"fixed_fold0","ALL")
if len(pp)==5:score(pd.concat(pp).reindex(z.index),z,"block_cv","ALL")
for realm,g in z.groupby("region"):
    tr=z[~z.region.eq(realm)&~z.block.isin(g.block)]
    if len(tr)>=60 and len(g)>=20:score(predict(tr,g),g,"leave_realm_out",realm)
if preds:pd.concat(preds).to_csv(o/"predictions.csv",index=False)
R["status"]="FIT";save()
