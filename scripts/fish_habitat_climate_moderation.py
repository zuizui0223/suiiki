"""Frozen water chronology panel: climate moderation, matched spatial validation."""
from pathlib import Path
import json,hashlib,itertools
import numpy as np,pandas as pd,statsmodels.api as sm
from sklearn.preprocessing import StandardScaler,OneHotEncoder,SplineTransformer
from sklearn.linear_model import Ridge
from statsmodels.stats.multitest import multipletests
from fish_habitat_amount import C,Y,safe
o=Path("climate_moderation");o.mkdir(exist_ok=True)
early=pd.read_csv("early/chronology_results/pooled_common_panel.csv")
z=pd.read_csv("final/chronology_results/pooled_common_panel.csv")
assert len(z)==558 and len(early)==376 and z.basin.is_unique and early.basin.is_unique
T=["recurrence","continuity","graph_far20"];H=["low_precip","precip_seasonality"]
B=[k for k in C if k not in ["bio12","bio15"]]+H+["within_pixel_variance","variable_draw_share","mean_amount","straight_far20","observed_fraction"]
P=list(itertools.combinations(T,2));M=list(itertools.product(T,H))
kn=lambda a,b:a+"*"+b
I=[kn(*p) for p in P];J=[kn(*p) for p in M]
for g in [early,z]:
    assert (g.bio12>=0).all()
    g["low_precip"]=-np.log1p(g.bio12)
    g["precip_seasonality"]=g.bio15
    assert np.isfinite(g[B+T+[Y]]).all().all()
R={"scope":"BIO12 low annual precipitation proxy, not precipitation/PET aridity; BIO15 precipitation seasonality. 1970-2000 WorldClim; direct water chronology 2022-2024; fixed 558 basins.","n":len(z),"blocks":int(z.block.nunique()),"regions":z.region.value_counts().to_dict(),"fits":{},"cv":[]}
x=(z[B+T]-z[B+T].mean())/z[B+T].std(ddof=0).replace(0,1);y=(z[Y]-z[Y].mean())/z[Y].std(ddof=0)
for a,b in P+M:x[kn(a,b)]=x[a]*x[b]
nl=[]
for k in ["mean_amount","straight_far20"]+T+H:
    for p in [2,3]:
        n=k+"^"+str(p);x[n]=x[k]**p;nl.append(n)
def fit(g,terms,group):
    d=x.loc[g.index,terms].copy()
    d=pd.concat([d,pd.get_dummies(g[group],prefix=group,drop_first=True,dtype=float)],axis=1)
    d=sm.add_constant(d,has_constant="add")
    if len(g)<3*d.shape[1] or g.block.nunique()<15 or np.linalg.matrix_rank(d)!=d.shape[1]:return None
    return sm.OLS(y.loc[g.index],d).fit(cov_type="cluster",cov_kwds={"groups":g.block,"use_correction":True,"df_correction":True},use_t=True)
def joint(f,keys):
    r=np.zeros((len(keys),len(f.params)))
    for i,k in enumerate(keys):r[i,f.params.index.get_loc(k)]=1
    w=f.wald_test(r,use_f=True,scalar=True);return {"p":float(w.pvalue),"F":float(w.statistic)}
def describe(f):
    if f is None:return {"status":"INSUFFICIENT"}
    ci=f.conf_int();out={"status":"FIT","r2":float(f.rsquared),"terms":{k:{"beta":float(f.params[k]),"ci":ci.loc[k].tolist(),"p":float(f.pvalues[k])} for k in J},"joint":joint(f,J),"by_moderator":{h:joint(f,[kn(t,h) for t in T]) for h in H}}
    for k,p in zip(J,multipletests([out["terms"][k]["p"] for k in J],method="holm")[1]):out["terms"][k]["holm_p"]=float(p)
    for k,p in zip(H,multipletests([out["by_moderator"][k]["p"] for k in H],method="holm")[1]):out["by_moderator"][k]["holm_p"]=float(p)
    # Conditional slope at focal predictor mean, other focal predictors and moderator centered.
    out["slopes"]={}
    for t,h in M:
        a=[]
        for q in [.2,.8]:
            val=float(x[h].quantile(q));r=np.zeros(len(f.params));r[f.params.index.get_loc(t)]=1;r[f.params.index.get_loc(kn(t,h))]=val
            v=f.t_test(r);a.append({"quantile":q,"standardized_moderator":val,"beta":float(v.effect.item()),"ci":v.conf_int()[0].tolist()})
        out["slopes"][kn(t,h)]=a
    return out
for group in ["region","block_region"]:
    g=z if group=="region" else z[z.groupby(group)[group].transform("size")>=3]
    for pair in [False,True]:
        f=fit(g,B+T+nl+J+(I if pair else []),group)
        R["fits"][group+(":pairwise" if pair else ":base")]={"n":len(g),"blocks":int(g.block.nunique()),**describe(f)}
spec={"mean":[],"additive":T,"pairwise":T+I,"climate":T+J,"both":T+I+J,"precip":T+[kn(t,H[0]) for t in T],"seasonality":T+[kn(t,H[1]) for t in T]}
contrasts=[("additive","mean"),("pairwise","additive"),("climate","mean"),("climate","additive"),("both","pairwise"),("precip","additive"),("seasonality","additive")]
alphas=[.1,1,10,100]
def design(tr,te,smooth):
    enc=OneHotEncoder(handle_unknown="ignore",sparse_output=False).fit(tr[["region"]]);e1,e2=enc.transform(tr[["region"]]),enc.transform(te[["region"]])
    u,v,r1,r2={},{},{},{}
    for k in B+T:
        sc=StandardScaler().fit(tr[[k]]);a,b=sc.transform(tr[[k]]),sc.transform(te[[k]]);r1[k],r2[k]=a,b
        if smooth and k in T+H+["mean_amount","straight_far20"] and np.unique(a).size>=4:
            sp=SplineTransformer(n_knots=4,degree=3,include_bias=False).fit(a);a,b=sp.transform(a),sp.transform(b);sc=StandardScaler().fit(a);a,b=sc.transform(a),sc.transform(b)
        u[k],v[k]=a,b
    for i,j in P+M:
        a,b=r1[i]*r1[j],r2[i]*r2[j];sc=StandardScaler().fit(a);u[kn(i,j)],v[kn(i,j)]=sc.transform(a),sc.transform(b)
    return {k:(np.column_stack([e1]+[u[j] for j in B+t]),np.column_stack([e2]+[v[j] for j in B+t])) for k,t in spec.items()}
def predict(tr,te,smooth):
    assert not set(tr.block)&set(te.block) and not set(tr.basin)&set(te.basin)
    fold=tr.block.map(lambda k:int(hashlib.sha256(("climate_mod_v1:"+str(k)).encode()).hexdigest()[:12],16)%3)
    scores={k:np.zeros(len(alphas)) for k in spec};n=0
    for i in range(3):
        u,v=tr[fold.ne(i)],tr[fold.eq(i)]
        if len(u)<30 or len(v)<5:continue
        n+=1
        for k,(a,b) in design(u,v,smooth).items():
            for j,alpha in enumerate(alphas):
                p=Ridge(alpha=alpha).fit(a,u[Y]).predict(b);scores[k][j]+=pd.Series((p-v[Y].to_numpy())**2,index=v.index).groupby(v.block).mean().sum()
    assert n
    return pd.DataFrame({k:Ridge(alpha=alphas[int(np.argmin(scores[k]))]).fit(a,tr[Y]).predict(b) for k,(a,b) in design(tr,te,smooth).items()},index=te.index)
preds=[]
def score(p,g,split,smooth,train):
    e=p.sub(g[Y],axis=0)**2;q=p.copy();q["basin"]=g.basin;q["block"]=g.block;q["region"]=g.region;q["observed"]=g[Y];q["split"]=split;q["smooth"]=smooth;preds.append(q)
    groups=[("ALL",g)]
    if split=="block_cv":
        for h in H:
            for label,sel in [("low",g[h]<=g[h].quantile(.33)),("high",g[h]>=g[h].quantile(.67))]:groups.append((h+":"+label,g[sel]))
    for group,h in groups:
        by=e.loc[h.index].groupby(h.block).mean()
        for a,b in contrasts:
            d=(by[b]-by[a]).to_numpy();ci=np.quantile(np.random.default_rng(193).choice(d,(3000,len(d)),replace=True).mean(axis=1),[.025,.975]).tolist() if len(d)>=10 else [None,None]
            R["cv"].append(dict(split=split,group=group,smooth=smooth,n=len(h),blocks=len(d),train=train,candidate=a,reference=b,gain=float(d.mean()),ci95=ci,mse_candidate=float(by[a].mean()),mse_reference=float(by[b].mean())))
fresh=z[~z.basin.isin(early.basin)];disjoint=fresh[~fresh.block.isin(early.block)]
assert len(fresh)==182 and len(disjoint)==141
for smooth in [False,True]:
    pp=[]
    for f in range(5):
        tr,te=z[z.fold.ne(f)],z[z.fold.eq(f)]
        if len(tr)>=60 and len(te)>=10:pp.append(predict(tr,te,smooth))
    if len(pp)==5:score(pd.concat(pp).reindex(z.index),z,"block_cv",smooth,None)
    score(predict(early,disjoint,smooth),disjoint,"late_disjoint",smooth,len(early))
    tr=early[~early.block.isin(fresh.block)];score(predict(tr,fresh,smooth),fresh,"late_purged",smooth,len(tr))
    for r,g in z.groupby("region"):
        tr=z[~z.region.eq(r)&~z.block.isin(g.block)]
        if len(tr)>=60 and len(g)>=20:score(predict(tr,g,smooth),g,"leave_realm:"+r,smooth,len(tr))
pd.concat(preds).to_csv(o/"predictions.csv",index=False)
r=safe(R);(o/"summary.json").write_text(json.dumps(r,indent=2,allow_nan=False))
print("CLIMATE_FITS "+json.dumps({k:v for k,v in r.items() if k!="cv"}),flush=True)
print("CLIMATE_CV "+json.dumps([v for v in r["cv"] if v["group"]=="ALL" and not v["split"].startswith("leave_realm")]),flush=True)
print("CLIMATE_CONTEXT "+json.dumps([v for v in r["cv"] if v["smooth"] and v["candidate"]=="climate" and v["reference"]=="additive" and (v["group"]!="ALL" or v["split"].startswith("leave_realm"))]),flush=True)
