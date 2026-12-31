"""Separate observed dry/wet spell persistence on the frozen chronology basins."""
from pathlib import Path
import json,hashlib,itertools
import numpy as np,pandas as pd,statsmodels.api as sm
from sklearn.linear_model import Ridge
from sklearn.preprocessing import StandardScaler,OneHotEncoder,SplineTransformer
from statsmodels.stats.multitest import multipletests
from fish_habitat_amount import C,Y,safe
o=Path("spell_matched");o.mkdir(exist_ok=True)
early_frame=pd.read_csv("input/early_spell_panel.csv")
full_frame=pd.read_csv("input/full_spell_panel.csv")
def qualify(g,h,n):
    return g[(g["dry"+str(h)+"_n"]>=n)&(g["wet"+str(h)+"_n"]>=n)&(g["dry"+str(h)+"_draws"]>=3)&(g["wet"+str(h)+"_draws"]>=3)].copy().reset_index(drop=True)
z=full_frame.copy();e=early_frame.copy()
for h in [2,3,6]:
    z=qualify(z,h,12);e=qualify(e,h,12)
early=early_frame
assert len(z)==541 and len(e)==365
R={"scope":"conditional persistence of same observed dry or wet state for 2,3,6 consecutive calendar months; complete windows only; no imputation; not estimated mean complete spell length. Window counts include overlapping windows and sampled draws; basin is analysis unit. Early uses original 16 shards only.","frames":{},"fits":{},"cv":[]}
B=[k for k in C if k!="bio12"]+["low_precip","within_pixel_variance","variable_draw_share","mean_amount","mean_fraction","straight_far20","observed_fraction"]
for g in [z,e]:g["low_precip"]=-np.log1p(g.bio12)
# primary 3 months, alternative 2/6; stricter window counts for sensitivity.
for h,n in [(2,12),(3,12),(6,12)]:
    zz=qualify(z,h,n);ee=qualify(e,h,n)
    key=f"{h}m_n{n}";R["frames"][key]={"n":len(zz),"early":len(ee),"blocks":int(zz.block.nunique()),"regions":zz.region.value_counts().to_dict(),"dry_n":zz[f"dry{h}_n"].quantile([0,.25,.5,.75,1]).to_dict(),"wet_n":zz[f"wet{h}_n"].quantile([0,.25,.5,.75,1]).to_dict()}
    T=[f"dry{h}",f"wet{h}","graph_far20"];D,W,G=T;I=[D+"*"+G,W+"*"+G,D+"*"+W]
    cols=B+T+["recurrence","continuity"]
    assert np.isfinite(zz[cols+[Y]]).all().all()
    x=(zz[cols]-zz[cols].mean())/zz[cols].std(ddof=0).replace(0,1);y=(zz[Y]-zz[Y].mean())/zz[Y].std(ddof=0)
    for a,b in [(D,G),(W,G),(D,W)]:x[a+"*"+b]=x[a]*x[b]
    nl=[]
    for k in ["mean_amount","mean_fraction","straight_far20"]+T:
        for p in [2,3]:
            j=k+"^"+str(p);x[j]=x[k]**p;nl.append(j)
    def fit(g,terms,group):
        d=x.loc[g.index,terms].copy();d=pd.concat([d,pd.get_dummies(g[group],prefix=group,drop_first=True,dtype=float)],axis=1);d=sm.add_constant(d,has_constant="add")
        if len(g)<3*d.shape[1] or g.block.nunique()<15 or np.linalg.matrix_rank(d)!=d.shape[1]:return {"status":"INSUFFICIENT","n":len(g)}
        f=sm.OLS(y.loc[g.index],d).fit(cov_type="cluster",cov_kwds={"groups":g.block,"use_correction":True,"df_correction":True},use_t=True)
        ci=f.conf_int();ks=[k for k in T+I if k in f.params];r={"status":"FIT","n":len(g),"blocks":int(g.block.nunique()),"r2":float(f.rsquared),"terms":{k:{"beta":float(f.params[k]),"ci":ci.loc[k].tolist(),"p":float(f.pvalues[k])} for k in ks}}
        if all(k in ks for k in I):
            for k,pv in zip(I,multipletests([r["terms"][k]["p"] for k in I],method="holm")[1]):r["terms"][k]["holm_p"]=float(pv)
            q=np.zeros((len(I),len(f.params)))
            for i,k in enumerate(I):q[i,f.params.index.get_loc(k)]=1
            r["joint_p"]=float(f.wald_test(q,use_f=True,scalar=True).pvalue)
            r["dry_slopes"]=[]
            for q in [.2,.8]:
                v=float(x[G].quantile(q));a=np.zeros(len(f.params));a[f.params.index.get_loc(D)]=1;a[f.params.index.get_loc(D+"*"+G)]=v
                t=f.t_test(a);r["dry_slopes"].append({"isolation_quantile":q,"beta":float(t.effect.item()),"ci":t.conf_int()[0].tolist()})
        return r
    for group in ["region","block_region"]:
        gg=zz if group=="region" else zz[zz.groupby(group)[group].transform("size")>=3]
        for mode,terms in [("additive",B+T+nl),("interactions",B+T+nl+I),("beyond_lag",B+T+nl+I+["recurrence","continuity"])]:
            R["fits"][key+":"+group+":"+mode]=fit(gg,terms,group)
    # all horizons fitted on the same intersected basin frame
    # Region-specific interactions with globally scaled variables, simpler linear fit to avoid overfitting.
    regional={}
    for realm,g in zz.groupby("region"):
        d=sm.add_constant(x.loc[g.index,B+T+I],has_constant="add")
        if len(g)<3*d.shape[1] or g.block.nunique()<10 or np.linalg.matrix_rank(d)!=d.shape[1]:regional[realm]={"n":len(g),"blocks":int(g.block.nunique()),"status":"INSUFFICIENT"};continue
        f=sm.OLS(y.loc[g.index],d).fit(cov_type="cluster",cov_kwds={"groups":g.block},use_t=True);k=D+"*"+G;regional[realm]={"n":len(g),"blocks":int(g.block.nunique()),"beta":float(f.params[k]),"ci":f.conf_int().loc[k].tolist(),"p":float(f.pvalues[k])}
    R["regional:"+key]=regional
    spec={"mean":[],"lag":["recurrence","continuity",G],"dry":[D,G],"wet":[W,G],"additive":T,"dry_interaction":T+[I[0]],"all_interactions":T+I,"lag_spells":T+["recurrence","continuity"],"lag_spells_interaction":T+["recurrence","continuity"]+[I[0]],"lag_dry_interaction":T+["recurrence","continuity"]+I}
    contrasts=[("dry","mean"),("wet","mean"),("additive","mean"),("dry_interaction","additive"),("dry_interaction","mean"),("all_interactions","dry_interaction"),("lag_spells","lag"),("lag_spells_interaction","lag_spells"),("lag_dry_interaction","lag")]
    alphas=[.1,1,10,100]
    def design(tr,te,smooth):
        enc=OneHotEncoder(handle_unknown="ignore",sparse_output=False).fit(tr[["region"]]);e1,e2=enc.transform(tr[["region"]]),enc.transform(te[["region"]])
        u,v,r1,r2={},{},{},{}
        for k in cols:
            sc=StandardScaler().fit(tr[[k]]);a,b=sc.transform(tr[[k]]),sc.transform(te[[k]]);r1[k],r2[k]=a,b
            if smooth and k in T+["mean_amount","mean_fraction","straight_far20","recurrence","continuity"] and np.unique(a).size>=4:
                sp=SplineTransformer(n_knots=4,degree=3,include_bias=False).fit(a);a,b=sp.transform(a),sp.transform(b);sc=StandardScaler().fit(a);a,b=sc.transform(a),sc.transform(b)
            u[k],v[k]=a,b
        for a,b in [(D,G),(W,G),(D,W)]:
            f,g=r1[a]*r1[b],r2[a]*r2[b];sc=StandardScaler().fit(f);u[a+"*"+b],v[a+"*"+b]=sc.transform(f),sc.transform(g)
        return {k:(np.column_stack([e1]+[u[j] for j in B+t]),np.column_stack([e2]+[v[j] for j in B+t])) for k,t in spec.items()}
    def predict(tr,te,smooth):
        assert not set(tr.block)&set(te.block) and not set(tr.basin)&set(te.basin)
        fold=tr.block.map(lambda k:int(hashlib.sha256(("spell_inner_v1:"+str(k)).encode()).hexdigest()[:12],16)%3)
        scores={k:np.zeros(len(alphas)) for k in spec};nn=0
        for i in range(3):
            u,v=tr[fold.ne(i)],tr[fold.eq(i)]
            if len(u)<30 or len(v)<5:continue
            nn+=1
            for k,(a,b) in design(u,v,smooth).items():
                for j,alpha in enumerate(alphas):
                    p=Ridge(alpha=alpha).fit(a,u[Y]).predict(b);scores[k][j]+=pd.Series((p-v[Y].to_numpy())**2,index=v.index).groupby(v.block).mean().sum()
        assert nn
        return pd.DataFrame({k:Ridge(alpha=alphas[int(np.argmin(scores[k]))]).fit(a,tr[Y]).predict(b) for k,(a,b) in design(tr,te,smooth).items()},index=te.index)
    preds=[]
    def score(p,g,split,smooth,train):
        e0=p.sub(g[Y],axis=0)**2;q=p.copy();q["basin"]=g.basin;q["block"]=g.block;q["region"]=g.region;q["observed"]=g[Y];q["split"]=split;q["smooth"]=smooth;preds.append(q)
        by=e0.groupby(g.block).mean()
        for a,b in contrasts:
            d=(by[b]-by[a]).to_numpy();ci=np.quantile(np.random.default_rng(193).choice(d,(3000,len(d)),replace=True).mean(axis=1),[.025,.975]).tolist() if len(d)>=10 else [None,None]
            R["cv"].append(dict(horizon=key,split=split,smooth=smooth,n=len(g),blocks=len(d),train=train,candidate=a,reference=b,gain=float(d.mean()),ci95=ci,mse_candidate=float(by[a].mean()),mse_reference=float(by[b].mean())))
    fresh=zz[~zz.basin.isin(early.basin)];disjoint=fresh[~fresh.block.isin(early.block)]
    for smooth in [False,True]:
        pp=[]
        for f in range(5):
            tr,te=zz[zz.fold.ne(f)],zz[zz.fold.eq(f)]
            if len(tr)>=60 and len(te)>=10:pp.append(predict(tr,te,smooth))
        if len(pp)==5:score(pd.concat(pp).reindex(zz.index),zz,"block_cv",smooth,None)
        if len(disjoint)>=10:score(predict(ee,disjoint,smooth),disjoint,"late_disjoint",smooth,len(ee))
        tr=ee[~ee.block.isin(fresh.block)]
        if len(tr)>=60 and len(fresh)>=10:score(predict(tr,fresh,smooth),fresh,"late_purged",smooth,len(tr))
        for realm,g in zz.groupby("region"):
            tr=zz[~zz.region.eq(realm)&~zz.block.isin(g.block)]
            if len(tr)>=60 and len(g)>=20:score(predict(tr,g,smooth),g,"leave_realm:"+realm,smooth,len(tr))
    if preds:pd.concat(preds).to_csv(o/("predictions_"+key+".csv"),index=False)
r=safe(R);(o/"summary.json").write_text(json.dumps(r,indent=2,allow_nan=False))
print("SPELL_FRAME "+json.dumps(r["frames"]),flush=True)
print("SPELL_FITS "+json.dumps(r["fits"]),flush=True)
print("SPELL_REGION "+json.dumps({k:v for k,v in r.items() if k.startswith("regional:")}),flush=True)
print("SPELL_CV "+json.dumps([v for v in r["cv"] if not v["split"].startswith("leave_realm")]),flush=True)
print("SPELL_TRANSFER "+json.dumps([v for v in r["cv"] if v["split"].startswith("leave_realm") and v["candidate"]=="dry_interaction" and v["reference"]=="additive"]),flush=True)
