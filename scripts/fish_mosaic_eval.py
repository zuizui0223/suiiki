"""Common-support prediction and inference for water mosaics or network endpoints."""
from pathlib import Path
import hashlib,json
import numpy as np,pandas as pd,statsmodels.api as sm
from sklearn.preprocessing import StandardScaler,OneHotEncoder,SplineTransformer
from sklearn.linear_model import Ridge
from statsmodels.stats.multitest import multipletests
from fish_habitat_amount import C,Y,safe
def evaluate(z,e,base,terms,pairs,spec,contrasts,out,scope):
    out=Path(out);out.mkdir(exist_ok=True)
    kn=lambda a,b:a+"*"+b
    I=[kn(*p) for p in pairs];cols=list(dict.fromkeys(base+terms))
    z=z.replace([np.inf,-np.inf],np.nan).dropna(subset=cols+[Y]).reset_index(drop=True)
    e=e.replace([np.inf,-np.inf],np.nan).dropna(subset=cols+[Y]).reset_index(drop=True)
    R={"scope":scope,"n":len(z),"early":len(e),"blocks":int(z.block.nunique()),"regions":z.region.value_counts().to_dict(),"fits":{},"cv":[]}
    z.to_csv(out/"full_common.csv",index=False);e.to_csv(out/"early_common.csv",index=False)
    if len(z)<100 or z.block.nunique()<15:
        R["status"]="INSUFFICIENT";(out/"summary.json").write_text(json.dumps(safe(R),indent=2));print("MOSAIC_FRAME "+json.dumps(safe(R)));return
    x=(z[cols]-z[cols].mean())/z[cols].std(ddof=0).replace(0,1);y=(z[Y]-z[Y].mean())/z[Y].std(ddof=0)
    for a,b in pairs:x[kn(a,b)]=x[a]*x[b]
    nl=[]
    for k in ["mean_amount","mean_fraction"]+terms:
        if k not in x or x[k].nunique()<5:continue
        for p in [2,3]:
            n=k+"^"+str(p);x[n]=x[k]**p;nl.append(n)
    def fit(g,keys,group):
        d=x.loc[g.index,keys].copy();d=pd.concat([d,pd.get_dummies(g[group],prefix=group,drop_first=True,dtype=float)],axis=1);d=sm.add_constant(d,has_constant="add")
        if len(g)<3*d.shape[1] or g.block.nunique()<15 or np.linalg.matrix_rank(d)!=d.shape[1]:return {"status":"INSUFFICIENT_OR_RANK","n":len(g),"parameters":d.shape[1]}
        f=sm.OLS(y.loc[g.index],d).fit(cov_type="cluster",cov_kwds={"groups":g.block,"use_correction":True,"df_correction":True},use_t=True);ci=f.conf_int();ks=[k for k in terms+I if k in f.params];r={"status":"FIT","n":len(g),"blocks":int(g.block.nunique()),"r2":float(f.rsquared),"terms":{k:{"beta":float(f.params[k]),"ci":ci.loc[k].tolist(),"p":float(f.pvalues[k])} for k in ks}}
        for k,p in zip(ks,multipletests([r["terms"][k]["p"] for k in ks],method="holm")[1]):r["terms"][k]["holm_p"]=float(p)
        return r
    for group in ["region","block_region"]:
        g=z if group=="region" else z[z.groupby(group)[group].transform("size")>=3]
        for mode,keys in [("linear",cols),("nonlinear",cols+nl),("interactions",cols+nl+I)]:
            R["fits"][group+":"+mode]=fit(g,keys,group)
    alphas=[.1,1,10,100]
    def design(tr,te,smooth):
        enc=OneHotEncoder(handle_unknown="ignore",sparse_output=False).fit(tr[["region"]]);e1,e2=enc.transform(tr[["region"]]),enc.transform(te[["region"]]);u,v,r1,r2={},{},{},{}
        for k in cols:
            sc=StandardScaler().fit(tr[[k]]);a,b=sc.transform(tr[[k]]),sc.transform(te[[k]]);r1[k],r2[k]=a,b
            if smooth and k in terms+["mean_amount","mean_fraction","straight_far20","graph_far20","dry6","wet3","recurrence","continuity"] and np.unique(a).size>=4:
                sp=SplineTransformer(n_knots=4,degree=3,include_bias=False).fit(a);a,b=sp.transform(a),sp.transform(b);sc=StandardScaler().fit(a);a,b=sc.transform(a),sc.transform(b)
            u[k],v[k]=a,b
        for i,j in pairs:
            a,b=r1[i]*r1[j],r2[i]*r2[j];sc=StandardScaler().fit(a);u[kn(i,j)],v[kn(i,j)]=sc.transform(a),sc.transform(b)
        return {k:(np.column_stack([e1]+[u[j] for j in base+t]),np.column_stack([e2]+[v[j] for j in base+t])) for k,t in spec.items()}
    def predict(tr,te,smooth):
        assert not set(tr.block)&set(te.block) and not set(tr.basin)&set(te.basin)
        fold=tr.block.map(lambda k:int(hashlib.sha256(("mosaic_inner_v1:"+str(k)).encode()).hexdigest()[:12],16)%3);scores={k:np.zeros(len(alphas)) for k in spec};nn=0
        for i in range(3):
            a,b=tr[fold.ne(i)],tr[fold.eq(i)]
            if len(a)<30 or len(b)<5:continue
            nn+=1
            for k,(h,l) in design(a,b,smooth).items():
                for j,alpha in enumerate(alphas):
                    p=Ridge(alpha=alpha).fit(h,a[Y]).predict(l);scores[k][j]+=pd.Series((p-b[Y].to_numpy())**2,index=b.index).groupby(b.block).mean().sum()
        if not nn:return None
        return pd.DataFrame({k:Ridge(alpha=alphas[int(np.argmin(scores[k]))]).fit(h,tr[Y]).predict(l) for k,(h,l) in design(tr,te,smooth).items()},index=te.index)
    preds=[]
    def score(p,g,split,smooth,train):
        if p is None:return
        err=p.sub(g[Y],axis=0)**2;by=err.groupby(g.block).mean();q=p.copy();q["basin"]=g.basin;q["block"]=g.block;q["region"]=g.region;q["observed"]=g[Y];q["split"]=split;q["smooth"]=smooth;preds.append(q)
        for a,b in contrasts:
            d=(by[b]-by[a]).to_numpy();ci=np.quantile(np.random.default_rng(193).choice(d,(3000,len(d)),replace=True).mean(axis=1),[.025,.975]).tolist() if len(d)>=10 else [None,None]
            R["cv"].append(dict(split=split,smooth=smooth,n=len(g),blocks=len(d),train=train,candidate=a,reference=b,gain=float(d.mean()),ci95=ci,mse_candidate=float(by[a].mean()),mse_reference=float(by[b].mean())))
    # Define late tranche by original frozen 376, not by model qualification.
    early_original=pd.read_csv("spell_input/early_spell_panel.csv")
    late=z[~z.basin.isin(early_original.basin)];disjoint=late[~late.block.isin(early_original.block)]
    for smooth in [False,True]:
        pp=[]
        for f in range(5):
            tr,te=z[z.fold.ne(f)],z[z.fold.eq(f)]
            if len(tr)>=60 and len(te)>=10:
                p=predict(tr,te,smooth)
                if p is not None:pp.append(p)
        if len(pp)==5:score(pd.concat(pp).reindex(z.index),z,"block_cv",smooth,None)
        if len(e)>=60 and len(disjoint)>=10:score(predict(e,disjoint,smooth),disjoint,"late_disjoint",smooth,len(e))
        tr=e[~e.block.isin(late.block)]
        if len(tr)>=60 and len(late)>=10:score(predict(tr,late,smooth),late,"late_purged",smooth,len(tr))
        for realm,g in z.groupby("region"):
            tr=z[~z.region.eq(realm)&~z.block.isin(g.block)]
            if len(tr)>=60 and len(g)>=20:score(predict(tr,g,smooth),g,"leave_realm:"+realm,smooth,len(tr))
    if preds:pd.concat(preds).to_csv(out/"predictions.csv",index=False)
    r=safe(R);(out/"summary.json").write_text(json.dumps(r,indent=2,allow_nan=False))
    print("MOSAIC_FRAME "+json.dumps({k:v for k,v in r.items() if k not in ["fits","cv"]}),flush=True)
    print("MOSAIC_FITS "+json.dumps(r["fits"]),flush=True)
    print("MOSAIC_CV "+json.dumps([v for v in r["cv"] if not v["split"].startswith("leave_realm")]),flush=True)
    print("MOSAIC_TRANSFER "+json.dumps([v for v in r["cv"] if v["split"].startswith("leave_realm") and v["smooth"]]),flush=True)
