"""Matched-support, equally flexible comparison and regional slope heterogeneity."""
import argparse,hashlib,json
from pathlib import Path
import numpy as np,pandas as pd,statsmodels.api as sm
from sklearn.linear_model import Ridge
from sklearn.preprocessing import StandardScaler,OneHotEncoder,SplineTransformer
from statsmodels.stats.multitest import multipletests
from fish_habitat_amount import A,C,Y,safe
def run(path,direct,out):
    z=pd.read_csv(path).reset_index(drop=True)
    base=C+(["within_pixel_variance","variable_draw_share"] if direct else [])
    target=["persistent_amount","recurrence"]+(["continuity"] if direct else [])+["graph_far20"]
    full=A+["recurrence"]+(["continuity"] if direct else [])+["graph_far20","straight_far20"]
    cols=base+full
    assert z.basin.is_unique and np.isfinite(z[cols+[Y]]).all().all()
    spec={"controls":[],"extent":[A[0]],"mean":[A[1]],"persistent":[A[2]],"three":A,"full":full}
    spec.update({"without_"+k:[x for x in full if x!=k] for k in target})
    spec["without_both_distances"]=[x for x in full if x not in ["graph_far20","straight_far20"]]
    contrasts=[("extent","controls"),("mean","controls"),("persistent","controls"),("mean","extent"),("persistent","mean"),("three","mean"),("full","mean"),("full","three")]+[("full","without_"+k) for k in target]+[("full","without_both_distances")]
    out.mkdir(parents=True,exist_ok=True)
    report={"n":len(z),"blocks":int(z.block.nunique()),"regions":z.region.value_counts().to_dict(),"direct":direct,"cv":[],"regional":{}}
    if len(z)<100 or z.block.nunique()<15:
        report["status"]="INSUFFICIENT";(out/"summary.json").write_text(json.dumps(safe(report)));print("FAIR_SUMMARY "+json.dumps(safe(report)));return
    alphas=[.1,1.,10.,100.]
    def design(tr,te,smooth):
        enc=OneHotEncoder(handle_unknown="ignore",sparse_output=False).fit(tr[["region"]])
        e1,e2=enc.transform(tr[["region"]]),enc.transform(te[["region"]])
        a,b={},{}
        for k in cols:
            sc=StandardScaler().fit(tr[[k]]);x,y=sc.transform(tr[[k]]),sc.transform(te[[k]])
            if smooth and k not in base and np.unique(x).size>=4:
                sp=SplineTransformer(n_knots=4,degree=3,include_bias=False).fit(x)
                x,y=sp.transform(x),sp.transform(y)
                sc=StandardScaler().fit(x);x,y=sc.transform(x),sc.transform(y)
            a[k],b[k]=x,y
        return {k:(np.column_stack([e1]+[a[j] for j in base+v]),np.column_stack([e2]+[b[j] for j in base+v])) for k,v in spec.items()}
    def predict(tr,te,smooth):
        assert not set(tr.block)&set(te.block)
        fold=tr.block.map(lambda k:int(hashlib.sha256(("fair_inner_v1:"+str(k)).encode()).hexdigest()[:12],16)%3)
        score={k:np.zeros(len(alphas)) for k in spec};nb=0
        for i in range(3):
            u,v=tr[fold.ne(i)],tr[fold.eq(i)]
            if len(u)<30 or len(v)<5:continue
            d=design(u,v,smooth);nb+=v.block.nunique()
            for k,(a,b) in d.items():
                for j,alpha in enumerate(alphas):
                    p=Ridge(alpha=alpha).fit(a,u[Y]).predict(b)
                    score[k][j]+=pd.Series((p-v[Y].to_numpy())**2,index=v.index).groupby(v.block).mean().sum()
        assert nb>0
        d=design(tr,te,smooth)
        p={k:Ridge(alpha=alphas[int(np.argmin(score[k]))]).fit(a,tr[Y]).predict(b) for k,(a,b) in d.items()}
        return pd.DataFrame(p,index=te.index)
    predictions=[]
    def score(p,g,split,realm,smooth):
        e=p.sub(g[Y],axis=0)**2
        by=e.groupby(g.block).mean()
        for a,b in contrasts:
            d=(by[b]-by[a]).to_numpy()
            ci=np.quantile(np.random.default_rng(193).choice(d,(2000,len(d)),replace=True).mean(axis=1),[.025,.975]).tolist() if len(d)>=10 else [None,None]
            report["cv"].append(dict(split=split,region=realm,smooth=smooth,n=len(g),blocks=len(d),candidate=a,reference=b,gain=float(d.mean()),ci95=ci,mse_candidate=float(by[a].mean()),mse_reference=float(by[b].mean())))
        q=p.copy();q["basin"]=g.basin;q["block"]=g.block;q["region"]=g.region;q["observed"]=g[Y];q["split"]=split;q["smooth"]=smooth;predictions.append(q)
    for smooth in [False,True]:
        p=[]
        for f in range(5):
            tr,te=z[z.fold.ne(f)],z[z.fold.eq(f)]
            if len(tr)>=60 and len(te)>=10:
                q=predict(tr,te,smooth);p.append(q)
                if f==0:score(q,te,"fixed_fold0","ALL",smooth)
        if len(p)==5:score(pd.concat(p).reindex(z.index),z,"block_cv","ALL",smooth)
        for realm,g in z.groupby("region"):
            tr=z[~z.region.eq(realm)&~z.block.isin(g.block)]
            if len(tr)>=60 and len(g)>=20:score(predict(tr,g,smooth),g,"leave_realm_out",realm,smooth)
    if predictions:pd.concat(predictions).to_csv(out/"predictions.csv",index=False)
    # Fully region-specific linear fits, using global SDs and shared cluster covariance.
    # Include only regions individually identifiable before joint tests; record exclusions.
    x=z[cols];sd=x.std(ddof=0);x=(x-x.mean())/sd.where(sd>1e-12,1)
    y=(z[Y]-z[Y].mean())/z[Y].std(ddof=0)
    eligible=[];excluded={}
    for r,g in z.groupby("region"):
        xx=sm.add_constant(x.loc[g.index],has_constant="add")
        if len(g)>=3*xx.shape[1] and g.block.nunique()>=10 and np.linalg.matrix_rank(xx)==xx.shape[1]:eligible.append(r)
        else:excluded[r]={"n":len(g),"blocks":int(g.block.nunique())}
    report["regional"]={"eligible":eligible,"excluded":excluded,"scale":"global SD x and y; cluster-robust; region-specific controls"}
    if len(eligible)>=2:
        keep=z.region.isin(eligible);g=z[keep];xx=sm.add_constant(x[keep],has_constant="add")
        mats=[]
        for i,r in enumerate(eligible):
            a=xx.mul(g.region.eq(r).astype(float),axis=0);a.columns=[str(i)+":"+k for k in a.columns];mats.append(a)
        d=pd.concat(mats,axis=1)
        f=sm.OLS(y[keep],d).fit(cov_type="cluster",cov_kwds={"groups":g.block,"use_correction":True,"df_correction":True},use_t=True)
        tests={};ci=f.conf_int()
        for k in target:
            rr=np.zeros((len(eligible)-1,d.shape[1]))
            for i in range(1,len(eligible)):
                rr[i-1,d.columns.get_loc(str(i)+":"+k)]=1;rr[i-1,d.columns.get_loc("0:"+k)]=-1
            w=f.wald_test(rr,use_f=True,scalar=True)
            tests[k]={"p":float(w.pvalue),"F":float(w.statistic),"slopes":{r:{"beta":float(f.params[str(i)+":"+k]),"ci95":ci.loc[str(i)+":"+k].tolist()} for i,r in enumerate(eligible)}}
        for k,p in zip(tests,multipletests([v["p"] for v in tests.values()],method="holm")[1]):tests[k]["holm_p"]=float(p)
        report["regional"]["tests"]=tests
    report["status"]="FIT"
    report=safe(report);(out/"summary.json").write_text(json.dumps(report,indent=2,allow_nan=False))
    print("FAIR_SUMMARY "+json.dumps({k:v for k,v in report.items() if k!="cv"},allow_nan=False),flush=True)
    print("FAIR_CV "+json.dumps([v for v in report["cv"] if v["split"]=="block_cv"],allow_nan=False),flush=True)
    print("FAIR_TRANSFER "+json.dumps([v for v in report["cv"] if v["split"]=="leave_realm_out" and v["smooth"] and v["candidate"]=="full" and v["reference"]=="mean"],allow_nan=False),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("panel");p.add_argument("output");p.add_argument("--direct",action="store_true");a=p.parse_args();run(a.panel,a.direct,Path(a.output))
