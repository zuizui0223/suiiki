"""Audit-only verification of frozen static OLS and geographically disjoint richness results.
Input is the original archived panel + early cohort and v0.7 result tables.
No result selection, no new ecological hypotheses, no republished input panel.
"""
from pathlib import Path
import argparse, json
import numpy as np
import pandas as pd
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
from sklearn.linear_model import Ridge

B=["log_area","abs_lat","bio1","bio4","bio15","log_river_density","stable_snap_coverage","dynamic_snap_coverage","low_precip","coverage","observed_fraction","within_pixel_variance","variable_draw_share","dry6_null","wet3_null","interannual_variance","mean_amount","mean_fraction"]
T=["recurrence","continuity","dry6_excess","wet3_excess","calendar_excess"]
S=["straight_far20","graph_far20"]
I=[("calendar_excess","graph_far20"),("dry6_excess","graph_far20"),("wet3_excess","graph_far20")]
MODELS={"M1_amount":(B,[]),"M2_time":(B+T,[]),"M3_isolation":(B+T+S,[]),"M3i_interaction":(B+T+S,I)}
Y=["richness","native_richness","all_fdis","locomotion_fdis","feeding_fdis","all_ses","locomotion_ses","feeding_ses","local_nnd_ses","red_ses","unique_ses"]
EXTRA={"rich_minus_loco":("richness","locomotion_fdis"),"loco_minus_feeding":("locomotion_fdis","feeding_fdis"),"red_minus_unique":("red_ses","unique_ses")}
FOCAL=set(["mean_amount","mean_fraction"]+T+S+[x+"*"+z for x,z in I])
COVER_TERMS=set(["mean_amount","mean_fraction"]+T+S+["calendar_excess*graph_far20"])
COVER_Y=["native_richness","richness","all_fdis","locomotion_fdis","feeding_fdis","local_nnd_ses","rich_minus_loco","red_minus_unique","log_native_species"]

def design(ref,d,cols,pairs,realm=False):
    mu=ref[cols].mean(); sd=ref[cols].std(ddof=0).replace(0,1)
    a=(ref[cols]-mu)/sd; b=(d[cols]-mu)/sd
    for x,y in pairs:
        k=x+"*"+y
        a[k]=a[x]*a[y];b[k]=b[x]*b[y]
        m=a[k].mean(); z=a[k].std(ddof=0)
        if z<1e-10:z=1
        a[k]=(a[k]-m)/z;b[k]=(b[k]-m)/z
    if realm:
        for reg in sorted(ref.region.unique()):
            a["realm:"+reg]=ref.region.eq(reg).astype(float)
            b["realm:"+reg]=d.region.eq(reg).astype(float)
    return a,b

def outcome(ref,d,k):
    if k in EXTRA:
        a,b=EXTRA[k]
        return outcome(ref,d,a)-outcome(ref,d,b)
    return (d[k]-ref[k].mean())/ref[k].std(ddof=0)

def fit(ref,d,cols,pairs,name,k):
    X=design(ref,d,cols,pairs)[1]
    X=X.loc[:,X.std()>1e-10]
    X=pd.concat([X,pd.get_dummies(d.region,drop_first=True,dtype=float)],axis=1)
    X=sm.add_constant(X,has_constant="add")
    if len(d)<X.shape[1]+8 or d.block.nunique()<5 or np.linalg.matrix_rank(X)!=X.shape[1]:return None
    f=sm.OLS(outcome(ref,d,k),X).fit(cov_type="cluster",cov_kwds={"groups":d.block},use_t=True)
    ci=f.conf_int()
    rows=[dict(model=name,outcome=k,term=t,beta=float(f.params[t]),lo=float(ci.loc[t,0]),hi=float(ci.loc[t,1]),p=float(f.pvalues[t])) for t in cols+[x+"*"+y for x,y in pairs] if t in f.params]
    return rows,dict(model=name,outcome=k,n=len(d),blocks=d.block.nunique(),r2=f.rsquared,adj_r2=f.rsquared_adj,parameters=X.shape[1])

def compare(actual,expected,keys,values,label):
    assert not actual.duplicated(keys).any() and not expected.duplicated(keys).any(),label
    aa=actual.set_index(keys).sort_index(); ee=expected.set_index(keys).sort_index()
    assert aa.index.equals(ee.index),(label,"row keys",len(aa),len(ee),list(aa.index.difference(ee.index))[:3],list(ee.index.difference(aa.index))[:3])
    mx=0.
    for k in values:
        a=aa[k].to_numpy(dtype=float);e=ee[k].to_numpy(dtype=float)
        assert np.allclose(a,e,rtol=1e-8,atol=2e-9,equal_nan=True),(label,k,np.nanmax(abs(a-e)))
        delta=abs(a-e); valid=np.isfinite(delta)
        if valid.any():mx=max(mx,float(delta[valid].max()))
    return {"rows":len(aa),"max_abs_delta":mx}

def ridge_error(ref,dis,cols):
    tr,te=design(ref,dis,cols,[],realm=True)
    z=outcome(ref,dis,"native_richness")
    pred=Ridge(alpha=10.).fit(tr,outcome(ref,ref,"native_richness")).predict(te)
    return ((z-pred)**2).groupby(dis.block).mean()

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--panel",type=Path,required=True)
    p.add_argument("--early",type=Path,required=True)
    p.add_argument("--tables",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args();a.output.mkdir(parents=True,exist_ok=True)
    static=pd.read_csv(a.panel).query("frame == 'static'").copy().reset_index(drop=True)
    early=pd.read_csv(a.early)
    ref=static[static.basin.isin(early.basin)]
    late=static[~static.basin.isin(early.basin)]
    dis=late[~late.block.isin(early.block)]
    assert static.basin.is_unique and (len(static),static.block.nunique(),len(ref),len(late),len(dis),dis.block.nunique())==(361,66,256,105,82,20)
    assert not set(ref.block)&set(dis.block)
    e=pd.read_csv(a.tables/"S3_effects.csv").query("frame == 'static'").copy()
    f=pd.read_csv(a.tables/"S2_fits.csv").query("frame == 'static'").copy()
    rows=[];fits=[]
    for scope,d in [("global",static),("early",ref),("late",late),("late_disjoint",dis)]:
        for name,(cols,pairs) in MODELS.items():
            for k in Y+list(EXTRA):
                result=fit(ref,d,cols,pairs,name,k)
                if result is None: continue
                rr,ff=result
                rows.extend([dict(scope=scope,n=len(d),**r) for r in rr])
                fits.append(dict(scope=scope,**ff))
    aa=pd.DataFrame(rows);aa["holm_p"]=np.nan
    ix=aa.term.isin(FOCAL)
    aa.loc[ix,"holm_p"]=aa.loc[ix].groupby(["scope","model","outcome"]).p.transform(lambda p:multipletests(p,method="holm")[1])
    keys=["scope","model","outcome","term"]
    receipt={"status":"passed","static_n":len(static),"blocks":static.block.nunique(),"early_n":len(ref),"late_n":len(late),"disjoint_n":len(dis),"disjoint_blocks":dis.block.nunique()}
    receipt["S3_static_effects"]=compare(aa,e,keys,["n","beta","lo","hi","p","holm_p"],"S3")
    receipt["S2_static_fits"]=compare(pd.DataFrame(fits),f,["scope","model","outcome"],["n","blocks","r2","adj_r2","parameters"],"S2")
    rows=[]
    for mode in ["with_coverage","without_coverage"]:
        for model,(cols,pairs) in MODELS.items():
            cols=[x for x in cols if mode=="with_coverage" or x!="coverage"]
            for k in COVER_Y:
                if k not in EXTRA and (k not in static or not np.isfinite(static[k]).all()):continue
                rr,_=fit(ref,static,cols,pairs,model,k)
                rows.extend([dict(mode=mode,**r) for r in rr if r["term"] in COVER_TERMS])
    aa2=pd.DataFrame(rows)
    aa2["holm_p"]=aa2.groupby(["mode","model","outcome"]).p.transform(lambda p:multipletests(p,method="holm")[1])
    ec=pd.read_csv(a.tables/"S5_coverage_effects.csv").query("frame == 'static'").copy()
    receipt["S5_static_coverage_effects"]=compare(aa2,ec,["mode","model","outcome","term"],["beta","lo","hi","p","holm_p"],"S5")
    tt=pd.read_csv(a.tables/"S6_coverage_transfer.csv")
    rr=[]
    for mode in ["with_coverage","without_coverage"]:
        cols=[c for c in B if mode=="with_coverage" or c!="coverage"]
        base=ridge_error(ref,dis,cols)
        for model,c in [("M2_time",cols+T),("M3_isolation",cols+T+S)]:
            test=ridge_error(ref,dis,c);assert base.index.equals(test.index)
            delta=(base-test).to_numpy()
            ci=np.quantile(np.random.default_rng(404).choice(delta,(1999,len(delta)),replace=True).mean(1),[.025,.975])
            rr.append(dict(mode=mode,model=model,reference="M1_amount",outcome="native_richness",blocks=len(delta),gain=float(delta.mean()),pct_gain=float(100*delta.mean()/base.mean()),lo=float(ci[0]),hi=float(ci[1])))
    rr=pd.DataFrame(rr)
    tt=tt.query("frame == 'static' and split == 'disjoint' and outcome == 'native_richness' and reference == 'M1_amount' and model in ['M2_time','M3_isolation']")
    receipt["S6_disjoint_native_richness"]=compare(rr,tt,["mode","model","reference","outcome"],["blocks","gain","pct_gain","lo","hi"],"S6")
    tr=pd.read_csv(a.tables/"S4_transfer.csv").query("frame == 'static' and split == 'early_to_disjoint' and outcome == 'native_richness' and reference == 'M1_amount' and model in ['M2_time','M3_isolation']")
    receipt["S4_disjoint_native_richness"]=compare(rr.query("mode == 'with_coverage'"),tr,["model","reference","outcome"],["blocks","gain","pct_gain","lo","hi"],"S4")
    # Publish replay summaries, not the source climate or species matrices.
    aa.to_csv(a.output/"replayed_static_effects.csv",index=False)
    aa2.to_csv(a.output/"replayed_static_coverage_effects.csv",index=False)
    rr.to_csv(a.output/"replayed_disjoint_native_richness.csv",index=False)
    receipt["scope"]="same previously analysed data, not independent biological replication; no raw source or derived model panel redistributed"
    (a.output/"core_replay_receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
    print(json.dumps(receipt,indent=2),flush=True)

if __name__=="__main__":main()
