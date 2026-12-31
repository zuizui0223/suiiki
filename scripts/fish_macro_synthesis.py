"""Nested same-support macroecology: habitat amount, time, isolation and route timing.
Retrospective geographical evaluation; no movement or causal inference.
"""
from pathlib import Path
import json
import numpy as np,pandas as pd,statsmodels.api as sm
from sklearn.linear_model import Ridge
from sklearn.model_selection import GroupKFold
from statsmodels.stats.multitest import multipletests
from fish_habitat_amount import C,safe
o=Path("synthesis_results");o.mkdir(exist_ok=True)
h=pd.read_csv("common_input/common_panel.csv")
e=pd.read_csv("spell_input/early_spell_panel.csv")
r=pd.read_csv("redundancy_input/redundancy_metrics.csv")
assert len(h)==361 and h.basin.is_unique
for group,cols in [("all",["local_nnd_ses"]),("feeding",["red_ses","unique_ses"])]:
    h=h.merge(r.loc[r.group.eq(group),["basin"]+cols],on="basin",validate="one_to_one")
# Keep order-specific null expectation, sampling coverage and variation as shared nuisance controls.
# mean_amount is long-run occurrence-weighted water area / basin area (log); mean_fraction is monthly support mean.
B=[v for v in C if v!="bio12"]+["low_precip","coverage","observed_fraction","within_pixel_variance","variable_draw_share","dry6_null","wet3_null","interannual_variance","mean_amount","mean_fraction"]
T=["recurrence","continuity","dry6_excess","wet3_excess","calendar_excess"]
S=["straight_far20","graph_far20"]
Q=["path_wet_fraction","distance","static_path_access","log_gate_routes","gate_observed_share","dynamic_wet_rate","expected_opportunity"]
G=["gate_excess"]
I=[("calendar_excess","graph_far20"),("dry6_excess","graph_far20"),("wet3_excess","graph_far20")]
J=[("dry6_excess","gate_excess"),("wet3_excess","gate_excess"),("calendar_excess","gate_excess")]
Y=["richness","native_richness","all_fdis","locomotion_fdis","feeding_fdis","all_ses","locomotion_ses","feeding_ses","local_nnd_ses","red_ses","unique_ses"]
Yextra={"rich_minus_loco":("richness","locomotion_fdis"),"loco_minus_feeding":("locomotion_fdis","feeding_fdis"),"red_minus_unique":("red_ses","unique_ses")}
primary=["richness","native_richness","all_fdis","locomotion_fdis","feeding_fdis","local_nnd_ses","rich_minus_loco","red_minus_unique"]
models_static={"M1_amount":(B,[]),"M2_time":(B+T,[]),"M3_isolation":(B+T+S,[]),"M3i_interaction":(B+T+S,I)}
models_route={"M1_amount":(B,[]),"M2_time":(B+T,[]),"M3_isolation":(B+T+S,[]),"M4a_route_availability":(B+T+S+Q,[]),"M4b_route_timing":(B+T+S+Q+G,[]),"M5_interaction":(B+T+S+Q+G,I+J)}
def keys(cols,inter):return cols+[a+"*"+b for a,b in inter]
def design(tr,te,cols,inter,realm=True):
    mu=tr[cols].mean();sd=tr[cols].std(ddof=0).replace(0,1)
    a=(tr[cols]-mu)/sd;b=(te[cols]-mu)/sd
    for x,y in inter:
        k=x+"*"+y;a[k]=a[x]*a[y];b[k]=b[x]*b[y]
        ini=a[k].mean();sc=a[k].std(ddof=0)
        if sc<1e-10:sc=1
        a[k]=(a[k]-ini)/sc;b[k]=(b[k]-ini)/sc
    if realm:
        # Known training categories; unobserved realms receive the pooled/intercept coding.
        for reg in sorted(tr.region.unique()):
            a["realm:"+reg]=tr.region.eq(reg).astype(float)
            b["realm:"+reg]=te.region.eq(reg).astype(float)
    return a,b
def outcomes(tr,te):
    mu=tr[Y].mean();sd=tr[Y].std(ddof=0).replace(0,1)
    a=(tr[Y]-mu)/sd;b=(te[Y]-mu)/sd
    for k,(x,y) in Yextra.items():a[k]=a[x]-a[y];b[k]=b[x]-b[y]
    return a,b
def fit(d,models,scope,frame,ref):
    # same reference scaling for all scopes; no rescaling of interaction across scopes
    yy=outcomes(ref,d)[1]
    results=[]
    for name,(cols,inter) in models.items():
        X=design(ref,d,cols,inter,realm=False)[1]
        X=X.loc[:,X.std()>1e-10]
        X=pd.concat([X,pd.get_dummies(d.region,drop_first=True,dtype=float)],axis=1)
        X=sm.add_constant(X,has_constant="add")
        if len(d)<X.shape[1]+8 or d.block.nunique()<5 or np.linalg.matrix_rank(X)!=X.shape[1]:continue
        for k in yy:
            f=sm.OLS(yy[k],X).fit(cov_type="cluster",cov_kwds={"groups":d.block},use_t=True);ci=f.conf_int()
            results.append(dict(frame=frame,scope=scope,model=name,outcome=k,n=len(d),blocks=d.block.nunique(),r2=f.rsquared,adj_r2=f.rsquared_adj,parameters=X.shape[1]))
            for t in keys(cols,inter):
                if t in f.params:
                    effects.append(dict(frame=frame,scope=scope,model=name,outcome=k,term=t,n=len(d),beta=f.params[t],lo=ci.loc[t,0],hi=ci.loc[t,1],p=f.pvalues[t]))
    return results
def pred(tr,te,models):
    assert not set(tr.block)&set(te.block)
    y,a=outcomes(tr,te);out={}
    for k,(cov,pairs) in models.items():
        X,Z=design(tr,te,cov,pairs)
        # Keep ridge penalty equal across nested models; all scaling learned in training.
        out[k]=pd.DataFrame(Ridge(alpha=10.).fit(X,y).predict(Z),index=te.index,columns=y.columns)
    return out,a
def score(parts,models,frame,split):
    # Training-fold standardized outcomes (and paired differences) for comparable errors.
    errs=[];pp=[]
    for tr,te in parts:
        if len(tr)<50 or len(te)<10:continue
        p,a=pred(tr,te,models)
        for m,v in p.items():
            q=(v-a)**2;q["model"]=m;q["block"]=te.block;q["basin"]=te.basin;q["region"]=te.region;errs.append(q)
            tmp=v.copy();tmp["model"]=m;tmp["basin"]=te.basin;tmp["split"]=split;tmp["frame"]=frame;pp.append(tmp)
    if not errs:return
    predictions.extend(pp)
    err=pd.concat(errs)
    assert not err.duplicated(["model","basin"]).any()
    by=err.groupby(["model","block"])[list(Y)+list(Yextra)].mean()
    names=list(models)
    for i,m in enumerate(names):
        if i==0:continue
        for base in dict.fromkeys([names[i-1],names[0]]):
            for k in Y+list(Yextra):
                a=by.loc[base,k];b=by.loc[m,k];assert a.index.equals(b.index)
                delta=(a-b).to_numpy()
                if len(delta)>=5:
                    ci=np.quantile(np.random.default_rng(404).choice(delta,(1999,len(delta)),replace=True).mean(1),[.025,.975])
                else:ci=[np.nan,np.nan]
                transfer.append(dict(frame=frame,split=split,model=m,reference=base,outcome=k,n=err.basin.nunique(),blocks=len(delta),mse_base=a.mean(),mse_model=b.mean(),gain=delta.mean(),pct_gain=100*delta.mean()/a.mean() if a.mean()>0 else np.nan,lo=ci[0],hi=ci[1]))
frames=[];fits=[];effects=[];transfer=[];predictions=[];panels=[]
for frame,models in [("static",models_static),("route",models_route)]:
    allcols=list(dict.fromkeys(c for cov,_ in models.values() for c in cov))
    last=[]
    for cov,pairs in models.values():
        cur=keys(cov,pairs);assert set(last)<=set(cur);last=cur
    d=h.replace([np.inf,-np.inf],np.nan).dropna(subset=allcols+Y).copy()
    early=d[d.basin.isin(e.basin)];late=d[~d.basin.isin(e.basin)];dis=late[~late.block.isin(e.block)]
    frames.append(dict(frame=frame,n=len(d),blocks=d.block.nunique(),early=len(early),late=len(late),disjoint=len(dis),disjoint_blocks=dis.block.nunique(),regions=d.region.value_counts().to_dict()))
    d["frame"]=frame;panels.append(d)
    for scope,v in [("global",d),("early",early),("late",late),("late_disjoint",dis)]:
        fits.extend(fit(v,models,scope,frame,early))
    folds=[(d.iloc[a],d.iloc[b]) for a,b in GroupKFold(n_splits=5).split(d,groups=d.block)]
    score(folds,models,frame,"block_cv")
    score([(early,dis)],models,frame,"early_to_disjoint")
    for reg,v in d.groupby("region"):
        tr=d[~d.region.eq(reg)&~d.block.isin(v.block)]
        score([(tr,v)],models,frame,"leave_region:"+str(reg))
F=pd.DataFrame(fits);E=pd.DataFrame(effects);V=pd.DataFrame(transfer)
focal=set(["mean_amount","mean_fraction"]+T+S+G+[a+"*"+b for a,b in I+J])
E["holm_p"]=np.nan
ix=E.term.isin(focal)
E.loc[ix,"holm_p"]=E[ix].groupby(["frame","scope","model","outcome"]).p.transform(lambda v:multipletests(v,method="holm")[1])
for name,df in [("fits",F),("effects",E),("transfer",V),("frames",pd.DataFrame(frames)),("predictions",pd.concat(predictions)),("panel",pd.concat(panels))]:df.to_csv(o/(name+".csv"),index=False)
# Report compact log subsets; full tables are archived.
def printj(k,v):print(k+" "+json.dumps(safe(v)),flush=True)
printj("SYN_FRAME",frames)
printj("SYN_FITS",F[(F.scope=="global")&F.outcome.isin(primary)].to_dict("records"))
printj("SYN_EFFECTS",E[(E.scope=="global")&E.outcome.isin(primary)&E.term.isin(focal)&E.model.isin(["M3_isolation","M3i_interaction","M4b_route_timing","M5_interaction"])].to_dict("records"))
printj("SYN_TRANSFER",V[V.outcome.isin(primary)&V.split.isin(["block_cv","early_to_disjoint"])].to_dict("records"))
printj("SYN_REALM",V[V.outcome.isin(primary)&V.split.str.startswith("leave_region:")&(V.reference=="M1_amount")&V.model.isin(["M2_time","M3_isolation","M4b_route_timing","M5_interaction"])].to_dict("records"))
