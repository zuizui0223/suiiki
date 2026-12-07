"""Stage carryover on the previously frozen Appalachian paired surveys.
New endpoint, no climate or width refit. No cohort or survival identification.
"""
import argparse,hashlib,json,math
from collections import Counter
from pathlib import Path
import numpy as np
import pandas as pd
PAIR_SHA="51f7fa74c0acb1076eeae8d757c35fb5a8536026f27d8a84f5ef78d5ba543327"
SUMMARY_SHA="a166d8c6140f8a2ba83d6e943ade4457ecfd9b3bf29a6a82a38fe51fc83b2a1a"
STAGES=("YOY","Adult")
ALPHA=1.0
def req(x,m):
    if not x:raise ValueError(m)
def clean(x):
    return json.loads(json.dumps(x,allow_nan=False,default=lambda v:v.item() if isinstance(v,np.generic) else str(v)))
def emit(t,x):print(t+" "+json.dumps(clean(x)),flush=True)
def write(p,x):p.write_text(json.dumps(clean(x),indent=2)+"\n")
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def load(prior,expected):
    p=prior/"exact_coordinates_pairs.csv";q=prior/"appalachian_width_stage_summary.json"
    req(sha(p)==PAIR_SHA and sha(q)==SUMMARY_SHA,"Frozen artifact hash")
    r=json.loads(expected.read_text())
    req(r["run_id"]==47792065015 and json.loads(q.read_text())==r["summary"],"Frozen summary identity")
    d=pd.read_csv(p,dtype={"site":str,"source":str,"date0":str,"date1":str,"state":str})
    req(len(d)==1114 and d.site.nunique()==201 and d.comid.nunique()==132,"Frozen support")
    req(not d.duplicated(["site","year0","month"]).any() and (d.width0==d.width1).all() and (d.length>0).all() and d.passes.isin([1,2,3]).all(),"Frozen effort/identity")
    for sp in STAGES:
        a=d[sp+"_count0"];b=d[sp+"_count1"]
        req(np.isfinite(a).all() and np.isfinite(b).all() and (a>=0).all() and (b>=0).all() and (a%1==0).all() and (b%1==0).all(),"Stage count validity")
        v=np.log1p(100*b/d.length)-np.log1p(100*a/d.length)
        req(np.allclose(v,d[sp+"_log1p_length_change"],rtol=0,atol=1e-12),"Frozen stage-change mismatch")
    for k in ("date0","date1"):d[k]=pd.to_datetime(d[k],errors="raise")
    req((d.date0.dt.year==d.year0).all() and (d.date1.dt.year==d.year0+1).all() and (d.date0.dt.month==d.month).all() and (d.date1.dt.month==d.month).all(),"Frozen dates")
    return d
def triples(d):
    rr=[];ex=Counter()
    lookup={(x.site,int(x.year0),int(x.month)):x for x in d.itertuples(index=False)}
    for a in d.itertuples(index=False):
        b=lookup.get((a.site,int(a.year0)+1,int(a.month)))
        if b is None:ex["no_second_interval"]+=1;continue
        ex["consecutive_pair_chain"]+=1
        req(a.date1==b.date0 and a.comid==b.comid and a.source==b.source and a.state==b.state,"Intermediate survey identity")
        for sp in STAGES:req(getattr(a,sp+"_count1")==getattr(b,sp+"_count0"),"Intermediate count mismatch")
        if a.length!=b.length or a.passes!=b.passes:ex["effort_conflict"]+=1;continue
        row={"site":a.site,"comid":int(a.comid),"source":a.source,"state":a.state,"month":int(a.month),"year0":int(a.year0),"target_year":int(a.year0+2),"length":float(a.length),"passes":int(a.passes),
             "date0":str(a.date0.date()),"date1":str(a.date1.date()),"date2":str(b.date1.date())}
        for sp in STAGES:
            n=[float(getattr(a,sp+"_count0")),float(getattr(a,sp+"_count1")),float(getattr(b,sp+"_count1"))]
            z=[math.log1p(100*x/a.length) for x in n]
            for i in range(3):
                row[f"{sp}_count{i}"]=n[i];row[f"{sp}_log{i}"]=z[i]
            row[sp+"_innovation"]=z[1]-z[0];row[sp+"_target_change"]=z[2]-z[1]
        rr.append(row)
    q=pd.DataFrame(rr)
    req(not q.empty and not q.duplicated(["site","month","year0"]).any(),"Triple identities")
    support={"input_pairs":len(d),"triplets":len(q),"sites":int(q.site.nunique()),"reaches":int(q.comid.nunique()),"target_years":sorted(map(int,q.target_year.unique())),"sources":{str(k):int(v) for k,v in q.source.value_counts().items()},"exclusions":dict(ex),
             "zero_yoy_middle":int((q.YOY_count1==0).sum()),"zero_adult_middle":int((q.Adult_count1==0).sum()),
             "scope":"Exact shared middle survey and identical recorded effort across all three surveys. Overlapping triplets are not independent cohorts."}
    emit("STAGE_LAG_SUPPORT",support)
    return q,support
def design(train,test,target,other,extended):
    # Baseline uses target stage's observed history and other stage at
    # t-1, so the innovation is incremental beyond prior productivity.
    cont=[target+"_log0",target+"_log1",other+"_log0","length","year0"]
    if extended:cont.append(other+"_innovation")
    xs=[];zs=[];names=[];scales={}
    for k in cont:
        x=train[k].to_numpy(float);z=test[k].to_numpy(float)
        mu=float(x.mean());sd=float(x.std())
        if sd<=1e-12:continue
        xs.append((x-mu)/sd);zs.append((z-mu)/sd);names.append(k);scales[k]=sd
    for k in ("source","month","passes"):
        levels=sorted(train[k].unique())
        # Treatment encoding with fixed training reference. Unseen
        # categories receive reference predictions, explicitly counted.
        for v in levels[1:]:
            xs.append((train[k].to_numpy()==v).astype(float));zs.append((test[k].to_numpy()==v).astype(float));names.append(k+"="+str(v))
    X=np.column_stack([np.ones(len(train)),*xs]);Z=np.column_stack([np.ones(len(test)),*zs])
    return X,Z,names,scales
def fit(train,test,target,other,extended):
    X,Z,names,scales=design(train,test,target,other,extended)
    # Each reach has total training weight one; fixed ridge penalty
    # ALPHA on slopes (including factor coefficients), no tuning.
    w=1/train.groupby("comid")[target+"_target_change"].transform("size").to_numpy(float)
    y=train[target+"_target_change"].to_numpy(float)
    penalty=np.diag([0.]+[ALPHA]*(X.shape[1]-1))
    beta=np.linalg.solve(X.T@(X*w[:,None])+penalty,X.T@(w*y))
    pred=Z@beta
    req(np.isfinite(pred).all(),"Nonfinite predictions")
    k=other+"_innovation"
    coef=float(beta[names.index(k)+1]/scales[k]) if k in names else None
    return pred,coef
def split_plan(q):
    ids=sorted(map(int,q.comid.unique()),key=lambda x:hashlib.sha256(("stage-lag-v1:"+str(x)).encode()).hexdigest())
    reach_folds=[]
    for i in range(5):
        testids=set(ids[i::5]);tr=q[~q.comid.isin(testids)];te=q[q.comid.isin(testids)]
        req(not set(tr.comid)&set(te.comid),"Reach leakage")
        reach_folds.append(("reach_"+str(i+1),tr,te))
    years=np.array(sorted(q.target_year.unique()),int)
    blocks=np.array_split(years,5)
    time_folds=[]
    for i in range(2,5):
        by=blocks[i]
        if not len(by):continue
        # Training target years strictly before earliest test input year.
        # No survey year is shared across training and test in a fold.
        tr=q[q.target_year<int(by.min())-2];te=q[q.target_year.isin(by)]
        req(tr.empty or tr.target_year.max()<te.year0.min(),"Temporal survey overlap")
        time_folds.append(("future_"+str(i-1),tr,te))
    return {"held_reach":reach_folds,"future_year":time_folds}
def losses(a):
    # Equal reach weighting within each evaluation; also report errors
    # at every test reach and time-block separately.
    by=a.groupby("comid")[["zero_sq","baseline_sq","innovation_sq"]].mean()
    m=by.mean().to_dict()
    return {"rows":len(a),"reaches":len(by),"mse":{k.replace("_sq",""):float(v) for k,v in m.items()},
        "better_than_baseline_reaches":int((by.innovation_sq<by.baseline_sq).sum()),
        "better_than_zero_reaches":int((by.innovation_sq<by.zero_sq).sum())}
def evaluate(q,target,other,plan):
    out={};predictions=[]
    for mode,folds in plan.items():
        rows=[];receipts=[]
        for label,tr,te in folds:
            r={"fold":label,"train_rows":len(tr),"train_reaches":tr.comid.nunique(),"test_rows":len(te),"test_reaches":te.comid.nunique(),
                "train_target_years":[int(tr.target_year.min()),int(tr.target_year.max())] if len(tr) else None,
                "test_target_years":sorted(map(int,te.target_year.unique()))}
            if len(tr)<80 or tr.comid.nunique()<20 or len(te)<10 or te.comid.nunique()<5:
                r["status"]="INSUFFICIENT_FOLD_SUPPORT";receipts.append(r);continue
            a,_=fit(tr,te,target,other,False);b,c=fit(tr,te,target,other,True)
            y=te[target+"_target_change"].to_numpy(float)
            z=te[["site","comid","target_year","month"]].copy()
            z["mode"]=mode;z["fold"]=label;z["target"]=target;z["observed_change"]=y;z["baseline_pred"]=a;z["innovation_pred"]=b
            z["zero_sq"]=y*y;z["baseline_sq"]=(y-a)**2;z["innovation_sq"]=(y-b)**2
            rows.append(z);predictions.append(z)
            r.update(losses(z));r["status"]="EVALUATED";r["innovation_coef"]=c
            r["unseen_category_rows"]={k:int((~te[k].isin(set(tr[k]))).sum()) for k in ("source","month","passes")}
            receipts.append(r)
        if not rows:
            out[mode]={"status":"NO_EVALUABLE_FOLDS","folds":receipts,"gate":False};continue
        z=pd.concat(rows,ignore_index=True);req(not z.duplicated(["site","target_year","month"]).any(),"Duplicate out-of-sample prediction")
        m=losses(z);ms=m["mse"]
        good=[r for r in receipts if r["status"]=="EVALUATED"]
        # Main held-reach gate must evaluate all five folds. Future
        # gate requires all three prespecified forward time blocks.
        complete=len(good)==len(folds) and len(folds)==(5 if mode=="held_reach" else 3)
        wins=sum(r["mse"]["innovation"]<r["mse"]["baseline"] for r in good)
        gate=complete and ms["innovation"]<min(ms["baseline"],ms["zero"]) and m["better_than_baseline_reaches"]>m["reaches"]/2 and wins>len(good)/2
        out[mode]={"status":"EVALUATED" if complete else "PARTIAL_FOLDS",**m,
            "improvement_vs_baseline_pct":100*(1-ms["innovation"]/ms["baseline"]) if ms["baseline"]>0 else None,
            "improvement_vs_zero_pct":100*(1-ms["innovation"]/ms["zero"]) if ms["zero"]>0 else None,
            "innovation_beats_baseline_folds":wins,"gate":bool(gate),"folds":receipts}
    _,coef=fit(q,q,target,other,True)
    return {"target":target,"predictor_stage":other,"descriptive_full_panel_coef":coef,"modes":out,
        "joint_gate":all(v["gate"] for v in out.values())},predictions
def run(prior,expected,out):
    out.mkdir(parents=True,exist_ok=True)
    d=load(prior,expected);q,support=triples(d)
    q.to_csv(out/"stage_triplets.csv",index=False)
    result={"pair_sha256":PAIR_SHA,"support":support,"scope":"New cross-lag predictive question on existing brook trout observations. Not individual cohort tracking, survival, maturation probability, recruitment, drought mediation or causal inference. Ridge fixed; overlapping sequences and shared watersheds limit independence."}
    if len(q)<120 or q.comid.nunique()<30 or q.target_year.nunique()<15:
        result["status"]="INSUFFICIENT_SUPPORT"
    else:
        plan=split_plan(q);result["status"]="EVALUATED"
        result["primary"],p=evaluate(q,"Adult","YOY",plan)
        result["reverse_stage_companion"],p2=evaluate(q,"YOY","Adult",plan)
        if p or p2:pd.concat(p+p2,ignore_index=True).to_csv(out/"held_predictions.csv",index=False)
    write(out/"stage_lag_summary.json",result);emit("STAGE_LAG_RESULT",result)
def tests():
    # Actual feature dates are <=middle observation; no use of t+1 count
    # except outcome. Ridge fits on known synthetic variation.
    q=pd.DataFrame({"Adult_log0":[1.,2.,3.],"Adult_log1":[1.,1.,2.],"YOY_log0":[.2,.4,.1],"YOY_innovation":[.1,.2,.3],
        "length":[100.,100.,100.],"year0":[2000,2001,2002],"source":["a","b","a"],"month":[7,7,8],"passes":[1,1,1],
        "comid":[1,2,3],"Adult_target_change":[.1,.2,.3]})
    p,c=fit(q,q,"Adult","YOY",True)
    req(np.isfinite(p).all() and c is not None,"Design test")
    req("Adult_target_change" not in design(q,q,"Adult","YOY",True)[2],"Outcome leakage")
    print("Stage innovation design and fixed-ridge tests passed",flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true")
    for k in ("prior","expected","out"):p.add_argument("--"+k,type=Path)
    a=p.parse_args()
    if a.self_test:tests()
    else:run(a.prior,a.expected,a.out)
