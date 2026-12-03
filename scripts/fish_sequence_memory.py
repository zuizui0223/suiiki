"""Separate environmental history, biological state inventory and state ordering.

Post-discovery exploratory analysis of the same released daily records.
Only preceding days enter features. No inferred locations or movement routes.
"""
import argparse
import datetime as dt
import json
import math
from collections import Counter
from pathlib import Path
import numpy as np
import pandas as pd
from sklearn.compose import ColumnTransformer
from sklearn.preprocessing import StandardScaler,OneHotEncoder
from sklearn.pipeline import make_pipeline
from sklearn.linear_model import LogisticRegression
from threadpoolctl import threadpool_limits
from fish_flow_history import acquire,make_panel,strict_dates,present,num,basic,DAY,BASE,CAT,hindcast,write

CODES=tuple("ABCDEFGHIJKL")
# Deterministic block exchange, applied identically to each seven-day history.
# Endpoints t (origin) and t+1 (outcome) are never permuted.
ALT=(3,4,5,6,0,1,2)
FLOW_BAG=tuple(f"flow_sorted_{k}" for k in range(7))
STATE_BAG=tuple("state_count_"+k for k in CODES)+("state_current_count","state_distinct")
FLOW_ORDER=("flow_change7","flow_slope","flow_recent_minus_early","flow_change1")
STATE_ORDER=("state_run_before","state_switches","state_return_now")
FLOW_ALT=tuple("alt_"+k for k in FLOW_ORDER)
STATE_ALT=tuple("alt_"+k for k in STATE_ORDER)
GAUGES=("log_lock8","lock7")
EXPECTED_BASE=69425
EXPECTED_GAUGE=39946

def features(flow,states,current,origin):
    assert len(flow)==len(states)==7 and all(s in CODES for s in states) and origin in CODES
    a=np.asarray(flow,float)
    if not np.isfinite(a).all():raise ValueError("Nonfinite antecedent flow")
    result={k:float(v) for k,v in zip(FLOW_BAG,sorted(a))}
    count=Counter(states)
    result.update({"state_count_"+k:count[k] for k in CODES})
    result.update({"state_current_count":count[origin],"state_distinct":len(count)})
    def order(f,s):
        f=np.asarray(f,float)
        run=0
        for x in reversed(s):
            if x!=origin:break
            run+=1
        seq=tuple(s)+(origin,)
        # All inputs observed on or before date t, not outcome at t+1.
        return dict(zip(FLOW_ORDER+STATE_ORDER,(
            float(current-f[0]),float(np.dot(np.arange(-3,4),f)/28),
            float(np.mean(f[-3:])-np.mean(f[:3])),float(current-f[-1]),
            run,sum(x!=y for x,y in zip(seq[:-1],seq[1:])),
            int(s[-1]!=origin and origin in s[:-1]))))
    result.update(order(a,states))
    result.update({"alt_"+k:v for k,v in order(a[list(ALT)],[states[i] for i in ALT]).items()})
    return result

def panel(fish,hydro):
    original,receipt=make_panel(fish,hydro,"exclude_extra_individual")
    if len(original)!=EXPECTED_BASE or sum(r["log_lock8"] is not None and r["lock7"] is not None for r in original)!=EXPECTED_GAUGE:
        raise ValueError("Original primary population changed")
    fd,_=strict_dates([r["Date"] for r in fish],"fish")
    hd,_=strict_dates([r["date"] for r in hydro],"hydro")
    fish_day={}
    for r,d in zip(fish,fd):
        key=(str(r["FishID"]).strip(),d)
        if key in fish_day:raise ValueError("Original fish-days must be unique")
        s=str(r["Location"]).strip()
        fish_day[key]=s if present(s) and s in CODES else None
    gauge={d:num(r["Mullaroo_discharge"]) for d,r in zip(hd,hydro)}
    rows=[];dropped=0
    for r in original:
        d=dt.date.fromisoformat(r["date"])
        dates=[d-k*DAY for k in range(7,0,-1)]
        s=[fish_day.get((r["fish"],x)) for x in dates]
        if any(x is None for x in s):
            dropped+=1;continue
        if fish_day.get((r["fish"],d))!=r["origin"]:raise ValueError("Current state mismatch")
        f=[gauge.get(x) for x in dates]
        if any(x is None or x<=0 for x in f):raise ValueError("Original flow filter inconsistent")
        q=features(np.log(np.asarray(f)/1000),s,r["lf"],r["origin"])
        if abs(q["flow_change7"]-r["change"])>1e-10:raise ValueError("Original history feature mismatch")
        rows.append({**r,**q})
    return original,rows,{"original_rows":len(original),"excluded_missing_prior_states":dropped,"complete_prior_history":basic(rows)}

def model_specs(extra):
    base=BASE+(GAUGES if extra else ())
    eb=base+FLOW_BAG
    eo=eb+FLOW_ORDER
    sb=eo+STATE_BAG
    return {
        "current":base,
        "environment_inventory":eb,
        "environment_order":eo,
        "environment_block_reference":eb+FLOW_ALT,
        "individual_inventory":sb,
        "individual_order":sb+STATE_ORDER,
        "individual_block_reference":sb+STATE_ALT}

def blocked_folds(df):
    # Whole water year withheld. A training window t-7...t+1 cannot
    # overlap a held-out window at the year boundary.
    ds=np.array([dt.date.fromisoformat(x).toordinal() for x in df.date])
    ys=df.year.to_numpy();folds=[]
    for k in sorted(set(ys)):
        begin=dt.date(int(k)-1,7,1).toordinal()
        end=dt.date(int(k),6,30).toordinal()
        tr=np.flatnonzero((ys!=k)&((ds<begin-8)|(ds>end+8)))
        te=np.flatnonzero(ys==k)
        if not len(tr) or not len(te):raise ValueError("Empty fold")
        if np.any((ds[tr]>=begin-8)&(ds[tr]<=end+8)):raise AssertionError("Purging failed")
        folds.append((int(k),tr,te))
    return folds

def score(y,p,w,ys):
    p=np.clip(p,1e-8,1-1e-8)
    loss=-y*np.log(p)-(1-y)*np.log1p(-p);brier=(y-p)**2
    return {"log_loss":float(np.average(loss,weights=w)),
            "brier":float(np.average(brier,weights=w)),
            "by_water_year":{str(k):{"log_loss":float(np.average(loss[ys==k],weights=w[ys==k])),
                "brier":float(np.average(brier[ys==k],weights=w[ys==k]))} for k in sorted(set(ys))}}

def compare(scores,new,ref):
    a,b=scores[new],scores[ref]
    d=a["log_loss"]-b["log_loss"]
    by={k:a["by_water_year"][k]["log_loss"]-b["by_water_year"][k]["log_loss"] for k in a["by_water_year"]}
    return {"new":new,"reference":ref,"delta_log_loss":d,
            "relative_improvement_pct":float(-100*d/b["log_loss"]),
            "delta_brier":a["brier"]-b["brier"],
            "years_improved":sum(v<0 for v in by.values()),"years":len(by),
            "by_year_delta":by,
            "descriptive_gate":bool(-d/b["log_loss"]>=.005 and sum(v<0 for v in by.values())>=math.ceil(2*len(by)/3))}

def fit(rows,extra):
    info=basic(rows)
    if info["water_years"]<4 or min(info["changed"],len(rows)-info["changed"])<30:
        return {**info,"status":"NOT_EVALUABLE"}
    df=pd.DataFrame(rows);y=df.y.to_numpy();ys=df.year.to_numpy()
    w=1/df.groupby("date")["y"].transform("size").to_numpy()
    folds=blocked_folds(df)
    if any(len(set(y[tr]))<2 for k,tr,te in folds):
        return {**info,"status":"NOT_EVALUABLE_TRAIN_CLASS"}
    scores={}
    for name,cols in model_specs(extra).items():
        pred=np.full(len(df),np.nan)
        for k,tr,te in folds:
            prep=ColumnTransformer([("num",StandardScaler(),list(cols)),
                 ("cat",OneHotEncoder(handle_unknown="ignore"),list(CAT))])
            model=make_pipeline(prep,LogisticRegression(C=1.,max_iter=2000,solver="lbfgs"))
            wt=w[tr]*len(tr)/w[tr].sum()
            with threadpool_limits(limits=1):
                model.fit(df.iloc[tr],y[tr],logisticregression__sample_weight=wt)
                pred[te]=model.predict_proba(df.iloc[te])[:,1]
        if not np.isfinite(pred).all():raise ValueError("Incomplete held-out predictions")
        scores[name]=score(y,pred,w,ys)
        print("SEQUENCE_MODEL "+json.dumps({"model":name,"log_loss":scores[name]["log_loss"]},allow_nan=False),flush=True)
    c={
        "environment_inventory":compare(scores,"environment_inventory","current"),
        "environment_order_vs_inventory":compare(scores,"environment_order","environment_inventory"),
        "environment_order_vs_block":compare(scores,"environment_order","environment_block_reference"),
        "individual_inventory":compare(scores,"individual_inventory","environment_order"),
        "individual_order_vs_inventory":compare(scores,"individual_order","individual_inventory"),
        "individual_order_vs_block":compare(scores,"individual_order","individual_block_reference")}
    return {**info,"status":"EXPLORATORY_PURGED_WATER_YEAR_HINDCAST",
            "folds":[{"water_year":k,"training_rows":len(tr),"test_rows":len(te)} for k,tr,te in folds],
            "scores":scores,"contrasts":c,
            "environment_order_both_gates":all(c[k]["descriptive_gate"] for k in ("environment_order_vs_inventory","environment_order_vs_block")),
            "individual_order_both_gates":all(c[k]["descriptive_gate"] for k in ("individual_order_vs_inventory","individual_order_vs_block"))}

def tests():
    f=np.arange(7,dtype=float);s=list("AAAABBA")
    q=features(f,s,8.,"A");z=features(f[list(ALT)],[s[i] for i in ALT],8.,"A")
    assert all(q[k]==z[k] for k in FLOW_BAG+STATE_BAG)
    assert q["state_run_before"]==1 and q["state_switches"]==2
    assert all(q["alt_"+k]==z[k] for k in FLOW_ORDER+STATE_ORDER)
    assert q["flow_change7"]==8.
    df=pd.DataFrame({"date":["2018-06-20","2018-06-29","2018-07-02","2019-07-12"],"year":[2018,2018,2019,2020]})
    fs=blocked_folds(df)
    assert 1 not in next(tr for k,tr,te in fs if k==2019)
    assert fit([],False)["status"]=="NOT_EVALUABLE"
    print("Sequence inventory invariance, causal time order and purged fold tests passed",flush=True)

def run(mode,out):
    fish,hydro=acquire("fish"),acquire("hydro")
    original,rows,receipt=panel(fish,hydro)
    if mode!="all":
        rows=[r for r in rows if r["log_lock8"] is not None and r["lock7"] is not None]
    q=fit(rows,mode=="complete_gauges")
    result={"panel":mode,"receipt":receipt,"analysis":q,
            "scope":"same opened public daily-state panel; predictive history not causal movement or independent replication"}
    if mode=="complete_current":
        # Exact original 7-day effect on the very same complete-case rows,
        # without the new fish-history restriction. Compare with original gauge
        # model so sample restriction is not confused with added covariates.
        cc=[r for r in original if r["log_lock8"] is not None and r["lock7"] is not None]
        result["original_same_rows_covariate_audit"]={
            "without_additional_gauges":hindcast(cc,False),
            "with_additional_gauges":hindcast(cc,True)}
    out.mkdir(parents=True,exist_ok=True);write(out/f"sequence_{mode}.json",result)
    print("SEQUENCE_SUMMARY "+json.dumps(result,allow_nan=False),flush=True)

def summarize(src,out):
    modes=("all","complete_current","complete_gauges")
    res={m:json.loads((src/f"sequence_{m}.json").read_text()) for m in modes}
    a=res["complete_current"]["analysis"];b=res["complete_gauges"]["analysis"]
    for k in ("rows","fish","dates","water_years","changed"):
        if a[k]!=b[k]:raise ValueError("Complete-case panel mismatch")
    result={"scope":"post-discovery exploratory same-system predictive sequence comparison","panels":res}
    out.mkdir(parents=True,exist_ok=True);write(out/"sequence_summary.json",result)
    print("SEQUENCE_FINAL "+json.dumps({m:{"receipt":q["receipt"],"analysis":{k:v for k,v in q["analysis"].items() if k!="scores"},
        "model_log_loss":{k:v["log_loss"] for k,v in q["analysis"].get("scores",{}).items()},
        "original_same_rows_covariate_audit":{k:{"rows":v["rows"],"delta":v.get("history_minus_current_date_weighted_logloss"),"years_improved":v.get("years_improved")}
        for k,v in q.get("original_same_rows_covariate_audit",{}).items()}} for m,q in res.items()},allow_nan=False),flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--mode",choices=["test","run","summary"],required=True)
    p.add_argument("--panel",choices=["all","complete_current","complete_gauges"])
    p.add_argument("--input",type=Path);p.add_argument("--out",type=Path)
    a=p.parse_args()
    if a.mode=="test":tests()
    elif a.mode=="run":run(a.panel,a.out)
    else:summarize(a.input,a.out)
