"""Distinguish residence duration from earlier order, on the opened Murray cod panel."""
import argparse,datetime as dt,json,math
from pathlib import Path
import numpy as np
import pandas as pd
from collections import Counter
from sklearn.compose import ColumnTransformer
from sklearn.preprocessing import StandardScaler,OneHotEncoder
from sklearn.pipeline import make_pipeline
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import GroupKFold
from threadpoolctl import threadpool_limits
from fish_flow_history import acquire,strict_dates,present,basic,DAY,BASE,CAT,write
from fish_sequence_memory import panel,blocked_folds,score,compare,FLOW_BAG,FLOW_ORDER,STATE_BAG,GAUGES

# Keep the maximal trailing run of current state and the immediately
# preceding distinct state unchanged; reverse only the earlier prefix.
# This preserves inventory, capped tenure, last state and last distinct state.
def seq_features(s,origin):
    run=0
    for x in reversed(s):
        if x!=origin:break
        run+=1
    cut=max(0,len(s)-run-1)
    alt=list(reversed(s[:cut]))+list(s[cut:])
    def calculate(x):
        seq=list(x)+[origin]
        switch=[int(a!=b) for a,b in zip(seq[:-1],seq[1:])]
        # No future states; return events refer to previous revisits in the window.
        return {"switches":sum(switch),"recent_switches":sum(switch[-3:]),
                "switch_recency":sum((j+1)*v for j,v in enumerate(switch)),
                "revisits":sum(seq[j]!=seq[j-1] and seq[j] in seq[:j-1] for j in range(1,len(seq)))}
    a,b=calculate(s),calculate(alt)
    assert Counter(s)==Counter(alt) and s[cut:]==alt[cut:]
    return {"tenure":str(run),"last_state":s[-1],"previous_distinct":s[cut] if cut<len(s) and run<len(s) else "none",
            **a,**{"alt_"+k:v for k,v in b.items()},"contrast":int(a!=b)}
ORDER=("switches","recent_switches","switch_recency","revisits")
def prepare():
    fish,hydro=acquire("fish"),acquire("hydro")
    _,rows,receipt=panel(fish,hydro)
    if len(rows)!=68665:raise ValueError("Frozen sequence panel changed")
    dates,_=strict_dates([r["Date"] for r in fish],"fish")
    st={(str(r["FishID"]).strip(),d):str(r["Location"]).strip() for d,r in zip(dates,fish) if present(r["Location"])}
    for r in rows:
        d=dt.date.fromisoformat(r["date"])
        s=[st[(r["fish"],d-k*DAY)] for k in range(7,0,-1)]
        q=seq_features(s,r["origin"])
        if int(q["tenure"])!=r["state_run_before"] or q["switches"]!=r["state_switches"]:raise ValueError("Original sequence mismatch")
        r.update(q)
    return rows,receipt

def fit(rows,extra,split):
    q=basic(rows);q["contrasting_rows"]=sum(r["contrast"] for r in rows)
    q["contrasting_changes"]=sum(r["contrast"]*r["y"] for r in rows)
    if len({r["fish"] for r in rows})<10 or q["water_years"]<4 or q["changed"]<30:
        return {**q,"status":"NOT_EVALUABLE"}
    df=pd.DataFrame(rows);y=df.y.to_numpy();ys=df.year.to_numpy()
    w=1/df.groupby("date")["y"].transform("size").to_numpy()
    base=BASE+(GAUGES if extra else ())+FLOW_BAG+FLOW_ORDER+STATE_BAG
    cat=CAT
    suffix=("tenure","last_state","previous_distinct")
    specs={"inventory":(base,cat),"residence":(base,cat+suffix),
           "earlier_order":(base+ORDER,cat+suffix),
           "suffix_preserving_reference":(base+tuple("alt_"+k for k in ORDER),cat+suffix)}
    if split=="year":
        folds=blocked_folds(df)
    else:
        folds=[(i,tr,te) for i,(tr,te) in enumerate(GroupKFold(n_splits=5).split(df,y,groups=df.fish),1)]
        if any(set(df.fish.iloc[tr])&set(df.fish.iloc[te]) for k,tr,te in folds):raise AssertionError("Fish leakage")
    scores={};contrast_scores={};flags=df.contrast.to_numpy().astype(bool)
    for name,(nums,cats) in specs.items():
        pred=np.full(len(df),np.nan)
        for k,tr,te in folds:
            if len(set(y[tr]))<2:return {**q,"status":"NOT_EVALUABLE_TRAIN_CLASS"}
            prep=ColumnTransformer([("num",StandardScaler(),list(nums)),
                 ("cat",OneHotEncoder(handle_unknown="ignore"),list(cats))])
            model=make_pipeline(prep,LogisticRegression(C=1.,max_iter=2000,solver="lbfgs"))
            wt=w[tr]*len(tr)/w[tr].sum()
            with threadpool_limits(limits=1):
                model.fit(df.iloc[tr],y[tr],logisticregression__sample_weight=wt)
                pred[te]=model.predict_proba(df.iloc[te])[:,1]
        if not np.isfinite(pred).all():raise ValueError("Incomplete predictions")
        labels=ys if split=="year" else np.zeros(len(y),int)
        if split=="fish":
            for k,tr,te in folds:labels[te]=k
        scores[name]=score(y,pred,w,labels)
        if flags.any():contrast_scores[name]=score(y[flags],pred[flags],w[flags],labels[flags])
    c={k:compare(scores,new,ref) for k,new,ref in (
         ("residence_vs_inventory","residence","inventory"),
         ("earlier_order_vs_residence","earlier_order","residence"),
         ("earlier_order_vs_reference","earlier_order","suffix_preserving_reference"))}
    return {**q,"status":"EXPLORATORY","split":split,"scores":scores,"contrasts":c,
            "contrast_subset_scores":contrast_scores,
            "earlier_order_gate":all(c[k]["descriptive_gate"] for k in ("earlier_order_vs_residence","earlier_order_vs_reference"))}

def tests():
    a=seq_features(list("ABCDBAA"),"A")
    assert a["tenure"]=="2" and a["last_state"]=="A" and a["previous_distinct"]=="B"
    assert seq_features(list("AAAAAAA"),"A")["contrast"]==0
    assert seq_features(list("ABCBCBD"),"A")["tenure"]=="0"
    print("Suffix-preserving history tests passed",flush=True)

def run(out,mode):
    rows,receipt=prepare()
    extra=mode.startswith("gauges")
    if extra:rows=[r for r in rows if r["log_lock8"] is not None and r["lock7"] is not None]
    result={"mode":mode,"receipt":receipt,"result":fit(rows,extra,mode.split("_")[-1]),
            "scope":"post-discovery same-system predictive audit; not cognition or causal movement"}
    out.mkdir(parents=True,exist_ok=True);write(out/f"residence_{mode}.json",result)
    print("RESIDENCE_SUMMARY "+json.dumps(result,allow_nan=False),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path);p.add_argument("--mode",choices=["all_year","gauges_year","all_fish","gauges_fish"]);p.add_argument("--self-test",action="store_true")
    a=p.parse_args()
    if a.self_test:tests()
    else:run(a.out,a.mode)
