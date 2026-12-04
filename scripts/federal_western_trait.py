"""Exploratory trait-dependent re-detection in the frozen western flow cohort.

Initial detections define the risk set. No biological extinction or dispersal claim.
A fixed morphology block, no trait selection by observed outcome.
"""
import argparse,json,math
from collections import Counter,defaultdict
from pathlib import Path
import numpy as np
import pandas as pd
from sklearn.compose import ColumnTransformer
from sklearn.impute import SimpleImputer
from sklearn.preprocessing import StandardScaler,OneHotEncoder
from sklearn.pipeline import make_pipeline
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import GroupKFold
from threadpoolctl import threadpool_limits
from federal_fish_flow import obtain_fish,rank,write
from federal_full_flow import MATRIX_SHA,BASE,INVENTORY,ORDER,ALT,attach

# Original codebook: body length (cm), body length/depth, caudal
# fin/peduncle depth, pectoral length/body length. Not measured swimming speed.
TRAITS=("MBl","BEl","CPt","PFs")
TC=tuple("trait_"+k for k in TRAITS)
CAT=("project","ecoregion","protocol","species","genus")
CTRL=BASE+("log_cpue0","log_relative_cpue0")
# Relative low-flow inventory contrasts at each survey; thresholds are
# relative to the preceding 365-day window, not a physiological threshold.
EXPOSURES=tuple(f"{k}_{t}" for t in (0,1) for k in ("low_days","relative_mean"))
IX=tuple(f"{a}__{b}" for a in TC for b in EXPOSURES)
OX=tuple(f"{a}__{b}" for a in TC for b in ORDER)
RX=tuple(f"{a}__{b}" for a in TC for b in ALT)

def read(p):return json.loads(p.read_text())
def tvec(z):
    if not z or any(z.get(k) is None for k in TRAITS):return None
    a=[float(z[k]) for k in TRAITS]
    if not np.isfinite(a).all() or min(a[:3])<=0 or a[3]<0:return None
    return dict(zip(TC,[math.log(a[0]),math.log(a[1]),math.log(a[2]),a[3]]))

def prepare(src,fish,flow,traits):
    rows=read(src/"national_frame.json")
    rows=[r for r in rows if r["previous_western_reach"]]
    if len(rows)!=86 or len({r["comid"] for r in rows})!=24:raise ValueError("Frozen western cohort changed")
    events={e["sample_id"]:e for e in read(src/"national_events.json")}
    tv=read(traits/"national_trait_values.json")
    tr=read(traits/"national_trait_receipt.json")
    if tv["source_doi"]!="10.14278/rodare.1316" or tr["exact_name_observed_species"]!=274 or len(tv["species"])!=274:raise ValueError("Trait receipt mismatch")
    vectors={k:tvec(v) for k,v in tv["species"].items()}
    zz=[read(p) for p in sorted(flow.glob("**/interval_*.json"))]
    if len(zz)!=86 or {q["case_id"] for q in zz}!={rank(r) for r in rows} or any(q["status"]!="ok" for q in zz):
        raise ValueError("Incomplete western flow artifacts")
    by={r["case_id"]:r["flow"] for r in zz}
    df,receipt=obtain_fish(fish)
    if receipt["csv_sha256"]!=MATRIX_SHA:raise ValueError("Frozen fish source changed")
    q=df[df.Agency.eq("USGS")&df.SampleMethod.eq("Shocking")]
    lookup=defaultdict(list)
    for j,r in q.iterrows():lookup[str(r.SampleID)].append(j)
    records=[];ex=Counter();original=0;allsp=set();included=set()
    for r in rows:
        key=rank(r)
        a=set(events[r["sample0"]]["species"]);b=set(events[r["sample1"]]["species"])
        if (len(a),len(b),len(a-b))!=(r["richness0"],r["richness1"],r["lost"]):raise ValueError("Risk set mismatch")
        hits=[]
        for j in lookup[r["sample0"]]:
            x=df.loc[j]
            if str(x.SiteNumber)==r["site"] and str(x.StudyReachName)==r["reach_name"] and str(x.ProjectLabel)==r["project"] and str(x.CollectionDate)==r["date0"] and float(x.COMID)==r["comid"] and float(x.MethodEffort)==r["effort0"]:
                hits.append(j)
        if len(hits)!=1:raise ValueError("Initial survey match ambiguous")
        values={s:float(df.loc[hits[0],s.replace(" ",".")]) for s in a}
        if not all(math.isfinite(v) and v>0 for v in values.values()):raise ValueError("Invalid initial CPUE")
        total=sum(values.values())
        f=by[key];z=attach(r,f)
        for t in (0,1):
            p=f[f"date{t}"]
            z[f"relative_mean_{t}"]=math.log1p(p["mean_flow"])-math.log1p(p["reference_q20_m3s"])
        for s in sorted(a):
            original+=1;allsp.add(s)
            if vectors.get(s) is None:
                ex["missing_or_invalid_morphology"]+=1;continue
            v={**z,**vectors[s],"species":s,"genus":s.split()[0],
               "log_cpue0":math.log(values[s]),"log_relative_cpue0":math.log(values[s]/total),
               "y":int(s not in b)}
            # Interaction inputs on fixed interpretable scales to avoid using
            # test-set means. Training-fold preprocessing still standardizes.
            for trait in TC:
                for k in EXPOSURES+ORDER+ALT:
                    v[f"{trait}__{k}"]=v[trait]*v[k]
            records.append(v);included.add(s)
    info={"intervals":len(rows),"source_risk_rows":original,"eligible_rows":len(records),
          "source_species":len(allsp),"eligible_species":len(included),"excluded":dict(ex),
          "scope":"species initially detected, complete selected traits; response is later non-redetection"}
    return records,info

def describe(rows):
    return {"rows":len(rows),"species":len({r["species"] for r in rows}),"intervals":len({r["case_id"] for r in rows}),
            "reaches":len({r["comid"] for r in rows}),"not_redetected":sum(r["y"] for r in rows),
            "redetected":sum(1-r["y"] for r in rows),"order_contrast_reaches":len({r["comid"] for r in rows if r["order_differs"]})}

def fit(rows,split):
    info=describe(rows)
    if info["reaches"]<20 or info["intervals"]<40 or info["species"]<20 or min(info["not_redetected"],info["redetected"])<30 or info["order_contrast_reaches"]<5:
        return {**info,"status":"NOT_EVALUABLE"}
    df=pd.DataFrame(rows);y=df.y.to_numpy(int)
    g=df.comid.to_numpy() if split=="reach" else df.species.to_numpy()
    # Each reach receives equal total weight, each interval equal weight
    # within reach, and each eligible species equal weight within interval.
    n=df.groupby("case_id")["y"].transform("size").to_numpy(float)
    m=df.groupby("comid")["case_id"].transform("nunique").to_numpy(float)
    w=1/(n*m)
    # Compute train weights within each fold from training rows only:
    # grouped species holdout changes per-interval risk-set size.
    folds=list(GroupKFold(5).split(df,y,g))
    if any(len(set(y[tr]))<2 for tr,te in folds):return {**info,"status":"NOT_EVALUABLE_TRAIN_CLASSES"}
    common=CTRL+INVENTORY+ORDER
    specs={"base":common,"traits":common+TC,"inventory_interaction":common+TC+IX,
           "actual_interaction":common+TC+IX+OX,"reversed_interaction":common+TC+IX+RX}
    scores={}
    for name,cols in specs.items():
        pred=np.full(len(df),np.nan)
        for tr,te in folds:
            if set(g[tr])&set(g[te]):raise AssertionError("Group leakage")
            train=df.iloc[tr]
            wt=1/(train.groupby("case_id")["y"].transform("size").to_numpy(float)*train.groupby("comid")["case_id"].transform("nunique").to_numpy(float))
            p=ColumnTransformer([("num",make_pipeline(SimpleImputer(strategy="median",add_indicator=True,keep_empty_features=True),StandardScaler()),list(cols)),
                                 ("cat",OneHotEncoder(handle_unknown="ignore"),list(CAT))])
            mod=make_pipeline(p,LogisticRegression(C=1.,max_iter=2500,solver="lbfgs"))
            with threadpool_limits(limits=1):
                mod.fit(train,y[tr],logisticregression__sample_weight=wt*len(tr)/wt.sum())
                pred[te]=mod.predict_proba(df.iloc[te])[:,1]
        if not np.isfinite(pred).all():raise ValueError("Incomplete predictions")
        p=np.clip(pred,1e-8,1-1e-8)
        loss=-y*np.log(p)-(1-y)*np.log1p(-p)
        scores[name]={"log_loss":float(np.average(loss,weights=w)),"brier":float(np.average((y-p)**2,weights=w)),
                      "fold_log_loss":{str(i):float(np.average(loss[te],weights=w[te])) for i,(tr,te) in enumerate(folds,1)}}
    contrasts={}
    for label,a,b in (("trait_main","traits","base"),("trait_inventory","inventory_interaction","traits"),
                      ("trait_order","actual_interaction","inventory_interaction"),("trait_order_vs_reversed","actual_interaction","reversed_interaction")):
        x,z=scores[a],scores[b];d=x["log_loss"]-z["log_loss"];rel=-100*d/z["log_loss"]
        by={k:x["fold_log_loss"][k]-z["fold_log_loss"][k] for k in x["fold_log_loss"]}
        nbetter=sum(v<0 for v in by.values())
        contrasts[label]={"delta":d,"improvement_pct":rel,"folds_improved":nbetter,"folds":len(by),
                          "by_fold_delta":by,"gate":bool(rel>=.5 and nbetter>=4)}
    return {**info,"status":"EXPLORATORY","split":split,"scores":scores,"contrasts":contrasts,
            "order_both_gates":all(contrasts[k]["gate"] for k in ("trait_order","trait_order_vs_reversed"))}

def tests():
    assert tvec({"MBl":20,"BEl":3,"CPt":2,"PFs":0}) is not None
    assert tvec({"MBl":0,"BEl":3,"CPt":2,"PFs":.2}) is None
    assert fit([],"reach")["status"]=="NOT_EVALUABLE"
    assert len(IX)==16 and len(OX)==len(RX)==24
    print("Trait block, risk-set and sample gate tests passed",flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("source","fish","flow","traits","out"):p.add_argument("--"+k,type=Path)
    p.add_argument("--self-test",action="store_true");a=p.parse_args()
    if a.self_test:tests()
    else:
        rows,receipt=prepare(a.source,a.fish,a.flow,a.traits)
        result={"receipt":receipt,"models":{k:fit(rows,k) for k in ("reach","species")},
                "scope":"opened western cohort; morphology-linked incremental predictive comparison, no causal effect or independent confirmation"}
        a.out.mkdir(parents=True,exist_ok=True);write(a.out/"western_trait_summary.json",result)
        print("WESTERN_TRAIT_SUMMARY "+json.dumps(result,allow_nan=False),flush=True)
