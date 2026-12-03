"""Full frozen western-US repeat-survey cohort: flow inventory versus order.
Exploratory prediction of recorded assemblage turnover, not colonization.
"""
import argparse,hashlib,json,math,traceback
from collections import Counter,defaultdict
from pathlib import Path
import numpy as np
import pandas as pd
from sklearn.compose import ColumnTransformer
from sklearn.impute import SimpleImputer
from sklearn.preprocessing import StandardScaler,OneHotEncoder
from sklearn.pipeline import make_pipeline
from sklearn.linear_model import Ridge
from sklearn.model_selection import GroupKFold
from federal_fish_flow import open_flow,probe,rank,obtain_fish,write,NAME

SHARDS=8
MATRIX_SHA="6446bdb85b44d85f0882abe356f014db6c43adbe3e158175c69e1098d367c8d8"
FLOW_SHA="44300607ad3d783a428fe0e0a7c5c09c4f429f64f6e93f43ee8dbef40634b29c"
ORDER_KEYS=("max_low_run","days_since_low","last30_low_days")
BASE=("log_richness0","log_lag","log_effort0","log_effort_ratio","sin_season","cos_season","year1",
      "stream_order","log_width","log_length0","log_length_ratio","lat","lon")
CATS=("project","ecoregion","protocol")
INVENTORY=tuple(f"{key}_{t}" for t in (0,1) for key in ("q20","prior","mean","q10","q25","q50","q75","q90","low_days"))
ORDER=tuple(f"{key}_{t}" for t in (0,1) for key in ORDER_KEYS)
ALT=tuple("reversed_"+k for k in ORDER)

def read(p):return json.loads(p.read_text())
def num(x):
    try:
        v=float(x);return v if math.isfinite(v) else None
    except (ValueError,TypeError):return None
def category(x):
    return str(x) if pd.notna(x) else "[missing]"
def logpos(x):
    v=num(x);return math.log(v) if v is not None and v>0 else None
def validate_frame(folder):
    rr=read(folder/"candidate_frame.json")
    if len(rr)!=86 or len({rank(r) for r in rr})!=86 or len({r["comid"] for r in rr})!=24:
        raise ValueError("Frozen 86-interval frame mismatch")
    if {r["agency"] for r in rr}!={"USGS"}:raise ValueError("Unexpected agency")
    p=read(folder/"federal_flow_summary.json")
    if p["fish_source"]["csv_sha256"]!=MATRIX_SHA or p["flow_source"]["metadata_sha256"]!=FLOW_SHA:
        raise ValueError("Pilot source receipt mismatch")
    old=read(folder/"pilot_cases.json")
    if len(old)!=12 or any(z["status"]!="ok" for z in old):raise ValueError("Pilot success receipt mismatch")
    previous={rank(z["case"]):z for z in old}
    if not set(previous)<={rank(r) for r in rr}:raise ValueError("Pilot cases not in full frame")
    return sorted(rr,key=rank),previous

def run(src,shard,out):
    rr,old=validate_frame(src)
    ds,ids,receipt=open_flow()
    if receipt["metadata_sha256"]!=FLOW_SHA or receipt["units"]!="m3 s-1":
        ds.close();raise ValueError("Flow metadata/units changed")
    out.mkdir(parents=True,exist_ok=True)
    try:
        for r in rr[int(shard)::SHARDS]:
            k=rank(r)
            try:
                if r["comid"] not in ids:raise ValueError("Frozen COMID missing")
                z=probe(ds,r)
                if k in old and z!=old[k]["flow"]:raise ValueError("Prior pilot window hash/features changed")
                rec={"case_id":k,"status":"ok","flow":z,"reproduced_pilot":k in old}
            except Exception as e:
                traceback.print_exc();rec={"case_id":k,"status":"error","reason":str(e)}
            write(out/f"interval_{k}.json",rec)
    finally:ds.close()

def add_metadata(rr,df):
    # Match frozen agency/sample/gear identity, COMID, dates and effort.
    # Source SampleID is unique in the eligible western panel but may
    # repeat for other gears in the national matrix.
    q=df[df.SampleMethod.eq("Shocking")].copy()
    q=q[q.Agency.eq("USGS")].copy()
    taxa=[k for k in df if NAME.fullmatch(k)]
    lookup=defaultdict(list)
    for j,r in q.iterrows():lookup[(str(r["Agency"]),str(r["SampleID"]))].append(j)
    out=[]
    for r in rr:
        es=[]
        for k in (0,1):
            hits=[]
            for j in lookup[(r["agency"],r[f"sample{k}"])]:
                v=df.loc[j]
                if num(v.COMID)==r["comid"] and str(v.CollectionDate)==r[f"date{k}"] and str(v.SiteNumber)==r["site"] and str(v.ProjectLabel)==r["project"] and str(v.StudyReachName)==r["reach_name"] and num(v.MethodEffort)==r[f"effort{k}"]:
                    hits.append(j)
            if len(hits)!=1:raise ValueError("Frozen survey crosswalk not unique")
            es.append(df.loc[hits[0]])
        a,b=es
        aa=pd.to_numeric(a[taxa],errors="raise").to_numpy(float)>0
        bb=pd.to_numeric(b[taxa],errors="raise").to_numpy(float)>0
        if (int(aa.sum()),int(bb.sum()),int((~aa&bb).sum()),int((aa&~bb).sum()))!=(r["richness0"],r["richness1"],r["gained"],r["lost"]):
            raise ValueError("Archived fish outcomes not reproduced")
        union=int((aa|bb).sum())
        if not union or abs(1-(aa&bb).sum()/union-r["jaccard_turnover"])>1e-10:raise ValueError("Archived turnover not reproduced")
        t=pd.Timestamp(r["date1"]);angle=2*math.pi*(t.dayofyear-1)/365.2425
        l0,l1=logpos(a.ReachLengthFished_m),logpos(b.ReachLengthFished_m)
        out.append({**r,"case_id":rank(r),"y":r["jaccard_turnover"],
              "log_richness0":math.log1p(r["richness0"]),"log_lag":math.log(r["lag_days"]),
              "log_effort0":math.log(r["effort0"]),"log_effort_ratio":math.log(r["effort1"]/r["effort0"]),
              "sin_season":math.sin(angle),"cos_season":math.cos(angle),"year1":t.year,
              "stream_order":num(a.StreamOrder),"log_width":logpos(a.PredictedWettedWidth_m),
              "log_length0":l0,"log_length_ratio":l1-l0 if l0 is not None and l1 is not None else None,
              "length_comparable":l0 is not None and l1 is not None and abs(l1-l0)<=math.log(2)+1e-12,
              "lat":num(a.Latitude_dd),"lon":num(a.Longitude_dd),
              "ecoregion":category(a.NARS_Ecoregion),"protocol":category(a.SampleTypeCode)})
    return out

def attach(r,flow):
    z=dict(r)
    for t in (0,1):
        q=flow[f"date{t}"]
        for k,key in (("q20","reference_q20_m3s"),("prior","prior_day_flow"),("mean","mean_flow")):
            z[f"{k}_{t}"]=math.log1p(q[key])
        for k,v in zip(("q10","q25","q50","q75","q90"),q["flow_quantiles"]):
            z[f"{k}_{t}"]=math.log1p(v)
        z[f"low_days_{t}"]=q["low_days"]
        for k in ORDER_KEYS:
            z[f"{k}_{t}"]=q[k];z[f"reversed_{k}_{t}"]=q["reversed_"+k]
    z["order_differs"]=any(z[k]!=z["reversed_"+k] for k in ORDER)
    return z

def info(rows):
    return {"intervals":len(rows),"reaches":len({r["comid"] for r in rows}),
            "projects":len({r["project"] for r in rows}),"ecoregions":dict(Counter(r["ecoregion"] for r in rows)),
            "order_different_intervals":sum(r["order_differs"] for r in rows),
            "order_different_reaches":len({r["comid"] for r in rows if r["order_differs"]}),
            "turnover_mean":float(np.mean([r["y"] for r in rows])) if rows else None,
            "turnover_median":float(np.median([r["y"] for r in rows])) if rows else None,
            "sampled_length_comparable":sum(r["length_comparable"] for r in rows),
            "numeric_covariate_missingness":{k:sum(r[k] is None for r in rows) for k in BASE}}
def fit(rows,split):
    q=info(rows)
    if q["intervals"]<40 or q["reaches"]<20 or q["order_different_reaches"]<5:
        return {**q,"status":"NOT_EVALUABLE_SAMPLE_OR_CONTRAST"}
    df=pd.DataFrame(rows);y=df.y.to_numpy(float);g=df.comid.to_numpy()
    if not np.isfinite(y).all() or np.ptp(y)<=0:raise ValueError("Invalid response")
    w=1/df.groupby("comid")["y"].transform("size").to_numpy()
    if split=="reach":
        folds=[(str(i),tr,te) for i,(tr,te) in enumerate(GroupKFold(5).split(df,y,g),1)]
    else:
        # Only if released ecoregion labels form whole-reach groups.
        if any(df.groupby("comid").ecoregion.nunique()>1) or "[missing]" in set(df.ecoregion):
            return {**q,"status":"NOT_EVALUABLE_ECOREGION"}
        groups=sorted(set(df.ecoregion))
        if len(groups)<3:return {**q,"status":"NOT_EVALUABLE_ECOREGION"}
        folds=[(k,np.flatnonzero(df.ecoregion.to_numpy()!=k),np.flatnonzero(df.ecoregion.to_numpy()==k)) for k in groups]
        if any(len(set(g[tr]))<10 or len(set(g[te]))<2 for k,tr,te in folds):
            return {**q,"status":"NOT_EVALUABLE_ECOREGION_FOLD"}
    models={"baseline":BASE,"inventory":BASE+INVENTORY,"actual_order":BASE+INVENTORY+ORDER,
            "reversed_order":BASE+INVENTORY+ALT}
    scores={}
    for name,cols in models.items():
        pred=np.full(len(df),np.nan)
        for k,tr,te in folds:
            if set(g[tr])&set(g[te]):raise AssertionError("Reach leakage")
            pre=ColumnTransformer([("numeric",make_pipeline(SimpleImputer(strategy="median",add_indicator=True,keep_empty_features=True),StandardScaler()),list(cols)),
                  ("categorical",OneHotEncoder(handle_unknown="ignore"),list(CATS))])
            model=make_pipeline(pre,Ridge(alpha=10.))
            wt=w[tr]*len(tr)/w[tr].sum()
            model.fit(df.iloc[tr],y[tr],ridge__sample_weight=wt)
            pred[te]=np.clip(model.predict(df.iloc[te]),0,1)
        if not np.isfinite(pred).all():raise ValueError("Incomplete held-out predictions")
        loss=(y-pred)**2;ab=np.abs(y-pred)
        scores[name]={"reach_weighted_mse":float(np.average(loss,weights=w)),
                      "reach_weighted_mae":float(np.average(ab,weights=w)),
                      "fold_mse":{k:float(np.average(loss[te],weights=w[te])) for k,tr,te in folds}}
    contrasts={}
    for name,new,ref in (("inventory","inventory","baseline"),("actual_vs_inventory","actual_order","inventory"),("actual_vs_reversed","actual_order","reversed_order")):
        a,b=scores[new],scores[ref];d=a["reach_weighted_mse"]-b["reach_weighted_mse"]
        rel=-100*d/b["reach_weighted_mse"] if b["reach_weighted_mse"]>0 else None
        by={k:a["fold_mse"][k]-b["fold_mse"][k] for k,tr,te in folds}
        improved=sum(v<0 for v in by.values())
        contrasts[name]={"delta_mse":d,"relative_improvement_pct":rel,"folds_improved":improved,"folds":len(by),
                         "by_fold_delta":by,"descriptive_gate":bool(rel is not None and rel>=.5 and improved>=math.ceil(2*len(by)/3))}
    return {**q,"status":"EXPLORATORY_REACH_BLOCKED_HINDCAST","split":split,"scores":scores,"contrasts":contrasts,
            "order_both_gates":all(contrasts[k]["descriptive_gate"] for k in ("actual_vs_inventory","actual_vs_reversed"))}

def summarize(src,fish,cases,out):
    rr,old=validate_frame(src);df,receipt=obtain_fish(fish)
    if receipt["csv_sha256"]!=MATRIX_SHA:raise ValueError("Matrix changed")
    zz=[read(p) for p in sorted(cases.glob("**/interval_*.json"))]
    expected={rank(r) for r in rr}
    if len(zz)!=len(rr) or {r["case_id"] for r in zz}!=expected:raise ValueError("Incomplete full cohort")
    lookup={r["case_id"]:r for r in zz}
    m=add_metadata(rr,df)
    rows=[attach(r,lookup[r["case_id"]]["flow"]) for r in m if lookup[r["case_id"]]["status"]=="ok"]
    result={"source_pilot_run":47141239066,"intended":len(rr),"flow_success":len(rows),
            "flow_failures":[{"case_id":z["case_id"],"reason":z.get("reason")} for z in zz if z["status"]!="ok"],
            "pilot_windows_reproduced":sum(z.get("reproduced_pilot",False) for z in zz),
            "order_feature_difference_counts":{k:sum(r[k]!=r["reversed_"+k] for r in rows) for k in ORDER},
            "models":{"all_reaches":fit(rows,"reach"),"ecoregion_holdout":fit(rows,"ecoregion"),
                      "length_comparable_reaches":fit([r for r in rows if r["length_comparable"]],"reach")},
            "scope":"post-feasibility western USGS sampled assemblage turnover and modeled flow; no organism path, causal effect, or continental extrapolation"}
    out.mkdir(parents=True,exist_ok=True);write(out/"federal_full_summary.json",result)
    print("FEDERAL_FULL_SUMMARY "+json.dumps(result,allow_nan=False),flush=True)
    if not rows:raise RuntimeError("No flow joins; not evaluable")

def tests():
    from federal_fish_flow import features,tests as original_tests
    original_tests()
    flow=features(np.r_[np.arange(365,dtype=float),np.arange(90,dtype=float)])
    z=attach({},{"date0":flow,"date1":flow})
    assert z["low_days_0"]==73 and z["order_differs"]
    assert len(INVENTORY)==18 and len(ORDER)==len(ALT)==6
    assert fit([],"reach")["status"]=="NOT_EVALUABLE_SAMPLE_OR_CONTRAST"
    # Test model and complete holdout mechanics on synthetic observations.
    rr=[]
    for k in range(24):
        for j in range(2):
            r={x:float((k+j)%7) for x in BASE+INVENTORY+ORDER+ALT}
            r.update({"comid":k,"y":((k+j)%7)/6,"project":"p","ecoregion":str(k%3),"protocol":"w",
                      "length_comparable":True,"order_differs":True})
            rr.append(r)
    q=fit(rr,"reach")
    assert q["status"].startswith("EXPLORATORY") and q["reaches"]==24
    print("Frozen cohort, order features, and reach-block model tests passed",flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--mode",choices=["test","run","summary"],required=True)
    p.add_argument("--source",type=Path);p.add_argument("--fish",type=Path);p.add_argument("--cases",type=Path);p.add_argument("--out",type=Path);p.add_argument("--shard");a=p.parse_args()
    if a.mode=="test":tests()
    elif a.mode=="run":run(a.source,a.shard,a.out)
    else:summarize(a.source,a.fish,a.cases,a.out)
