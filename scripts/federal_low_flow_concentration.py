"""New endpoint on the fixed complete-gap cohort: catch concentration, not chronology.
No new hydrograph access. Observed electrofishing CPUE is not density or abundance.
"""
import argparse,hashlib,json,math
from collections import Counter,defaultdict
from pathlib import Path
import numpy as np
import pandas as pd
import statsmodels.api as sm
from federal_fish_flow import obtain_fish,rank,NAME
from federal_full_flow import MATRIX_SHA,add_metadata
GAP_HASHES={"1":"04cc481fac3b52b22dc8a343c86c146f364335afdeb09316e0db4bc8d0cd1c8b","2":"be8f9b3f087d2ced92fcbbfcdada38076226ec047867d68a200e9d409fce0a9f","3":"0ec8dd981afbf25beb60b0afe8cde2f776453ab630bfb13a738fd0ffc9f61f4a","4":"ddbbc738cdc67940a86411a108f6e52fb34a695b3af8935d08577d14f10fc951"}
OUTCOMES=("log_total_cpue_ratio","log_richness_ratio","log_effective_taxa_ratio","log_evenness_ratio")
CONTROLS=("initial_log_cpue","initial_log_richness","low_days0","log_effort_ratio","log_length_ratio","sin_season","cos_season","year1","log_lag")
def require(b,msg):
    if not b:raise ValueError(msg)
def read(p):return json.loads(p.read_text())
def hashfile(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def summarize(v):
    x=np.asarray(v,float);require(np.isfinite(x).all() and (x>=0).all() and x.sum()>0,"Invalid positive-community CPUE")
    total=float(x.sum());p=x/total;s=int((x>0).sum());n=float(1/(p*p).sum())
    return {"total_cpue":total,"richness":s,"effective_taxa":n,"evenness":n/s,"dominant_share":float(p.max())}
def load(source,fish,gaps):
    rows=read(source/"national_frame.json")
    require(len(rows)==535 and len({rank(r) for r in rows})==535,"Frame identity")
    new=[r for r in rows if not r["previous_western_reach"]]
    require(len(new)==449 and len({r["comid"] for r in new})==133,"Frozen new reach cohort")
    require(read(source/"national_frame_receipt.json")["matrix_sha256"]==MATRIX_SHA,"Matrix provenance")
    cases={}
    for n in range(1,5):
        root=gaps/f"gap-stage{n}";p=root/"gap_cases.json";rc=read(root/"gap_receipt.json");z=read(p)
        require(rc["stage"]==n and hashfile(p)==rc["cases_sha256"]==GAP_HASHES[str(n)],"Frozen gap artifact hash")
        require(len(z)==rc["case_count"] and dict(Counter(x["status"] for x in z))==rc["status_counts"],"Gap receipt counts")
        require(len({x["case_id"] for x in z})==len(z) and not set(cases)&{x["case_id"] for x in z},"Duplicate case")
        cases.update({x["case_id"]:x for x in z})
    require(set(cases)=={rank(r) for r in new},"Complete case keys")
    rr=[r for r in new if cases[rank(r)]["status"]=="complete_gap"]
    require(len(rr)==378 and len({r["comid"] for r in rr})==118 and sum(r["length_comparable"] for r in rr)==375,"Frozen complete-gap cohort")
    df,receipt=obtain_fish(fish);require(receipt["csv_sha256"]==MATRIX_SHA and df.shape==(6044,708),"Frozen fish matrix")
    taxa=[k for k in df if NAME.fullmatch(k)];require(len(taxa)==685,"Taxa inventory")
    # Unchanged crosswalk check from the completed national analysis.
    add_metadata(rr,df)
    lookup=defaultdict(list)
    for j,v in df[df.Agency.eq("USGS")&df.SampleMethod.eq("Shocking")].iterrows():
        lookup[str(v.SampleID)].append(j)
    events={e["sample_id"]:e for e in read(source/"national_events.json")}
    out=[]
    for r in rr:
        endpoints=[]
        for t in (0,1):
            hits=[]
            for j in lookup[r[f"sample{t}"]]:
                v=df.loc[j]
                if str(v.SiteNumber)==r["site"] and str(v.StudyReachName)==r["reach_name"] and str(v.ProjectLabel)==r["project"] and str(v.CollectionDate)==r[f"date{t}"] and float(v.COMID)==r["comid"] and float(v.MethodEffort)==r[f"effort{t}"]:hits.append(j)
            require(len(hits)==1,"Unique sample match")
            x=pd.to_numeric(df.loc[hits[0],taxa],errors="raise").to_numpy(float)
            sp={k.replace("."," ") for k,b in zip(taxa,x>0) if b}
            require(sp==set(events[r[f"sample{t}"]]["species"]) and len(sp)==r[f"richness{t}"],"Frozen event outcomes")
            endpoints.append(summarize(x))
        a,b=endpoints;h=cases[rank(r)]["full_between_surveys"]
        q=h["date0"];f=h["date1"]
        require(q["reference_q20_m3s"]==f["reference_q20_m3s"],"Reference changed")
        require(0<=q["low_days"]<=1 and 0<=f["low_days"]<=1,"Low-day proportion")
        z={**r,"case_id":rank(r),"low_days0":q["low_days"],"low_days_gap":f["low_days"],
            "low_flow_10pp":10*f["low_days"],"initial_log_cpue":math.log(a["total_cpue"]),
            "initial_log_richness":math.log(a["richness"])}
        for k in ("total_cpue","richness","effective_taxa","evenness","dominant_share"):
            z[k+"0"]=a[k];z[k+"1"]=b[k]
        for k in ("total_cpue","richness","effective_taxa","evenness"):z["log_"+k+"_ratio"]=math.log(b[k]/a[k])
        out.append(z)
    return pd.DataFrame(out)
def model(d,y,controls):
    cols=["low_flow_10pp",*controls]
    q=d[["comid",y,*cols]].dropna().copy()
    # No synthetic filling of missing fished length. Equal weight per
    # interval; cluster covariance by reach. Demean within reach to remove
    # all reach-fixed intercepts, including baseline network properties.
    sizes=q.groupby("comid")[y].transform("size");q=q[sizes>=2]
    if q.empty:return {"status":"NOT_EVALUABLE"}
    q=q.loc[q.groupby("comid")["low_flow_10pp"].transform("std").fillna(0)>1e-12].copy()
    if q.comid.nunique()<20 or len(q)<40:return {"status":"NOT_EVALUABLE","rows":len(q),"reaches":int(q.comid.nunique())}
    x=q[[y,*cols]]-q.groupby("comid")[[y,*cols]].transform("mean")
    keep=[c for c in cols if np.ptp(x[c])>1e-12]
    if "low_flow_10pp" not in keep or np.linalg.matrix_rank(x[keep].to_numpy())!=len(keep):return {"status":"NOT_EVALUABLE_RANK","rows":len(q),"reaches":int(q.comid.nunique())}
    # Within transformation: no additional constant. Cluster intervals
    # not treated as independent. CI is exploratory, not multiplicity-adjusted.
    fit=sm.OLS(x[y],x[keep]).fit(cov_type="cluster",cov_kwds={"groups":q.comid,"use_correction":True},use_t=True)
    a=float(fit.params["low_flow_10pp"]);lo,hi=map(float,fit.conf_int().loc["low_flow_10pp"])
    return {"status":"ESTIMATED","rows":len(q),"reaches":int(q.comid.nunique()),"coef_log_ratio_per_10pp":a,
        "ci95":[lo,hi],"percent_change":100*math.expm1(a),"percent_ci95":[100*math.expm1(lo),100*math.expm1(hi)],"controls":keep}
def run(source,fish,gaps,out):
    d=load(source,fish,gaps)
    out.mkdir(parents=True,exist_ok=True)
    fields=["case_id","comid","ecoregion","project","protocol","sample0","sample1","date0","date1","length_comparable","low_days_gap","low_days0",*CONTROLS,*OUTCOMES]
    fields=list(dict.fromkeys(fields))
    d[fields].to_csv(out/"concentration_cases.csv",index=False)
    result={"scope":"Post-chronology exploratory new response on already-opened USGS panel; not independent validation of order, density, abundance or movement.",
        "intervals":len(d),"reaches":int(d.comid.nunique()),"low_days_gap_quantiles":d.low_days_gap.quantile([0,.25,.5,.75,1]).tolist(),
        "raw_changes":{y:{"median_log_ratio":float(d[y].median()),"positive":int((d[y]>0).sum()),"negative":int((d[y]<0).sum()),"zero":int((d[y]==0).sum())} for y in OUTCOMES},
        "models":{}}
    for y in OUTCOMES:
        # Same controls and same exposure for all outcomes. No chronology
        # variables, feature selection by outcomes or different flow windows.
        result["models"][y]={"primary":model(d,y,CONTROLS),
            "without_baseline_outcome_controls":model(d,y,tuple(c for c in CONTROLS if c not in ("initial_log_cpue","initial_log_richness"))),
            "length_comparable":model(d[d.length_comparable],y,CONTROLS)}
    (out/"concentration_summary.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print("FEDERAL_CONCENTRATION "+json.dumps(result,allow_nan=False),flush=True)
def tests():
    z=summarize([1,1,0]);assert z["effective_taxa"]==2 and z["evenness"]==1 and z["total_cpue"]==2
    a=summarize([3,1]);assert math.isclose(a["effective_taxa"],1.6) and math.isclose(a["evenness"],.8)
    assert summarize([2,2])["effective_taxa"]==z["effective_taxa"]
    print("CPUE total, inverse Simpson and evenness tests passed",flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true")
    for k in ("source","fish","gaps","out"):p.add_argument("--"+k,type=Path)
    a=p.parse_args()
    if a.self_test:tests()
    else:run(a.source,a.fish,a.gaps,a.out)
