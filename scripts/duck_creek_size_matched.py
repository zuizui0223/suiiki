"""Size-dependent observed recapture/growth within fixed Duck Creek reach-years.
Post-support diagnostic. No survival model, no causal drought effect, no new gates
on the earlier analysis. All source hashes and archived risk summaries must match.
"""
import argparse,json,math
from pathlib import Path
from collections import Counter
import numpy as np
import pandas as pd
import duck_creek_stage_support as src
SMALL="80-119";LARGE="120+"
CONTEXTS=(("YCT","allopatric"),("YCT","sympatric"),("BNT","sympatric"))
def require(b,msg):
    if not b:raise ValueError(msg)
def mean(a):
    return float(np.mean(a)) if len(a) else None
def median(a):
    return float(np.median(a)) if len(a) else None
def rank_corr(a,b):
    if len(a)<5 or len(set(a))<3 or len(set(b))<3:return None
    x=pd.Series(a).rank().to_numpy(float);y=pd.Series(b).rank().to_numpy(float)
    return float(np.corrcoef(x,y)[0,1])
def reconstruct(raw,expected):
    src.obtain(raw)
    q,t,fr=src.fish_frame(raw);daily,hr=src.hydro_frame(raw)
    d,sites,ex=src.pairs(q,t,daily)
    s=src.clean(src.summarize(d,sites,ex))
    require(src.clean(fr)==expected["fish_frame"] and src.clean(hr)==expected["hydro_frame"] and s==expected["summary"],"Archived source or risk-set summary changed")
    require(not d.duplicated(["site","year","tag"]).any(),"Duplicate baseline risk row")
    visits=pd.DataFrame([{"site":x["site"],"year":x["year"],"date0":x["date0"],"date1":x["date1"]} for x in sites])
    for k in ("date0","date1"):visits[k]=pd.to_datetime(visits[k])
    d=d.merge(visits,on=["site","year"],how="left",validate="many_to_one")
    initial=t.merge(visits[["site","year","date0"]],on=["site","year"],how="inner",validate="many_to_one")
    initial=initial[initial.date==initial.date0].copy()
    initial["first_record_date"]=initial.tag.map(t.groupby("tag").date.min())
    initial["previously_recorded"]=initial.first_record_date<initial.date
    initial=initial[["site","year","tag","pass","previously_recorded"]].rename(columns={"pass":"initial_pass"})
    d=d.merge(initial,on=["site","year","tag"],how="left",validate="one_to_one")
    require(len(d)==1970 and d.previously_recorded.notna().all() and d.date0.notna().all() and d.date1.notna().all(),"Baseline history join")
    require((d.interval_days==(d.date1-d.date0).dt.days).all() and (d.interval_days>0).all(),"Follow-up date interval")
    d["any_october_detection"]=d[["same_reach_october_recapture","other_reach_october_detection"]].max(axis=1)
    d["other_only"]=((d.other_reach_october_detection==1)&(d.same_reach_october_recapture==0)).astype(int)
    require((d.same_reach_october_recapture+d.other_only==d.any_october_detection).all(),"Detection partition")
    # Relative growth rate is defined here only for observed same-reach
    # recaptures; no unobserved growth imputation. Retain negative values.
    d["growth_mm_per_day"]=d.growth_mm/d.interval_days
    return d,sites
def counts(d):
    if d.empty:return {"rows":0,"tags":0,"recaptures":0,"any_detections":0,"other_only":0,"recapture_fraction":None,"any_detection_fraction":None,"growth_n":0,"median_growth_mm_per_day":None}
    a=d.growth_mm_per_day.dropna()
    return {"rows":len(d),"tags":int(d.tag.nunique()),"recaptures":int(d.same_reach_october_recapture.sum()),
        "any_detections":int(d.any_october_detection.sum()),"other_only":int(d.other_only.sum()),
        "recapture_fraction":float(d.same_reach_october_recapture.mean()),"any_detection_fraction":float(d.any_october_detection.mean()),
        "growth_n":len(a),"median_growth_mm_per_day":median(a),"negative_growth_n":int((a<0).sum())}
def contrast_rows(d,min_n,mode):
    rr=[]
    for (site,year,taxa,typ),g in d.groupby(["site","year","taxa","reach_type"],sort=True):
        a=counts(g[g.size_class==SMALL]);b=counts(g[g.size_class==LARGE])
        if min(a["rows"],b["rows"])<min_n:continue
        ga=g[g.size_class==SMALL].growth_mm_per_day.dropna();gb=g[g.size_class==LARGE].growth_mm_per_day.dropna()
        require(g.stream.nunique()==1 and g.hydro_status.nunique()==1,"Inconsistent stream exposure")
        support=g.hydro_status.iloc[0]=="SUPPORTED_STREAM_PROXY"
        if support:
            require(g.mean_discharge.nunique()==1 and g.mean_temperature.nunique()==1,"Inconsistent exposure within site-year")
        rr.append({"mode":mode,"min_per_size":min_n,"site":site,"stream":str(g.stream.iloc[0]),"year":int(year),
            "taxa":taxa,"reach_type":typ,"small":a,"large":b,
            "same_reach_diff_pp":100*(a["recapture_fraction"]-b["recapture_fraction"]),
            "any_detection_diff_pp":100*(a["any_detection_fraction"]-b["any_detection_fraction"]),
            "growth_rate_diff_mm_per_day":median(ga)-median(gb) if min(len(ga),len(gb))>=2 else None,
            "hydro_supported":bool(support),"mean_discharge":float(g.mean_discharge.iloc[0]) if support else None,
            "mean_temperature":float(g.mean_temperature.iloc[0]) if support else None})
    return rr
def describe(rr):
    a=[v["same_reach_diff_pp"] for v in rr];b=[v["any_detection_diff_pp"] for v in rr]
    c=[v["growth_rate_diff_mm_per_day"] for v in rr if v["growth_rate_diff_mm_per_day"] is not None]
    # Independent year is not assumed across this shared watershed.
    # Equal reach-year weighting, simple direction counts, no p-values.
    return {"matched_reach_years":len(rr),"reaches":len({v["site"] for v in rr}),"years":len({v["year"] for v in rr}),
        "same_reach_mean_diff_pp":mean(a),"same_reach_median_diff_pp":median(a),"same_reach_small_lower":sum(x<0 for x in a),"same_reach_ties":sum(x==0 for x in a),
        "any_detection_mean_diff_pp":mean(b),"any_detection_small_lower":sum(x<0 for x in b),
        "growth_paired_strata":len(c),"growth_median_diff_mm_per_day":median(c),"small_grows_more":sum(x>0 for x in c)}
def summary_rows(rr):
    out=[]
    for mode in ("all_tagged","first_recorded","first_recorded_pass1"):
        for minimum in (3,5):
            for taxa,typ in CONTEXTS:
                z=[x for x in rr if x["mode"]==mode and x["min_per_size"]==minimum and x["taxa"]==taxa and x["reach_type"]==typ]
                out.append({"mode":mode,"min_per_size":minimum,"taxa":taxa,"reach_type":typ,**describe(z)})
    return out
def hydro_years(rr):
    # Same primary matched-stratum contrast, stream proxy limited to
    # Henrys Fork. Equal reach-year weighting; no treating individual
    # fish or multiple reaches as independent hydroclimate realizations.
    # All 7 eligible stream-proxy years retained; report support per context.
    records=[];correlations=[]
    for mode in ("all_tagged","first_recorded"):
        for taxa,typ in CONTEXTS:
            a=[v for v in rr if v["mode"]==mode and v["min_per_size"]==3 and v["taxa"]==taxa and v["reach_type"]==typ and v["hydro_supported"] and v["stream"]=="Henrys Fork"]
            by=[]
            for y in sorted({v["year"] for v in a}):
                z=[v for v in a if v["year"]==y]
                by.append({"mode":mode,"taxa":taxa,"reach_type":typ,"year":y,"matched_reaches":len(z),
                    "mean_discharge":mean([v["mean_discharge"] for v in z]),
                    "mean_temperature":mean([v["mean_temperature"] for v in z]),
                    "same_reach_size_diff_pp":mean([v["same_reach_diff_pp"] for v in z]),
                    "any_detection_size_diff_pp":mean([v["any_detection_diff_pp"] for v in z])})
            records.extend(by)
            # At least 5 distinct years; no inferential test. Flow and
            # temperature correlated; cannot isolate either causal effect.
            x=[v["mean_discharge"] for v in by];temp=[v["mean_temperature"] for v in by];y=[v["same_reach_size_diff_pp"] for v in by]
            corr=rank_corr(x,y);sensitivity=[]
            if corr is not None:
                for i,v in enumerate(by):
                    z=rank_corr(x[:i]+x[i+1:],y[:i]+y[i+1:])
                    if z is not None:sensitivity.append({"excluded_year":v["year"],"rho":z})
            correlations.append({"mode":mode,"taxa":taxa,"reach_type":typ,"years":len(by),
                "status":"DESCRIPTIVE_ONLY" if corr is not None else "INSUFFICIENT_YEAR_SUPPORT",
                "spearman_flow_vs_same_reach_size_gap":corr,"spearman_flow_vs_temperature":rank_corr(x,temp),
                "leave_one_year_out":sensitivity})
    return records,correlations
def tests():
    assert rank_corr([1,2,3,4,5],[5,4,3,2,1])<-0.999
    assert rank_corr([1,2],[2,1]) is None
    d=pd.DataFrame([{"tag":"a","same_reach_october_recapture":1,"any_october_detection":1,"other_only":0,"growth_mm_per_day":.1}])
    assert counts(d)["recapture_fraction"]==1 and counts(d)["growth_n"]==1
    print("Direction, growth and year-support tests passed",flush=True)
def run(raw,out,expected):
    out.mkdir(parents=True,exist_ok=True)
    exp=json.loads(expected.read_text());require(exp["run_id"]==47795584040,"Frozen source identity")
    d,sites=reconstruct(raw,exp)
    audit=[]
    for (tx,typ,sz),g in d.groupby(["taxa","reach_type","size_class"]):
        audit.append({"taxa":tx,"reach_type":typ,"size_class":sz,
            "all":counts(g),"first_recorded":counts(g[~g.previously_recorded]),
            "previously_recorded":counts(g[g.previously_recorded]),
            "first_recorded_pass1":counts(g[(~g.previously_recorded)&(g.initial_pass==1)])})
    modes={"all_tagged":d,"first_recorded":d[~d.previously_recorded],
        "first_recorded_pass1":d[(~d.previously_recorded)&(d.initial_pass==1)]}
    rr=[]
    for mode,z in modes.items():
        for minimum in (3,5):rr.extend(contrast_rows(z,minimum,mode))
    summaries=summary_rows(rr);years,corr=hydro_years(rr)
    result={"scope":"Exploratory paired size differences in observed October detection and conditional daily growth, same reach-year and taxon. First recorded is not necessarily first tagged; size and PIT tag technology remain confounded. Known nonempty visits only, unknown complete sampling effort. Flow correlations descriptive, shared logger-year, no causal model or p-values.",
        "risk_rows":len(d),"unique_tags":int(d.tag.nunique()),"history_counts":audit,
        "matched_summaries":summaries,"strata":rr,"henrys_fork_years":years,"henrys_fork_correlations":corr}
    src.write(out/"duck_size_matched_summary.json",result)
    src.emit("DUCK_SIZE_HISTORY",audit);src.emit("DUCK_SIZE_MATCHED",summaries)
    src.emit("DUCK_SIZE_HYDRO_YEARS",years);src.emit("DUCK_SIZE_HYDRO_CORRELATIONS",corr)
    # Aggregate strata only, no individual tag IDs.
    src.write(out/"matched_strata.json",rr)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true")
    for k in ("raw","out","expected"):p.add_argument("--"+k,type=Path)
    a=p.parse_args()
    if a.self_test:tests()
    else:run(a.raw,a.out,a.expected)
