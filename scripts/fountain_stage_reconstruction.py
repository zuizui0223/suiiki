"""Fountain Creek: reconcile size bins and catch counts; fixed stage and flow diagnostics.
One basin, not independent catchments; size groups, not measured ages.
"""
import argparse,hashlib,json,math,re
from collections import Counter
from pathlib import Path
import numpy as np
import pandas as pd
import appalachian_stage_lag as lag
FOCAL="Platygobio gracilis"
GAGES={"T07105800":"07105800","T07106000":"07106000"}
STAGES=("small","large")
def req(b,m):lag.req(b,m)
def emit(k,x):lag.emit(k,x)
def write(p,x):lag.write(p,x)
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):
    for enc in ("utf-8-sig","cp1252"):
        try:return pd.read_csv(p,encoding=enc,low_memory=False,dtype={"SIDNO":str,"SiteNumber":str,"SiteID":str})
        except UnicodeError:pass
    raise ValueError("Unrecognized CSV encoding")
def verify(root,receipt):
    v=json.loads(receipt.read_text())
    for f in v["files"]:
        p=root/f["name"]
        req(f["status"]=="VERIFIED" and p.is_file() and p.stat().st_size==f["bytes"] and digest(p)==f["sha256"],"Frozen file mismatch: "+f["name"])
    return v
def bin_class(s):
    # 2 cm bins; no assertion about exact individual lengths at endpoints.
    v=str(s).split(" - ",1)[0].strip()
    m=re.fullmatch(r"TL(\d+)-(\d+)cm(?:;\s*YOY)?",v,re.I)
    if not m:return "unknown"
    a,b=map(int,m.groups())
    if b-a!=2 or a%2!=0 or a<0:return "unknown"
    return "small" if b<=6 else "large" if a>=6 else "unknown"
def target_ok(value):
    # Same literal category, case/outer whitespace normalization only.
    return str(value).strip().casefold()=="entire fish assemblage"

def reconstruct(raw, calendar=False, additive=False):
    s=read(raw/"Fish_Samp_Info.csv");c=read(raw/"Fish_Count.csv");b=read(raw/"Fish_Bin_Length.csv")
    req((len(s),len(c),len(b))==(262,1588,7002),"Source inventory")
    req(s.SIDNO.notna().all() and not s.SIDNO.duplicated().any(),"Survey ID identity")
    for d in (s,c,b):d["date"]=pd.to_datetime(d.CollectionDate,format="mixed",errors="raise")
    # Diagnose independent source date fields, never rewrite them.
    ym=s.date.dt.year.eq(s.CollectionYear)&s.date.dt.month.eq(s.CollectionMonth)
    day1=s.date.dt.dayofyear.eq(s.CollectionDayOfYear)
    day0=(s.date.dt.dayofyear-1).eq(s.CollectionDayOfYear)
    # If the entire year/month-consistent table uses zero-based days,
    # accept that single convention. Otherwise retain the calendar
    # one-based primary and quarantine discrepancies; no per-row choice.
    convention="zero_based" if ym.any() and day0[ym].all() else "one_based"
    s["date_ok"]=ym&(day0 if convention=="zero_based" else day1)
    date_audit={"year_month_conflict_rows":int((~ym).sum()),"one_based_day_conflict_rows":int((~day1).sum()),
        "zero_based_day_conflict_rows":int((~day0).sum()),"convention":convention,"quarantined_rows":int((~s.date_ok).sum()),
        "discrepancies":json.loads(s.loc[~s.date_ok,["SIDNO","SiteNumber","CollectionDate","CollectionYear","CollectionMonth","CollectionDayOfYear"]].assign(parsed_day=s.loc[~s.date_ok,"date"].dt.dayofyear).to_json(orient="records"))}
    # Separate sensitivity: a systematic omitted leap day cannot change the
    # observed calendar year/month. Require an entire affected year to have
    # this pattern; retain the raw date and original discrepancy audit.
    s["calendar_sensitivity"]=False
    if calendar:
        for y,g in s.groupby("CollectionYear"):
            idx=g.index
            if (ym.loc[idx].all() and g.date.dt.is_leap_year.all() and g.date.dt.month.ge(3).all() and day0.loc[idx].all()):
                s.loc[idx,"calendar_sensitivity"]=True
    date_audit["calendar_sensitivity_candidates"]=int(s.calendar_sensitivity.sum())
    emit("FOUNTAIN_DATE_DIAGNOSIS",date_audit)
    req((c.Count>=0).all() and (c.Count%1==0).all() and (b.Abundance>=0).all() and (b.Abundance%1==0).all(),"Count validity")
    S=s.set_index("SIDNO")
    keys=["SiteNumber","StudyReachName","Assemblage","MethodCode","date"]
    good={}
    for k,d in (("count",c),("bins",b)):
        j=d.merge(s[["SIDNO"]+keys],on="SIDNO",how="left",suffixes=("","_survey"),validate="many_to_one")
        ok=j["date_survey"].notna()
        for x in keys:ok &= j[x].eq(j[x+"_survey"])
        good[k]={"rows":len(j),"orphan_rows":int(j.date_survey.isna().sum()),"conflicting_rows":int((~ok&j.date_survey.notna()).sum()),
            "conflicting_samples":sorted(set(j.loc[~ok,"SIDNO"])),"focal_conflicting_rows":int((~ok&j.ITIS_TaxonName.eq(FOCAL)).sum())}
        d["identity_ok"]=ok.to_numpy()
    # Check exact focal taxon field; no guessed synonym or broad taxon mapping.
    for d in (c,b):
        focal=d.ITIS_TaxonName.eq(FOCAL)
        req(d.loc[focal,"ITIS_MatchCode"].eq("exact match").all(),"Focal taxonomic match")
    fc=c[c.ITIS_TaxonName.eq(FOCAL)]
    fb=b[b.ITIS_TaxonName.eq(FOCAL)].copy()
    fb["class"]=fb.FishFlag.map(bin_class)
    counts=set(c.SIDNO);bins=set(b.SIDNO)
    rows=[];status=Counter()
    for z in s.itertuples(index=False):
        sid=z.SIDNO
        r={"site":z.SiteNumber,"reach":z.StudyReachName,"sid":sid,"date":str(z.date.date()),"year":int(z.CollectionYear),"month":int(z.CollectionMonth),
            "length":float(z.ReachLengthFished_m),"bp":int(z.NumberBPunits),"coverage":str(z.ChannelCoverage),"target":str(z.SamplingTarget),"method":str(z.MethodCode),"pass":str(z.Pass)}
        a=fc[fc.SIDNO==sid];v=fb[fb.SIDNO==sid]
        total=int(a.Count.sum());sm=int(v.loc[v["class"]=="small","Abundance"].sum());lg=int(v.loc[v["class"]=="large","Abundance"].sum());u=int(v.loc[v["class"]=="unknown","Abundance"].sum())
        # Some very small fish are unresolved to species; retain their
        # counts as a caveat and stricter sensitivity, not assign them.
        unresolved=int(c.loc[(c.SIDNO==sid)&c.ITIS_TaxonName.isin(["Cyprinidae","Osteichthyes"]),"Count"].sum())
        r.update({"focal_count":total,"small":sm,"large":lg,"unknown":u,"unresolved_higher_taxon_count":unresolved,"has_count_table":sid in counts,"has_bin_table":sid in bins})
        calendar_ok=bool(z.calendar_sensitivity and sid in counts and sid in bins and c.loc[c.SIDNO==sid,"identity_ok"].all() and b.loc[b.SIDNO==sid,"identity_ok"].all())
        r["calendar_sensitivity_accepted"]=calendar_ok
        r["additive_bin_sensitivity"]=bool(additive and v.FishFlag.duplicated().any())
        if not z.date_ok and not calendar_ok:why="survey_date_field_conflict"
        elif sid not in counts or sid not in bins:why="missing_count_or_bin_visit"
        elif not a.identity_ok.all() or not v.identity_ok.all():why="focal_identity_conflict"
        elif len(a)>1:why="duplicate_focal_total_rows"
        elif v.FishFlag.duplicated().any() and not additive:why="duplicate_focal_bin_rows"
        elif sm+lg+u!=total:why="focal_bin_total_mismatch"
        elif u>0:why="unknown_focal_length"
        elif total==0 and (unresolved>0 or not c.loc[c.SIDNO==sid,"identity_ok"].all() or not b.loc[b.SIDNO==sid,"identity_ok"].all()):why="unresolved_zero"
        else:why="reconstructed"
        r["reconstruction"]=why
        r["share"]=sm/total if why=="reconstructed" and total>0 else None
        r["eligible"]=bool(why=="reconstructed" and target_ok(r["target"]) and r["method"]=="Backpack-P1" and r["pass"]=="Pass 1" and r["coverage"]=="Entire width" and r["length"]>0 and r["bp"]>0 and z.CollectionMonth>=9)
        status[why]+=1
        rows.append(r)
    q=pd.DataFrame(rows)
    audit={"raw_surveys":len(s),"date_audit":date_audit,"raw_sites":int(s.SiteNumber.nunique()),"raw_years":sorted(map(int,s.CollectionYear.unique())),"identity_audit":good,"count_samples":len(counts),"bin_samples":len(bins),
        "focal_count_rows":len(fc),"focal_bin_rows":len(fb),"focal_flag_counts":dict(fb.FishFlag.value_counts()),"reconstruction_status":dict(status),
        "eligible_surveys":int(q.eligible.sum()),"eligible_sites":int(q.loc[q.eligible,"site"].nunique()),"eligible_with_unresolved_higher_taxon":int((q.eligible&(q.unresolved_higher_taxon_count>0)).sum()),
        "sample_target_counts":dict(s.SamplingTarget.value_counts()),"coverage_counts":{str(k):int(v) for k,v in s.ChannelCoverage.value_counts(dropna=False).items()}}
    # Outcome-blind protocol audit: count each exclusion independently, including overlap.
    audit["protocol_by_year"]={}
    for y,g in q.groupby("year"):
        masks={"reconstructed":g.reconstruction.eq("reconstructed"),"entire_target":g.target.map(target_ok),"backpack_p1":g.method.eq("Backpack-P1"),"pass1":g["pass"].eq("Pass 1"),"whole_width":g.coverage.eq("Entire width"),"positive_effort":g.length.gt(0)&g.bp.gt(0),"autumn":g.month.ge(9),"eligible":g.eligible}
        audit["protocol_by_year"][str(y)]={"surveys":len(g),**{k:int(v.sum()) for k,v in masks.items()},"raw_targets":{str(k):int(v) for k,v in g.target.value_counts().items()}}
    # Diagnostic only: duplicate bins are still excluded irrespective of agreement.
    duplicate_audit=[]
    for sid,g in fb.groupby("SIDNO"):
        if not g.FishFlag.duplicated().any():continue
        total=int(fc.loc[fc.SIDNO.eq(sid),"Count"].sum())
        unique=g.drop_duplicates(subset=["FishFlag","Abundance"])
        def summarize(v):
            n=int(v.Abundance.sum());small=int(v.loc[v["class"].eq("small"),"Abundance"].sum())
            return {"total":n,"small":small,"small_share":small/n if n else None,"equals_count_total":n==total}
        duplicate_audit.append({"sid":sid,"site":str(g.SiteNumber.iloc[0]),"focal_count":total,"rows":len(g),"distinct_flag_abundance_rows":len(unique),"all_rows":summarize(g),"unique_flag_abundance":summarize(unique),"repeated_flags":{str(k):[int(x) for x in v.Abundance] for k,v in g.groupby("FishFlag") if len(v)>1}})
    audit["duplicate_bin_diagnostic"]=duplicate_audit
    emit("FOUNTAIN_RECONSTRUCTION",audit)
    return q,audit

def report_check(q,root):
    a=read(root/"figure_4_fhc_cpue_peak_flow.csv")
    req(len(a)==40 and not a.SIDNO.duplicated().any(),"Frozen report rows")
    a["date"]=pd.to_datetime(a.CollectionDate,format="mixed").dt.strftime("%Y-%m-%d")
    z=a.merge(q,left_on="SIDNO",right_on="sid",how="left",suffixes=("_report",""),validate="one_to_one")
    z["id_match"]=z.site.eq(z.SiteID)&z.date.eq(z.date_report)
    z["share_diff"]=z.share-z.prop_ageZero
    z["equal"]=z.id_match&z.share_diff.abs().le(1e-7)
    r={"report_rows":len(z),"exact_sample_site_date":int(z.id_match.sum()),"evaluable_share":int((z.id_match&z.share.notna()).sum()),"equal_share":int(z.equal.sum()),
        "max_abs_share_diff":float(z.loc[z.id_match&z.share.notna(),"share_diff"].abs().max()) if (z.id_match&z.share.notna()).any() else None,
        "nonmatching":json.loads(z.loc[~z.equal,["SIDNO","SiteID","date_report","reconstruction","prop_ageZero","share","share_diff","id_match"]].to_json(orient="records"))}
    emit("FOUNTAIN_REPORT_CHECK",r);return r,z

def load_flow(root,receipt):
    v=json.loads(receipt.read_text());a=json.loads((root/"flow_support_summary.json").read_text())
    req(a["gages"]==v["receipts"],"Frozen daily-flow receipt mismatch")
    rows=[]
    for r in v["receipts"]:
        p=root/(r["gage"]+"_daily.csv")
        d=pd.read_csv(p,dtype={"gage":str})
        req(len(d)==r["approved_days"] and d.gage.eq(r["gage"]).all() and not d.date.duplicated().any(),"Daily identity")
        d["date"]=pd.to_datetime(d.date,format="%Y-%m-%d")
        req(np.isfinite(d.flow_cfs).all() and (d.flow_cfs>=0).all(),"Discharge validity")
        ref=d[d.date.dt.year.between(1983,2002)]
        thresholds={}
        for m,t in r["reference_monthly_q20"].items():
            x=ref.loc[ref.date.dt.month==int(m),"flow_cfs"]
            req(len(x)==t["observed"],"Reference days")
            if t["q20_cfs"] is not None:
                req(abs(x.quantile(.2)-t["q20_cfs"])<1e-9,"Reference threshold")
            thresholds[int(m)]=t["q20_cfs"]
        for t in r["may_august_support"]:
            x=d[(d.date.dt.year==t["year"])&d.date.dt.month.between(5,8)]
            req(len(x)==t["approved_days"]==123 and abs(x.flow_cfs.mean()-t["mean_cfs"])<1e-8,"Season mean/coverage")
            high=int((x.flow_cfs>20/.028316846592).sum())
            req(high==t["high_flow_days_gt_20m3s"],"High-flow count")
            low=t.get("low_flow_fraction")
            if low is not None:
                q=x.date.dt.month.map(thresholds)
                req(q.notna().all() and abs((x.flow_cfs<=q).mean()-low)<1e-12,"Low-flow fraction")
            rows.append({"site":"T"+r["gage"],"year":t["year"],"high":high,"logmean":math.log(t["mean_cfs"]),"low":low})
    return pd.DataFrame(rows)

def annual(q):
    d=q[q.eligible].copy()
    # Exclude multiple visits before selecting by fish outcome.
    keys=["site","year"];dup=d.duplicated(keys,keep=False)
    d=d[~dup].copy()
    for k in STAGES:d[k+"_log"]=np.log1p(100*d[k]/d.length)
    return d,{"duplicate_eligible_site_year_rows":int(dup.sum()),"annual_surveys":len(d),"sites":int(d.site.nunique()),"year_range":[int(d.year.min()),int(d.year.max())] if len(d) else None}

def chain(d):
    rr=[];tt=[];ex=Counter()
    for site,g in d.groupby("site",sort=True):
        by={int(x.year):x for x in g.itertuples(index=False)}
        for y,a in sorted(by.items()):
            b=by.get(y+1)
            if b is None:continue
            ex["adjacent_years"]+=1
            if a.reach!=b.reach or a.month!=b.month or a.bp!=b.bp:
                ex["incomparable_reach_month_bp"]+=1
                for k in ("reach","month","bp"):
                    if getattr(a,k)!=getattr(b,k):ex["different_"+k]+=1
                continue
            row={"site":site,"year0":y,"year1":y+1,"month":a.month,"bp":a.bp,"same_length":a.length==b.length,
                 "no_unresolved_taxon":a.unresolved_higher_taxon_count==b.unresolved_higher_taxon_count==0,
                 "length0":a.length,"length1":b.length}
            for k in STAGES:
                row[k+"_log0"]=getattr(a,k+"_log");row[k+"_log1"]=getattr(b,k+"_log")
                row[k+"_innovation"]=row[k+"_log1"]-row[k+"_log0"]
            row["stage_difference"]=row["small_innovation"]-row["large_innovation"]
            rr.append(row)
            c=by.get(y+2)
            if c is None or c.reach!=a.reach or c.month!=a.month or c.bp!=a.bp:continue
            t={**row,"target_year":y+2,"same_length":a.length==b.length==c.length,"no_unresolved_taxon":row["no_unresolved_taxon"] and c.unresolved_higher_taxon_count==0}
            for k in STAGES:t[k+"_target_change"]=getattr(c,k+"_log")-getattr(b,k+"_log")
            tt.append(t)
    return pd.DataFrame(rr),pd.DataFrame(tt),dict(ex)

def link_flow(p,flow):
    a=flow.rename(columns={"year":"year0","high":"high0","logmean":"logmean0","low":"low0"})
    b=flow.rename(columns={"year":"year1","high":"high1","logmean":"logmean1","low":"low1"})
    z=p.merge(a,on=["site","year0"],how="inner",validate="many_to_one").merge(b,on=["site","year1"],how="inner",validate="many_to_one")
    z["high_change_10d"]=(z.high1-z.high0)/10
    z["low_change_10pp"]=(z.low1-z.low0)*10
    z["mean_log_change"]=z.logmean1-z.logmean0
    return z

def descriptive(z,exposure,features,minimum):
    outcomes=("small_innovation","large_innovation","stage_difference")
    a=z.dropna(subset=list(features)+list(outcomes)).copy()
    r={"pairs":len(a),"sites":int(a.site.nunique()),"years":int(a.year1.nunique())}
    if len(a)<minimum or r["years"]<10:return {**r,"status":"INSUFFICIENT_SUPPORT"}
    # Fixed contrasts, no reselecting columns by outcome. Retain
    # site and survey-month offsets, baseline size indices; both stage
    # outcomes use identical weights. Leave a shared calendar year out.
    def fit(d):
        x=pd.get_dummies(d[["site","month"]].astype(str),drop_first=True,dtype=float)
        X=np.column_stack([np.ones(len(d)),d[list(features)].to_numpy(float),x.to_numpy(float)])
        if np.linalg.matrix_rank(X)<X.shape[1] or len(d)-X.shape[1]<5:return None
        Y=d[list(outcomes)].to_numpy(float)
        w=1/d.groupby("site").year1.transform("size").to_numpy(float)
        coef=np.linalg.lstsq(X*np.sqrt(w[:,None]),Y*np.sqrt(w[:,None]),rcond=None)[0][1+list(features).index(exposure)]
        req(abs(coef[0]-coef[1]-coef[2])<1e-8,"Stage contrast identity")
        return dict(zip(outcomes,map(float,coef)))
    co=fit(a)
    if co is None:return {**r,"status":"NOT_IDENTIFIED"}
    loo=[]
    for y in sorted(a.year1.unique()):
        v=fit(a[a.year1!=y])
        if v is not None:loo.append({"excluded_year":int(y),**v})
    return {**r,"status":"LOCAL_DESCRIPTIVE_ONLY","exposure":exposure,"coefficients":co,
        "leave_year_out":{"evaluated":len(loo),"expected":r["years"],"ranges":{k:[min(v[k] for v in loo),max(v[k] for v in loo)] if loo else None for k in outcomes},"records":loo}}

def predict(tr,te,target,other,extended):
    fields=[target+"_log0",target+"_log1",other+"_log0","length0","length1","year0"]
    if extended:fields.append(other+"_innovation")
    X=[np.ones(len(tr))];Z=[np.ones(len(te))]
    for k in fields:
        v=tr[k].to_numpy(float);u=te[k].to_numpy(float);sd=v.std()
        if sd>1e-10:X.append((v-v.mean())/sd);Z.append((u-v.mean())/sd)
    for k in ("month","bp"):
        for v in sorted(tr[k].unique())[1:]:
            X.append((tr[k]==v).to_numpy(float));Z.append((te[k]==v).to_numpy(float))
    X=np.column_stack(X);Z=np.column_stack(Z)
    w=1/tr.groupby("site").year0.transform("size").to_numpy(float)
    y=tr[target+"_target_change"].to_numpy(float)
    beta=np.linalg.solve(X.T@(X*w[:,None])+np.diag([0.]+[1.]*(X.shape[1]-1)),X.T@(w*y))
    return Z@beta

def carry(q):
    if q.empty:return {"status":"NO_TRIPLETS"}
    base={"triplets":len(q),"sites":int(q.site.nunique()),"years":int(q.target_year.nunique())}
    if len(q)<40 or base["sites"]<6 or base["years"]<10:return {**base,"status":"INSUFFICIENT_SUPPORT"}
    out={}
    for target,other in (("large","small"),("small","large")):
        parts=[];folds=[]
        for site,te in q.groupby("site",sort=True):
            tr=q[q.site!=site]
            if len(tr)<30 or tr.site.nunique()<5:
                folds.append({"site":site,"status":"INSUFFICIENT_TRAIN"});continue
            a=predict(tr,te,target,other,False);b=predict(tr,te,target,other,True);y=te[target+"_target_change"].to_numpy(float)
            folds.append({"site":site,"status":"EVALUATED","n":len(y),"zero":float(np.mean(y*y)),"baseline":float(np.mean((y-a)**2)),"extension":float(np.mean((y-b)**2))})
        valid=[v for v in folds if v["status"]=="EVALUATED"]
        if not valid:out[target]={"status":"NO_FOLDS","folds":folds};continue
        m={k:float(np.mean([v[k] for v in valid])) for k in ("zero","baseline","extension")}
        out[target]={"mse":m,"gain_pct":100*(1-m["extension"]/m["baseline"]) if m["baseline"]>0 else None,"better_sites":sum(v["extension"]<v["baseline"] for v in valid),"evaluated_sites":len(valid),"gate":bool(len(valid)==base["sites"] and m["extension"]<min(m["baseline"],m["zero"]) and sum(v["extension"]<v["baseline"] for v in valid)>len(valid)/2),"folds":folds}
    return {**base,"status":"LOCAL_HELD_SITE","directions":out}
def run(raw,report,flow,monitoring_receipt,report_receipt,flow_receipt,out,calendar=False,additive=False):
    out.mkdir(parents=True,exist_ok=True)
    verify(raw,monitoring_receipt);verify(report,report_receipt)
    q,a=reconstruct(raw,calendar=calendar,additive=additive);q.to_csv(out/"stage_surveys.csv",index=False)
    rr,rz=report_check(q,report);rz.to_csv(out/"report_reconciliation.csv",index=False)
    d,aa=annual(q);p,t,ex=chain(d)
    result={"sensitivity":{"calendar":calendar,"additive":additive},"reconstruction":a,"report_check":rr,"annual":aa,"chain_exclusions":ex,
        "pairs":len(p),"triplets":len(t),"pair_sites":int(p.site.nunique()) if len(p) else 0,"triplet_sites":int(t.site.nunique()) if len(t) else 0,
        "scope":"Size-bin-defined caught fish, not age or cohort survival; matched whole-width single-pass autumn surveys. Local single-basin results, flow at two documented stations only."}
    p.to_csv(out/"stage_pairs.csv",index=False);t.to_csv(out/"stage_triplets.csv",index=False)
    if len(p):
        f=load_flow(flow,flow_receipt);z=link_flow(p,f);z.to_csv(out/"observed_flow_pairs.csv",index=False)
        result["flow_support"]={"pairs":len(z),"sites":int(z.site.nunique()),"by_site":dict(z.site.value_counts()),"low_pairs":int(z.low_change_10pp.notna().sum()),"same_length_pairs":int(z.same_length.sum())}
        result["high_flow"]=descriptive(z,"high_change_10d",("high_change_10d","mean_log_change","small_log0","large_log0"),20)
        result["low_flow"]=descriptive(z,"low_change_10pp",("low_change_10pp","high_change_10d","small_log0","large_log0"),12)
    else:result["flow_support"]={"pairs":0}
    result["carryover"]=carry(t)
    result["same_length_carryover"]=carry(t[t.same_length]) if len(t) else {"status":"NO_TRIPLETS"}
    result["resolved_taxa_carryover"]=carry(t[t.no_unresolved_taxon]) if len(t) else {"status":"NO_TRIPLETS"}
    write(out/"fountain_stage_summary.json",result);emit("FOUNTAIN_STAGE_RESULT",result)
def tests():
    req(bin_class("TL4-6cm - Total length")=="small" and bin_class("TL6-8cm")=="large" and bin_class("TL0-2cm; YOY - Young")=="small" and bin_class("NR")=="unknown","Bin labels")
    req(target_ok("Entire fish assemblage") and target_ok("Entire Fish Assemblage") and not target_ok("Target species") and not target_ok("Entire side channel"),"Exact case-normalized target labels")
    print("Size-bin mapping and target normalization tests passed",flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true")
    p.add_argument("--calendar-sensitivity",action="store_true")
    p.add_argument("--additive-bin-sensitivity",action="store_true")
    for k in ("raw","report","flow","monitoring-receipt","report-receipt","flow-receipt","out"):p.add_argument("--"+k,type=Path)
    a=p.parse_args()
    if a.self_test:tests()
    else:run(a.raw,a.report,a.flow,a.monitoring_receipt,a.report_receipt,a.flow_receipt,a.out,calendar=a.calendar_sensitivity,additive=a.additive_bin_sensitivity)
