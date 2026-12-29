"""Observed 1981-2010 monthly discharge: distinguish persistence from severity.
Same frozen largest-catchment stations, no reselection; no claim of physical wetted area.
"""
import csv,hashlib,json,re,zipfile
from pathlib import Path
import numpy as np,pandas as pd,statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
out=Path("flow_regime");out.mkdir(exist_ok=True)
def norm(s):return re.sub("[^a-z0-9]","",s.lower())
def split(s):
    s=s.strip().lstrip("#").strip()
    if "," in s:return [x.strip().strip('"') for x in next(csv.reader([s]))]
    return [x.strip('"') for x in s.split()]
def read_mon(z,path):
    lines=z.read(path).decode("utf-8-sig",errors="strict").splitlines()
    header=None
    for i,line in enumerate(lines):
        k=[norm(x) for x in split(line)]
        if "date" in k and "mean" in k:
            header=i;break
    if header is None:raise ValueError("no date/MEAN header "+repr(lines[:15]))
    cols=[norm(x) for x in split(lines[header])]
    assert len(cols)==len(set(cols)),cols
    # Quality columns must explicitly identify counts; no positional guesses.
    nkeys=[k for k in cols if k in ("navailable","nvalid","nobs","nobserved","nvalues")]
    mkeys=[k for k in cols if k in ("nmissing","nmiss","nmissingdays")]
    if len(nkeys)!=1 or len(mkeys)!=1:raise ValueError("unknown count columns "+str(cols))
    rows=[split(x) for x in lines[header+1:] if x.strip() and not x.lstrip().startswith("#")]
    if any(len(r)!=len(cols) for r in rows):raise ValueError("inconsistent row length "+str(cols))
    d=pd.DataFrame(rows,columns=cols)
    dates=pd.to_datetime(d.date,format="%Y-%m-%d",errors="raise")
    ix=pd.PeriodIndex(dates,freq="M")
    assert ix.is_unique
    q=pd.to_numeric(d["mean"],errors="coerce").to_numpy(float);a=pd.to_numeric(d[nkeys[0]],errors="coerce").to_numpy(float);m=pd.to_numeric(d[mkeys[0]],errors="coerce").to_numpy(float)
    valid=np.isfinite(q)&(q>=0)&(a>=.9*ix.days_in_month)&(a+m==ix.days_in_month)
    return pd.Series(np.where(valid,q,np.nan),index=ix).reindex(pd.period_range("1981-01","2010-12",freq="M"))
def features(s):
    n=int(s.notna().sum());by=s.groupby(s.index.month);ct=by.count()
    if n<240 or ct.min()<20:return {"status":"INSUFFICIENT_MONTHS","months":n,"minimum_calendar_month_count":int(ct.min())}
    clim=by.mean();mu=float(s.mean())
    if not np.isfinite(mu) or mu<=0:return {"status":"NONPOSITIVE_MEAN","months":n}
    q20=by.quantile(.2)
    low=pd.Series(np.where(s.notna(),s.le(s.index.month.map(q20)).astype(float),np.nan),index=s.index)
    freq=low.groupby(low.index.month).mean()
    x=low.to_numpy();ok=np.isfinite(x[:-1])&np.isfinite(x[1:])
    if ok.sum()<180 or low.nunique()<2:return {"status":"INSUFFICIENT_TRANSITIONS","months":n}
    p=low.index.month.map(freq).to_numpy(float);obs=float(np.mean((x[:-1]*x[1:])[ok]));expected=float(np.mean((p[:-1]*p[1:])[ok]))
    tmp=s.groupby(s.index.year);annual=tmp.mean()[tmp.count().eq(12)]
    if len(annual)<15:return {"status":"INSUFFICIENT_COMPLETE_YEARS","months":n,"complete_years":len(annual)}
    anom=s-s.index.month.map(clim)
    return {"status":"QUALIFIED","months":n,"adjacent_pairs":int(ok.sum()),"complete_years":len(annual),"mean_flow":mu,"seasonal_cv":float(clim.std(ddof=0)/clim.mean()),"anomaly_cv":float(anom.std(ddof=0)/mu),"annual_cv":float(annual.std(ddof=0)/annual.mean()),"low_month_fraction":float(low.mean()),"low_low_observed":obs,"low_low_seasonal_null":expected,"low_persistence_excess":obs-expected,"zero_month_fraction":float(s.dropna().eq(0).mean())}

f=Path("global_sources/GSIM_indices.zip")
with f.open("rb") as h:assert hashlib.file_digest(h,"sha256").hexdigest()=="227e48e25cac415146b0d53c6ad8fea799c769f20390c8dcd082b46791f3c06b"
d=pd.read_csv("macro_results/analysis_panel.csv")
assert d.basin.is_unique and d.station.is_unique and len(d)==331
rows=[]
with zipfile.ZipFile(f) as z:
    paths={Path(p).stem:p for p in z.namelist() if p.endswith(".mon")}
    assert len(paths)==30959
    for v in d.itertuples():
        s=read_mon(z,paths[v.station]); old=features(s)
        assert old["status"]=="QUALIFIED"
        assert abs(old["low_persistence_excess"]-v.low_persistence_excess)<1e-10
        q20=s.groupby(s.index.month).quantile(.2)
        threshold=s.index.month.map(q20).to_numpy(float)
        q=s.to_numpy();valid=np.isfinite(q);low=valid&(q<=threshold)
        mu=float(s.mean())
        # Absolute deficit below the calendar-month 20th percentile, normalized by mean flow.
        # This is zero for tied observations at the threshold; it is not a zero-flow indicator.
        deficit=np.maximum(threshold-q,0)/mu
        adjacent=valid[:-1]&valid[1:]
        exitlow=adjacent&low[:-1]&~low[1:]
        pp=adjacent&low[:-1]
        # Run lengths use complete spells only, bounded by observed non-low months.
        starts=np.flatnonzero(adjacent&~low[:-1]&low[1:])+1
        spells=[]
        for a in starts:
            b=a
            while b<len(q) and low[b]:b+=1
            if b<len(q) and valid[b] and not low[b]:spells.append(b-a)
        rows.append({"basin":v.basin,"station":v.station,"low_deficit":float(deficit[low].mean()),"low_deficit_all_months":float(deficit[valid].mean()),"low_exit_probability":float(exitlow.sum()/pp.sum()) if pp.any() else None,"exit_flow_gain":float(np.mean((q[1:]-q[:-1])[exitlow])/mu) if exitlow.any() else None,"complete_spells":len(spells),"mean_complete_spell_months":float(np.mean(spells)) if spells else None,"max_complete_spell_months":max(spells,default=None)})
a=pd.DataFrame(rows);a.to_csv(out/"station_regimes.csv",index=False)
d=d.merge(a,on=["basin","station"],validate="one_to_one")
target="low_persistence_excess"
ctrl=["seasonal_cv","annual_cv","anomaly_cv","low_month_fraction","zero_month_fraction","log_specific_flow","log_area","abs_lat","bio1","bio4","bio12","bio15"]
cats=["region","climate_type"]
def model(x,y):
    cols=[target,"low_deficit"]+ctrl
    x=x.dropna(subset=cols+cats+[y,"block"]).copy()
    x=x[np.isfinite(x[cols+[y]]).all(axis=1)]
    n=len(x);blocks=x.block.nunique()
    r={"n":n,"blocks":int(blocks),"regions":x.region.value_counts().astype(int).to_dict()}
    if n<60 or blocks<10 or x.region.nunique()<3:return {**r,"status":"INSUFFICIENT_SUPPORT"}
    scales=x[cols].std(ddof=0);active=[k for k in cols if scales[k]>1e-12]
    if not all(k in active for k in [target,"low_deficit"]) or x[y].std(ddof=0)<=1e-12:return {**r,"status":"CONSTANT"}
    X=(x[active]-x[active].mean())/scales[active]
    X["persistence_x_deficit"]=X[target]*X["low_deficit"]
    X=sm.add_constant(pd.concat([X,pd.get_dummies(x[cats].astype(str),drop_first=True,dtype=float)],axis=1),has_constant="add")
    yy=(x[y]-x[y].mean())/x[y].std(ddof=0)
    if n<max(60,5*X.shape[1]) or np.linalg.matrix_rank(X.to_numpy())<X.shape[1]:return {**r,"status":"INSUFFICIENT_OR_COLLINEAR_DESIGN","parameters":X.shape[1]}
    fit=sm.OLS(yy,X).fit(cov_type="cluster",cov_kwds={"groups":x.block,"use_correction":True,"df_correction":True},use_t=True)
    terms={}
    for k in [target,"low_deficit","persistence_x_deficit"]:
        ci=fit.conf_int().loc[k]
        terms[k]={"beta":float(fit.params[k]),"ci95":[float(ci.iloc[0]),float(ci.iloc[1])],"p":float(fit.pvalues[k])}
    return {**r,"status":"FIT","terms":terms,"condition_number":float(fit.condition_number),"r2":float(fit.rsquared)}
results={}
for cut in [.5,.2]:
    x=d[d.basin_coverage.ge(cut)]
    corr=x[[target,"low_deficit","low_deficit_all_months","low_exit_probability","exit_flow_gain","mean_complete_spell_months"]].corr(method="spearman")
    rr={}
    for trait in ["AgeMatMin","Longevity","MaxFec","MBL"]:
        q=x[x[trait+"_n"].ge(5)&x[trait+"_coverage"].ge(.5)]
        rr[trait]=model(q,trait+"_log_median")
    tests=[(t,k) for t in rr for k in [target,"low_deficit","persistence_x_deficit"]]
    pp=[rr[t].get("terms",{}).get(k,{}).get("p",1.) for t,k in tests]
    for (t,k),p in zip(tests,multipletests(pp,method="holm")[1]):
        if rr[t]["status"]=="FIT":rr[t]["terms"][k]["holm_p"]=float(p)
    results[str(cut)]={"basins":len(x),"spearman":json.loads(corr.to_json()),"models":rr}
summary={"scope":"Post-result exploratory extension using original fixed gauges and specimen-independent flow features. Low deficit is threshold-relative severity, not absolute habitat contraction. Exit gain is descriptive only. Complete spells exclude censored spells. Whole-assemblage models retain >=50% measured trait coverage, with Holm across 12 planned terms per coverage cut.","replayed_stations":len(a),"regime_nonmissing":a.notna().sum().astype(int).to_dict(),"cuts":results}
(out/"summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False)+"\n")
print("GLOBAL_FLOW_REGIME "+json.dumps(summary,allow_nan=False),flush=True)
