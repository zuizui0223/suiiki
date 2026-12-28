"""Audit seasonal low-flow proxy with reference thresholds frozen at 2001–2014.
Actual forcing retrospective, mean forcing retrospective and subsequent 2016–2021.
No fish response opened. Original annual-quantile gate remains immutable.
"""
import argparse,json
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import spearmanr
p=argparse.ArgumentParser();p.add_argument("--variant",choices=["actual","mean"],required=True);a=p.parse_args()
o=Path("validation");o.mkdir(exist_ok=True)
g=pd.read_csv("model/gauges.csv");assert len(g)==24
m=np.load("model/daily.npz");dates=pd.DatetimeIndex(pd.to_datetime(m["dates"]));flow=m["flow"]
assert dates.equals(pd.date_range("2001-01-01","2014-12-31" if a.variant=="actual" else "2021-12-31"))
obs=pd.read_csv("observed/daily.csv",parse_dates=["date"],keep_default_na=False);obs.flow=pd.to_numeric(obs.flow,errors="coerce")
def cor(x,y):
    if len(x)<3 or np.std(x)==0 or np.std(y)==0:return None
    r=float(spearmanr(x,y).statistic);return r if np.isfinite(r) else None
def monthly(z):
    z=z.copy();z["month"]=z.date.dt.to_period("M")
    q=z.groupby("month").agg(obs_low=("obs_low","mean"),model_low=("model_low","mean"),n=("flow","size"))
    return q[q.n.ge(.9*q.index.days_in_month)].copy()
records=[]
for _,v in g.iterrows():
    gid=int(v.NRFA_Gauging_Station_ID)
    z=pd.DataFrame({"date":dates,"model":flow[:,int(v.cell_id)]}).merge(obs[obs.gauge.eq(gid)][["date","flow","flag"]],on="date",how="left",validate="one_to_one")
    z["paired"]=z.flag.eq("")&z.flow.ge(0)&z.model.ge(0)&z.flow.notna()&z.model.notna()
    ref=z[z.date.dt.year.le(2014)].copy()
    rec={"gauge":gid,"area_km2":float(v.area_km2),"ref_paired_fraction":float(ref.paired.mean()),"periods":{}}
    by=ref.groupby(ref.date.dt.month).paired.mean()
    if rec["ref_paired_fraction"]<.9 or len(by)!=12 or by.min()<.9:
        rec["status"]="INSUFFICIENT_REFERENCE";records.append(rec);continue
    # Thresholds use all finite model days as in the fish implementation;
    # observed thresholds use available unflagged observations in reference.
    modref=ref[ref.model.notna()&ref.model.ge(0)]
    obsref=ref[ref.flow.notna()&ref.flow.ge(0)&ref.flag.eq("")]
    mc=modref.groupby(modref.date.dt.month).model.quantile(.1)
    oc=obsref.groupby(obsref.date.dt.month).flow.quantile(.1)
    z["model_low"]=z.model.le(z.date.dt.month.map(mc));z["obs_low"]=z.flow.le(z.date.dt.month.map(oc))
    base=monthly(z[z.date.dt.year.le(2014)&z.paired])
    clim=base.groupby(base.index.month)[["model_low","obs_low"]].mean()
    rec["status"]="REFERENCE_AVAILABLE"
    periods=[("reference",2001,2014,120)]
    if a.variant=="mean":periods.append(("held_time",2016,2021,60))
    for name,start,end,minmonths in periods:
        q=z[z.date.dt.year.between(start,end)];ok=q[q.paired];mon=monthly(ok)
        obs_an=mon.obs_low-mon.index.month.map(clim.obs_low)
        model_an=mon.model_low-mon.index.month.map(clim.model_low)
        d={"paired_fraction":float(q.paired.mean()),"months":len(mon),"daily_spearman":cor(ok.flow,ok.model),"seasonal_low_fraction_spearman":cor(mon.obs_low,mon.model_low),"seasonal_low_anomaly_spearman":cor(obs_an,model_an)}
        # 11 complete calendar-month windows: require every month in window.
        full=pd.period_range(f"{start}-01",f"{end}-12",freq="M")
        mon=mon.reindex(full);roll=mon[["obs_low","model_low"]].rolling(11,min_periods=11).mean().dropna()
        d["rolling_11month_n"]=len(roll);d["rolling_11month_spearman"]=cor(roll.obs_low,roll.model_low)
        d["status"]="EVALUATED" if d["paired_fraction"]>=.9 and len(mon.dropna(subset=["n"]))>=minmonths and d["daily_spearman"] is not None and d["seasonal_low_anomaly_spearman"] is not None else "INSUFFICIENT"
        rec["periods"][name]=d
    records.append(rec)
summary={}
for name in ["reference"]+(["held_time"] if a.variant=="mean" else []):
    ev=[r["periods"][name] for r in records if r["periods"].get(name,{}).get("status")=="EVALUATED"]
    md=lambda k: float(np.median([r[k] for r in ev if r[k] is not None])) if any(r[k] is not None for r in ev) else None
    dd=md("daily_spearman");ll=md("seasonal_low_anomaly_spearman")
    summary[name]={"n":len(ev),"daily_median":dd,"seasonal_low_anomaly_median":ll,"seasonal_low_fraction_median":md("seasonal_low_fraction_spearman"),"rolling_11month_median":md("rolling_11month_spearman"),"gate":"PASS" if len(ev)>=12 and dd>=.7 and ll>=.5 else "FAIL_OR_INSUFFICIENT"}
result={"variant":a.variant,"selected":len(g),"reference":"2001-2014","periods":summary,"gauges":records,"scope":"Season-specific thresholds fixed before held-time evaluation; model calibration independence and local fish discharge not established; no fish outcomes opened."}
(o/"summary.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n");print("G2G_SEASONAL "+json.dumps(result,allow_nan=False),flush=True)
