"""Compare daily and monthly low-flow anomalies on frozen gauge panel."""
import json
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import spearmanr
o=Path("validation");o.mkdir(exist_ok=True)
g=pd.read_csv("model/gauges.csv");assert len(g)==24
m=np.load("model/daily.npz");dates=pd.to_datetime(m["dates"]);a=m["flow"]
obs=pd.read_csv("observed/daily.csv",parse_dates=["date"],keep_default_na=False);obs.flow=pd.to_numeric(obs.flow,errors="coerce")
result=[]
def cor(x,y):
    if len(x)<3 or np.std(x)==0 or np.std(y)==0:return None
    r=float(spearmanr(x,y).statistic);return r if np.isfinite(r) else None
for _,v in g.iterrows():
    gid=int(v.NRFA_Gauging_Station_ID)
    z=pd.DataFrame({"date":dates,"model":a[:,int(v.cell_id)]}).merge(obs[obs.gauge.eq(gid)][["date","flow","flag"]],on="date",how="left",validate="one_to_one")
    # Only unflagged, nonnegative daily observations and valid model values.
    ok=z.flag.eq("")&z.flow.ge(0)&z.model.ge(0)&z.flow.notna()&z.model.notna()
    frac=float(ok.mean());s={"gauge":gid,"area_km2":float(v.area_km2),"area_stratum":str(v.area_stratum),"paired_fraction":frac}
    if frac<.9:s["status"]="INSUFFICIENT_DAILY_PAIR";result.append(s);continue
    z=z[ok].copy();s["daily_spearman"]=cor(z.flow,z.model);z["month"]=z.date.dt.to_period("M")
    oq=z.flow.quantile(.1);mq=z.model.quantile(.1)
    z["obs_low"]=z.flow.le(oq);z["model_low"]=z.model.le(mq)
    monthly=z.groupby("month").agg(obs_mean=("flow","mean"),model_mean=("model","mean"),obs_low=("obs_low","mean"),model_low=("model_low","mean"),n=("flow","size"))
    monthly=monthly[monthly.n.ge(.9*monthly.index.days_in_month)].copy()
    for k in ["obs_low","model_low"]:monthly[k+"_anomaly"]=monthly[k]-monthly.groupby(monthly.index.month)[k].transform("mean")
    s["months"]=len(monthly);s["monthly_mean_spearman"]=cor(monthly.obs_mean,monthly.model_mean)
    s["low_flow_anomaly_spearman"]=cor(monthly.obs_low_anomaly,monthly.model_low_anomaly)
    s["status"]="EVALUATED" if s["daily_spearman"] is not None and s["low_flow_anomaly_spearman"] is not None and len(monthly)>=120 else "INSUFFICIENT_MONTHLY"
    result.append(s)
ev=[v for v in result if v["status"]=="EVALUATED"]
daily=float(np.median([v["daily_spearman"] for v in ev])) if ev else None
low=float(np.median([v["low_flow_anomaly_spearman"] for v in ev])) if ev else None
out={"selected":len(g),"evaluated":len(ev),"median_daily_spearman":daily,"median_low_flow_anomaly_spearman":low,"gate":"PASS" if len(ev)>=12 and daily>=.7 and low>=.5 else "FAIL_OR_INSUFFICIENT","gauges":result,"scope":"Independent from fish outcomes; not proof of source model calibration independence or local fish-reach discharge. No bias correction."}
(o/"summary.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n");print("G2G_GAUGE_VALIDATION "+json.dumps(out,allow_nan=False),flush=True)
