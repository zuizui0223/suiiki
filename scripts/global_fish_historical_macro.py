"""Same station, same quarter annual observed fish turnover against preceding water changes."""
import json
from pathlib import Path
import numpy as np,pandas as pd,statsmodels.api as sm
o=Path("historical_results");o.mkdir(exist_ok=True)
p=pd.read_csv("historical_frame/survey_pairs.csv",dtype={"series":str});req=pd.read_csv("historical_frame/requests.csv",dtype={"series":str})
files=list(Path("historical_shards").glob("**/observations.csv"));assert len(files)==24
v=pd.concat([pd.read_csv(f,dtype={"series":str}) for f in files],ignore_index=True);assert not v.duplicated(["series","month"]).any()
ledger=[r for f in Path("historical_shards").glob("**/ledger.json") for r in json.loads(f.read_text())]
l=pd.DataFrame(ledger);assert not l.duplicated(["tile","month"]).any() and set(map(tuple,l[["tile","month"]].to_numpy()))==set(map(tuple,req[["tile","month"]].drop_duplicates().to_numpy()))
l.to_csv(o/"file_ledger.csv",index=False)
u=req[["series","month"]].merge(v,on=["series","month"],how="left",validate="one_to_one")
u.to_csv(o/"monthly_observations.csv",index=False)
lookup=u.set_index(["series","month"]);rows=[]
for z in p.itertuples(index=False):
    r=z._asdict()
    for radius in [5,15]:
        for label in ["before0","before1"]:
            months=getattr(z,label).split(";");h=lookup.loc[[(z.series,m) for m in months]]
            y=h[f"water_{radius}"].where(h[f"coverage_{radius}"].ge(.8))
            r[f"{label}_{radius}"]=float(y.mean()) if y.notna().sum()==3 else np.nan
            r[f"{label}_coverage_{radius}"]=float(h[f"coverage_{radius}"].mean())
    rows.append(r)
a=pd.DataFrame(rows);a["gain_rate"]=a.gains/a.n0;a["loss_rate"]=a.losses/a.n0;a["group"]=a.series.astype(str)+"_"+a.quarter.astype(str);a.to_csv(o/"paired_surveys.csv",index=False)
res=[]
for radius in [5,15]:
    d=a.dropna(subset=[f"before0_{radius}",f"before1_{radius}"]).copy()
    d["delta"]=d[f"before1_{radius}"]-d[f"before0_{radius}"];d["absdelta"]=d.delta.abs();d["base"]=d[f"before0_{radius}"]
    d=d[d.groupby("group").group.transform("size").ge(3)]
    for response,pred in [("jaccard","absdelta"),("gain_rate","delta"),("loss_rate","delta")]:
        z=d[[response,pred,"base","group","basin","year"]].dropna().copy()
        rec={"radius_px":radius,"response":response,"predictor":pred,"n":len(z),"groups":int(z.group.nunique()),"basins":int(z.basin.nunique())}
        if len(z)<100 or z.basin.nunique()<15:res.append({**rec,"status":"INSUFFICIENT"});continue
        X=pd.concat([z[[pred,"base"]],pd.get_dummies(z.year,drop_first=True,dtype=float)],axis=1)
        X=X-X.groupby(z.group).transform("mean");y=z[response]-z.groupby("group")[response].transform("mean")
        X=X.loc[:,X.std()>1e-10]
        if pred not in X or y.std()<1e-10:res.append({**rec,"status":"CONSTANT"});continue
        X=X/X.std();y=y/y.std()
        if np.linalg.matrix_rank(X.to_numpy())<X.shape[1]:res.append({**rec,"status":"COLLINEAR"});continue
        fit=sm.OLS(y,X).fit(cov_type="cluster",cov_kwds={"groups":z.basin,"df_correction":True},use_t=True);ci=fit.conf_int().loc[pred]
        res.append({**rec,"status":"FIT","beta":float(fit.params[pred]),"ci95":[float(ci.iloc[0]),float(ci.iloc[1])],"p":float(fit.pvalues[pred])})
summary={"requested_station_months":len(req),"downloaded_station_months":len(v),"file_status":l.status.value_counts().to_dict(),"pairs":len(a),"paired_valid_150m":int(a[["before0_5","before1_5"]].notna().all(axis=1).sum()),"paired_valid_450m":int(a[["before0_15","before1_15"]].notna().all(axis=1).sum()),"models":res}
(o/"summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False));print("HISTORICAL_FISH_MACRO "+json.dumps(summary,allow_nan=False),flush=True)
