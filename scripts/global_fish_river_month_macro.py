"""Basin-level paired 2x2 contrasts and descriptive environmental gradients."""
import json
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import spearmanr
o=Path("monthly_results");o.mkdir(exist_ok=True)
m=json.loads(Path("monthly_river/landscapes/manifest.json").read_text())
expected={x["basin"] for x in m["landscapes"]}
fs=list(Path("monthly_sim_shards").glob("**/runs.csv"));assert len(fs)==24
r=pd.concat([pd.read_csv(f) for f in fs],ignore_index=True)
key=["basin","seed","policy","layout","timing"]
assert set(r.basin)==expected and len(r)==len(expected)*24 and not r.duplicated(key).any()
r.to_csv(o/"runs.csv",index=False)
coverage=pd.read_csv("monthly_river/coverage.csv")
if not expected:
    print("MONTHLY_AGENT_MACRO "+json.dumps({"eligible":0,"status":"NO_QUALIFIED_BASINS"}));raise SystemExit(0)
metrics=["stranded","movement","distance_km","unknown","individual_gain","clustered_fraction","heldout_gain_nats"]
rows=[]
for k in metrics:
    p=r.pivot(index=["basin","seed","policy"],columns=["layout","timing"],values=k)
    aa=p[("actual","actual")];at=p[("actual","permuted")];sa=p[("permuted","actual")];st=p[("permuted","permuted")]
    for label,d in [("temporal",aa-at),("spatial",aa-sa),("interaction",aa-at-sa+st),("actual",aa)]:
        q=d.rename("value").reset_index();q["metric"]=k;q["contrast"]=label;rows.append(q)
q=pd.concat(rows).groupby(["basin","policy","metric","contrast"],as_index=False).value.mean().merge(coverage,on="basin",validate="many_to_one")
q.to_csv(o/"basin_contrasts.csv",index=False)
rng=np.random.default_rng(923)
summary=[]
for region,g in [("global",q),*q.groupby("region")]:
    for (policy,k,label),h in g.groupby(["policy","metric","contrast"]):
        a=h.value.dropna().to_numpy()
        if not len(a):continue
        boot=np.array([rng.choice(a,len(a),replace=True).mean() for _ in range(1000)])
        summary.append({"region":region,"policy":policy,"metric":k,"contrast":label,"n":len(a),"mean":float(a.mean()),"median":float(np.median(a)),"positive":int((a>0).sum()),"ci_low":float(np.quantile(boot,.025)),"ci_high":float(np.quantile(boot,.975))})
pd.DataFrame(summary).to_csv(o/"summary.csv",index=False)
grad=[]
for (region,policy,k,label),h in q.groupby(["region","policy","metric","contrast"]):
    for var in ["wet_dry_switch_rate","known_wet_fraction","changing_nodes","known_fraction"]:
        a=h[[var,"value"]].dropna()
        if len(a)<20 or a[var].nunique()<2 or a.value.nunique()<2:continue
        z=spearmanr(a[var],a.value)
        grad.append({"region":region,"policy":policy,"metric":k,"contrast":label,"variable":var,"n":len(a),"rho":float(z.statistic),"p_unadjusted":float(z.pvalue)})
pd.DataFrame(grad).to_csv(o/"regional_gradients.csv",index=False)
print("MONTHLY_AGENT_MACRO "+json.dumps({"basins":len(expected),"runs":len(r),"global":[x for x in summary if x["region"]=="global" and x["policy"]=="both" and x["metric"] in ["movement","individual_gain","unknown","stranded"] and x["contrast"]!="actual"]}),flush=True)
