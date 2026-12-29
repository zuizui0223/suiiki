"""Paired basin contrasts by monthly mobility budget, with graph accessibility and agent responses."""
import json
from pathlib import Path
import numpy as np,pandas as pd
import statsmodels.formula.api as smf
o=Path("dynamic_results");o.mkdir(exist_ok=True)
m=json.loads(Path("monthly_river/landscapes/manifest.json").read_text());expected={x["basin"] for x in m["landscapes"]}
cov=pd.read_csv("monthly_river/coverage.csv")
allq=[]
for filename,kind in [("runs.csv","agent"),("graph.csv","graph")]:
    fs=list(Path("dynamic_shards").glob(f"**/{filename}"));assert len(fs)==24
    r=pd.concat([pd.read_csv(f) for f in fs],ignore_index=True)
    if kind=="graph":r["policy"]="graph"
    key=["basin","seed","policy","budget","layout","timing"]
    assert set(r.basin)==expected and len(r)==len(expected)*(72 if kind=="agent" else 36) and not r.duplicated(key).any()
    r.to_csv(o/filename,index=False)
    metrics=["movement","active_movement","distance_per_month","movement_per_month","individual_gain","stranded","unknown","heldout_gain_nats","clustered_fraction"] if kind=="agent" else [k+"_"+b for b in ["lower","upper"] for k in ["reach_final","reach_mean","reach_ever","continuous_survival"]]
    for k in metrics:
        p=r.pivot(index=["basin","seed","policy","budget"],columns=["layout","timing"],values=k)
        aa=p[("actual","actual")];at=p[("actual","permuted")];sa=p[("permuted","actual")];st=p[("permuted","permuted")]
        for label,z in [("temporal",aa-at),("spatial",aa-sa),("interaction",aa-at-sa+st),("actual",aa)]:
            q=z.rename("value").reset_index();q["metric"]=k;q["contrast"]=label;allq.append(q)
q=pd.concat(allq).groupby(["basin","policy","budget","metric","contrast"],as_index=False).value.mean().merge(cov,on="basin",validate="many_to_one")
q.to_csv(o/"basin_contrasts.csv",index=False)
rng=np.random.default_rng(923);summary=[]
for tier,panel in [("strict",q[q.tier.eq("strict")]),("strict_moderate",q[q.tier.isin(["strict","moderate"])]),("all",q)]:
    for (policy,budget,k,label),h in panel.groupby(["policy","budget","metric","contrast"]):
        a=h.value.dropna().to_numpy()
        if not len(a):continue
        boot=np.array([rng.choice(a,len(a),replace=True).mean() for _ in range(1000)])
        summary.append({"tier":tier,"policy":policy,"budget":int(budget),"metric":k,"contrast":label,"n":len(a),"mean":float(a.mean()),"positive":int((a>0).sum()),"ci_low":float(np.quantile(boot,.025)),"ci_high":float(np.quantile(boot,.975))})
pd.DataFrame(summary).to_csv(o/"summary.csv",index=False)
# Difference of spatial/temporal contrasts between high and low mobility; basin is unit.
w=q.pivot(index=["basin","policy","metric","contrast"],columns="budget",values="value").reset_index()
w["delta_12_minus_1"]=w[12]-w[1];w=w.merge(cov,on="basin",validate="many_to_one");w.to_csv(o/"mobility_interactions.csv",index=False)
grad=[]
for tier,panel in [("strict",q[q.tier.eq("strict")]),("all",q)]:
    for (budget,contrast),g in panel.groupby(["budget","contrast"]):
        h=g[g.policy.eq("graph")].pivot(index="basin",columns="metric",values="value").reset_index()
        for pol in ["neutral","both"]:
            a=g[g.policy.eq(pol)].pivot(index="basin",columns="metric",values="value").reset_index().merge(h,on="basin").merge(cov,on="basin",validate="one_to_one")
            for response in ["distance_per_month","individual_gain","stranded"]:
                for predictor in ["reach_mean_lower","continuous_survival_lower","reach_mean_upper"]:
                    z=a[[response,predictor,"region","known_fraction","known_wet_fraction","nodes"]].dropna().copy()
                    if len(z)<40 or z[predictor].std()<1e-10 or z[response].std()<1e-10:continue
                    z["y"]=(z[response]-z[response].mean())/z[response].std();z["x"]=(z[predictor]-z[predictor].mean())/z[predictor].std()
                    f=smf.ols("y ~ x + known_fraction + known_wet_fraction + np.log(nodes) + C(region)",data=z).fit(cov_type="HC3")
                    ci=f.conf_int().loc["x"];grad.append({"tier":tier,"budget":int(budget),"contrast":contrast,"policy":pol,"response":response,"predictor":predictor,"n":len(z),"beta":float(f.params.x),"lo":float(ci.iloc[0]),"hi":float(ci.iloc[1]),"p_unadjusted":float(f.pvalues.x)})
pd.DataFrame(grad).to_csv(o/"access_gradients.csv",index=False)
sel=[v for v in summary if v["tier"]=="all" and v["policy"] in ["both","graph"] and v["metric"] in ["individual_gain","distance_per_month","reach_mean_lower","continuous_survival_lower","reach_mean_upper"] and v["contrast"] in ["spatial","temporal"]]
print("DYNAMIC_ACCESS_MACRO "+json.dumps({"basins":len(expected),"agent_runs":len(expected)*72,"graph_runs":len(expected)*36,"results":sel}),flush=True)
