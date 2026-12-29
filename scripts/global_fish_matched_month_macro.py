"""Matched initial wet state; contrasts by quality tier and ecological connectivity gradient."""
import json
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import spearmanr
import statsmodels.formula.api as smf
o=Path("monthly_results");o.mkdir(exist_ok=True)
m=json.loads(Path("monthly_river/landscapes/manifest.json").read_text())
expected={x["basin"] for x in m["landscapes"]}
fs=list(Path("monthly_sim_shards").glob("**/runs.csv"));assert len(fs)==24
r=pd.concat([pd.read_csv(f) for f in fs],ignore_index=True)
key=["basin","seed","policy","layout","timing"]
assert set(r.basin)==expected and len(r)==len(expected)*24 and not r.duplicated(key).any()
r.to_csv(o/"runs.csv",index=False)
coverage=pd.read_csv("monthly_river/coverage.csv")
metrics=["stranded","movement","active_movement","distance_km","unknown","individual_gain","clustered_fraction","heldout_gain_nats","wet_adjacency","wet_lcc"]
rows=[]
for k in metrics:
    p=r.pivot(index=["basin","seed","policy"],columns=["layout","timing"],values=k)
    aa=p[("actual","actual")];at=p[("actual","permuted")];sa=p[("permuted","actual")];st=p[("permuted","permuted")]
    for label,z in [("temporal",aa-at),("spatial",aa-sa),("interaction",aa-at-sa+st),("actual",aa)]:
        q=z.rename("value").reset_index();q["metric"]=k;q["contrast"]=label;rows.append(q)
q=pd.concat(rows).groupby(["basin","policy","metric","contrast"],as_index=False).value.mean().merge(coverage,on="basin",validate="many_to_one")
q.to_csv(o/"basin_contrasts.csv",index=False)
rng=np.random.default_rng(923);summary=[];grad=[]
panels={"strict":q[q.tier.eq("strict")],"strict_moderate":q[q.tier.isin(["strict","moderate"])],"all":q}
for tier,panel in panels.items():
    for region,g in [("global",panel),*panel.groupby("region")]:
        for (policy,k,label),h in g.groupby(["policy","metric","contrast"]):
            a=h.value.dropna().to_numpy()
            if not len(a):continue
            boot=np.array([rng.choice(a,len(a),replace=True).mean() for _ in range(1000)])
            summary.append({"tier":tier,"region":region,"policy":policy,"metric":k,"contrast":label,"n":len(a),"mean":float(a.mean()),"positive":int((a>0).sum()),"ci_low":float(np.quantile(boot,.025)),"ci_high":float(np.quantile(boot,.975))})
    for (policy,contrast),g in panel.groupby(["policy","contrast"]):
        w=g.pivot(index="basin",columns="metric",values="value").reset_index().merge(coverage,on="basin",validate="one_to_one")
        for response in ["movement","active_movement","individual_gain","stranded","heldout_gain_nats"]:
            for predictor in ["wet_adjacency","wet_lcc","wet_dry_switch_rate"]:
                z=w[[response,predictor,"region","known_fraction","known_wet_fraction","nodes"]].dropna().copy()
                if len(z)<40 or z[predictor].std()<1e-10 or z[response].std()<1e-10:continue
                z["y"]=(z[response]-z[response].mean())/z[response].std();z["x"]=(z[predictor]-z[predictor].mean())/z[predictor].std()
                fit=smf.ols("y ~ x + known_fraction + known_wet_fraction + np.log(nodes) + C(region)",data=z).fit(cov_type="HC3")
                ci=fit.conf_int().loc["x"];grad.append({"tier":tier,"policy":policy,"contrast":contrast,"response":response,"predictor":predictor,"n":len(z),"beta":float(fit.params.x),"ci_low":float(ci.iloc[0]),"ci_high":float(ci.iloc[1]),"p_unadjusted":float(fit.pvalues.x)})
pd.DataFrame(summary).to_csv(o/"summary.csv",index=False);pd.DataFrame(grad).to_csv(o/"connectivity_gradients.csv",index=False)
print("MATCHED_MONTHLY_MACRO "+json.dumps({"basins":len(expected),"runs":len(r),"global":[x for x in summary if x["region"]=="global" and x["policy"]=="both" and x["metric"] in ["movement","active_movement","individual_gain","unknown","stranded","wet_lcc"] and x["contrast"]!="actual"]}),flush=True)
