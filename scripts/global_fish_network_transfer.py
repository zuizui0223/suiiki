"""Fixed-support transfer test: held-out river basins and survey sources, with matched nulls."""
from pathlib import Path
import json
import numpy as np,pandas as pd
from sklearn.model_selection import GroupKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import Ridge

o=Path("transfer_results");o.mkdir(exist_ok=True)
keys=["series","year","quarter"]
point=pd.read_csv("point_results/paired_surveys.csv",dtype={"series":str})
assert not point.duplicated(keys).any()
pointcols=[f"before{i}_{r}" for i in (0,1) for r in (5,15)]
for r in (5,15):
    point[f"point_base_{r}"]=point[f"before0_{r}"]
    point[f"point_change_{r}"]=point[f"before1_{r}"]-point[f"before0_{r}"]
    point[f"point_abschange_{r}"]=point[f"point_change_{r}"].abs()
pointcols=[f"point_{f}_{r}" for f in ("base","change","abschange") for r in (5,15)]
results=[];coverage=[];preds=[]
def paired_ci(blockdiff):
    a=blockdiff.to_numpy();rng=np.random.default_rng(791)
    if len(a)<10:return [None,None]
    b=rng.choice(a,size=(2000,len(a)),replace=True).mean(1)
    return np.quantile(b,[.025,.975]).tolist()
for fn in sorted(Path("network_results").glob("*_paired_surveys.csv")):
    policy=fn.name.split("_paired_surveys")[0]
    d=pd.read_csv(fn,dtype={"series":str})
    if d.empty:continue
    assert not d.duplicated(keys).any()
    d=d.merge(point[keys+pointcols],on=keys,how="left",validate="one_to_one")
    d["river_block"]=d.file.str.extract(r"^network_(\d+)_")[0]
    assert d.river_block.notna().all()
    d["log_prior_richness"]=np.log1p(d.n0)
    for k in (2,3,4):d[f"season_{k}"]=(d.quarter==k).astype(float)
    # Actual minus permuted is stored upstream; subtract contrast to recover the null.
    moves=["distance_per_month","stranded","root_visit_fraction"]
    niche=["individual_gain"]
    for f in moves+niche:
        for arm in ["spatial","temporal"]:
            d[f"delta_null_{arm}_{f}"]=d[f"delta_actual_{f}"]-d[f"delta_{arm}_{f}"]
        for arm in ["actual","null_spatial","null_temporal"]:
            d[f"magnitude_{arm}_{f}"]=d[f"delta_{arm}_{f}"].abs()
    d["reach_change_lower"]=d.delta_actual_reach_final_lower
    d["reach_change_upper"]=d.delta_actual_reach_final_upper
    d["reach_uncertainty_0"]=d.actual_reach_final_upper_0-d.actual_reach_final_lower_0
    for col in ["reach_change_lower","reach_change_upper"]:d["abs_"+col]=d[col].abs()
    d["unknown_delta"]=d.delta_actual_unknown
    for target in ["jaccard","gain_rate","loss_rate"]:
        mode="magnitude" if target=="jaccard" else "delta"
        geom=["actual_reach_final_lower_0","reach_uncertainty_0"]+[(("abs_" if mode=="magnitude" else "")+f"reach_change_{x}") for x in ["lower","upper"]]
        base=["log_prior_richness","year","season_2","season_3","season_4","wet_fraction_0","known_fraction_0","coverage_delta","water_absdelta" if mode=="magnitude" else "water_delta"]
        for support in ["network","common_point_150m","common_point_450m"]:
            b=base.copy()
            if support!="network":
                r=5 if support.endswith("150m") else 15
                b+= [f"point_base_{r}",f"point_{'abschange' if mode=='magnitude' else 'change'}_{r}"]
            graph=b+geom
            models={"water":b,"graph":graph,"actual_movement":graph+[f"{mode}_actual_{x}" for x in moves],"actual_movement_niche":graph+[f"{mode}_actual_{x}" for x in moves+niche]}
            for null in ["spatial","temporal"]:models["null_"+null]=graph+[f"{mode}_null_{null}_{x}" for x in moves+niche]
            features=list(dict.fromkeys(v for cols in models.values() for v in cols))
            z=d.dropna(subset=[target,"river_block","source","region"]+features).copy()
            z=z[np.isfinite(z[[target]+features]).all(axis=1)].reset_index(drop=True)
            cover={"policy":policy,"support":support,"target":target,"n":len(z),"series":int(z.series.nunique()),"river_blocks":int(z.river_block.nunique()),"sources":int(z.source.nunique()),"regions":z.region.value_counts().to_dict()}
            coverage.append(cover)
            for block in ["river_block","source"]:
                rec={**cover,"split":block}
                if len(z)<100 or z[block].nunique()<10:
                    results.append({**rec,"status":"INSUFFICIENT"});continue
                y=z[target].to_numpy();pred={m:np.full(len(z),np.nan) for m in models};g=z[block].astype(str)
                fold=np.full(len(z),-1)
                for fi,(tr,te) in enumerate(GroupKFold(n_splits=5).split(z,y,g)):
                    assert not set(g.iloc[tr])&set(g.iloc[te])
                    fold[te]=fi
                    for m,cols in models.items():
                        fit=make_pipeline(StandardScaler(),Ridge(alpha=10.0)).fit(z.iloc[tr][cols],y[tr])
                        pred[m][te]=fit.predict(z.iloc[te][cols])
                assert (fold>=0).all() and all(np.isfinite(x).all() for x in pred.values())
                # Score all comparisons on identical observations; weight each held-out block equally.
                errors=pd.DataFrame({m:(y-x)**2 for m,x in pred.items()})
                by=errors.groupby(g).mean()
                for candidate,reference in [("graph","water"),("actual_movement","graph"),("actual_movement_niche","actual_movement"),("actual_movement_niche","water"),("actual_movement_niche","null_spatial"),("actual_movement_niche","null_temporal")]:
                    diff=by[reference]-by[candidate]
                    results.append({**rec,"status":"FIT","candidate":candidate,"reference":reference,"block_mean_mse_gain":float(diff.mean()),"ci95":paired_ci(diff),"block_fraction_improved":float((diff>0).mean()),"candidate_rmse":float(np.sqrt(errors[candidate].mean())),"reference_rmse":float(np.sqrt(errors[reference].mean()))})
                pp=z[keys+["river_block","source","region"]].copy();pp["policy"]=policy;pp["support"]=support;pp["target"]=target;pp["split"]=block;pp["fold"]=fold;pp["observed"]=y
                for m,x in pred.items():pp[m]=x
                preds.append(pp)
if preds:pd.concat(preds,ignore_index=True).to_csv(o/"predictions.csv",index=False)
summary={"coverage":coverage,"comparisons":results,"interpretation":"Positive held-out MSE gain favors candidate; observed community turnover is not direct measurement of simulated individual niches. Bootstrap intervals describe held-out block error heterogeneity, not independent experimental replications."}
(o/"summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False))
print("NETWORK_FISH_TRANSFER "+json.dumps(summary,allow_nan=False),flush=True)
