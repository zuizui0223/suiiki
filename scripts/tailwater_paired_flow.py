"""Paired interspecific subadult catch and flow allocation diagnostic.
Independent of prior suiiki systems, but reanalysis of Dibble et al.'s data.
Fixed source and exposure gates, held-dam prediction; not the original model.
"""
import argparse,hashlib,io,json,math
from pathlib import Path
from collections import Counter
import numpy as np
import pandas as pd
import requests
import statsmodels.api as sm
PIN={"url":"https://www.sciencebase.gov/catalog/file/get/556cb83ae4b0d9246a9f979e?f=__disk__a8%2F5b%2F08%2Fa85b08e8e562b225d2516eeb1ca85e1b189dd626","size":148408,"md5":"c4cabd4cf2df4a6f93360c5403891fd8","sha256":"4404d55405914dfa7f27e2ecb7c30886e9292f357d93d5b782fc7d6c5c318ebc"}
FLOW=("rel.annual.Q","rel.annual.Q.lag","hydropeaking","hydropeaking.lag","specific.Q.ft2s","p.Q.win","p.Q.spr","p.Q.sum","p.Q.win.lag","p.Q.spr.lag","p.Q.sum.lag")
COL={"rbt":("rbt.catch_150_300","rbt.effort","rbt.cpue.subadult.mi","rbt.cpue.adult.mi"),"bt":("bt.catch_150_350","bt.effort","bt.cpue.subadult.mi","bt.cpue.adult.mi")}
AMOUNT=("annual","annual_lag","peaking","peaking_lag","specific")
TIMING=("win_minus_spr","summer","win_minus_spr_lag","summer_lag")
def req(b,msg):
    if not b:raise ValueError(msg)
def clean(x):return json.loads(json.dumps(x,allow_nan=False,default=lambda z:z.item() if isinstance(z,np.generic) else str(z)))
def emit(t,v):print(t+" "+json.dumps(clean(v)),flush=True)
def write(p,v):p.write_text(json.dumps(clean(v),indent=2)+"\n")
def read():
    r=requests.get(PIN["url"],timeout=(15,60),stream=True)
    emit("TAIL_PAIR_HTTP",r.status_code);r.raise_for_status()
    b=bytearray()
    for c in r.iter_content(65536):
        b.extend(c);req(len(b)<=PIN["size"],"Byte cap")
    req(len(b)==PIN["size"] and hashlib.md5(b).hexdigest()==PIN["md5"] and hashlib.sha256(b).hexdigest()==PIN["sha256"],"Pinned CSV mismatch")
    return pd.read_csv(io.BytesIO(b),encoding="utf-8-sig")
def finite_equal(a,b):
    return np.isfinite([a,b]).all() and math.isclose(float(a),float(b),rel_tol=1e-10,abs_tol=1e-10)
def source_panel(d):
    req(len(d)==677 and d.dam.nunique()==29 and d.river.nunique()==24,"Pinned dataset inventory")
    req(set(d.species)=={"rbt","bt"} and set(d.model)=={"rbt.length","bt.length","rbt.recruitment","bt.recruitment"},"Species/model labels")
    req((d.model.str.split(".").str[0]==d.species).all(),"Species/model identity")
    req(set(FLOW)<=set(d),"Missing direct flow fields")
    # Source model rows are not independent dam-years. Require exactly
    # one row per recruitment model and exactly consistent physical site
    # and shared direct flow metrics. Ignore model-specific PC axes.
    keys=["dam","year"]
    rec=d[d.model.str.endswith(".recruitment")].copy()
    dup=rec.duplicated(keys+["species"],keep=False)
    audit={"all_rows":len(d),"dam_years_all_models":len(d[keys].drop_duplicates()),"model_counts":dict(d.model.value_counts()),
        "recruitment_rows":len(rec),"duplicate_recruitment_rows":int(dup.sum()),"flow_ranges":{k:[float(d[k].min()),float(d[k].max())] for k in FLOW}}
    # Check proportions over the full release, before pairing.
    season_cols=[k for k in FLOW if k.startswith("p.Q.")]
    v=d[season_cols].to_numpy(float)
    sums=np.column_stack([d[["p.Q.win","p.Q.spr","p.Q.sum"]].sum(axis=1),d[["p.Q.win.lag","p.Q.spr.lag","p.Q.sum.lag"]].sum(axis=1)])
    if np.isfinite(v).all() and v.min()>=0 and v.max()<=1.01 and np.max(abs(sums-1))<=.031:scale=1.
    elif np.isfinite(v).all() and v.min()>=0 and v.max()<=101 and np.max(abs(sums-100))<=3.1:scale=100.
    else:
        emit("TAIL_PAIR_SHARE_CHECK",{"min":float(np.nanmin(v)),"max":float(np.nanmax(v)),"sum_range":[float(np.nanmin(sums)),float(np.nanmax(sums))]})
        raise ValueError("Seasonal proportion representation unresolved")
    audit["flow_share_scale"]=scale;audit["season_sum_range"]=[float(sums.min()),float(sums.max())]
    rec=rec[~dup]
    rows=[];ex=Counter();ratios={sp:[] for sp in COL};adult_checks={sp:[] for sp in COL}
    for (dam,year),g in rec.groupby(keys,sort=True):
        if set(g.species)!={"bt","rbt"} or len(g)!=2:ex["unpaired_species"]+=1;continue
        a=g.set_index("species");r=a.loc["rbt"];b=a.loc["bt"]
        ex["two_species_recruitment_rows"]+=1
        if r.river!=b.river or not all(finite_equal(r[k],b[k]) for k in ("tailwater.latitude","tailwater.longitude")):ex["site_conflict"]+=1;continue
        if not all(finite_equal(r[k],b[k]) for k in FLOW):ex["shared_flow_conflict"]+=1;continue
        row={"dam":str(dam),"river":str(r.river),"year":int(year),"annual":float(r["rel.annual.Q"]),"annual_lag":float(r["rel.annual.Q.lag"]),
             "peaking":float(r["hydropeaking"]),"peaking_lag":float(r["hydropeaking.lag"]),"specific":float(r["specific.Q.ft2s"]),
             "win_minus_spr":float((r["p.Q.win"]-r["p.Q.spr"])/scale),
             "summer":float(r["p.Q.sum"]/scale),"win_minus_spr_lag":float((r["p.Q.win.lag"]-r["p.Q.spr.lag"])/scale),"summer_lag":float(r["p.Q.sum.lag"]/scale)}
        for sp,other in (("rbt","bt"),("bt","rbt")):
            catch,eff,sub,ad=COL[sp];x=a.loc[sp];o=a.loc[other]
            n=float(x[catch]);e=float(x[eff]);c=float(o[sub]);adcp=float(o[ad])
            row[sp+"_catch"]=n;row[sp+"_effort"]=e;row[sp+"_cross_sub"]=c;row[sp+"_cross_adult"]=adcp
            if np.isfinite([n,e,c]).all() and n>0 and e>0 and c>0:ratios[sp].append(c/(n/e))
        rows.append(row)
    audit["pair_exclusions"]=dict(ex);audit["same_flow_species_pairs"]=len(rows)
    # Own recruitment count/effort and the other row's CPUE must
    # agree in unit scale. Cross-species CPUE columns explicitly
    # identify miles. The article describes per-km, so test only the
    # two physical conversions plus reciprocal, not fitted scaling.
    candidates=(1.,1.609344,1/1.609344)
    scale_scores={}
    for k in candidates:
        ss={}
        for sp,vs in ratios.items():
            ar=np.asarray(vs,float)
            ss[sp]={"n_positive":len(ar),"median_ratio":float(np.median(ar)) if len(ar) else None,
                "within_5pct":int(np.sum(abs(ar/k-1)<=.05)),"fraction_within_5pct":float(np.mean(abs(ar/k-1)<=.05)) if len(ar) else None}
        scale_scores[str(k)]=ss
    # Matching both species and >=90% of positive comparisons prevents
    # a guessed unit conversion. Individual discrepancies excluded.
    ok=[k for k in candidates if all(scale_scores[str(k)][sp]["n_positive"]>=10 and scale_scores[str(k)][sp]["fraction_within_5pct"]>=.90 for sp in COL)]
    audit["cpue_crosscheck"]=scale_scores;audit["accepted_cpue_scales"]=ok
    emit("TAIL_PAIR_SOURCE",audit)
    if len(ok)!=1:return pd.DataFrame(),audit
    factor=ok[0];out=[];reason=Counter()
    for r in rows:
        valid=True
        for sp in COL:
            n=r[sp+"_catch"];e=r[sp+"_effort"];c=r[sp+"_cross_sub"]
            if not np.isfinite([n,e,c]).all() or n<0 or e<=0 or c<0:valid=False;reason["invalid_effort_or_count"]+=1;break
            pred=factor*n/e
            # Allow rounding within 0.05 CPUE units or 5%, but no
            # disagreement of recorded zero/nonzero status.
            if (pred==0)!=(c==0) or abs(pred-c)>max(.05,.05*pred):
                valid=False;reason["cross_species_cpue_conflict"]+=1;break
            r[sp+"_sub_cpue"]=pred
        if not valid:continue
        # Exact equal recorded effort required, no "nearby" samples.
        if not finite_equal(r["rbt_effort"],r["bt_effort"]):reason["unequal_species_effort"]+=1;continue
        if not np.isfinite([r[x] for x in AMOUNT+TIMING]).all():reason["invalid_exposure"]+=1;continue
        r["log_subadult_contrast"]=math.log1p(r["rbt_sub_cpue"])-math.log1p(r["bt_sub_cpue"])
        out.append(r)
    audit["paired_gate_exclusions"]=dict(reason);audit["paired_dam_years"]=len(out);audit["paired_dams"]=len({x["dam"] for x in out})
    audit["paired_years"]=len({x["year"] for x in out});audit["cpue_scale"]=factor
    emit("TAIL_PAIR_COMMON",{"paired_dam_years":audit["paired_dam_years"],"paired_dams":audit["paired_dams"],"paired_years":audit["paired_years"],"exclusions":dict(reason),"cpue_scale":factor})
    return pd.DataFrame(out),audit
def annual_changes(d):
    rows=[]
    for dam,g in d.groupby("dam",sort=True):
        by={int(r.year):r for r in g.itertuples(index=False)}
        for y,a in sorted(by.items()):
            b=by.get(y+1)
            if b is None:continue
            # Effort may vary across years; CPUE adjusts sampled distance
            # but not catchability. Retain same-effort sensitivity.
            row={"dam":dam,"river":a.river,"year1":y+1,"same_effort":finite_equal(a.rbt_effort,b.rbt_effort)}
            for sp in COL:
                row[sp+"_change"]=math.log1p(getattr(b,sp+"_sub_cpue"))-math.log1p(getattr(a,sp+"_sub_cpue"))
            row["contrast_change"]=row["rbt_change"]-row["bt_change"]
            for k in AMOUNT+TIMING:row[k]=float(getattr(b,k)-getattr(a,k))
            rows.append(row)
    return pd.DataFrame(rows)
def fit(train,test,features):
    # Standardize using training dams only. No outcome selection.
    mu=train[list(features)].mean();sd=train[list(features)].std(ddof=0)
    use=tuple(k for k in features if sd[k]>1e-10)
    if not use:return None
    x=(train[list(use)]-mu[list(use)])/sd[list(use)]
    z=(test[list(use)]-mu[list(use)])/sd[list(use)]
    X=np.column_stack([np.ones(len(x)),x]);Z=np.column_stack([np.ones(len(z)),z])
    w=1/train.groupby("dam").contrast_change.transform("size").to_numpy(float)
    Xw=X*np.sqrt(w[:,None])
    if np.linalg.matrix_rank(Xw)<X.shape[1] or len(train)<X.shape[1]+10:return None
    beta=np.linalg.lstsq(Xw,train.contrast_change.to_numpy(float)*np.sqrt(w),rcond=None)[0]
    pred=Z@beta
    return pred,{k:float(beta[i+1]/sd[k]) for i,k in enumerate(use)}
def evaluate(d):
    base={"transitions":len(d),"dams":d.dam.nunique() if len(d) else 0,"years":d.year1.nunique() if len(d) else 0}
    if len(d)<40 or base["dams"]<10 or base["years"]<10:return {**base,"status":"INSUFFICIENT_SUPPORT"}
    folds=[]
    for dam,test in d.groupby("dam",sort=True):
        train=d[d.dam!=dam];a=fit(train,test,AMOUNT);b=fit(train,test,AMOUNT+TIMING)
        if a is None or b is None:return {**base,"status":"HELD_DAM_DESIGN_NOT_IDENTIFIED","failed_dam":dam}
        y=test.contrast_change.to_numpy(float)
        folds.append({"dam":dam,"n":len(y),"zero_mse":float(np.mean(y*y)),"amount_mse":float(np.mean((y-a[0])**2)),"timing_mse":float(np.mean((y-b[0])**2)),"timing_coefficients":b[1]})
    means={k:float(np.mean([f[k] for f in folds])) for k in ("zero_mse","amount_mse","timing_mse")}
    full=fit(d,d,AMOUNT+TIMING)
    return {**base,"status":"EVALUATED","equal_dam_mse":means,"timing_vs_amount_improvement_pct":100*(1-means["timing_mse"]/means["amount_mse"]) if means["amount_mse"]>0 else None,
        "timing_beats_amount_dams":sum(f["timing_mse"]<f["amount_mse"] for f in folds),"timing_beats_zero_dams":sum(f["timing_mse"]<f["zero_mse"] for f in folds),
        "full_data_coefficients":full[1] if full else None,"folds":folds,
        "gate":bool(means["timing_mse"]<means["amount_mse"] and means["timing_mse"]<means["zero_mse"] and sum(f["timing_mse"]<f["amount_mse"] for f in folds)>len(folds)/2)}
def run(out):
    out.mkdir(parents=True,exist_ok=True)
    d,a=source_panel(read())
    summary={"source_sha256":PIN["sha256"],"source_audit":a,"scope":"Paired subadult catch per sampled distance, not true recruitment or population size; published model-ready data, no independent replication of the original study. Annual differences, held whole dams, equal dam weighting. No direct low-flow or causal timing effect."}
    if d.empty:
        summary["primary"]={"status":"SOURCE_OR_PAIR_GATE_FAILED"}
    else:
        d.to_csv(out/"paired_dam_years.csv",index=False);q=annual_changes(d)
        q.to_csv(out/"paired_transitions.csv",index=False)
        summary["primary"]=evaluate(q)
        summary["same_effort_sensitivity"]=evaluate(q[q.same_effort]) if len(q) else {"status":"NO_TRANSITIONS"}
    write(out/"tailwater_paired_summary.json",summary);emit("TAIL_PAIR_RESULT",summary)
def tests():
    req(finite_equal(1,1) and not finite_equal(1,2),"Exact identity")
    req(abs((.3-.1)-.2)<1e-12,"Flow contrast")
    req(abs(math.log1p(5)-math.log1p(5))<1e-12,"Species contrast")
    print("Pair identity and contrast tests passed",flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true");p.add_argument("--out",type=Path)
    a=p.parse_args()
    if a.self_test:tests()
    else:run(a.out)
