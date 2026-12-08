"""Climate-stage carryover: join two completed artifacts without rerunning either.
Post-result diagnostic; descriptive path decomposition, not causal mediation.
"""
import argparse,hashlib,json,math
from pathlib import Path
import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from statsmodels.stats.sandwich_covariance import cov_cluster_2groups
from scipy.stats import t as student_t
import appalachian_stage_lag as lag

def req(b,msg):lag.req(b,msg)
def emit(k,v):lag.emit(k,v)
def write(p,v):lag.write(p,v)
def close(a,b,tol=1e-10):return np.allclose(a,b,atol=tol,rtol=0,equal_nan=True)
KEY=["site","month","year0"]
CARRY_KEYS=["site","comid","target_year","month","mode","fold","target"]
def prior_inputs(stage,climate,expected_stage,expected_climate):
    a=json.loads((stage/"stage_lag_summary.json").read_text())
    b=json.loads((climate/"appalachian_climate_stage_summary.json").read_text())
    ea=json.loads(expected_stage.read_text());eb=json.loads(expected_climate.read_text())
    req(ea["run_id"]==47819668435 and a==ea["summary"],"Stage archive mismatch")
    req(eb["run_id"]==47806641307,"Climate run identity")
    slim={**b,"transitions":{k:v for k,v in b["transitions"].items() if k!="triplet_rows"}}
    req(slim==eb["summary"],"Climate archive mismatch")
    q=pd.read_csv(stage/"stage_triplets.csv",dtype={"site":str,"source":str,"state":str,"date0":str,"date1":str,"date2":str})
    c=pd.read_csv(climate/"climate_linked_pairs.csv",dtype={"site":str,"source":str,"state":str,"division":str,"date0":str,"date1":str})
    p=pd.read_csv(stage/"held_predictions.csv",dtype={"site":str,"mode":str,"fold":str,"target":str})
    req(len(q)==697 and q.site.nunique()==151 and q.comid.nunique()==97 and not q.duplicated(KEY).any(),"Stage triplet frame")
    req(len(c)==1114 and c.site.nunique()==201 and c.comid.nunique()==132 and c.drying.notna().sum()==1112 and not c.duplicated(KEY).any(),"Climate pair frame")
    req(c.loc[c.division.notna(),"division"].str.fullmatch(r"\d{4}").all(),"Division code")
    req(len(p)==2*(697+443) and not p.duplicated(CARRY_KEYS).any(),"Frozen held predictions")
    for k in ("YOY","Adult"):
        for j in range(3):
            v=q[f"{k}_count{j}"];req((v>=0).all() and (v%1==0).all() and close(np.log1p(100*v/q.length),q[f"{k}_log{j}"]),"Frozen log count mismatch")
        req(close(q[k+"_log1"]-q[k+"_log0"],q[k+"_innovation"]) and close(q[k+"_log2"]-q[k+"_log1"],q[k+"_target_change"]),"Frozen stage outcome")
    # Verify held row identities and all archived errors without refitting.
    for target,k in (("Adult","primary"),("YOY","reverse_stage_companion")):
        for mode in ("held_reach","future_year"):
            z=p[(p.target==target)&(p["mode"]==mode)]
            z=z.merge(q[["site","comid","target_year","month",target+"_target_change"]],on=["site","comid","target_year","month"],how="left",validate="one_to_one")
            req(z[target+"_target_change"].notna().all() and close(z.observed_change,z[target+"_target_change"]),"Held observation identity")
            req(close(z.zero_sq,z.observed_change**2) and close(z.baseline_sq,(z.observed_change-z.baseline_pred)**2) and close(z.innovation_sq,(z.observed_change-z.innovation_pred)**2),"Stored squared errors")
            ms=lag.losses(z);old=a[k]["modes"][mode]
            req(ms["rows"]==old["rows"] and ms["reaches"]==old["reaches"] and all(abs(ms["mse"][x]-old["mse"][x])<1e-10 for x in ms["mse"]),"Frozen held errors mismatch")
    hashes={str(f.name):hashlib.sha256(f.read_bytes()).hexdigest() for f in (stage/"stage_triplets.csv",stage/"stage_lag_summary.json",stage/"held_predictions.csv",climate/"climate_linked_pairs.csv",climate/"appalachian_climate_stage_summary.json")}
    emit("PATH_PRIOR",{"hashes":hashes,"triplets":len(q),"climate_pairs":len(c),"held_prediction_rows":len(p)})
    return q,c,p,hashes

def join(q,c):
    by={tuple(getattr(x,k) for k in KEY):x for x in c.itertuples(index=False)}
    rows=[];missing=[]
    for x in q.itertuples(index=False):
        a=by.get((x.site,x.month,x.year0));b=by.get((x.site,x.month,x.year0+1))
        req(a is not None and b is not None,"Missing original pair")
        req(a.date0==x.date0 and a.date1==b.date0==x.date1 and b.date1==x.date2,"Three-survey date identity")
        for v in (a,b):req(v.comid==x.comid and v.source==x.source and v.state==x.state and v.length==x.length and v.passes==x.passes,"Effort or site mismatch")
        for k in ("YOY","Adult"):
            req(getattr(a,k+"_count0")==getattr(x,k+"_count0") and getattr(a,k+"_count1")==getattr(b,k+"_count0")==getattr(x,k+"_count1") and getattr(b,k+"_count1")==getattr(x,k+"_count2"),"Fish count cross-artifact mismatch")
        if not (pd.notna(a.division) and pd.notna(b.division) and np.isfinite([a.pdsi0,a.pdsi1,b.pdsi0,b.pdsi1]).all()):
            missing.append({"site":x.site,"year0":x.year0,"month":x.month});continue
        req(a.division==b.division and abs(a.pdsi1-b.pdsi0)<1e-12,"Middle climate mismatch")
        req(abs(a.drying-(a.pdsi0-a.pdsi1))<1e-10 and abs(b.drying-(b.pdsi0-b.pdsi1))<1e-10,"Drying identity")
        rows.append({**x._asdict(),"division":a.division,"middle_year":int(x.year0+1),"pdsi0":float(a.pdsi0),"pdsi1":float(a.pdsi1),"pdsi2":float(b.pdsi1),"drying01":float(a.drying),"drying12":float(b.drying)})
    d=pd.DataFrame(rows)
    req(len(d)>=.8*len(q) and d.comid.nunique()>=30 and d.division.nunique()>=6,"Climate-linked triplet support")
    support={"input_triplets":len(q),"complete_triplets":len(d),"sites":int(d.site.nunique()),"reaches":int(d.comid.nunique()),"divisions":int(d.division.nunique()),"middle_years":sorted(map(int,d.middle_year.unique())),"excluded_missing_climate":missing}
    emit("PATH_JOIN",support);return d,support

def cells(d):
    # All path equations use identical climate cell means and weights.
    # No replication of shared climate exposure across fish surveys.
    fields=["pdsi0","drying01","drying12","YOY_innovation","Adult_target_change","YOY_log0","Adult_log0","Adult_log1"]
    for k in ("pdsi0","drying01","drying12"):
        req(d.groupby(["division","middle_year","month"])[k].nunique().max()==1,"Shared climate cell inconsistency")
    a=d.groupby(["division","middle_year","month"],as_index=False)[fields].mean()
    a["w"]=1/a.groupby(["division","middle_year"]).drying01.transform("size")
    return a

def path_fit(a,retrospective=False):
    # Common control set for exact descriptive OLS coefficient-product
    # identity. Adult at the middle observation and later climate are
    # potentially post-exposure; included only in retrospective companion.
    common="pdsi0 + YOY_log0 + Adult_log0 + C(division) + C(middle_year) + C(month)"
    if retrospective:common+=" + Adult_log1 + drying12"
    formulas={"a":"YOY_innovation ~ drying01 + "+common,
              "total":"Adult_target_change ~ drying01 + "+common,
              "adjusted":"Adult_target_change ~ drying01 + YOY_innovation + "+common}
    fit={}
    for k,f in formulas.items():
        m=smf.wls(f,data=a,weights=a.w)
        rank=np.linalg.matrix_rank(m.exog)
        if rank<m.exog.shape[1] or len(a)-rank<10:return None
        fit[k]=m.fit()
    A=float(fit["a"].params["drying01"]);B=float(fit["adjusted"].params["YOY_innovation"])
    total=float(fit["total"].params["drying01"]);direct=float(fit["adjusted"].params["drying01"])
    req(abs((total-direct)-A*B)<1e-8,"OLS descriptive path identity")
    return fit,{"a":A,"b":B,"total":total,"conditional_climate":direct,"product":A*B,"difference":total-direct}

def interval(m,key,a):
    nd=a.division.nunique();ny=a.middle_year.nunique()
    if min(nd,ny)<10:return None
    try:
        cov,_,_=cov_cluster_2groups(m,pd.factorize(a.division)[0],pd.factorize(a.middle_year)[0])
        i=m.model.exog_names.index(key);v=float(cov[i,i])
        if v<=0 or not math.isfinite(v):return None
        b=float(m.params[key]);h=float(student_t.ppf(.975,min(nd,ny)-1))*math.sqrt(v)
        return [b-h,b+h]
    except (ValueError,ZeroDivisionError,np.linalg.LinAlgError):return None

def path(d,retrospective):
    a=cells(d)
    r={"cells":len(a),"division_years":len(a[["division","middle_year"]].drop_duplicates()),"divisions":int(a.division.nunique()),"years":int(a.middle_year.nunique()),"retrospective_controls":retrospective}
    if len(a)<60 or r["divisions"]<6 or r["years"]<10 or r["division_years"]<30:return {**r,"status":"INSUFFICIENT_SUPPORT"}
    z=path_fit(a,retrospective)
    if z is None:return {**r,"status":"NOT_IDENTIFIED"}
    f,b=z
    ci={k:interval(f[m],v,a) for k,m,v in (("a","a","drying01"),("b","adjusted","YOY_innovation"),("total","total","drying01"),("conditional_climate","adjusted","drying01"))}
    loo={}
    for k in ("division","middle_year"):
        vals=[]
        for v in sorted(a[k].unique()):
            q=a[a[k]!=v].copy();q["w"]=1/q.groupby(["division","middle_year"]).drying01.transform("size")
            z=path_fit(q,retrospective)
            if z is not None:vals.append({"excluded":v,**z[1]})
        loo[k]={"expected":int(a[k].nunique()),"evaluated":len(vals),"ranges":{v:[min(z[v] for z in vals),max(z[v] for z in vals)] if vals else None for v in b},"records":vals}
    # Joint evidence criterion, not a causal mediation significance test.
    # Direction was specified from earlier observed positive directions,
    # so this is post-result and not independent confirmation.
    gate=all(ci[k] is not None and ci[k][0]>0 for k in ("a","b")) and all(x["expected"]==x["evaluated"] and all(x["ranges"][v][0]>0 for v in ("a","b","product")) for x in loo.values())
    return {**r,"status":"DESCRIPTIVE_ESTIMATE","coefficients":b,"exploratory_two_way_ci95":ci,"leave_one_group_out":loo,"joint_positive_path_support":bool(gate)}

def climate_fit(tr,te,extended):
    # Same fixed ridge, weighting, and prior biological features as
    # the completed prediction. Add only known-by-middle PDSI fields.
    X,Z,names,scales=lag.design(tr,te,"Adult","YOY",extended)
    for k in ("pdsi0","drying01"):
        v=tr[k].to_numpy(float);u=te[k].to_numpy(float)
        mu=float(v.mean());sd=float(v.std())
        if sd<=1e-12:continue
        X=np.column_stack([X,(v-mu)/sd]);Z=np.column_stack([Z,(u-mu)/sd]);names.append(k);scales[k]=sd
    req("drying12" not in names and "pdsi2" not in names,"Future climate leakage")
    w=1/tr.groupby("comid").Adult_target_change.transform("size").to_numpy(float)
    y=tr.Adult_target_change.to_numpy(float)
    beta=np.linalg.solve(X.T@(X*w[:,None])+np.diag([0.]+[lag.ALPHA]*(X.shape[1]-1)),X.T@(w*y))
    v=Z@beta;req(np.isfinite(v).all(),"Climate prediction")
    return v,{k:float(beta[names.index(k)+1]/scales[k]) for k in ("YOY_innovation","pdsi0","drying01") if k in names}

def scores(z):
    fields=["zero_sq","baseline_sq","innovation_sq","climate_sq","both_sq"]
    a=z.groupby("comid")[fields].mean()
    m={k[:-3]:float(a[k].mean()) for k in fields}
    return {"rows":len(z),"reaches":len(a),"mse":m,"added_yoy_given_climate_pct":100*(1-m["both"]/m["climate"]),"added_climate_given_yoy_pct":100*(1-m["both"]/m["innovation"]),
        "added_yoy_without_climate_pct":100*(1-m["innovation"]/m["baseline"]),"both_vs_zero_pct":100*(1-m["both"]/m["zero"]),
        "yoy_given_climate_better_reaches":int((a.both_sq<a.climate_sq).sum()),"climate_given_yoy_better_reaches":int((a.both_sq<a.innovation_sq).sum())}

def forecast(full,d,p):
    # Preserve full-cohort original fold memberships, including
    # original chronological year blocks. Filter only after splitting.
    plan=lag.split_plan(full)
    key=["site","month","year0"]
    use=d.set_index(key,drop=False)
    old=p[p.target=="Adult"].copy()
    allp=[];res={}
    for mode,folds in plan.items():
        reports=[];parts=[]
        for label,tr0,te0 in folds:
            tr=tr0[key].merge(d,on=key,how="inner",validate="one_to_one")
            te=te0[key].merge(d,on=key,how="inner",validate="one_to_one")
            r={"fold":label,"train_rows":len(tr),"train_reaches":int(tr.comid.nunique()),"test_rows":len(te),"test_reaches":int(te.comid.nunique())}
            if len(tr)<80 or tr.comid.nunique()<20 or len(te)<10 or te.comid.nunique()<5:
                reports.append({**r,"status":"INSUFFICIENT_FOLD_SUPPORT"});continue
            if mode=="held_reach":req(not set(tr.comid)&set(te.comid),"Reach overlap")
            else:req(tr.target_year.max()<te.year0.min(),"Forward overlap")
            keys=["site","comid","target_year","month"]
            z=te.merge(old[(old["mode"]==mode)&(old.fold==label)][keys+["observed_change","zero_sq","baseline_sq","innovation_sq"]],on=keys,how="left",validate="one_to_one")
            req(z.observed_change.notna().all() and close(z.observed_change,z.Adult_target_change),"Frozen held row mismatch")
            a,_=climate_fit(tr,z,False);b,coef=climate_fit(tr,z,True)
            z["climate_pred"]=a;z["both_pred"]=b;z["climate_sq"]=(z.observed_change-a)**2;z["both_sq"]=(z.observed_change-b)**2
            z["mode"]=mode;z["fold"]=label
            parts.append(z);allp.append(z)
            reports.append({**r,**scores(z),"status":"EVALUATED","coefficients":coef})
        if not parts:
            res[mode]={"status":"NO_FOLDS","folds":reports,"yoy_given_climate_gate":False};continue
        a=pd.concat(parts,ignore_index=True)
        req(not a.duplicated(["site","target_year","month"]).any(),"Duplicate held prediction")
        v=scores(a);valid=[r for r in reports if r["status"]=="EVALUATED"]
        wins=sum(r["mse"]["both"]<r["mse"]["climate"] for r in valid)
        gate=len(valid)==len(folds) and v["mse"]["both"]<min(v["mse"]["climate"],v["mse"]["zero"]) and v["yoy_given_climate_better_reaches"]>v["reaches"]/2 and wins>len(valid)/2
        res[mode]={**v,"status":"EVALUATED" if len(valid)==len(folds) else "PARTIAL_FOLDS","yoy_given_climate_better_folds":wins,"yoy_given_climate_gate":bool(gate),"folds":reports}
    return res,pd.concat(allp,ignore_index=True) if allp else pd.DataFrame()

def run(stage,climate,expected_stage,expected_climate,out):
    out.mkdir(parents=True,exist_ok=True)
    q,c,p,hashes=prior_inputs(stage,climate,expected_stage,expected_climate)
    d,s=join(q,c);d.to_csv(out/"climate_stage_triplets.csv",index=False)
    res={"source_hashes":hashes,"support":s,"path_baseline_controls":path(d,False),"path_retrospective_controls":path(d,True),
         "scope":"Post-result climate-linked decomposition on existing stage and PDSI artifacts. Aggregated shared-exposure cells. Coefficient product is an algebraic association, not causal mediation. Climate PDSI is regional, not stream flow. Forecast uses antecedent climate only and old holdouts, not independent data."}
    v,pr=forecast(q,d,p);res["forecast"]=v
    if len(pr):pr.to_csv(out/"climate_conditioned_predictions.csv",index=False)
    write(out/"climate_stage_path_summary.json",res);emit("PATH_RESULT",res)
def tests():
    # OLS product identity on same controls/weights in a synthetic design.
    r=np.random.default_rng(410)
    a=pd.DataFrame({"division":np.repeat(["a","b","c"],60),"middle_year":np.tile(np.repeat(np.arange(2000,2010),6),3),"month":np.tile([5,6,7,8,9,10],30)})
    for k in ("pdsi0","drying01","drying12","YOY_log0","Adult_log0","Adult_log1"):a[k]=r.normal(size=len(a))
    a["YOY_innovation"]=.5*a.drying01+r.normal(size=len(a));a["Adult_target_change"]=.3*a.YOY_innovation+r.normal(size=len(a));a["w"]=1.
    z=path_fit(a);req(z is not None and abs(z[1]["product"]-z[1]["difference"])<1e-8,"Path identity test")
    print("Descriptive path identity passed",flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true")
    for k in ("stage","climate","expected-stage","expected-climate","out"):p.add_argument("--"+k,type=Path)
    a=p.parse_args()
    if a.self_test:tests()
    else:run(a.stage,a.climate,a.expected_stage,a.expected_climate,a.out)
