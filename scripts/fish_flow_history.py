"""Observed daily zone transitions and antecedent discharge: frozen exploratory test.

Use released states only, never reconstruct fish locations or label movements
as immigration or homing. Same-state consecutive days may conceal movements.
"""
import argparse,csv,datetime as dt,hashlib,io,json,math
from collections import Counter,defaultdict
from pathlib import Path
import numpy as np
import requests
from sklearn.compose import ColumnTransformer
from sklearn.preprocessing import StandardScaler,OneHotEncoder
from sklearn.pipeline import make_pipeline
from sklearn.linear_model import LogisticRegression
import pandas as pd

FILES={"fish":(31355758,"2904110c42fc60b388d1eced16cf862c",87369),
       "hydro":(31355818,"09d970d9307b0aa6609d4658286da2d1",3055)}
FORMATS=("%Y-%m-%d","%d/%m/%Y","%m/%d/%Y","%d/%m/%y","%m/%d/%y","%d-%b-%Y","%Y/%m/%d","%d-%m-%Y","%m-%d-%Y")
DAY=dt.timedelta(days=1)
PHASE=math.log(1.05)
CALIPER=math.log(1.10)
def write(p,z):p.write_text(json.dumps(z,indent=2,allow_nan=False)+"\n")
def num(s):
    try:
        v=float(s);return v if math.isfinite(v) else None
    except (ValueError,TypeError):return None
def present(s):return s is not None and str(s).strip().lower() not in ("","na","nan","null","none")
def strict_dates(values,label):
    u=sorted(set(str(v).strip() for v in values));candidates=[];counts={}
    for fmt in FORMATS:
        parsed={}
        for x in u:
            try:parsed[x]=dt.datetime.strptime(x,fmt).date()
            except ValueError:pass
        counts[fmt]=len(parsed)
        if len(parsed)==len(u):
            signature=tuple(parsed[x] for x in u)
            if not any(signature==q[0] for q in candidates):candidates.append((signature,fmt,parsed))
    print("DATE_FORMAT_AUDIT "+json.dumps({"dataset":label,"unique_raw_dates":len(u),"parse_counts":counts,
        "full_distinct_parses":len(candidates)},allow_nan=False),flush=True)
    if len(candidates)!=1:raise ValueError(f"{label}: no unique dataset-wide date parser")
    sig,fmt,m=candidates[0]
    return [m[str(v).strip()] for v in values],fmt

def acquire(kind):
    id,md5,n=FILES[kind]
    r=requests.get(f"https://api.figshare.com/v2/file/download/{id}",timeout=(20,90));r.raise_for_status()
    if hashlib.md5(r.content).hexdigest()!=md5:raise ValueError("Frozen source changed")
    reader=csv.DictReader(io.StringIO(r.content.decode("utf-8-sig")))
    rows=list(reader)
    if len(rows)!=n:raise ValueError("Frozen source rows changed")
    return rows

def regime(d):
    # Broad flood exclusion follows the original post-regulation management
    # analysis. Exclude construction months and retain pre/post separately.
    if not dt.date(2004,1,1)<=d<=dt.date(2019,3,31):return None
    if dt.date(2015,5,1)<=d<dt.date(2015,7,1):return None
    if dt.date(2016,6,1)<=d<dt.date(2017,5,1):return None
    return "pre" if d<dt.date(2015,5,1) else "post"
def year(d):return d.year+int(d.month>=7)
def make_panel(fish,hydro,state_policy="exclude_extra_individual"):
    if set(fish[0])!={"","Date","FishID","CaptureLoc","Location"}:raise ValueError("Unexpected fish schema")
    if set(hydro[0])!={"date","Lock_8_discharge","Mullaroo_discharge","Lock_8_US_Level","Lock_7_US_Level"}:raise ValueError("Unexpected hydrology schema")
    fd,ff=strict_dates([r["Date"] for r in fish],"fish")
    hd,hf=strict_dates([r["date"] for r in hydro],"hydrology")
    if len(set(hd))!=len(hd):raise ValueError("Duplicated gauge dates")
    h={d:{k:num(r[k]) for k in ("Mullaroo_discharge","Lock_8_discharge","Lock_7_US_Level")} for d,r in zip(hd,hydro)}
    if min(fd)<min(hd) or max(fd)>max(hd):raise ValueError("Fish dates outside gauge range")
    states=defaultdict(set);invalid=Counter();individuals=set();codes=set()
    canonical=set("ABCDEFGHIJKL")
    expected=canonical|{"M"}
    observed={str(r["Location"]).strip() for r in fish if present(r["Location"])}
    if observed!=expected:raise ValueError("Public state-code set changed")
    extra_fish={str(r["FishID"]).strip() for r in fish if present(r["FishID"]) and str(r["Location"]).strip()=="M"}
    if len(extra_fish)!=1:raise ValueError("Extra-state individual count changed")
    if state_policy not in ("exclude_extra_individual","all_released_codes","mask_extra_days"):raise ValueError("Unknown state policy")
    for d,r in zip(fd,fish):
        if not present(r["FishID"]):invalid["missing_id_rows"]+=1;continue
        i=str(r["FishID"]).strip()
        if state_policy=="exclude_extra_individual" and i in extra_fish:
            invalid["extra_state_individual_excluded"]+=1;continue
        individuals.add(i)
        z=str(r["Location"]).strip() if present(r["Location"]) else None
        if state_policy=="mask_extra_days" and z=="M":
            invalid["extra_state_day_masked"]+=1;z=None
        states[i,d].add(z)
        if z is not None:codes.add(z)
    if not 1<len(codes)<=13:raise ValueError("Unexpected public state count")
    if state_policy!="all_released_codes" and not codes<=canonical:raise ValueError("Noncanonical code in restricted panel")
    good={k:next(iter(v)) for k,v in states.items() if len(v)==1 and None not in v}
    panel=[];ex=Counter();next_possible=0
    for (i,d),origin in sorted(good.items()):
        follow=good.get((i,d+DAY))
        if follow is None:ex["no_valid_next_day_state"]+=1;continue
        next_possible+=1
        reg=regime(d)
        if reg is None or regime(d+DAY)!=reg or regime(d-7*DAY)!=reg:
            ex["excluded_regime_or_boundary"]+=1;continue
        history=[h.get(d-k*DAY,{}).get("Mullaroo_discharge") for k in range(8)]
        if any(v is None or v<=0 for v in history):
            ex["missing_or_nonpositive_antecedent_flow"]+=1;continue
        flow=history[0];change=math.log(flow/history[-1])
        p="rising" if change>=PHASE else ("falling" if change<=-PHASE else "neutral")
        a=h[d]["Lock_8_discharge"];b=h[d]["Lock_7_US_Level"]
        angle=2*math.pi*(d.timetuple().tm_yday-1)/365.2425
        # Center log flow at a fixed 1000 ML/day for polynomial basis.
        x=math.log(flow/1000)
        panel.append({"fish":i,"date":d.isoformat(),"year":year(d),"month":d.month,"origin":origin,"regime":reg,
            "y":int(origin!=follow),"flow":flow,"lf":x,"lf2":x*x,"lf3":x*x*x,"sin1":math.sin(angle),"cos1":math.cos(angle),
            "sin2":math.sin(2*angle),"cos2":math.cos(2*angle),"change":change,"phase":p,
            "log_lock8":math.log(a/1000) if a is not None and a>0 else None,"lock7":b})
    receipt={"state_policy":state_policy,"fish_rows":len(fish),"gauge_rows":len(hydro),"fish_date_format":ff,"gauge_date_format":hf,
             "fish_date_range":[min(fd).isoformat(),max(fd).isoformat()],
             "individuals":len(individuals),"released_nonmissing_states":len(codes),
             "individual_days":len(states),"single_valid_state_days":len(good),
             "days_only_missing":sum(v=={None} for v in states.values()),
             "days_conflicting_or_missing_and_valid":sum(len(v)>1 for v in states.values()),
             "consecutive_valid_state_pairs_before_flow_filters":next_possible,
             "exclusions":dict(ex),"invalid":dict(invalid),"eligible_rows":len(panel)}
    return panel,receipt

def basic(q):
    return {"rows":len(q),"fish":len({r["fish"] for r in q}),"dates":len({r["date"] for r in q}),
            "water_years":len({r["year"] for r in q}),"changed":sum(r["y"] for r in q),
            "recorded_change_fraction":sum(r["y"] for r in q)/len(q) if q else None}

def matched(panel):
    # Match one rising and one falling day in the same individual, origin,
    # regulation regime, water year and calendar month, with current flow
    # ratio <=1.10. Greedy deterministic matching independent of outcomes.
    groups=defaultdict(lambda:{"rising":[],"falling":[]})
    for r in panel:
        if r["phase"]=="neutral":continue
        groups[(r["fish"],r["origin"],r["regime"],r["year"],r["month"])][r["phase"]].append(r)
    pairs=[]
    for k,g in sorted(groups.items()):
        cand=[]
        for i,a in enumerate(g["rising"]):
            for j,b in enumerate(g["falling"]):
                dist=abs(a["lf"]-b["lf"])
                if dist<=CALIPER+1e-12:
                    cand.append((dist,abs((dt.date.fromisoformat(a["date"])-dt.date.fromisoformat(b["date"])).days),a["date"],b["date"],i,j))
        usedr=set();usedf=set()
        for dist,lag,_,__,i,j in sorted(cand):
            if i in usedr or j in usedf:continue
            usedr.add(i);usedf.add(j);pairs.append((g["rising"][i],g["falling"][j],dist))
    def stats(q):
        if not q:return {"pairs":0,"rising_rate":None,"falling_rate":None,"difference":None}
        n=len(q);a=sum(x["y"] for x,y,d in q);b=sum(y["y"] for x,y,d in q)
        return {"pairs":n,"fish":len({x["fish"] for x,y,d in q}),
                "distinct_dates":len({r["date"] for x,y,d in q for r in (x,y)}),
                "rising_changes":a,"falling_changes":b,
                "rising_rate":a/n,"falling_rate":b/n,"difference":(a-b)/n,
                "rise_only":sum(x["y"]==1 and y["y"]==0 for x,y,d in q),
                "fall_only":sum(x["y"]==0 and y["y"]==1 for x,y,d in q)}
    s=stats(pairs)
    s["by_water_year"]={str(k):stats([p for p in pairs if p[0]["year"]==k]) for k in sorted({p[0]["year"] for p in pairs})}
    s["by_regime"]={k:stats([p for p in pairs if p[0]["regime"]==k]) for k in ("pre","post")}
    s["mean_absolute_log_flow_difference"]=float(np.mean([p[2] for p in pairs])) if pairs else None
    # Fish and day repeated; no independent-pair p-value.
    return s

BASE=("lf","lf2","lf3","sin1","cos1","sin2","cos2")
CAT=("fish","origin","regime")
def hindcast(rows,extra=False):
    q=[r for r in rows if not extra or (r["log_lock8"] is not None and r["lock7"] is not None)]
    info=basic(q)
    years=sorted({r["year"] for r in q})
    if len(years)<4 or info["changed"]<30 or len(q)-info["changed"]<30:
        return {**info,"status":"NOT_EVALUABLE"}
    df=pd.DataFrame(q);y=df.y.to_numpy();w=1/df.groupby("date")["y"].transform("size").to_numpy()
    base=BASE+(("log_lock8","lock7") if extra else ())
    cols={"current":base,"history":base+("change",)}
    # Same full-year partitions, no tuning; same observations in both models.
    results={};folds=[]
    for name,numcols in cols.items():
        pred=np.full(len(df),np.nan)
        for k in years:
            tr=np.flatnonzero(df.year.to_numpy()!=k);te=np.flatnonzero(df.year.to_numpy()==k)
            if len(np.unique(y[tr]))<2:return {**info,"status":"NOT_EVALUABLE_TRAIN_CLASS"}
            transform=ColumnTransformer([("num",StandardScaler(),list(numcols)),
                        ("cat",OneHotEncoder(handle_unknown="ignore"),list(CAT))])
            model=make_pipeline(transform,LogisticRegression(C=1.,max_iter=2000,solver="lbfgs"))
            wt=w[tr]*len(tr)/w[tr].sum()
            model.fit(df.iloc[tr],y[tr],logisticregression__sample_weight=wt)
            pred[te]=model.predict_proba(df.iloc[te])[:,1]
        if not np.isfinite(pred).all():raise ValueError("Incomplete prediction")
        p=np.clip(pred,1e-8,1-1e-8)
        loss=-y*np.log(p)-(1-y)*np.log1p(-p);brier=(y-p)**2
        results[name]={"date_weighted_log_loss":float(np.average(loss,weights=w)),
                      "date_weighted_brier":float(np.average(brier,weights=w)),
                      "year_log_loss":{str(k):float(np.average(loss[df.year==k],weights=w[df.year==k])) for k in years}}
    d={str(k):results["history"]["year_log_loss"][str(k)]-results["current"]["year_log_loss"][str(k)] for k in years}
    return {**info,"status":"EXPLORATORY_LEAVE_WATER_YEAR_OUT","scores":results,
        "history_minus_current_date_weighted_logloss":results["history"]["date_weighted_log_loss"]-results["current"]["date_weighted_log_loss"],
        "history_minus_current_by_year":d,"years_improved":sum(v<0 for v in d.values()),
        "mean_year_delta":float(np.mean(list(d.values())))}

def tests():
    d,f=strict_dates(["13/01/2019","01/02/2019"],"toy")
    assert d==[dt.date(2019,1,13),dt.date(2019,2,1)]
    try:strict_dates(["01/02/2019"],"toy_ambiguous")
    except ValueError:pass
    else:raise AssertionError("Ambiguous date accepted")
    assert regime(dt.date(2016,10,1)) is None and regime(dt.date(2017,5,1))=="post"
    r={"fish":"a","origin":"x","regime":"pre","year":2005,"month":1,"lf":0.1,"date":"2005-01-04","phase":"rising","y":1}
    s={**r,"date":"2005-01-08","phase":"falling","lf":.11,"y":0}
    assert matched([r,s])["difference"]==1
    assert matched([r,{**s,"lf":1.}])["pairs"]==0
    assert hindcast([])["status"]=="NOT_EVALUABLE"
    print("Date, regulator, matching and model gate tests passed",flush=True)

def evaluate_policy(fish,hydro,policy):
    rows,receipt=make_panel(fish,hydro,policy)
    return {"scope":"conditional recorded code transitions; not verified physical routes or dispersal",
            "receipt":receipt,"overall":basic(rows),
            "phase":{k:basic([r for r in rows if r["phase"]==k]) for k in ("rising","falling","neutral")},
            "regime":{k:basic([r for r in rows if r["regime"]==k]) for k in ("pre","post")},
            "same_individual_origin_year_month_flow_matches":matched(rows),
            "models":{"creek_flow_all_eligible":hindcast(rows),"additional_gauges_complete_case":hindcast(rows,True)}}

def run(out):
    fish,hydro=acquire("fish"),acquire("hydro")
    policies=("exclude_extra_individual","mask_extra_days","all_released_codes")
    result={"scope":"A-L restricted code-transition analysis plus explicit handling of undocumented M; not verified physical zone mapping, true movement paths or causal inference",
            "code_policy_primary":"exclude_extra_individual",
            "policies":{}}
    for p in policies:
        result["policies"][p]=evaluate_policy(fish,hydro,p)
        print("FLOW_HISTORY_POLICY "+json.dumps({"policy":p,"result":result["policies"][p]},allow_nan=False),flush=True)
    out.mkdir(parents=True,exist_ok=True);write(out/"flow_history_summary.json",result)
    print("FLOW_HISTORY_SUMMARY "+json.dumps(result,allow_nan=False),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path);p.add_argument("--self-test",action="store_true")
    a=p.parse_args()
    if a.self_test:tests()
    else:run(a.out)
