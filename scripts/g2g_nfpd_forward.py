"""G2G mean forcing temporal transfer, no fit until seasonal gauge gates pass."""
import argparse,json,hashlib
from pathlib import Path
import numpy as np,pandas as pd
from sklearn.compose import ColumnTransformer
from sklearn.preprocessing import StandardScaler,OneHotEncoder
from sklearn.linear_model import Ridge
from nfpd_size_carryover import digest,chunks,weights,fitted,triplets
from nfpd_stage_support import KEY,SKEY,load
from nfpd_age_proxy import SPECIES,fold
NUM=["target0","target1","other0","length0","length1","year","month","NO_OF_RUNS"]
CAT=["SURVEY_METHOD","SURVEY_STRATEGY"]
HYD=["low_prior","low_current"]
def get_exposure(q):
    m=np.load("model/daily.npz");dates=pd.DatetimeIndex(pd.to_datetime(m["dates"]));a=m["flow"]
    cells=pd.read_csv("model/cells.csv");assert len(cells)==a.shape[1] and cells.cell_id.tolist()==list(range(len(cells)))
    grid=pd.read_csv("grid/fish_grid.csv")
    keys=["LATIN_NAME","SITE_ID","SURVEY_ID","year","month"]
    grid=grid[keys+["cell_e","cell_n","area_km2","noncoastal_area1_through2021"]]
    q=q.merge(grid,on=keys,validate="one_to_one").merge(cells[["cell_e","cell_n","cell_id"]],on=["cell_e","cell_n"],how="left",validate="many_to_one")
    q=q[q.noncoastal_area1_through2021&q.cell_id.notna()].copy()
    q.cell_id=q.cell_id.astype(int)
    # Frozen reference years, excluding all held-time model days.
    good=np.zeros((12,a.shape[1]),dtype=bool);cut=np.full((12,a.shape[1]),np.nan)
    for mo in range(1,13):
        v=a[(dates.month==mo)&(dates.year<=2014),:];good[mo-1]=np.isfinite(v).mean(axis=0)>=.9
        with np.errstate(invalid="ignore"):cut[mo-1]=np.nanquantile(v,.1,axis=0)
    cache={}
    for k,y,mo in q[["cell_id","year","month"]].drop_duplicates().itertuples(index=False,name=None):
        first=pd.Timestamp(year=int(y)-1,month=int(mo),day=1)+pd.offsets.MonthBegin(1)
        last=pd.Timestamp(year=int(y),month=int(mo),day=1)-pd.Timedelta(days=1)
        expected=(last-first).days+1;ix=np.flatnonzero((dates>=first)&(dates<=last))
        val=a[ix,k];months=dates[ix].month.to_numpy()-1;ok=np.isfinite(val)
        cache[(k,y,mo)]=float(np.mean(val[ok]<=cut[months[ok],k])) if len(ix)==expected and ok.mean()>=.95 and good[months,k].all() else np.nan
    q["low_current"]=[cache[(k,y,m)] for k,y,m in q[["cell_id","year","month"]].itertuples(index=False,name=None)]
    return q
def analysis_frame(q,target,other):
    q=q.sort_values(["SITE_ID","year"]).copy();g=q.groupby("SITE_ID",sort=False)
    q["low_prior"]=g.low_current.shift(1)
    q["same_cell"]=q.cell_id.eq(g.cell_id.shift(1))&q.cell_id.eq(g.cell_id.shift(2))
    q=triplets(q,target,other)
    q=q[q.same_cell&q.low_prior.notna()&q.low_current.notna()].copy()
    q["interaction"]=q.innovation*q.low_current
    return q
def cv(d):
    group=d.SITE_ID.map(lambda x:int.from_bytes(hashlib.sha256(("nfpd-size-cv:"+str(int(x))).encode()).digest()[:8],"big")%5)
    models={"hydro":NUM+HYD,"main":NUM+HYD+["innovation"],"interaction":NUM+HYD+["innovation","interaction"]}
    parts=[];splits=[]
    for k in range(5):
        tr=d[group.ne(k)];te=d[group.eq(k)]
        if len(tr)<30 or tr.SITE_ID.nunique()<5 or not len(te):continue
        z=te[["SITE_ID","year","y"]].copy();z["zero"]=z.y**2
        for name,cols in models.items():z[name]=(z.y-fitted(tr,te,cols,CAT))**2
        e=z.groupby("SITE_ID")[["zero"]+list(models)].mean().mean()
        splits.append({"fold":k,"n":len(z),"gain":float(e.main-e.interaction)})
        parts.append(z)
    if not parts:return {"status":"NO_EVALUABLE_SPLITS"}
    z=pd.concat(parts);e=z.groupby("SITE_ID")[["zero"]+list(models)].mean().mean()
    win=sum(s["gain"]>0 for s in splits)
    return {"n":len(z),"splits":splits,"wins":win,"mse":{k:float(v) for k,v in e.items()},"interaction_gain_pct":float(100*(1-e.interaction/e.main)) if e.main>0 else None,"status":"PASS" if len(z)>=20 and len(splits)==5 and win>=3 and e.interaction<min(e.main,e.hydro,e.zero) else "FAIL_OR_INSUFFICIENT"}
def estimate(d,seed=20261228):
    # Conditional standardized numeric interaction coefficient; unweighted
    # numeric standardization (as in original pipeline), site-equal ridge fit.
    cols=NUM+HYD+["innovation","interaction"];X=d[cols].to_numpy(float)
    cat=pd.get_dummies(d[CAT].astype(str),dtype=float).to_numpy()
    y=d.y.to_numpy(float);sites=d.SITE_ID.to_numpy()
    ix=[np.flatnonzero(sites==s) for s in np.unique(sites)]
    def coefficient(ids,w):
        x=X[ids];sd=x.std(axis=0);sd[sd==0]=1
        a=np.column_stack([np.ones(len(ids)),(x-x.mean(axis=0))/sd,cat[ids]])
        w=w/w.mean();r=np.eye(a.shape[1]);r[0,0]=0
        beta=np.linalg.solve((a.T*w)@a+r,(a.T*w)@y[ids])
        return float(beta[len(cols)])
    point=coefficient(np.arange(len(d)),weights(d))
    rng=np.random.default_rng(seed);bs=[]
    for _ in range(500):
        blocks=[ix[i] for i in rng.integers(0,len(ix),len(ix))]
        ids=np.concatenate(blocks);w=np.concatenate([np.full(len(b),1/len(b)) for b in blocks])
        bs.append(coefficient(ids,w))
    return {"coef_standardized_interaction":point,"cluster_bootstrap_95pct":[float(v) for v in np.quantile(bs,[.025,.975])],"bootstrap_n":len(bs)}
def forward(d):
    tr=d[d.year.le(2014)].copy();te=d[d.year.ge(2016)].copy()
    res={"train_n":len(tr),"train_sites":int(tr.SITE_ID.nunique()),"train_years":int(tr.year.nunique()),"test_n":len(te),"test_sites":int(te.SITE_ID.nunique()),"test_years":int(te.year.nunique())}
    if len(tr)<30 or tr.SITE_ID.nunique()<5 or len(te)<20 or te.SITE_ID.nunique()<6 or te.year.nunique()<3:
        return dict(res,status="INSUFFICIENT_SUPPORT")
    models={"hydro":NUM+HYD,"main":NUM+HYD+["innovation"],"interaction":NUM+HYD+["innovation","interaction"]}
    z=te[["SITE_ID","year","y"]].copy();z["zero"]=z.y**2
    for name,cols in models.items():z[name]=(z.y-fitted(tr,te,cols,CAT))**2
    split=[]
    for year,q in z.groupby("year"):
        e=q.groupby("SITE_ID")[["zero"]+list(models)].mean().mean()
        split.append({"year":int(year),"n":len(q),"gain":float(e.main-e.interaction)})
    e=z.groupby("SITE_ID")[["zero"]+list(models)].mean().mean()
    wins=sum(x["gain"]>0 for x in split)
    return dict(res,years=split,wins=wins,mse={k:float(v) for k,v in e.items()},interaction_gain_pct=float(100*(1-e.interaction/e.main)) if e.main>0 else None,status="PASS" if wins>len(split)/2 and e.interaction<min(e.main,e.hydro,e.zero) else "FAIL")

def main(root,receipt,frame,out):
    out.mkdir(parents=True,exist_ok=True)
    gate=json.loads(Path("validation/summary.json").read_text())
    if gate["variant"]!="mean" or any(gate["periods"][k]["gate"]!="PASS" for k in ["reference","held_time"]):
        result={"status":"BLOCKED_GAUGE_VALIDATION","gauge_gate":gate["periods"],"fish_outcome_opened":False}
        (out/"summary.json").write_text(json.dumps(result,indent=2)+"\n");print("G2G_FISH "+json.dumps(result),flush=True);return
    for job in json.loads(receipt.read_text())["jobs"]:
        kind=job["receipt"]["kind"]
        if kind not in ["counts","types","individual","banded"]:continue
        for f in job["receipt"]["files"]:
            p=root/kind/f["file"];assert p.stat().st_size==f["bytes"] and digest(p)==f["sha256_observed"]
    q=pd.read_csv(frame);support=pd.read_csv(frame.parent/"size_support.csv")
    assert len(q)==92242 and q.groupby("LATIN_NAME").size().sort_index().equals(support.set_index("species").surveys.sort_index().rename(None))
    q=q[q.LATIN_NAME.isin(SPECIES)].copy();q["fold"]=q.SITE_ID.map(fold)
    c=load(root,"counts",SKEY+["SITE_ID","LATIN_NAME","RUN1"])
    c["LATIN_NAME"]=c.LATIN_NAME.astype("string").str.strip()
    c=c.dropna(subset=SKEY+["SITE_ID"]);c=c[~c.duplicated(SKEY,keep=False)]
    match=["SURVEY_ID","SITE_ID","LATIN_NAME"];c=c[~c.duplicated(match,keep=False)]
    t=load(root,"types",KEY+["RUN_NUMBER"])
    t=t[t.RUN_NUMBER.eq(1)].dropna(subset=KEY);t=t[~t.duplicated(KEY,keep=False)&~t.duplicated(SKEY,keep=False)]
    m=q.merge(c,on=match,validate="one_to_one").merge(t[KEY],on=SKEY,validate="one_to_one")
    assert len(m)==68550
    thresholds=json.loads(Path("size/thresholds.json").read_text())
    good=pd.DataFrame([{"LATIN_NAME":r["species"],"month":r["month"],"cut":r["cut_mm"]} for r in thresholds if r["status"]=="QUALIFIED"])
    assert len(good)==109
    o=m[m.fold.ge(6)].merge(good,on=["LATIN_NAME","month"],validate="many_to_one");o["row"]=np.arange(len(o))
    ids=o[KEY+["row","cut"]];counts=[]
    for kind,cols in [("individual",["FISH_LENGTH"]),("banded",["BAND_LENGTH_START","BAND_LENGTH_END","BAND_FISH_COUNT"])]:
        for x in chunks(root,kind,cols):
            x=x.merge(ids,on=KEY,validate="many_to_one")
            if kind=="individual":
                low=high=pd.to_numeric(x.FISH_LENGTH);n=np.ones(len(x))
            else:
                low=pd.to_numeric(x.BAND_LENGTH_START);high=pd.to_numeric(x.BAND_LENGTH_END);n=pd.to_numeric(x.BAND_FISH_COUNT)
            x["small"]=np.where(high<x.cut,n,0);x["large"]=np.where(low>=x.cut,n,0);x["ambiguous"]=n-x.small-x.large
            counts.append(x.groupby("row")[["small","large","ambiguous"]].sum())
    v=pd.concat(counts).groupby(level=0).sum()
    o=o.merge(v,left_on="row",right_index=True,how="left",validate="one_to_one")
    for k in ["small","large","ambiguous"]:o[k]=o[k].fillna(0)
    assert (o.small+o.large+o.ambiguous==o.RUN1).all(),"first pass closure"
    n=len(o);o=o[o.ambiguous.eq(0)].copy()
    assert n==26514 and len(o)==26510
    o=get_exposure(o)
    results=[]
    for minimum in [1,10,50,100]:
        for sp in SPECIES:
            z=o[o.LATIN_NAME.eq(sp)&o.area_km2.ge(minimum)]
            row={"species":sp,"area_min":minimum}
            for label,target,other in [("small_to_large","large","small"),("large_to_small","small","large")]:
                d=analysis_frame(z,target,other);info={"triplets":len(d),"sites":int(d.SITE_ID.nunique()),"years":int(d.year.nunique())}
                tr=d[d.year.le(2014)]
                info["forward"]=forward(d)
                if len(tr)>=40 and tr.SITE_ID.nunique()>=6 and tr.year.nunique()>=10:
                    info.update(estimate(tr),site_cv=cv(tr),status="EVALUATED_REFERENCE")
                else:info["status"]="INSUFFICIENT_REFERENCE_SUPPORT"
                row[label]=info
            results.append(row)
    result={"status":"COMPLETE","gauge_gate":gate["periods"],"fish_outcome_opened":True,"matched_visits":len(o),"results":results,"scope":"Mean-anthropogenic model; frozen 2001-14 hydro thresholds and <=2014 fit, >=2016 evaluation; known prior fish-size analyses, not genuinely untouched outcome history; association only; no age or local discharge identity."}
    (out/"summary.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n");print("G2G_FISH "+json.dumps(result,allow_nan=False),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ["root","receipt","frame","out"]:p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args();main(a.root,a.receipt,a.frame,a.out)
