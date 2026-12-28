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

def pooled_score(z,cols):
    return z.groupby(["LATIN_NAME","SITE_ID"])[cols].mean().groupby("LATIN_NAME").mean().mean()
def balanced_weights(tr):
    n=tr.groupby(["LATIN_NAME","SITE_ID"]).SITE_ID.transform("size")
    s=tr.groupby("LATIN_NAME").SITE_ID.transform("nunique")
    w=1/(n*s)
    return w/w.mean()
def audit_errors(z,keys,e):
    # Frozen predictions, no refit or new hyperparameters. Resample site
    # clusters jointly across species; each sampled site retains its records.
    contrasts={"carryover_vs_hydro":("hydro","main"),"carryover_vs_zero":("zero","main"),"common_vs_main":("main","common"),"heterogeneous_vs_main":("main","heterogeneous")}
    def gains(x):
        return {k:float(100*(1-x[model]/x[base])) for k,(base,model) in contrasts.items()}
    agg=z.groupby(["LATIN_NAME","SITE_ID"])[keys].mean().reset_index()
    species=sorted(agg.LATIN_NAME.unique());sites=sorted(agg.SITE_ID.unique())
    si={k:i for i,k in enumerate(species)};st={k:i for i,k in enumerate(sites)}
    a=np.zeros((len(species),len(sites),len(keys)));present=np.zeros(a.shape[:2])
    for row in agg.itertuples(index=False):
        i,j=si[row.LATIN_NAME],st[row.SITE_ID];a[i,j,:]=[getattr(row,k) for k in keys];present[i,j]=1
    rng=np.random.default_rng(20261228);draw=rng.multinomial(len(sites),np.full(len(sites),1/len(sites)),size=4000)
    ns=draw@present.T;ok=(ns>0).all(axis=1);draw=draw[ok];ns=ns[ok]
    boot=(np.einsum("bs,isk->bik",draw,a)/ns[:,:,None]).mean(axis=1)
    point=gains(e);ci={}
    for k,(base,model) in contrasts.items():
        x=100*(1-boot[:,keys.index(model)]/boot[:,keys.index(base)])
        ci[k]={"point_pct":point[k],"percentile_95":[float(i) for i in np.quantile(x,[.025,.975])],"positive_fraction":float((x>0).mean())}
    def omit(col):
        return [{"omitted":str(k),"gains_pct":gains(pooled_score(z[z[col].ne(k)],keys))} for k in sorted(z[col].unique())]
    by_year=[{"year":int(k),"n":len(q),"gains_pct":gains(pooled_score(q,keys))} for k,q in z.groupby("year")]
    by_species=[{"species":k,"n":len(q),"gains_pct":gains(pooled_score(q,keys))} for k,q in z.groupby("LATIN_NAME")]
    return {"site_cluster_bootstrap":ci,"replicates":len(boot),"requested":len(ok),"sites":len(sites),"leave_one_site":omit("SITE_ID"),"leave_one_year":omit("year"),"leave_one_species":omit("LATIN_NAME"),"by_year":by_year,"by_species":by_species,"scope":"Post-result conditional diagnostic, held predictions fixed; no training uncertainty, no multiple-test correction, no claim of causality."}

def pooled(d,eligible):
    tr=d[d.year.le(2014)&d.fold.ge(6)].copy();te=d[d.year.ge(2016)].copy()
    tr=tr[tr.LATIN_NAME.isin(eligible)].copy();te=te[te.LATIN_NAME.isin(eligible)].copy()
    info={"eligible_species":eligible,"train_n":len(tr),"test_n":len(te),"train_sites":int(tr.SITE_ID.nunique()),"test_sites":int(te.SITE_ID.nunique()),"test_years":int(te.year.nunique()),"test_species":int(te.LATIN_NAME.nunique()),"support":{sp:{"train":int(tr.LATIN_NAME.eq(sp).sum()),"test":int(te.LATIN_NAME.eq(sp).sum())} for sp in eligible}}
    if len(eligible)<4 or len(te)<60 or te.SITE_ID.nunique()<20 or te.year.nunique()<3 or te.LATIN_NAME.nunique()<4:
        return dict(info,status="INSUFFICIENT_SUPPORT")
    # Common slopes and species deviations: main models include heterogeneity
    # in hydro and innovation before interaction terms are considered.
    hydro=list(NUM)+HYD
    main=hydro+["innovation"]
    cols={}
    for v in HYD+["innovation","interaction"]:
        cols[v]=[]
        for i,sp in enumerate(eligible):
            k=f"{v}_species_{i}"
            tr[k]=tr[v]*tr.LATIN_NAME.eq(sp)
            te[k]=te[v]*te.LATIN_NAME.eq(sp)
            cols[v].append(k)
    hydro=hydro+sum([cols[v] for v in HYD],[])
    main=hydro+["innovation"]+cols["innovation"]
    models={"hydro":hydro,"main":main,"common":main+["interaction"],"heterogeneous":main+["interaction"]+cols["interaction"]}
    cats=CAT+["LATIN_NAME"]
    z=te[["LATIN_NAME","SITE_ID","year","y"]].copy();z["zero"]=z.y**2
    for name,nums in models.items():
        pre=ColumnTransformer([("num",StandardScaler(),nums),("cat",OneHotEncoder(handle_unknown="ignore",sparse_output=False),cats)])
        a=pre.fit_transform(tr);b=pre.transform(te)
        z[name]=(te.y-Ridge(alpha=1.).fit(a,tr.y,sample_weight=balanced_weights(tr)).predict(b))**2
    keys=["zero"]+list(models)
    e=pooled_score(z,keys)
    by_year=[];by_species=[]
    for k,q in z.groupby("year"):
        x=pooled_score(q,keys);by_year.append({"year":int(k),"n":len(q),"gain":float(x.main-x.heterogeneous)})
    for k,q in z.groupby("LATIN_NAME"):
        x=pooled_score(q,keys);by_species.append({"species":k,"n":len(q),"gain":float(x.main-x.heterogeneous),"mse":{i:float(v) for i,v in x.items()}})
    win_year=sum(x["gain"]>0 for x in by_year);win_species=sum(x["gain"]>0 for x in by_species)
    passed=e.heterogeneous<min(e.main,e.hydro,e.zero,e.common) and win_year>len(by_year)/2 and win_species>len(by_species)/2
    return dict(info,status="PASS" if passed else "FAIL",mse={k:float(v) for k,v in e.items()},heterogeneous_gain_pct=float(100*(1-e.heterogeneous/e.main)),common_gain_pct=float(100*(1-e.common/e.main)),year_wins=win_year,species_wins=win_species,by_year=by_year,by_species=by_species,audit=audit_errors(z,keys,e))

def main(root,receipt,frame,out):
    out.mkdir(parents=True,exist_ok=True)
    gate=json.loads(Path("validation/summary.json").read_text())
    if gate["variant"]!="mean" or any(gate["periods"][k]["gate"]!="PASS" for k in ["reference","held_time"]):
        result={"status":"BLOCKED_GAUGE_VALIDATION","gauge_gate":gate["periods"],"fish_outcome_opened":False}
        (out/"summary.json").write_text(json.dumps(result,indent=2)+"\n");print("G2G_ERROR_AUDIT "+json.dumps(result),flush=True);return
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
    o=m[m.fold.ge(4)].merge(good,on=["LATIN_NAME","month"],validate="many_to_one");o["row"]=np.arange(len(o))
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
    assert int(o.fold.ge(6).sum())==26514
    o=o[o.ambiguous.eq(0)].copy()
    assert int(o.fold.ge(6).sum())==26510
    o=get_exposure(o)
    results=[]
    for minimum in [1,10,50,100]:
        row={"area_min":minimum}
        for label,target,other in [("small_to_large","large","small"),("large_to_small","small","large")]:
            parts=[];eligible=[]
            for sp in SPECIES:
                z=o[o.LATIN_NAME.eq(sp)&o.area_km2.ge(minimum)]
                d=analysis_frame(z,target,other);tr=d[d.year.le(2014)&d.fold.ge(6)]
                if len(tr)>=30 and tr.SITE_ID.nunique()>=5:
                    eligible.append(sp);parts.append(d)
            if parts:
                d=pd.concat(parts,ignore_index=True)
                # Exact original pooled training, new test sites only. Combined
                # test is separate from the frozen 19-site original failure.
                row[label]={"combined":pooled(d,eligible),"new_only":pooled(d[d.fold.lt(6)|d.year.le(2014)],eligible)}
            else:row[label]={"status":"NO_TRAIN_SUPPORT"}
        results.append(row)
    result={"status":"COMPLETE","gauge_gate":gate["periods"],"fish_outcome_opened":True,"matched_visits":len(o),"results":results,"scope":"Expanded held-site panel folds 4-5, previously used age-label proxy validation but not size cutoff fitting or prior abundance endpoint. Original fold 6-9 training retained. Combined and new-only results; original 19-site failure retained, no age or causal inference."}
    frozen=json.loads(Path("evidence/g2g_nfpd_expanded_20261228.json").read_text())["result"]
    assert result["matched_visits"]==frozen["matched_visits"]
    for rr,old in zip(result["results"],frozen["results"],strict=True):
        assert rr["area_min"]==old["area_min"]
        for direction in ["small_to_large","large_to_small"]:
            for panel in ["combined","new_only"]:
                a=rr[direction][panel];b=old[direction][panel]
                assert a["status"]==b["status"] and a["train_n"]==b["train_n"] and a["test_n"]==b["test_n"] and a["test_sites"]==b["test_sites"]
                if "mse" in b:assert all(np.isclose(a["mse"][k],b["mse"][k],rtol=1e-10,atol=1e-12) for k in b["mse"])
    result["frozen_replay_verified"]=True
    (out/"summary.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n");print("G2G_ERROR_AUDIT "+json.dumps(result,allow_nan=False),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ["root","receipt","frame","out"]:p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args();main(a.root,a.receipt,a.frame,a.out)
