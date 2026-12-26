"""Independent-site size classes; no age, recruitment, or discharge inference."""
import argparse,hashlib,json
from pathlib import Path
import numpy as np
import pandas as pd
from sklearn.compose import ColumnTransformer
from sklearn.preprocessing import StandardScaler,OneHotEncoder
from sklearn.linear_model import Ridge
from nfpd_age_proxy import SPECIES,fold
from nfpd_stage_support import KEY,SKEY,load

def digest(p):
    with p.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()
def chunks(root,kind,cols):
    for x in pd.read_csv(next((root/kind).glob("FW_*.zip")),usecols=KEY+["RUN_NUMBER"]+cols,chunksize=300000,low_memory=False):
        yield x[x.RUN_NUMBER.eq(1)].copy()
def weights(x):
    return (1/x.groupby("SITE_ID").SITE_ID.transform("size")).to_numpy()
def fitted(tr,te,cols,cats):
    w=weights(tr);w=w/w.mean()
    pre=ColumnTransformer([("num",StandardScaler(),cols),("cat",OneHotEncoder(handle_unknown="ignore",sparse_output=False),cats)])
    a=pre.fit_transform(tr);b=pre.transform(te)
    return Ridge(alpha=1.).fit(a,tr.y,sample_weight=w).predict(b)
def evaluate(d,mode):
    nums=["target0","target1","other0","length0","length1","year","month","NO_OF_RUNS"]
    cats=["SURVEY_METHOD","SURVEY_STRATEGY"]
    splits=[]
    if mode=="site":
        group=d.SITE_ID.map(lambda x:int.from_bytes(hashlib.sha256(("nfpd-size-cv:"+str(int(x))).encode()).digest()[:8],"big")%5)
        splits=[(d[group.ne(k)],d[group.eq(k)],k) for k in range(5)]
    else:
        splits=[(d[d.year.le(y-3)],d[d.year.eq(y)],int(y)) for y in sorted(d.year.unique()) if y>=2016]
    rows=[];parts=[]
    for tr,te,k in splits:
        if len(tr)<30 or tr.SITE_ID.nunique()<5 or len(te)==0:continue
        z=te[["SITE_ID","year","y"]].copy()
        base=fitted(tr,te,nums,cats);extended=fitted(tr,te,nums+["innovation"],cats)
        z["base"]=(z.y-base)**2;z["ext"]=(z.y-extended)**2;z["zero"]=z.y**2
        e=z.groupby("SITE_ID")[["base","ext","zero"]].mean().mean()
        rows.append({"split":int(k),"n":len(z),"gain":float(e.base-e.ext)})
        parts.append(z)
    if not parts:return {"status":"NO_EVALUABLE_SPLITS"}
    z=pd.concat(parts);e=z.groupby("SITE_ID")[["base","ext","zero"]].mean().mean()
    eligible=len(z)>=20 and len(rows)>=(5 if mode=="site" else 3)
    win=sum(r["gain"]>0 for r in rows)
    gain=float(100*(1-e.ext/e.base)) if e.base>0 else None
    return {"status":"PASS" if eligible and e.ext<min(e.base,e.zero) and win>len(rows)/2 else "FAIL_OR_INSUFFICIENT","n":len(z),"sites":int(z.SITE_ID.nunique()),"years":int(z.year.nunique()),"splits":rows,"wins":win,"base_mse":float(e.base),"extended_mse":float(e.ext),"zero_mse":float(e.zero),"gain_pct":gain}
def triplets(q,target,other):
    q=q.sort_values(["SITE_ID","year"]).copy()
    g=q.groupby("SITE_ID",sort=False)
    fixed=["month","SURVEY_METHOD","SURVEY_STRATEGY","NO_OF_RUNS"]
    p=g[fixed+["year"]].shift(1);p2=g[fixed+["year"]].shift(2)
    ok=q.year.eq(p.year+1)&q.year.eq(p2.year+2)&q[fixed].eq(p[fixed]).all(axis=1)&q[fixed].eq(p2[fixed]).all(axis=1)
    for k in (target,other):
        q[k+"log"]=np.log1p(100*q[k]/q.SURVEY_LENGTH)
    g=q.groupby("SITE_ID",sort=False)
    q["target0"]=g[target+"log"].shift(2);q["target1"]=g[target+"log"].shift(1)
    q["other0"]=g[other+"log"].shift(2);q["innovation"]=g[other+"log"].shift(1)-q.other0
    q["y"]=q[target+"log"]-q.target1
    q["length0"]=np.log(g.SURVEY_LENGTH.shift(2));q["length1"]=np.log(g.SURVEY_LENGTH.shift(1))
    return q[ok].copy()
def main(root,receipt,frame,out):
    out.mkdir(parents=True,exist_ok=True)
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
    train=m[m.fold.lt(4)&m.year.le(2015)][KEY+["SITE_ID","LATIN_NAME","year","month"]]
    parts=[]
    for x in chunks(root,"individual",["FISH_LENGTH"]):
        x=x.merge(train,on=KEY,validate="many_to_one")
        x["length"]=pd.to_numeric(x.FISH_LENGTH,errors="coerce")
        assert x.length.gt(0).all()
        parts.append(x[["SITE_ID","LATIN_NAME","year","month","length"]])
    a=pd.concat(parts,ignore_index=True);thresholds=[]
    for (sp,month),g in a.groupby(["LATIN_NAME","month"]):
        row={"species":sp,"month":int(month),"n":len(g),"sites":int(g.SITE_ID.nunique()),"years":int(g.year.nunique()),"status":"INSUFFICIENT"}
        if len(g)>=100 and g.SITE_ID.nunique()>=10 and g.year.nunique()>=3:
            z=g.sort_values("length");w=weights(z);v=z.length.to_numpy()
            cut=int(5*np.floor(v[np.searchsorted(w.cumsum(),w.sum()/2)]/5+0.5))
            share=float(w[v<cut].sum()/w.sum())
            row.update(cut_mm=cut,small_share=share,status="QUALIFIED" if .2<=share<=.8 else "IMBALANCED")
        thresholds.append(row)
    (out/"thresholds.json").write_text(json.dumps(thresholds,indent=2,allow_nan=False)+"\n")
    good=pd.DataFrame([{"LATIN_NAME":r["species"],"month":r["month"],"cut":r["cut_mm"]} for r in thresholds if r["status"]=="QUALIFIED"],columns=["LATIN_NAME","month","cut"])
    print("NFPD_SIZE_CAL "+json.dumps({"calibration_fish":len(a),"qualified_cells":len(good),"cells":len(thresholds)}),flush=True)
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
    results=[]
    for sp in SPECIES:
        q=o[o.LATIN_NAME.eq(sp)]
        row={"species":sp,"surveys":len(q)}
        for label,target,other in [("small_to_large","large","small"),("large_to_small","small","large")]:
            d=triplets(q,target,other);info={"triplets":len(d),"sites":int(d.SITE_ID.nunique()),"years":int(d.year.nunique())}
            if len(d)>=40 and d.SITE_ID.nunique()>=6 and d.year.nunique()>=10:
                info.update(site=evaluate(d,"site"),forward=evaluate(d,"forward"))
                info["both_pass"]=all(info[k]["status"]=="PASS" for k in ["site","forward"])
            else:info["status"]="INSUFFICIENT_SUPPORT"
            row[label]=info
        results.append(row)
    output={"scope":"Size classes, not ages; conditional first-pass catch per 100m; no flow fit","frame":len(m),"calibration_fish":len(a),"calibration_cells":len(thresholds),"qualified_cells":len(good),"outcome_candidate_surveys":n,"straddling_excluded":n-len(o),"outcome_surveys":len(o),"species":results}
    (out/"size_carryover.json").write_text(json.dumps(output,indent=2,allow_nan=False)+"\n")
    print("NFPD_SIZE_RESULT "+json.dumps(output,allow_nan=False),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ["root","receipt","frame","out"]:p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args();main(a.root,a.receipt,a.frame,a.out)
