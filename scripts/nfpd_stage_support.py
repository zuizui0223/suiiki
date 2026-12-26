"""Outcome-blind stage measurement, survey continuity and gauge proximity audit."""
import argparse,hashlib,json,re
from pathlib import Path
import numpy as np
import pandas as pd
KEY=["SURVEY_ID","SURVEY_SPECIES_ID","SPECIES_ID","SPECIES_RUN_ID"]
SKEY=KEY[:3]
SALMON={"salmo","salvelinus","oncorhynchus","coregonus","thymallus","hucho","brachymystax","prosopium","stenodus","parahucho","salvethymus"}
def require(ok,msg):
    if not ok:raise ValueError(msg)
def norm(x):return x.astype("string").str.strip().str.casefold()
def num(x):return pd.to_numeric(x,errors="coerce")
def goodint(x):return x.notna()&(x>=0)&(x%1==0)
def verify(root,receipt):
    for job in receipt["jobs"]:
        kind=job["receipt"]["kind"]
        for f in job["receipt"]["files"]:
            p=root/kind/f["file"]
            require(p.stat().st_size==f["bytes"],"byte size "+str(p))
            with p.open("rb") as q:sha=hashlib.file_digest(q,"sha256").hexdigest()
            require(sha==f["sha256_observed"],"digest "+str(p))
def load(root,kind,columns=None):
    p=next((root/kind).glob("FW_*.zip"))
    return pd.read_csv(p,usecols=columns,low_memory=False,dtype={k:"Int64" for k in KEY})
def measured(root,kind,types):
    individual=kind=="individual"
    extras=["LW_MEASURED_ID","FISH_LENGTH","AGE_BAND"] if individual else ["BANDED_MEASURED_ID","BAND_LENGTH_START","BAND_LENGTH_END","BAND_FISH_COUNT","AGE_BAND"]
    d=load(root,kind,KEY+["RUN_NUMBER"]+extras)
    d=d[num(d.RUN_NUMBER).eq(1)].copy()
    ids=extras[0]
    badid=d[ids].isna()|d[ids].duplicated(keep=False)
    if individual:
        d["n"]=1;valid=num(d.FISH_LENGTH).gt(0)
    else:
        d["n"]=num(d.BAND_FISH_COUNT)
        valid=goodint(d["n"])&num(d.BAND_LENGTH_START).ge(0)&num(d.BAND_LENGTH_END).ge(num(d.BAND_LENGTH_START))&num(d.BAND_LENGTH_END).gt(0)
    age=norm(d.AGE_BAND)
    ag=age.str.fullmatch(r"(?:0\+|[1-9]\d*\+|>[01]\+)",na=False)
    d["valid_n"]=d["n"].where(valid&~badid,0)
    d["age_n"]=d["n"].where(valid&~badid&ag,0)
    d["bad"]=~valid|badid|d[KEY].isna().any(axis=1)
    # Only exact full key joins, never join on species alone.
    check=d[KEY].merge(types[KEY],on=KEY,how="left",indicator=True,validate="many_to_one")
    result={"first_pass_rows":len(d),"orphan_rows":int(check._merge.ne("both").sum()),"bad_rows":int(d.bad.sum()),"age_labels":{str(k):int(v) for k,v in d.AGE_BAND.value_counts(dropna=False).head(25).items()}}
    a=d.groupby(KEY,dropna=False).agg(n=("n","sum"),valid_n=("valid_n","sum"),age_n=("age_n","sum"),bad=("bad","sum")).reset_index()
    a=a.rename(columns={k:kind+"_"+k for k in ["n","valid_n","age_n","bad"]})
    return a,result
def continuity(d):
    # One explicitly observed species/site/year only. All count-based supports are conditional on retained records.
    keys=["LATIN_NAME","SITE_ID","year"]
    d=d[~d.duplicated(keys,keep=False)].copy()
    d=d.sort_values(keys)
    group=d.groupby(["LATIN_NAME","SITE_ID"],sort=False)
    fields=["year","month","SURVEY_METHOD","SURVEY_STRATEGY","NO_OF_RUNS","SURVEY_LENGTH","SURVEY_AREA"]
    prev=group[fields].shift(1);prev2=group[fields].shift(2)
    fixed=["month","SURVEY_METHOD","SURVEY_STRATEGY","NO_OF_RUNS"]
    pair=d.year.eq(prev.year+1)&d[fixed].eq(prev[fixed]).all(axis=1)
    triple=pair&d.year.eq(prev2.year+2)&d[fixed].eq(prev2[fixed]).all(axis=1)
    length=triple&d.SURVEY_LENGTH.eq(prev.SURVEY_LENGTH)&d.SURVEY_LENGTH.eq(prev2.SURVEY_LENGTH)
    d["pair"]=pair;d["triple"]=triple;d["same_length_triple"]=length
    # Gauge proximity candidate only: each of the three survey coordinates needs same nearest gauge and <= radius.
    if "gauge" in d:
        for r in [500,1000,2000]:
            g=d.groupby(["LATIN_NAME","SITE_ID"],sort=False)
            d[f"near{r}_triple"]=triple&d.dist.le(r)&g.dist.shift(1).le(r)&g.dist.shift(2).le(r)&d.gauge.eq(g.gauge.shift(1))&d.gauge.eq(g.gauge.shift(2))
    records=[]
    for sp,g in d.groupby("LATIN_NAME"):
        t=g[g.triple];v={"species":sp,"surveys":len(g),"sites":int(g.SITE_ID.nunique()),"pairs":int(g.pair.sum()),"triplets":len(t),"triplet_sites":int(t.SITE_ID.nunique()),"triplet_years":int(t.year.nunique()),"same_length_triplets":int(g.same_length_triple.sum())}
        for r in [500,1000,2000]:
            if f"near{r}_triple" in g:
                z=g[g[f"near{r}_triple"]];v[f"near{r}_triplets"]=len(z);v[f"near{r}_sites"]=int(z.SITE_ID.nunique());v[f"near{r}_years"]=int(z.year.nunique())
        records.append(v)
    return d,pd.DataFrame(records).sort_values(["triplets","species"],ascending=[False,True]) if records else pd.DataFrame()
def main(root,receipt,out):
    out.mkdir(parents=True,exist_ok=True);verify(root,json.loads(receipt.read_text()))
    c=load(root,"counts");t=load(root,"types")
    t=t[num(t.RUN_NUMBER).eq(1)].copy()
    tc=t[~t[KEY].isna().any(axis=1)&~t.duplicated(KEY,keep=False)&~t.duplicated(SKEY,keep=False)].copy()
    i,ia=measured(root,"individual",tc);b,ba=measured(root,"banded",tc)
    raw={"count_rows":len(c),"count_surveys":int(c.SURVEY_ID.nunique()),"type_first_pass_rows":len(t),"unique_first_pass_keys":len(tc),"individual":ia,"banded":ba,"method_counts":{str(k):int(v) for k,v in c.SURVEY_METHOD.value_counts(dropna=False).items()},"strategy_counts":{str(k):int(v) for k,v in c.SURVEY_STRATEGY.value_counts(dropna=False).items()},"selective_counts":{str(k):int(v) for k,v in c.IS_SPECIES_SELECTIVE.value_counts(dropna=False).items()},"status_counts":{str(k):int(v) for k,v in c.SURVEY_STATUS.value_counts(dropna=False).items()},"country_counts":{str(k):int(v) for k,v in c.COUNTRY.value_counts(dropna=False).items()}}
    cc=c[~c[SKEY].isna().any(axis=1)&~c.duplicated(SKEY,keep=False)].copy()
    q=cc.merge(tc,on=SKEY,how="inner",validate="one_to_one")
    q=q.merge(i,on=KEY,how="left",validate="one_to_one").merge(b,on=KEY,how="left",validate="one_to_one")
    for kind in ["individual","banded"]:
        for key in ["n","valid_n","age_n","bad"]:q[kind+"_"+key]=q[kind+"_"+key].fillna(0)
    eq=num(q.RUN1).eq(num(q.FISH_COUNT))&goodint(num(q.FISH_COUNT))
    totalmatch=num(q.FISH_COUNT).eq(q.individual_n+q.banded_n)
    strict=eq&num(q.BULK_MEASURED_TOTAL).eq(0)&num(q.LW_MEASURED_TOTAL).eq(q.individual_n)&num(q.BANDED_MEASURED_TOTAL).eq(q.banded_n)&totalmatch
    # Blank measurement-type totals are not automatically zero: in a row
    # where the independently stored first-pass and fish-count totals agree,
    # only an absent type with zero corresponding measurement rows may be
    # treated as implied zero, and no positive unmeasured bulk count allowed.
    im=num(q.LW_MEASURED_TOTAL).eq(q.individual_n)|(q.LW_MEASURED_TOTAL.isna()&q.individual_n.eq(0))
    bm=num(q.BANDED_MEASURED_TOTAL).eq(q.banded_n)|(q.BANDED_MEASURED_TOTAL.isna()&q.banded_n.eq(0))
    bm0=num(q.BULK_MEASURED_TOTAL).eq(0)|q.BULK_MEASURED_TOTAL.isna()
    ar=eq&totalmatch&im&bm&bm0
    raw["arithmetic_diagnosis"]={"strict_all":int(strict.sum()),"count_equals_lengths":int((eq&totalmatch).sum()),"indiv_null":int(q.LW_MEASURED_TOTAL.isna().sum()),"band_null":int(q.BANDED_MEASURED_TOTAL.isna().sum()),"bulk_null":int(q.BULK_MEASURED_TOTAL.isna().sum()),"indiv_explicit_match":int(num(q.LW_MEASURED_TOTAL).eq(q.individual_n).sum()),"band_explicit_match":int(num(q.BANDED_MEASURED_TOTAL).eq(q.banded_n).sum()),"explicit_bulk_zero":int(num(q.BULK_MEASURED_TOTAL).eq(0).sum()),"indiv_implied_match":int(im.sum()),"band_implied_match":int(bm.sum()),"bulk_zero_or_blank":int(bm0.sum()),"arithmetic_with_implied_zero":int(ar.sum())}
    complete=ar&q.individual_n.eq(q.individual_valid_n)&q.banded_n.eq(q.banded_valid_n)&q.individual_bad.eq(0)&q.banded_bad.eq(0)
    dates=q.EVENT_DATE.astype("string");iso=dates.str.match(r"^\d{4}-\d{2}-\d{2}",na=False)
    date=pd.to_datetime(dates.where(~iso),format="mixed",dayfirst=True,errors="coerce").fillna(pd.to_datetime(dates.where(iso),format="mixed",yearfirst=True,errors="coerce"))
    q["year"]=date.dt.year;q["month"]=date.dt.month
    q["LATIN_NAME"]=q.LATIN_NAME.astype("string").str.strip()
    binomial=q.LATIN_NAME.str.fullmatch(r"[A-Z][a-z]+ [a-z][a-z-]+",na=False)
    non_salmon=binomial&~q.LATIN_NAME.str.split().str[0].str.casefold().isin(SALMON)
    for k in ["SURVEY_LENGTH","SURVEY_AREA","NO_OF_RUNS","SURVEY_RANKED_EASTING","SURVEY_RANKED_NORTHING"]:q[k]=num(q[k])
    protocol=norm(q.COUNTRY).eq("england")&norm(q.SURVEY_STATUS).eq("completed")&norm(q.IS_SPECIES_SELECTIVE).isin(["no","n","false","0"])&q.year.between(2001,2022)&q.year.eq(num(q.EVENT_DATE_YEAR))&q.SURVEY_LENGTH.gt(1)&q.SURVEY_AREA.gt(0)&q.NO_OF_RUNS.gt(0)&q.SURVEY_METHOD.notna()&q.SURVEY_STRATEGY.notna()
    # Exact category matching per triplet; do not claim comparability across different survey methods/strategies.
    # Restrict to documented whole-width electric-fishing strategies;
    # other matched protocols stay as a coverage diagnostic only.
    gear=norm(q.SURVEY_METHOD).isin(["pdc electric fishing","dc electric fishing","ac electric fishing","electric fishing"])
    strategy=norm(q.SURVEY_STRATEGY).isin(["single catch sample","catch depletion sample"])
    raw["protocol_diagnosis"]={"complete_non_salmon_all_protocols":int((complete&non_salmon&protocol).sum()),"complete_non_salmon_electric_full_strategy":int((complete&non_salmon&protocol&gear&strategy).sum()),"complete_non_salmon_explicit_arithmetic":int((complete&strict&non_salmon&protocol&gear&strategy).sum())}
    eligible=q[complete&non_salmon&protocol&gear&strategy].copy()
    eligible["age_complete"]=eligible.individual_age_n.add(eligible.banded_age_n).eq(num(eligible.FISH_COUNT))
    # Exclude multiple survey visits per site-year before considering species availability in that year.
    v=c[["SITE_ID","SURVEY_ID","EVENT_DATE_YEAR"]].drop_duplicates()
    ambiguous=v[v.duplicated(["SITE_ID","EVENT_DATE_YEAR"],keep=False)][["SITE_ID","EVENT_DATE_YEAR"]].drop_duplicates().assign(ambiguous=True)
    eligible=eligible.merge(ambiguous,on=["SITE_ID","EVENT_DATE_YEAR"],how="left",validate="many_to_one")
    eligible=eligible[eligible.ambiguous.isna()].copy()
    topo=pd.read_csv(root/"camels"/"camels_gb_v2_topographic_attributes.csv")
    require(len(topo)==671 and topo.gauge_id.nunique()==671,"station inventory")
    gauge=topo[["gauge_easting","gauge_northing"]].to_numpy(float)
    require(np.isfinite(gauge).all(),"gauge coordinates")
    eligible["dist"]=np.nan;eligible["gauge"]=pd.NA
    xy=eligible[["SURVEY_RANKED_EASTING","SURVEY_RANKED_NORTHING"]].to_numpy(float)
    valid=np.flatnonzero(np.isfinite(xy).all(axis=1)&(xy>0).all(axis=1))
    for ix in np.array_split(valid,max(1,len(valid)//1000+1)):
        if not len(ix):continue
        ds=((xy[ix,None,:]-gauge[None,:,:])**2).sum(axis=2);g=ds.argmin(axis=1)
        eligible.loc[eligible.index[ix],"dist"]=np.sqrt(ds[np.arange(len(ix)),g])
        eligible.loc[eligible.index[ix],"gauge"]=topo.gauge_id.iloc[g].to_numpy()
    rows,summary=continuity(eligible);_,age_summary=continuity(eligible[eligible.age_complete].copy())
    summary.to_csv(out/"size_support.csv",index=False);age_summary.to_csv(out/"age_support.csv",index=False)
    # Only metadata and eligibility flags, not fish responses.
    cols=["LATIN_NAME","SITE_ID","SURVEY_ID","year","month","SURVEY_METHOD","SURVEY_STRATEGY","NO_OF_RUNS","SURVEY_LENGTH","SURVEY_AREA","gauge","dist","pair","triple","age_complete"]
    rows[cols].to_csv(out/"qualified_survey_frame.csv",index=False)
    data={"raw":raw,"unique_count_rows":len(cc),"exact_count_type_join":len(q),"count_reconciled":int(eq.sum()),"size_complete":int(complete.sum()),"eligible_non_salmonid_rows":len(eligible),"eligible_positive_rows":int(num(eligible.FISH_COUNT).gt(0).sum()),"eligible_explicit_zero_rows":int(num(eligible.FISH_COUNT).eq(0).sum()),"eligible_age_complete":int(eligible.age_complete.sum()),"species_rows":len(summary),"meeting_size_floor":int(((summary.triplets>=40)&(summary.triplet_sites>=6)&(summary.triplet_years>=10)).sum()) if len(summary) else 0,"top_size_support":summary.head(20).to_dict("records"),"top_age_support":age_summary.head(10).to_dict("records"),"scope":"Support-only; exact positive measured and explicitly recorded zeros, proximity is not hydrological linkage. Source dates, method and strategy syntax preserved. No fit."}
    (out/"summary.json").write_text(json.dumps(data,indent=2,default=str)+"\n")
    print("NFPD_SUPPORT "+json.dumps(data,default=str),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ["root","receipt","out"]:p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args();main(a.root,a.receipt,a.out)
