"""Paired young-of-year/adult responses to measured wetted-width changes.
New endpoint; no imputed drought years, no chronology refit.
"""
import argparse,hashlib,io,json,math
from pathlib import Path
from collections import Counter,defaultdict
import numpy as np
import pandas as pd
import requests
import statsmodels.formula.api as smf
PIN={"url":"https://www.sciencebase.gov/catalog/file/get/6439af5dd34ee8d4ade231f8?f=__disk__15%2F6b%2F91%2F156b91b36b0265fe0eb27fc207fe34e21972f026","size":949696,"md5":"5eaf19b2736bd215d108ee1f8360ac26","sha256":"445c57856ab3b07e1c27a26b31f734c7a0542ea3faa0cfe46da4d5891391b1ae"}
STAGES=("YOY","Adult")
def require(b,msg):
    if not b:raise ValueError(msg)
def clean(x):
    return json.loads(json.dumps(x,allow_nan=False,default=lambda v:v.item() if isinstance(v,np.generic) else str(v)))
def write(p,x):p.write_text(json.dumps(clean(x),indent=2)+"\n")
def emit(k,x):print(k+" "+json.dumps(clean(x)),flush=True)
def obtain():
    r=requests.get(PIN["url"],timeout=(15,60))
    emit("APPALACHIAN_HTTP",r.status_code);r.raise_for_status()
    b=r.content
    require(len(b)==PIN["size"] and hashlib.md5(b).hexdigest()==PIN["md5"] and hashlib.sha256(b).hexdigest()==PIN["sha256"],"Pinned source mismatch")
    return pd.read_csv(io.BytesIO(b),dtype={"Source":"string","State":"string","StreamName":"string","Latitude":"string","Longitude":"string","COMID":"string","SampleDate":"string"},low_memory=False)
def nums(s):return pd.to_numeric(s,errors="coerce")
def prepare(d):
    require(set(["Source","State","StreamName","Latitude","Longitude","COMID","SampleDate","StreamLength_m","StreamWidth_m","NumPasses","pass1_YOY","pass1_Adult"])<=set(d.columns),"Schema")
    d=d.copy()
    d["date"]=pd.to_datetime(d.SampleDate,format="mixed",errors="coerce")
    for k in ("StreamLength_m","StreamWidth_m","NumPasses","pass1_YOY","pass1_Adult"):d[k]=nums(d[k])
    d["lat"]=nums(d.Latitude);d["lon"]=nums(d.Longitude);d["comid"]=nums(d.COMID)
    for k in ("Source","State","StreamName"):d[k]=d[k].str.strip()
    identity=d[["Source","State","StreamName"]].notna().all(axis=1)&d[["Source","State","StreamName"]].ne("").all(axis=1)
    counts=np.isfinite(d[["pass1_YOY","pass1_Adult"]]).all(axis=1)&(d[["pass1_YOY","pass1_Adult"]]>=0).all(axis=1)&(d[["pass1_YOY","pass1_Adult"]]%1==0).all(axis=1)
    dimensions=np.isfinite(d[["StreamLength_m","StreamWidth_m"]]).all(axis=1)&(d[["StreamLength_m","StreamWidth_m"]]>0).all(axis=1)
    base=identity&counts&dimensions&d.date.notna()&d.NumPasses.isin([1,2,3])&d.comid.notna()&(d.comid>0)&(d.comid%1==0)
    coords=(np.isfinite(d[["lat","lon"]]).all(axis=1)&d.lat.between(33,42)&d.lon.between(-86,-76)).fillna(False)
    base=base.fillna(False)
    qc={"rows":len(d),"source_counts":d.Source.value_counts(dropna=False).rename_axis("source").astype(int).reset_index(name="n").to_dict("records"),
        "year_range":[int(d.date.dt.year.min()),int(d.date.dt.year.max())],
        "pass_counts":{str(k):int(v) for k,v in d.NumPasses.value_counts(dropna=False).items()},
        "finite_first_pass_counts":int(counts.sum()),"positive_complete_dimensions":int(dimensions.sum()),"eligible_with_comid":int(base.sum()),"eligible_with_exact_coordinates":int((base&coords).sum()),
        "missing_width":int(d.StreamWidth_m.isna().sum()),"missing_or_invalid_coords":int((~coords).sum()),"metadata_reported_surveys":8130,"csv_minus_metadata_surveys":len(d)-8130,
        "scope":"Count/effort/location eligibility only; NumPasses outside 1-3 excluded, no unsampled years zero-filled."}
    emit("APPALACHIAN_QC",qc)
    return d.loc[base].copy(),qc
def build(d,mode):
    d=d.copy()
    if mode=="exact_coordinates":
        d=d[(np.isfinite(d[["lat","lon"]]).all(axis=1)&d.lat.between(33,42)&d.lon.between(-86,-76)).fillna(False)].copy()
        fields=["Source","State","StreamName","comid","lat","lon"]
    else:
        # Reach-only sensitivity: do not call these exact sites. Exclude
        # known multiple coordinate pairs per source/stream/reach.
        fields=["Source","State","StreamName","comid"]
        g=d.dropna(subset=["lat","lon"])[fields+["lat","lon"]].drop_duplicates()
        bad=set(tuple(v) for v in g.groupby(fields).size().loc[lambda x:x>1].index)
        d=d.loc[[tuple(v) not in bad for v in d[fields].itertuples(index=False,name=None)]].copy()
    d["site"]=[json.dumps(list(x),ensure_ascii=False,default=lambda v:v.item() if isinstance(v,np.generic) else str(v)) for x in d[fields].itertuples(index=False,name=None)]
    d["year"]=d.date.dt.year.astype(int);d["month"]=d.date.dt.month.astype(int)
    # Unambiguous site-month-year survey; no outcome-selected replicate.
    ambiguous=d.duplicated(["site","year","month"],keep=False)
    q=d.loc[~ambiguous].copy()
    pairs=[];trips=[];ex=Counter()
    for (site,month),g in q.groupby(["site","month"],sort=True):
        by={int(r.year):r for r in g.itertuples(index=False)}
        for y,a in sorted(by.items()):
            b=by.get(y+1)
            if b is None:continue
            ex["adjacent_years"]+=1
            if a.StreamLength_m!=b.StreamLength_m:ex["pair_length_differs"]+=1;continue
            if a.NumPasses!=b.NumPasses:ex["pair_pass_number_differs"]+=1;continue
            # Same calendar month and sampled reach length/pass protocol;
            # same number of passes does not guarantee identical detection.
            row={"site":site,"comid":int(a.comid),"source":str(a.Source),"state":str(a.State),
                "month":int(month),"year0":int(y),"date0":str(a.date.date()),"date1":str(b.date.date()),
                "length":float(a.StreamLength_m),"passes":int(a.NumPasses),"width0":float(a.StreamWidth_m),"width1":float(b.StreamWidth_m),
                "dlog_width":math.log(b.StreamWidth_m/a.StreamWidth_m)}
            for sp in STAGES:
                x=float(getattr(a,"pass1_"+sp));z=float(getattr(b,"pass1_"+sp))
                u=100*x/a.StreamLength_m;v=100*z/b.StreamLength_m
                row[f"{sp}_count0"]=x;row[f"{sp}_count1"]=z
                row[f"{sp}_log1p_length_change"]=math.log1p(v)-math.log1p(u)
                row[f"{sp}_log1p_area_change"]=math.log1p(v/b.StreamWidth_m)-math.log1p(u/a.StreamWidth_m)
                row[f"{sp}_length_change"]=v-u
                row[f"{sp}_area_change"]=v/b.StreamWidth_m-u/a.StreamWidth_m
            row["stage_difference"]=row["YOY_log1p_length_change"]-row["Adult_log1p_length_change"]
            n0=row["YOY_count0"]+row["Adult_count0"];n1=row["YOY_count1"]+row["Adult_count1"]
            row["yoy_share_change_pp"]=100*(row["YOY_count1"]/n1-row["YOY_count0"]/n0) if min(n0,n1)>0 else None
            pairs.append(row)
            c=by.get(y+2)
            if c is None:continue
            ex["adjacent_triplet_after_pair_gate"]+=1
            if c.StreamLength_m!=a.StreamLength_m or c.NumPasses!=a.NumPasses:continue
            ex["equal_length_pass_triplet"]+=1
            # Exposure-defined, not selected by fish response.
            if b.StreamWidth_m>0.8*a.StreamWidth_m or c.StreamWidth_m<a.StreamWidth_m:continue
            ex["contraction_reexpansion_triplet"]+=1
            t={k:row[k] for k in ("site","comid","source","state","month","year0","length","passes","width0","width1")}
            t["width2"]=float(c.StreamWidth_m)
            for sp in STAGES:
                n=[float(getattr(x,"pass1_"+sp)) for x in (a,b,c)]
                # Exact comparable length, so counts/length changes have
                # the same direction. Zero baseline remains explicit.
                t[sp+"_counts"]=n
                t[sp+"_state"]="zero_baseline" if n[0]==0 else "no_decline" if n[1]>=n[0] else "restored" if n[2]>=n[0] else "partial_rebound" if n[2]>n[1] else "no_rebound"
            trips.append(t)
    frame={"mode":mode,"eligible_events":len(d),"ambiguous_site_month_year_rows":int(ambiguous.sum()),"unique_events":len(q),
        "sites":int(q.site.nunique()),"reach_ids":int(q.comid.nunique()),"accounting":dict(ex),"pairs":len(pairs),"pair_reaches":len({x["comid"] for x in pairs}),
        "triplets":len(trips),"triplet_reaches":len({x["comid"] for x in trips}),
        "pair_sources":dict(Counter(x["source"] for x in pairs))}
    emit("APPALACHIAN_PAIR_FRAME",frame)
    return pd.DataFrame(pairs),trips,frame
def regression(d,outcome,adjusted):
    if not len(d):return {"status":"NOT_EVALUABLE"}
    a=d.dropna(subset=[outcome,"dlog_width"]).copy()
    n=len(a);g=a.comid.nunique()
    if n<40 or g<20 or a.dlog_width.std()<1e-8:return {"status":"INSUFFICIENT_SUPPORT","pairs":n,"reaches":int(g)}
    form=f"{outcome} ~ dlog_width"
    if adjusted:form+=" + C(year0) + C(month) + C(source)"
    model=smf.ols(form,data=a)
    # Check unique identification of width coefficient conditional on
    # nuisance covariates, and avoid excessive parameterization.
    x=model.exog;ix=model.exog_names.index("dlog_width");others=np.delete(x,ix,axis=1)
    rank=np.linalg.matrix_rank(x)
    if rank>=n-20 or rank==np.linalg.matrix_rank(others):return {"status":"NOT_IDENTIFIED","pairs":n,"reaches":int(g)}
    m=model.fit(cov_type="cluster",cov_kwds={"groups":a.comid.to_numpy(),"use_correction":True},use_t=True)
    # Scale to 10% narrower observed width. log1p results not a percent
    # change in population abundance.
    k=math.log(.9);b=float(m.params["dlog_width"])*k
    ci=sorted(float(v)*k for v in m.conf_int().loc["dlog_width"])
    if not np.isfinite([b,*ci]).all():return {"status":"INVALID_INTERVAL","pairs":n,"reaches":int(g)}
    return {"status":"ESTIMATED","pairs":n,"reaches":int(g),"change_per_10pct_narrower_width":b,"ci95":ci,"adjusted":adjusted}
def describe(d,trips):
    if not len(d):return {"pairs":0}
    # Direct descriptive response at >=20% narrower width. Retain all
    # pairs, including zero catches. Equal interval weights; overlapping
    # pairs not independent. No significance test from raw sign count.
    a=d[d.width1<=.8*d.width0]
    desc={"n_pairs":len(d),"width_contraction_pairs":len(a),"width_contraction_reaches":int(a.comid.nunique()),
        "width_ratio_quantiles":np.quantile(d.width1/d.width0,[0,.25,.5,.75,1]).tolist(),"stage":{},"triplet_states":{}}
    for sp in STAGES:
        b=a[f"{sp}_count0"];c=a[f"{sp}_count1"]
        desc["stage"][sp]={"declined":int((c<b).sum()),"increased":int((c>b).sum()),"unchanged":int((c==b).sum()),
            "median_length_change":float(a[f"{sp}_length_change"].median()) if len(a) else None,
            "median_area_change":float(a[f"{sp}_area_change"].median()) if len(a) else None,
            "median_log1p_length_change":float(a[f"{sp}_log1p_length_change"].median()) if len(a) else None,
            "median_log1p_area_change":float(a[f"{sp}_log1p_area_change"].median()) if len(a) else None,
            "length_declines_area_increases":int(((c<b)&(a[f"{sp}_area_change"]>0)).sum())}
        desc["triplet_states"][sp]=dict(Counter(x[sp+"_state"] for x in trips))
    desc["triplet_states"]["joint"]={"pairs_with_both_declines":sum(all(x[s+"_counts"][1]<x[s+"_counts"][0] for s in STAGES) for x in trips),
        "YOY_restored_adult_not":sum(x["YOY_state"]=="restored" and x["Adult_state"] in ("partial_rebound","no_rebound") for x in trips),
        "Adult_restored_YOY_not":sum(x["Adult_state"]=="restored" and x["YOY_state"] in ("partial_rebound","no_rebound") for x in trips)}
    return desc
def run(out):
    out.mkdir(parents=True,exist_ok=True);d,qc=prepare(obtain())
    result={"source_doi":"10.5066/P9DQID6G","source_sha256":PIN["sha256"],"qc":qc,"panels":{},
        "scope":"Observed same-month adjacent-year width and stage counts, fixed length and pass number. Not a drought manipulation, population abundance, movement or causal recovery. Exact coordinates primary; COMID-only sensitivity may conflate locations. Clustered exploratory intervals; not a new independent test of the original Lu et al. model."}
    for mode in ("exact_coordinates","reach_only"):
        a,trips,fr=build(d,mode)
        a.to_csv(out/(mode+"_pairs.csv"),index=False);write(out/(mode+"_triplets.json"),trips)
        models={}
        if len(a):
            for y in ("YOY_log1p_length_change","Adult_log1p_length_change","stage_difference","YOY_log1p_area_change","Adult_log1p_area_change","yoy_share_change_pp"):
                models[y]={"primary_adjusted":regression(a,y,True),"unadjusted":regression(a,y,False)}
        result["panels"][mode]={"frame":fr,"descriptive":describe(a,trips),"models":models}
    write(out/"appalachian_width_stage_summary.json",result)
    emit("APPALACHIAN_STAGE_RESULT",result)
def tests():
    assert math.isclose(math.log(.8),math.log(8/10))
    # Equal counts in a shrinking width imply no count/length change
    # and increased apparent count per sampled area.
    assert math.log1p(10/8)>math.log1p(10/10)
    assert json.loads(json.dumps([np.int64(123)],default=lambda v:v.item() if isinstance(v,np.generic) else str(v)))==[123]
    print("Area/length contrast and numpy identity checks passed",flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true");p.add_argument("--out",type=Path)
    a=p.parse_args()
    if a.self_test:tests()
    else:run(a.out)
