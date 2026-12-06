"""Area-standardized descriptive reanalysis of the verified managed recession.
One experiment; no causal movement estimate and no independent site replication.
"""
import argparse,json,math
from pathlib import Path
from collections import Counter
import numpy as np
import pandas as pd
from rio_grande_refuge_acquire import main as acquire,sha

HASHES={
    "Fish_pumping.csv":"7dabdb35da1f0b5b46c525f2e3cd98bba4a2b326d8a87630f6ce843fcf090229",
    "Fish_pumping_metadata.csv":"35007cb9aca17448c5027b39ca0c9663a9710e628bfbb8e5ace961ecd9bd958e",
    "Habitat_Final_2020.xlsx":"a1a00749831ff5de9818ce5f1df83dd2ea2d9370cec79e87f82ab11479dddcc0",
    "Recap.csv":"bf398e6eb67f0f7e1850c0100a97e2976d19a758ce170da2c60afb0be769ffa5",
    "Temp_Sites.csv":"fba68868b58fe7f7990a23e601c4fd429b7bc7380f38bc000fc299284ec9dc5a",
    "Temp_Sites_metadata.csv":"a1a010abc1c0af967bb56f35291392b0053c0ccf17ebb8531b9c13d6b86bca80",
}
H=("ru","po","bw","ip")
STAGES=(2,3,4,5)
REFUGE=(8,9) # final flowing sites in the published 2024 paper, not the tagging study's refuge designation
FOCAL=("CYPLUT","GAMAFF","HYBAMA","DORCEP","CYPCAR","CARCAR","ICTPUN","ICTFUR")
def require(ok,msg):
    if not ok:raise ValueError(msg)
def emit(tag,v):
    print(tag+" "+json.dumps(v,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x)),flush=True)
def normal(v):
    x=np.asarray(v,float)
    return x/x.sum() if np.isfinite(x).all() and x.sum()>0 else None
def tv(p,q):
    return None if p is None or q is None else float(np.abs(p-q).sum()/2)
def eff(p):
    return None if p is None else float(1/(p*p).sum())
def cleanhab(x):
    return x.astype(str).str.strip().str.lower().replace({"ba":"bw"})
def record(path,value):
    path.write_text(json.dumps(value,indent=2,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x))+"\n")

def run(raw,out):
    for name,digest in HASHES.items():
        require(sha((raw/name).read_bytes())==digest,"Frozen file hash: "+name)
    f=pd.read_csv(raw/"Fish_pumping.csv")
    h=pd.read_excel(raw/"Habitat_Final_2020.xlsx",sheet_name="habitat")
    meta=pd.read_csv(raw/"Fish_pumping_metadata.csv")
    hm=pd.read_excel(raw/"Habitat_Final_2020.xlsx",sheet_name="Metadata")
    recap=pd.read_csv(raw/"Recap.csv")
    require(len(f)==798 and len(h)==4400 and len(recap)==120,"Raw record count")
    require(not f.duplicated(["collno","seine"]).any(),"Duplicate seine haul")
    require(set(f.survey)=={1,2,3,4,5} and set(h.pumps)=={0,1,2,3},"Survey frame")
    require((f.groupby("survey").pumps.nunique()==1).all() and f.groupby("survey").pumps.first().to_dict()=={1:3,2:3,3:2,4:1,5:0},"Survey pump identity")
    # Source integrity diagnosis before any density/area result. Point IDs
    # may have transcription errors; do not deduplicate or silently renumber.
    dup=h[h.duplicated(["collno","transect","point"],keep=False)].copy()
    groups=[]
    for (c,k),d in h.groupby(["collno","transect"],sort=True):
        actual=sorted(int(v) for v in d.point)
        if actual!=list(range(1,12)):
            groups.append({"collno":str(c),"site":int(d.site.iloc[0]),"pumps":int(d.pumps.iloc[0]),"transect":int(k),"rows":len(d),"points":actual,
                "missing_points":sorted(set(range(1,12))-set(actual)),
                "duplicate_rows":json.loads(d[d.duplicated("point",keep=False)].to_json(orient="records",date_format="iso")),
                "width_values":d.wetted.dropna().tolist(),"habitat_counts":d.hab.value_counts().to_dict()})
    source_diag={"duplicate_point_rows":len(dup),"exact_full_duplicate_rows":int(h.duplicated(keep=False).sum()),
        "transect_group_sizes":h.groupby(["collno","transect"]).size().value_counts().to_dict(),
        "collection_group_sizes":h.groupby("collno").size().value_counts().to_dict(),
        "point_label_anomalies":groups,
        "fish_duplicate_haul_rows":int(f.duplicated(["collno","seine"],keep=False).sum()),
        "fish_survey_collections":f.groupby("survey").collno.nunique().to_dict(),
        "habitat_collections":h.groupby("pumps").collno.nunique().to_dict(),
        "fish_2_5_unmatched_collections":sorted(set(f[f.survey.isin(STAGES)].collno)-set(h.collno)),
        "habitat_unmatched_collections":sorted(set(h.collno)-set(f[f.survey.isin(STAGES)].collno)),
        "area_rounding_error_max":float(abs(f.area-f.length*f.v).max()),
        "nonpositive_seined_area":int((f.area<=0).sum()),
        "habitat_codes":h.hab.value_counts().to_dict(),"fish_habitat_codes":f.habitat.value_counts().to_dict()}
    record(out/"source_integrity_diagnosis.json",source_diag);emit("RIO_INTEGRITY",source_diag)
    require(not len(dup),"Duplicate habitat point; source integrity receipt emitted; no area inference")
    require((h.groupby("collno").size()==110).all() and (h.groupby(["collno","transect"]).size()==11).all(),"Transect frame")
    h["survey"]=5-h.pumps
    require(not h[["survey","site","collno"]].drop_duplicates().duplicated(["survey","site"]).any() and len(h[["survey","site","collno"]].drop_duplicates())==40,"Habitat site visit identity")
    f["habitat"]=cleanhab(f.habitat);h["hab"]=cleanhab(h.hab)
    require(set(f.habitat)<=set(H) and set(h.hab)<=set(H)|{"dry"},"Unrecognized habitat codes")
    require(np.isfinite(f.area).all() and (f.area>0).all(),"Invalid sampling area")
    # The published procedure is length × seine width; rounding tolerance.
    require((abs(f.area-f.length*f.v)<=0.21).all(),"Seine area differs from length × width")
    require(np.isfinite(h.depth).all() and (h.depth>=0).all(),"Invalid depth")
    # Do not parse the corrupt fish date/year fields. Link visits 2–5
    # using the exact collection number in the independently dated habitat workbook.
    mapping=h[["collno","survey","site","Date"]].drop_duplicates()
    require(len(mapping)==40 and not mapping.collno.duplicated().any(),"Habitat collection mapping")
    ff=f[f.survey.isin(STAGES)].merge(mapping.rename(columns={"site":"site_id","survey":"habitat_survey"}),on="collno",how="left",validate="many_to_one")
    require(ff.site_id.notna().all() and ff.survey.eq(ff.habitat_survey).all(),"Fish-habitat collection or survey mismatch")
    cross=ff[["site","site_id","rkm"]].drop_duplicates()
    require(len(cross)==10 and cross.site.nunique()==cross.site_id.nunique()==10,"Stable site crosswalk")
    require(cross.rkm.nunique()==10,"Unique river positions")
    f=f.merge(cross,on=["site","rkm"],how="left",validate="many_to_one")
    require(f.site_id.notna().all(),"Unmapped fish site")
    f.site_id=f.site_id.astype(int)
    # All columns between DORCEP and COMMENTS are candidate count fields;
    # retain original codes, never merge taxonomic or life-stage categories.
    sp=list(f.columns[f.columns.get_loc("DORCEP"):f.columns.get_loc("COMMENTS")])
    require(set(FOCAL)<=set(sp),"Missing species code")
    require(np.isfinite(f[sp].to_numpy()).all() and (f[sp]>=0).all().all() and np.equal(f[sp],np.trunc(f[sp])).all().all(),"Invalid count")
    active=[s for s in sp if f[s].sum()>0]
    # Reconstruct each transect's width. Repeated identical widths are
    # harmless; distinct widths are explicitly flagged and averaged, with
    # min/max area sensitivity. An entirely dry unmeasured transect is zero.
    widths=[];multi=[];missing_dry=0
    for (t,i,k),d in h.groupby(["survey","site","transect"],sort=True):
        v=d.wetted.dropna().to_numpy(float)
        if len(v)==0:
            require(d.hab.eq("dry").all(),"Missing width in wet transect")
            v=np.array([0.]);missing_dry+=1
        require(np.isfinite(v).all() and (v>=0).all(),"Invalid width")
        if len(np.unique(v))>1:multi.append({"survey":int(t),"site":int(i),"transect":int(k),"widths":v.tolist()})
        a={"survey":t,"site":i,"transect":k,"width":v.mean(),"wmin":v.min(),"wmax":v.max()}
        for hab in H:a[hab]=float(d.hab.eq(hab).mean())
        a["dry_fraction"]=float(d.hab.eq("dry").mean());widths.append(a)
    w=pd.DataFrame(widths)
    require(len(w)==400,"Transect inventory")
    areas=[]
    for (t,i),d in w.groupby(["survey","site"],sort=True):
        a={"survey":t,"site_id":i}
        for hab in H:
            a[hab]=200*float(d.width.mean())*float(d[hab].mean()) # published 2024 definition
            a["local_"+hab]=200*float((d.width*d[hab]).mean()) # paired-transect sensitivity
            a["min_"+hab]=200*float(d.wmin.mean())*float(d[hab].mean())
            a["max_"+hab]=200*float(d.wmax.mean())*float(d[hab].mean())
        areas.append(a)
    a=pd.DataFrame(areas)
    a["area_total"]=a[list(H)].sum(axis=1)
    a["area_paired"]=a[["local_"+k for k in H]].sum(axis=1)
    a["area_min"]=a[["min_"+k for k in H]].sum(axis=1);a["area_max"]=a[["max_"+k for k in H]].sum(axis=1)
    dry=set(a[(a.survey==5)&a.area_total.eq(0)].site_id)
    require(a[a.survey<5].area_total.gt(0).all(),"Unexpected earlier completely dry site")
    # The exact identity must come from the raw habitat frame. Report
    # discrepancies rather than force the article's reported sites.
    require(not (dry&set(REFUGE)),"Published final-flow sites calculated dry")
    pools=set(range(1,11))-set(REFUGE)-dry
    require(set(a.site_id)==set(range(1,11)),"Site numbers changed")
    sf=f[f.survey.isin(STAGES)].groupby(["survey","site_id","habitat"],sort=True).agg(effort=("area","sum"),hauls=("seine","size"),**{s:(s,"sum") for s in active}).reset_index()
    sd=sf.groupby(["survey","site_id"],sort=True)[["effort","hauls",*active]].sum().reset_index()
    joined=a.merge(sd,on=["survey","site_id"],how="left",validate="one_to_one")
    require(joined.loc[joined.effort.isna(),"area_total"].eq(0).all(),"Wet sites without fish sampling")
    require(joined.loc[joined.area_total.eq(0),"effort"].fillna(0).eq(0).all(),"Fish effort in calculated dry site")
    joined[["effort","hauls",*active]]=joined[["effort","hauls",*active]].fillna(0)
    mismatch=[]
    for row in joined.itertuples(index=False):
        for hab in H:
            q=sf[(sf.survey==row.survey)&(sf.site_id==row.site_id)&(sf.habitat==hab)]
            effort=float(q.effort.sum());ar=getattr(row,hab)
            if (ar>0 and effort==0) or (ar==0 and effort>0):
                mismatch.append({"survey":int(row.survey),"site":int(row.site_id),"habitat":hab,"area":float(ar),"effort":effort})
    a.to_csv(out/"site_habitat_area.csv",index=False)
    cross.to_csv(out/"collection_site_crosswalk.csv",index=False)
    rowlist=[]
    for row in joined.itertuples(index=False):
        for s in active:
            catch=float(getattr(row,s)) if s.isidentifier() else float(joined.loc[(joined.survey==row.survey)&(joined.site_id==row.site_id),s].iloc[0])
            simple=row.area_total*catch/row.effort if row.effort>0 else 0.
            weighted=0.;paired=0.;imputed_area=0.;unresolved_area=0.
            for hab in H:
                ar=float(getattr(row,hab));ar2=float(getattr(row,"local_"+hab))
                if ar==0 and ar2==0:continue
                local=sf[(sf.survey==row.survey)&(sf.site_id==row.site_id)&(sf.habitat==hab)]
                if len(local)==0:
                    local=sf[(sf.survey==row.survey)&(sf.habitat==hab)]
                    imputed_area+=ar
                if local.effort.sum()==0:
                    unresolved_area+=ar;continue
                rate=float(local[s].sum()/local.effort.sum())
                weighted+=ar*rate;paired+=ar2*rate
            rowlist.append({"survey":row.survey,"site":row.site_id,"species":s,"catch":catch,"seined_m2":row.effort,
                "area_m2":row.area_total,"simple":simple,"poststratified":weighted if unresolved_area==0 else None,
                "paired_poststratified":paired if unresolved_area==0 else None,
                "imputed_m2":imputed_area,"unresolved_m2":unresolved_area})
    z=pd.DataFrame(rowlist);z.to_csv(out/"species_site_visit.csv",index=False)
    site_stats=[];summaries={}
    for s in active:
        ss=z[z.species==s].sort_values(["survey","site"])
        baseline=ss[ss.survey==2].sort_values("site")
        for estimator in ("catch","simple","poststratified","paired_poststratified"):
            b=baseline[estimator].to_numpy(float);ab=baseline.area_m2.to_numpy(float)
            bnorm=normal(b)
            for t in STAGES:
                q=ss[ss.survey==t].sort_values("site");n=q[estimator].to_numpy(float);ar=q.area_m2.to_numpy(float)
                p=normal(n);area_ref=normal(ar)
                density_ref=normal(np.divide(b,ab,out=np.zeros_like(b),where=ab>0)*ar)
                retain_ref=normal(b*(ar>0))
                idx=q.site.isin(REFUGE).to_numpy();idy=q.site.isin(dry).to_numpy();idz=q.site.isin(pools).to_numpy()
                share=lambda r,i:None if r is None else float(r[i].sum())
                arow={"survey":t,"species":s,"estimator":estimator,"total":float(n.sum()) if np.isfinite(n).all() else None,
                    "relative_total":float(n.sum()/b.sum()) if np.isfinite(n).all() and np.isfinite(b).all() and b.sum()>0 else None,
                    "effective_sites":eff(p),"area_effective_sites":eff(area_ref),"final_flow_share":share(p,idx),
                    "future_dry_share":share(p,idy),"final_pool_share":share(p,idz),
                    "area_ref_flow_share":share(area_ref,idx),"baseline_density_ref_flow_share":share(density_ref,idx),
                    "retention_ref_flow_share":share(retain_ref,idx),
                    "tv_baseline_allocation":tv(p,bnorm),"tv_uniform_density":tv(p,area_ref),
                    "tv_baseline_density":tv(p,density_ref),"tv_local_retention":tv(p,retain_ref)}
                # Leave-one-site-out robustness of reference comparison,
                # only comparing valid normalized allocations.
                loo=[]
                for j in range(10):
                    keep=np.arange(10)!=j
                    pp=normal(n[keep]);dref=normal((np.divide(b,ab,out=np.zeros_like(b),where=ab>0)*ar)[keep]);rref=normal((b*(ar>0))[keep])
                    d1,d2=tv(pp,dref),tv(pp,rref)
                    if d1 is not None and d2 is not None:loo.append(d1-d2)
                arow["loo_retention_closer"]=sum(v>1e-12 for v in loo);arow["loo_comparable"]=len(loo)
                site_stats.append(arow)
                if s in FOCAL and estimator in ("simple","poststratified","paired_poststratified") and t in (2,3,4,5):
                    summaries.setdefault(s,{}).setdefault(estimator,[]).append(arow)
    pd.DataFrame(site_stats).to_csv(out/"allocation_comparison.csv",index=False)
    habitat_totals=a.groupby("survey")[["area_total","area_paired","area_min","area_max",*H]].sum()
    catch_totals=f.groupby("survey")[["area","TOT.FISH",*active]].sum()
    # Recapture distances are reported as recorded; compare monitoring
    # and rescue separately, without treating mark colors as individual IDs.
    rc={}
    for (typ,s),d in recap.groupby(["type","species"]):
        dis=d.distance.to_numpy(float)
        require(np.isfinite(dis).all(),"Missing recapture distance")
        rc[str(typ)+"/"+str(s)]={"events":len(d),"within_0_5_recorded_distance_units":int((abs(dis)<=.5).sum()),
            "median_abs_distance":float(np.median(abs(dis))),"max_abs_distance":float(abs(dis).max())}
    diag={"fish_rows":len(f),"habitat_rows":len(h),"recapture_rows":len(recap),"active_count_columns":active,
        "fish_source_years":sorted(f.year.unique().tolist()),"habitat_date_range":[str(h.Date.min()),str(h.Date.max())],
        "metadata_area_definitions":meta[meta.Header.astype(str).str.strip().str.lower().isin(["area","length","v"])][["Header","Definition"]].fillna("").to_dict("records"),
        "site_crosswalk":cross.to_dict("records"),"future_dry":sorted(dry),"published_expected_dry":[1,6,10],
        "final_flow_sites":list(REFUGE),"other_wet_sites":sorted(pools),"width_conflicts":multi,"missing_all_dry_widths":missing_dry,
        "habitat_sampling_mismatches":mismatch,"habitat_totals":{str(k):v for k,v in habitat_totals.to_dict("index").items()},
        "catch_totals":{str(k):v for k,v in catch_totals.to_dict("index").items()},
        "recapture_by_type_species":rc,"published_2024_total_catch":32973,
        "published_2024_red_shiner_by_visit":[3343,4081,10377,6780,5687],
        "published_2024_western_mosquitofish_by_visit":[69,91,371,472,1047],
        "published_area_ha_rounded":[4.1,3.7,2.5,.38],
        "scope":"Same single managed recession; catchability, local demographic change and movement confounded; poststratified unsampled habitat imputed only from same visit/habitat across sites; no inferential p-values."}
    record(out/"diagnostics.json",diag);emit("RIO_DIAGNOSTICS",diag)
    record(out/"focal_allocation_summary.json",summaries)
    # Bounded log primary result for all focal species; full sensitivity
    # table is in the artifact.
    compact={s:{e:[{k:r[k] for k in ("survey","total","relative_total","effective_sites","final_flow_share","future_dry_share","final_pool_share","area_ref_flow_share","baseline_density_ref_flow_share","retention_ref_flow_share","tv_baseline_density","tv_local_retention","loo_retention_closer","loo_comparable")} for r in rs] for e,rs in v.items()} for s,v in summaries.items()}
    emit("RIO_ALLOCATION",compact)
def tests():
    p=normal([1,1,0]);assert eff(p)==2
    assert tv(normal([1,0]),normal([0,1]))==1
    assert normal([0,0]) is None
    print("Area allocation algebra tests passed",flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path);p.add_argument("--raw",type=Path);p.add_argument("--self-test",action="store_true");p.add_argument("--acquire",action="store_true")
    arg=p.parse_args()
    if arg.self_test:tests()
    else:
        arg.out.mkdir(parents=True,exist_ok=True)
        if arg.acquire:acquire(arg.out/"source",arg.raw)
        run(arg.raw,arg.out)
