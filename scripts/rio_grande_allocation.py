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
    # All 60 duplicate-key rows in the receipt are from site 6, transects
    # 3,7,8, with the same collno but distinct verified dates/pump stages.
    # TPA20-062 has the missing first-point records. Use the independently
    # recorded stage/site/date, not a repaired raw collection number.
    require(len(dup)==60 and int(h.duplicated(keep=False).sum())==0,"Unexpected collection-number defect")
    require(set(dup.site)=={6} and set(dup.pumps)=={0,1} and set(dup.transect)=={3,7,8},"Unexpected duplicate identity")
    h["survey"]=5-h.pumps
    key=["survey","site","transect","point"]
    require(not h.duplicated(key).any(),"Unresolved duplicate stage/site/point")
    require(len(h.groupby(["survey","site"]))==40 and (h.groupby(["survey","site"]).size()==110).all(),"Incomplete stage/site visits")
    require(len(h.groupby(["survey","site","transect"]))==400,"Transect inventory")
    require(all(sorted(g.point.tolist())==list(range(1,12)) for _,g in h.groupby(["survey","site","transect"])),"Incomplete point inventory under corrected key")
    require((h.groupby(["survey","site"]).Date.nunique()==1).all(),"Inconsistent dates within habitat visit")
    f["habitat"]=cleanhab(f.habitat);h["hab"]=cleanhab(h.hab)
    require(set(f.habitat)<=set(H) and set(h.hab)<=set(H)|{"dry"},"Unrecognized habitat codes")
    require(np.isfinite(f.area).all() and (f.area>0).all(),"Invalid sampling area")
    require((abs(f.area-f.length*f.v)<=0.21).all(),"Seine area differs from length × width")
    require(np.isfinite(h.depth).all() and (h.depth>=0).all(),"Invalid depth")
    # Baseline survey 2 has 10 exact collection-number matches and no
    # observed numbering defect; use its one-to-one crosswalk only.
    bm=h[h.survey==2][["collno","site"]].drop_duplicates().rename(columns={"site":"site_id"})
    require(len(bm)==10 and bm.collno.nunique()==bm.site_id.nunique()==10,"Baseline habitat mapping")
    bf=f[f.survey==2].merge(bm,on="collno",how="left",validate="many_to_one")
    require(bf.site_id.notna().all(),"Baseline fish-habitat match")
    cross=bf[["site","site_id","rkm"]].drop_duplicates()
    require(len(cross)==10 and cross.site.nunique()==cross.site_id.nunique()==cross.rkm.nunique()==10,"Stable baseline site crosswalk")
    f=f.merge(cross,on=["site","rkm"],how="left",validate="many_to_one")
    require(f.site_id.notna().all(),"Unmapped fish site")
    f.site_id=f.site_id.astype(int)
    # Audit stage-specific exact collection matches and unmatched/suffixed
    # numbers. At later visits the stable baseline mapping, not collno,
    # defines the site. Exact matches may not contradict it.
    hmapping=h[["survey","site","collno"]].drop_duplicates().rename(columns={"site":"hab_site"})
    fmapping=f[f.survey.isin(STAGES)][["survey","site_id","collno"]].drop_duplicates()
    check=fmapping.merge(hmapping,on=["survey","collno"],how="left",validate="many_to_one")
    require(check.loc[check.hab_site.notna(),"site_id"].eq(check.loc[check.hab_site.notna(),"hab_site"]).all(),"Contradictory stage-specific collection match")
    join_diag={"corrected_key":key,"complete_site_visits":40,"complete_transects":400,
        "exact_stage_collection_matches":int(check.hab_site.notna().sum()),
        "nonexact_stage_collection_matches":json.loads(check[check.hab_site.isna()].to_json(orient="records")),
        "baseline_site_crosswalk":cross.to_dict("records"),
        "habitat_visits":json.loads(h.groupby(["survey","site"]).agg(date=("Date","first"),collections=("collno",lambda v:sorted(set(v)))).reset_index().to_json(orient="records",date_format="iso"))}
    record(out/"stage_site_join_receipt.json",join_diag);emit("RIO_STAGE_JOIN",join_diag)
    # All columns between DORCEP and COMMENTS are candidate count fields;
    # retain original codes, never merge taxonomic or life-stage categories.
    sp=list(f.columns[f.columns.get_loc("DORCEP"):f.columns.get_loc("COMMENTS")])
    require(set(FOCAL)<=set(sp),"Missing species code")
    require(np.isfinite(f[sp].to_numpy()).all() and (f[sp]>=0).all().all() and np.equal(f[sp],np.trunc(f[sp])).all().all(),"Invalid count")
    active=[s for s in sp if f[s].sum()>0]
    # Independent biological endpoint: area of seine actually sampled
    # is complete, even if some habitat transect widths are missing.
    # Separate actual zero catches at sampled sites from unsampled sites.
    counts=f.groupby(["survey","site_id"],sort=True)[["area",*active]].sum().reset_index()
    rec=[]
    for (t,i),g in h.groupby(["survey","site"],sort=True):
        q=counts[(counts.survey==t)&(counts.site_id==i)]
        wet=int((g.hab!="dry").sum())
        rec.append({"survey":int(t),"site":int(i),"wet_points":wet,
            "habitat_point_counts":g.hab.value_counts().to_dict(),
            "sampled":bool(len(q)),"seined_m2":float(q.area.iloc[0]) if len(q) else None})
    pdiag=[]
    for (t,i,k),g in h.groupby(["survey","site","transect"],sort=True):
        v=g.wetted.dropna().to_numpy(float)
        pdiag.append({"survey":int(t),"site":int(i),"transect":int(k),
            "widths":v.tolist(),"width_points":g.loc[g.wetted.notna(),"point"].tolist(),
            "wet_points":int((g.hab!="dry").sum()),"habitat_counts":g.hab.value_counts().to_dict(),
            "depth_max":float(g.depth.max())})
    wd=pd.DataFrame(pdiag)
    missing=[v for v in pdiag if not v["widths"] and v["wet_points"]>0]
    width_audit={"wet_width_missing":missing,"width_missing_all_dry":[v for v in pdiag if not v["widths"] and v["wet_points"]==0],
        "multiple_width_values":[v for v in pdiag if len(v["widths"])>1],
        "site_visits":rec,
        "width_by_stage_site":[{"survey":int(t),"site":int(i),"transects":json.loads(g.to_json(orient="records"))} for (t,i),g in wd.groupby(["survey","site"]) if any(not v for v in g.widths)]}
    record(out/"width_audit.json",width_audit)
    emit("RIO_WIDTH_AUDIT",{k:v for k,v in width_audit.items() if k!="width_by_stage_site"})
    # CPUE at unchanged site coordinates: not a population abundance
    # estimator. A dry unsampled site is not assigned a density of zero.
    effort=[]
    for sp0 in FOCAL:
        if sp0 not in active:continue
        b=counts[counts.survey==2].set_index("site_id")
        for t in STAGES:
            g=counts[counts.survey==t].set_index("site_id")
            common=b.index.intersection(g.index)
            cp0=(b.loc[common,sp0]/b.loc[common,"area"]).to_numpy(float)
            cp=(g.loc[common,sp0]/g.loc[common,"area"]).to_numpy(float)
            ratio=float(cp.mean()/cp0.mean()) if cp0.mean()>0 else None
            effort.append({"species":sp0,"survey":int(t),"matched_sites":len(common),
                "site_ids":common.tolist(),"catch":int(g[sp0].sum()),"seined_m2":float(g.area.sum()),
                "mean_site_density":float(cp.mean()),"baseline_mean_site_density":float(cp0.mean()),
                "density_ratio":ratio,"sites_density_increased":int((cp>cp0).sum()),
                "sites_density_decreased":int((cp<cp0).sum()),"density_allocation_tv":tv(normal(cp0),normal(cp))})
    recap_rc={}
    for (typ,species),g in recap.groupby(["type","species"]):
        v=g.distance.to_numpy(float)
        require(np.isfinite(v).all(),"Missing recapture distance")
        recap_rc[str(typ)+"/"+str(species)]={"events":len(g),"within_0_5_recorded_distance_units":int((abs(v)<=.5).sum()),"median_abs_distance":float(np.median(abs(v))),"max_abs_distance":float(abs(v).max())}
    effort_result={"site_matched_cpue":effort,"recapture_by_type_species":recap_rc,
        "scope":"Area of seine hauls is observed; density only among sampled sites, no abundance or inferred migration."}
    record(out/"effort_only_results.json",effort_result);emit("RIO_EFFORT_ONLY",effort_result)
    # Width unknown is not zero. If there are missing wet transects,
    # retain the receipt and stop the full-area analysis. Do not impute
    # before the magnitude and location of missingness are reviewed.
    # Frozen after source QC, before inspection of any area-adjusted
    # allocation: remove whole sites 7 (missing baseline widths), 3
    # (ambiguous vector of ten widths in one transect), 9 (final all-dry
    # habitat despite positive fish effort). Never impute width or call
    # these sites dry. This is a restricted-support sensitivity only.
    require({(v["survey"],v["site"],v["transect"]) for v in missing}=={(2,7,5),(2,7,6)},"Missing width inventory changed")
    conflicts=[v for v in pdiag if len(set(v["widths"]))>1]
    require({(v["survey"],v["site"],v["transect"]) for v in conflicts}=={(4,3,1)},"Ambiguous width inventory changed")
    bad_wetness={(v["survey"],v["site"]) for v in rec if v["wet_points"]==0 and v["sampled"]}
    require(bad_wetness=={(5,9)},"Fish/habitat wetness mismatch inventory changed")
    excluded={3,7,9}
    keep_sites=sorted(set(range(1,11))-excluded)
    h=h[h.site.isin(keep_sites)].copy()
    # Full effort-only results above remain unchanged. Restrict area
    # comparison to identical seven locations in all four visits.
    f=f[f.site_id.isin(keep_sites)].copy()
    support={"status":"RESTRICTED_QC_SENSITIVITY_ONLY","excluded_sites":sorted(excluded),"included_sites":keep_sites,
        "reason":"site 7 baseline wet width missing; site 3 visit 4 ambiguous widths; site 9 visit 5 habitat all dry but fish sampled",
        "full_panel_area_status":"NOT_EVALUABLE"}
    record(out/"area_common_support.json",support);emit("RIO_AREA_COMMON_SUPPORT",support)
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
    require(len(w)==280,"Restricted transect inventory")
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
    # The fish dry code is recorded at haul level, not an invariant
    # site-level connectivity measurement. A site may contain both
    # flowing and isolated-pool hauls. Preserve that category; do not
    # discard further sites or force a binary classification.
    final_f=f[f.survey==5]
    wetstatus={int(i):set(g.dry.astype(str).str.strip().str.lower()) for i,g in final_f.groupby("site_id")}
    require(all(v and v<={"flow","ip"} for v in wetstatus.values()),"Unexpected final haul wetness code")
    flow_only={i for i,v in wetstatus.items() if v=={"flow"}}
    mixed={i for i,v in wetstatus.items() if v=={"flow","ip"}}
    pools={i for i,v in wetstatus.items() if v=={"ip"}}
    flow=flow_only|mixed
    require(set(a.site_id)==set(keep_sites),"Restricted site frame changed")
    class_ok=not(dry&set(wetstatus)) and dry|flow|pools==set(keep_sites)
    wet_receipt={"flow_only_haul_sites":sorted(flow_only),"mixed_haul_sites":sorted(mixed),
        "isolated_only_haul_sites":sorted(pools),"zero_measured_area_sites":sorted(dry),
        "site_haul_counts":[{"site":int(i),"codes":g.dry.value_counts().to_dict(),
            "seined_area_by_code":g.groupby("dry").area.sum().to_dict()} for i,g in final_f.groupby("site_id")],
        "site_area_rows":json.loads(a.to_json(orient="records")),
        "site_area_vs_sampling_consistent":bool(class_ok),
        "scope":"Haul codes describe sampling locations, not verified whole-site connectivity. Any-flow includes mixed sites."}
    record(out/"restricted_wetness_receipt.json",wet_receipt);emit("RIO_RESTRICTED_WETNESS",wet_receipt)
    require(class_ok,"Restricted site measured-area/sampling mismatch")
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
    record(out/"habitat_sampling_support.json",mismatch);emit("RIO_HABITAT_SUPPORT",mismatch)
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
                "area_m2":row.area_total,"paired_area_m2":row.area_paired,"simple":simple,"poststratified":weighted if unresolved_area==0 else None,
                "paired_poststratified":paired if unresolved_area==0 else None,
                "imputed_m2":imputed_area,"unresolved_m2":unresolved_area})
    z=pd.DataFrame(rowlist);z.to_csv(out/"species_site_visit.csv",index=False)
    site_stats=[];summaries={}
    for s in active:
        ss=z[z.species==s].sort_values(["survey","site"])
        baseline=ss[ss.survey==2].sort_values("site")
        for estimator in ("catch","simple","poststratified","paired_poststratified"):
            area_col="paired_area_m2" if estimator=="paired_poststratified" else "area_m2"
            b=baseline[estimator].to_numpy(float);ab=baseline[area_col].to_numpy(float)
            bnorm=normal(b)
            for t in STAGES:
                q=ss[ss.survey==t].sort_values("site");n=q[estimator].to_numpy(float);ar=q[area_col].to_numpy(float)
                p=normal(n);area_ref=normal(ar)
                density_ref=normal(np.divide(b,ab,out=np.zeros_like(b),where=ab>0)*ar)
                retain_ref=normal(b*(ar>0))
                idx=q.site.isin(flow).to_numpy();idy=q.site.isin(dry).to_numpy();idz=q.site.isin(pools).to_numpy();idm=q.site.isin(mixed).to_numpy();idf=q.site.isin(flow_only).to_numpy()
                share=lambda r,i:None if r is None else float(r[i].sum())
                arow={"survey":t,"species":s,"estimator":estimator,"total":float(n.sum()) if np.isfinite(n).all() else None,
                    "relative_total":float(n.sum()/b.sum()) if np.isfinite(n).all() and np.isfinite(b).all() and b.sum()>0 else None,
                    "effective_sites":eff(p),"area_effective_sites":eff(area_ref),"final_flow_share":share(p,idx),
                    "future_dry_share":share(p,idy),"final_pool_share":share(p,idz),
                    "final_flow_only_share":share(p,idf),"final_mixed_share":share(p,idm),
                    "area_ref_flow_share":share(area_ref,idx),"baseline_density_ref_flow_share":share(density_ref,idx),
                    "retention_ref_flow_share":share(retain_ref,idx),
                    "tv_baseline_allocation":tv(p,bnorm),"tv_uniform_density":tv(p,area_ref),
                    "tv_baseline_density":tv(p,density_ref),"tv_local_retention":tv(p,retain_ref)}
                # Leave-one-site-out robustness of reference comparison,
                # only comparing valid normalized allocations.
                loo=[]
                for j in range(len(keep_sites)):
                    keep=np.arange(len(keep_sites))!=j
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
        "final_any_flow_haul_sites":sorted(flow),"final_flow_only_haul_sites":sorted(flow_only),"final_mixed_haul_sites":sorted(mixed),"published_expected_final_flow":list(REFUGE),"isolated_only_haul_sites":sorted(pools),"stage_site_join":join_diag,"width_conflicts":multi,"missing_all_dry_widths":missing_dry,
        "habitat_sampling_mismatches":mismatch,"habitat_totals":{str(k):v for k,v in habitat_totals.to_dict("index").items()},
        "catch_totals":{str(k):v for k,v in catch_totals.to_dict("index").items()},
        "recapture_by_type_species":rc,"published_2024_full_panel_total_catch_not_comparable":32973,
        "published_2024_full_panel_red_shiner_by_visit_not_comparable":[3343,4081,10377,6780,5687],
        "published_2024_full_panel_western_mosquitofish_by_visit_not_comparable":[69,91,371,472,1047],
        "published_full_panel_area_ha_rounded_not_comparable":[4.1,3.7,2.5,.38],
        "area_common_support":support,"wetness_receipt":{k:v for k,v in wet_receipt.items() if k!="site_area_rows"},"imputation_support_by_visit":json.loads(z.drop_duplicates(["survey","site"]).groupby("survey")[["area_m2","imputed_m2","unresolved_m2"]].sum().reset_index().to_json(orient="records")),"scope":"Restricted seven-site sensitivity only; not full reach. Catchability, local demographic change and movement confounded; unsampled habitat rate borrowed only from same visit/habitat across retained sites; no inferential p-values."}
    record(out/"diagnostics.json",diag);emit("RIO_DIAGNOSTICS",diag)
    record(out/"focal_allocation_summary.json",summaries)
    # Bounded log primary result for all focal species; full sensitivity
    # table is in the artifact.
    compact={s:{e:[{k:r[k] for k in ("survey","total","relative_total","effective_sites","final_flow_share","future_dry_share","final_pool_share","final_flow_only_share","final_mixed_share","area_ref_flow_share","baseline_density_ref_flow_share","retention_ref_flow_share","tv_baseline_density","tv_local_retention","loo_retention_closer","loo_comparable")} for r in rs] for e,rs in v.items()} for s,v in summaries.items()}
    emit("RIO_ALLOCATION",compact)
    # Explicit named site trajectories for the two common taxa, all stages.
    common=z[z.species.isin(["CYPLUT","GAMAFF"])].copy()
    emit("RIO_COMMON_SITE_TRAJECTORIES",json.loads(common.to_json(orient="records")))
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
