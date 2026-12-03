"""Audit frozen nationwide fish matrix before selecting a macroecological cohort.
No outcomes used to choose a new cohort. Report sequential attrition and protocol risks.
"""
import argparse,csv,hashlib,json,re
from pathlib import Path
from collections import Counter
import numpy as np
import pandas as pd
REQ=("Agency","SampleID","ProjectLabel","SiteNumber","StudyReachName","CollectionDate","COMID",
     "SampleTypeCode","SampleMethod","MethodEffort","MethodEffort_units","FishCollection")
NAME=re.compile(r"^[A-Z][a-zA-Z-]+\.[a-z][a-z-]+$")
SHA="6446bdb85b44d85f0882abe356f014db6c43adbe3e158175c69e1098d367c8d8"
def write(p,x):p.write_text(json.dumps(x,indent=2,allow_nan=False)+"\n")
def counts(s):
    return {str(k):int(v) for k,v in s.value_counts(dropna=False).items()}
def run(src,out):
    p=src/"fish.csv";receipt=json.loads((src/"fish_source.json").read_text())
    if hashlib.sha256(p.read_bytes()).hexdigest()!=SHA or receipt["csv_sha256"]!=SHA:
        raise ValueError("Frozen matrix mismatch")
    df=pd.read_csv(p,dtype={k:"string" for k in REQ if k not in ("COMID","MethodEffort")},low_memory=False)
    if df.shape!=(6044,708) or not set(REQ)<=set(df):raise ValueError("Matrix schema mismatch")
    taxa=[k for k in df if NAME.fullmatch(k)]
    # This is the original lexical selection, not reconciliation of species names.
    # Inspect all excluded columns and any explicitly ambiguous genus-level labels.
    possible_taxa=list(df.columns[23:])
    ambiguous=[k for k in taxa if k.split(".")[1].lower() in ("sp","spp","species","cf","aff","indet","unknown","unidentified")]
    a=df[taxa].apply(pd.to_numeric,errors="coerce")
    bad=a.isna().any(axis=1)|(a<0).any(axis=1)|(~np.isfinite(a)).any(axis=1)
    com=pd.to_numeric(df.COMID,errors="coerce");eff=pd.to_numeric(df.MethodEffort,errors="coerce")
    dates=pd.to_datetime(df.CollectionDate,format="%Y-%m-%d",errors="coerce")
    status=df.FishCollection.isin(["Fish Collected","No Fish Collected"])
    stages=[("species_matrix_valid",~bad),("integer_comid",com.notna()&com.mod(1).eq(0)),
      ("iso_sampling_date",dates.notna()),("positive_effort",eff.gt(0)),("shocking",df.SampleMethod.eq("Shocking")),
      ("all_required_metadata_nonmissing",df[list(REQ)].notna().all(axis=1)),("documented_collection_status",status)]
    good=pd.Series(True,index=df.index);attr=[]
    for k,v in stages:
        v=v.fillna(False);before=int(good.sum());good &= v
        attr.append({"stage":k,"before":before,"after":int(good.sum()),"excluded":before-int(good.sum()),
                     "by_agency":counts(df.loc[good,"Agency"])})
    q=df.loc[good].copy();q["comid_int"]=com[good].astype("int64");q["date"]=dates[good];q["eff"]=eff[good]
    q["src_idx"]=np.flatnonzero(good.to_numpy(dtype=bool))
    q["length"]=pd.to_numeric(q["ReachLengthFished_m"],errors="coerce")
    q["width"]=pd.to_numeric(q["PredictedWettedWidth_m"],errors="coerce")
    group=["Agency","ProjectLabel","SiteNumber","StudyReachName","comid_int","SampleTypeCode","MethodEffort_units"]
    # Match the frozen primary group definition; no relaxing project or reach.
    # Report duplicate IDs rather than manufacturing independent samples.
    result={"matrix_sha256":SHA,"matrix_rows":len(df),"matrix_columns":len(df.columns),
       "taxa_lexically_selected":len(taxa),"lexically_ambiguous_selected":ambiguous,
       "taxon_columns_not_selected":[k for k in possible_taxa if k not in taxa],
       "missing_required_by_field":{k:int(df[k].isna().sum()) for k in REQ},
       "sample_method":counts(df.SampleMethod),"sample_type":counts(df.SampleTypeCode),
       "collection_status":counts(df.FishCollection),"attrition":attr,
       "sampleid_duplicate_rows_after_filter":int(q.SampleID.duplicated(keep=False).sum()),
       "agency_sampleid_duplicate_rows_after_filter":int(q.duplicated(["Agency","SampleID"],keep=False).sum()),
       "eligible_events":len(q),"eligible_comids":int(q.comid_int.nunique()),
       "eligible_reaches_by_agency":{str(k):int(g.comid_int.nunique()) for k,g in q.groupby("Agency")},
       "eligible_date_range":[str(q.date.min().date()),str(q.date.max().date())] if len(q) else None,
       "eligible_sampled_length_available":int(q.length.gt(0).sum()),"eligible_predicted_width_available":int(q.width.gt(0).sum()),
       "fish_status_inconsistent_rows":int(((df.FishCollection.eq("No Fish Collected").fillna(False))&(a.gt(0).any(axis=1))).sum())}
    def panel(gg):
        ex=Counter();candidate=[];repeat_groups=0
        for _,g in gg.groupby(group,sort=True):
            ex["same_date_ambiguous_events"]+=int(g.date.duplicated(keep=False).sum())
            g=g[~g.date.duplicated(keep=False)].sort_values("date")
            if len(g)>=2:repeat_groups+=1
            rr=list(g.itertuples(index=False))
            for x,y in zip(rr,rr[1:]):
                ex["adjacent_pairs"]+=1
                lag=(y.date-x.date).days
                if not 180<=lag<=1827:ex["lag_outside_180_1827"]+=1;continue
                season=abs(x.date.dayofyear-y.date.dayofyear);season=min(season,366-season)
                if season>30:ex["different_season"]+=1;continue
                if max(x.eff,y.eff)/min(x.eff,y.eff)>2:ex["effort_ratio_over_2"]+=1;continue
                candidate.append({"comid":int(x.comid_int),"ecoregion":str(x.NARS_Ecoregion),
                                  "project":str(x.ProjectLabel),"length_both":bool(x.length>0 and y.length>0),
                                  "length_ratio_le2":bool(x.length>0 and y.length>0 and max(x.length,y.length)/min(x.length,y.length)<=2)})
        return {"groups_with_repeat_events":repeat_groups,"candidate_intervals":len(candidate),
                "candidate_comids":len({x["comid"] for x in candidate}),
                "candidate_ecoregions":dict(Counter(x["ecoregion"] for x in candidate)),
                "candidate_project_count":len({x["project"] for x in candidate}),
                "both_sampled_lengths_available":sum(x["length_both"] for x in candidate),
                "sampled_length_ratio_le2":sum(x["length_ratio_le2"] for x in candidate),
                "exclusions_and_denominators":dict(ex)}
    result["nationwide_original_pair_rules"]=panel(q)
    result["by_agency"]={str(k):panel(g) for k,g in q.groupby("Agency")}
    result["scope"]="nationwide pre-hydrology feasibility; no biological regression; exact lexical taxonomy and original strict project/reach grouping, not proof of survey comparability"
    out.mkdir(parents=True,exist_ok=True);write(out/"federal_matrix_audit.json",result)
    print("FEDERAL_MATRIX_AUDIT "+json.dumps(result,allow_nan=False),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--input",type=Path,required=True);p.add_argument("--out",type=Path,required=True);a=p.parse_args();run(a.input,a.out)
