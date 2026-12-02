"""Audit study methods and candidate structure using the archived BioTIME files.
No automatic claim that metadata is sufficient for inference, no author/contact fields.
"""
import argparse,csv,json,math
from collections import Counter,defaultdict
from pathlib import Path
from statistics import median

FIELDS=("TITLE","HABITAT","GRAIN_SIZE_TEXT","AREA_SQ_KM","METHODS","SUMMARY_METHODS",
        "LOC_ADDED","DATES_CHANGED","ABUNDANCE_TYPE","BIOMASS_TYPE","SAMPLE_DESC_NAME",
        "AB_BIO","WEB_LINK","DATA_SOURCE","PERMISSIONS","TREATMENT","TREAT_COMMENTS")
def read_csv(p):
    with p.open(encoding="utf-8-sig",newline="") as f:return list(csv.DictReader(f))
def main(src,out):
    meta={r["STUDY_ID"]:r for r in read_csv(src/"fish_study_metadata.csv")}
    rows=read_csv(src/"candidate_pairs.csv")
    receipt=json.loads((src/"fish_feasibility.json").read_text())
    if len(rows)!=receipt["candidate_ordered_site_time_pairs"]:raise ValueError("Candidate count differs")
    groups=defaultdict(list)
    for r in rows:
        groups[r["study"]].append(r)
    if len(groups)!=receipt["candidate_studies"]:raise ValueError("Study count differs")
    summaries={}
    for study,rr in sorted(groups.items()):
        if study not in meta:raise ValueError("Missing study metadata: "+study)
        m={k:(v or "").strip() for k,v in meta[study].items() if k}
        target=defaultdict(list)
        for r in rr:
            key=tuple(r[k] for k in ("target_lat","target_lon","t0_year","t0_month","t1_year","t1_month"))
            target[key].append(r)
        eligible=[r for r in rr if int(r["source_candidate_species"])>0 and
          all(int(r[k])>0 for k in ("source_t0_sample_ids","target_t0_sample_ids","target_t1_sample_ids"))]
        te=defaultdict(list)
        for r in eligible:te[tuple(r[k] for k in ("target_lat","target_lon","t0_year","t0_month","t1_year","t1_month"))].append(r)
        # Identical target interval should always have the same target sample count.
        for x in target.values():
            for f in ("target_t0_species","target_t1_species","target_t0_sample_ids","target_t1_sample_ids"):
                if len({r[f] for r in x})!=1:raise ValueError("Inconsistent target event counts")
        samples=[(int(r[0]["target_t0_sample_ids"]),int(r[0]["target_t1_sample_ids"])) for r in te.values()]
        distances=[float(r["distance_km"]) for r in eligible]
        durations=Counter(12*(int(r["t1_year"])-int(r["t0_year"]))+int(r["t1_month"])-int(r["t0_month"]) for r in eligible)
        summaries[study]={"metadata":{k:m.get(k,"")[:1200] for k in FIELDS},
             "source_pairs":len(rr),"target_intervals":len(target),
             "eligible_source_pairs":len(eligible),"eligible_target_intervals":len(te),
             "distinct_target_coordinates":len({k[:2] for k in te}),
             "sources_per_target_interval_median":median([len(v) for v in te.values()]) if te else None,
             "source_target_distance_km_median":median(distances) if distances else None,
             "lag_months_counts":dict(durations),
             "target_intervals_equal_sample_id_count":sum(a==b for a,b in samples),
             "target_intervals_single_sample_id_both":sum(a==b==1 for a,b in samples),
             "target_intervals_min_sample_id_count":min((min(a,b) for a,b in samples),default=None),
             "target_intervals_max_sample_id_count":max((max(a,b) for a,b in samples),default=None),
             "interpretation":"Sample ID counts are proxies only, not actual gear effort. Metadata field values require study-specific interpretation."}
    result={"source_run":46893270693,"studies":len(groups),"candidate_pairs":len(rows),
           "unique_target_intervals":sum(v["target_intervals"] for v in summaries.values()),
           "eligible_target_intervals":sum(v["eligible_target_intervals"] for v in summaries.values()),
           "studies_detail":summaries,"scope":"metadata and repeated-event feasibility; no inference or automatic inclusion"}
    out.mkdir(parents=True,exist_ok=True)
    (out/"study_audit.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print("FISH_STUDY_AUDIT "+json.dumps({**result,"studies_detail":{k:{**v,"metadata":{f:x[:300] for f,x in v["metadata"].items() if f in ("TITLE","HABITAT","GRAIN_SIZE_TEXT","SUMMARY_METHODS","LOC_ADDED","DATES_CHANGED","ABUNDANCE_TYPE","SAMPLE_DESC_NAME")}} for k,v in summaries.items()}},allow_nan=False),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--input",type=Path);p.add_argument("--out",type=Path)
    a=p.parse_args();main(a.input,a.out)
