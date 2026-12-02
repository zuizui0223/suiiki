"""Outcome-blind fish survey feasibility audit before any water-graph fit.

Only recorded detections/observed events; no absence or movement claim.
"""
import argparse,csv,gzip,hashlib,json,math,re
from collections import Counter,defaultdict
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree

R=6371.0088
def xyz(lon,lat):
    p,q=np.radians([lon,lat]);return [np.cos(q)*np.cos(p),np.cos(q)*np.sin(p),np.sin(q)]
def valid_species(s):
    return bool(re.fullmatch(r"[A-Z][a-zA-Z-]+ [a-z][a-zA-Z-]+",s)) and s.split()[1].lower() not in {"sp","spp","cf","aff","indet","unknown"}
def number(x):
    try:
        v=float(x);return v if math.isfinite(v) else None
    except (ValueError,TypeError):return None
def integer(x):
    v=number(x);return int(v) if v is not None and v==int(v) else None
def canon(s):return " ".join(s.replace("_"," ").strip().split())
def open_csv(p):
    return gzip.open(p,"rt",encoding="utf-8-sig",newline="") if p.suffix==".gz" else p.open(encoding="utf-8-sig",newline="")
def trait_panel(folder):
    p=folder/"FISHMORPH_Database.csv"
    if not p.exists():return {"status":"not_acquired"},set()
    if hashlib.md5(p.read_bytes()).hexdigest()!="3ccac8902244dccf51b3050301df1dd0":raise ValueError("FISHMORPH fingerprint mismatch")
    with p.open(encoding="utf-8-sig",errors="replace",newline="") as f:
        sample=f.read(8192);f.seek(0)
        dialect=csv.Sniffer().sniff(sample,delimiters=",;\t")
        reader=csv.DictReader(f,dialect=dialect);rows=list(reader)
    schema=list(reader.fieldnames or [])
    names={re.sub(r"[^a-z0-9]","",k.lower()):k for k in schema}
    candidates=[k for k in schema if "species" in k.lower() or "binomial" in k.lower() or "scientific" in k.lower()]
    def name(r):
        for k in candidates:
            v=canon(r.get(k) or "")
            if valid_species(v):return v
        if "genus" in names and "species" in names:
            return canon(r[names["genus"]]+" "+r[names["species"]])
        return ""
    sp={name(r) for r in rows};sp={s for s in sp if valid_species(s)}
    return {"status":"acquired","rows":len(rows),"species_parsed":len(sp),"schema":schema,"md5":hashlib.md5(p.read_bytes()).hexdigest()},sp

def run(src,out):
    out.mkdir(parents=True,exist_ok=True);traits,trait_species=trait_panel(src)
    result={"status":"feasibility_only","source":"BioTIME v2.0 frozen release 2025-04-15","traits":traits,"exclusions":Counter()}
    groups=defaultdict(lambda:defaultdict(lambda:defaultdict(lambda:{"species":set(),"samples":set()})))
    total=0;species=set();resolution=Counter();month_counts=Counter()
    with open_csv(src/"fish_records.csv.gz") as f:
        for r in csv.DictReader(f):
            total+=1
            resolution[r.get("resolution","")]+=1
            st=r["study"];year=integer(r["year"]);month=integer(r["month"])
            lat=number(r["lat"]);lon=number(r["lon"]);sp=canon(r["species"])
            if year is None or month is None or not 1<=month<=12:
                result["exclusions"]["missing_month"]+=1;continue
            if lat is None or lon is None or not (-60<lat<80 and -180<=lon<180):
                result["exclusions"]["invalid_coordinates"]+=1;continue
            if not valid_species(sp):
                result["exclusions"]["non_binomial"]+=1;continue
            a,b=number(r["abundance"]),number(r["biomass"])
            if not ((a is not None and a>0) or (b is not None and b>0)):
                result["exclusions"]["no_positive_count_or_biomass"]+=1;continue
            # Keep exact original station coordinates (no location snapping).
            monthidx=12*year+month-1;site=(lat,lon)
            z=groups[st][site][monthidx];z["species"].add(sp)
            if r["sample"] not in ("","NA"):z["samples"].add(r["sample"])
            species.add(sp);month_counts[str(year)]+=1
    candidates=[];by_study={}
    for st,ss in sorted(groups.items()):
        sites=sorted(ss);sp={x for m in ss.values() for v in m.values() for x in v["species"]}
        nmonths=sum(len(m) for m in ss.values())
        z={"sites":len(sites),"site_months_positive":nmonths,"species":len(sp),
           "trait_species_exact":len(sp&trait_species),"candidate_ordered_site_time_pairs":0,
           "unique_target_intervals":0,"candidate_species_pair_intervals":0,"candidate_species_new_detections":0,
           "candidate_species_not_redetected":0}
        intervals=set()
        if len(sites)>=2:
            coords=np.asarray([xyz(lon,lat) for lat,lon in sites]);tree=cKDTree(coords)
            pairs=sorted(tree.query_pairs(2*math.sin(25/(2*R))))
            for i,j in pairs:
                distance=2*R*math.asin(min(1,np.linalg.norm(coords[i]-coords[j])/2))
                if distance<.15:continue
                for i1,j1 in ((i,j),(j,i)):
                    s,t=sites[i1],sites[j1]
                    # At t0 both stations sampled; target sampled again t1.
                    # Require 2–5 month separation (3–6 layers); stay within
                    # one Landsat processing edition. Missing fish events are not zeros.
                    for t0 in sorted(ss[s].keys()&ss[t].keys()):
                        for t1 in sorted(ss[t]):
                            if not 2<=t1-t0<=5:continue
                            if t0//12<=2021<t1//12:continue
                            eligible_species=ss[s][t0]["species"]-ss[t][t0]["species"]
                            gained=eligible_species&ss[t][t1]["species"]
                            intervals.add((t,t0,t1))
                            z["candidate_species_pair_intervals"]+=len(eligible_species)
                            z["candidate_species_new_detections"]+=len(gained)
                            z["candidate_species_not_redetected"]+=len(eligible_species-gained)
                            rec={"study":st,"source_lat":s[0],"source_lon":s[1],"target_lat":t[0],"target_lon":t[1],
                                 "t0_year":t0//12,"t0_month":t0%12+1,"t1_year":t1//12,"t1_month":t1%12+1,
                                 "distance_km":distance,
                                 "source_t0_species":len(ss[s][t0]["species"]),
                                 "target_t0_species":len(ss[t][t0]["species"]),
                                 "target_t1_species":len(ss[t][t1]["species"]),
                                 "source_candidate_species":len(eligible_species),
                                 "newly_detected_at_target":len(gained),
                                 "source_t0_sample_ids":len(ss[s][t0]["samples"]),
                                 "target_t0_sample_ids":len(ss[t][t0]["samples"]),
                                 "target_t1_sample_ids":len(ss[t][t1]["samples"])}
                            candidates.append(rec);z["candidate_ordered_site_time_pairs"]+=1
        z["unique_target_intervals"]=len(intervals)
        by_study[st]=z
    result.update({"input_rows":total,"studies_with_valid_positive_month_records":len(groups),
                   "valid_species":len(species),"trait_exact_name_overlap":len(species&trait_species),
                   "taxonomy_resolution_counts":dict(resolution),"valid_records_by_year":dict(month_counts),
                   "candidate_species_pair_intervals":sum(z["candidate_species_pair_intervals"] for z in by_study.values()),
                   "candidate_species_new_detections":sum(z["candidate_species_new_detections"] for z in by_study.values()),
                   "unique_target_intervals_within_study":sum(z["unique_target_intervals"] for z in by_study.values()),
                   "candidate_ordered_site_time_pairs":len(candidates),
                   "candidate_studies":sum(z["candidate_ordered_site_time_pairs"]>0 for z in by_study.values()),
                   "by_study":by_study,
                   "scope":"candidate sample alignment only; survey protocols, effort, site precision, freshwater classification, temporal direction, and species nondetection still require audit"})
    (out/"fish_feasibility.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    if candidates:
        with (out/"candidate_pairs.csv").open("w",newline="") as f:
            w=csv.DictWriter(f,fieldnames=list(candidates[0]));w.writeheader();w.writerows(candidates)
    print("FISH_FEASIBILITY "+json.dumps({k:v for k,v in result.items() if k!="by_study"},allow_nan=False),flush=True)
    print("FISH_STUDIES "+json.dumps(by_study,allow_nan=False),flush=True)
    if total>0 and not species:raise RuntimeError("Taxonomic extraction produced no valid binomials; not evaluable")

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--input",type=Path,required=True);p.add_argument("--out",type=Path,required=True)
    a=p.parse_args();run(a.input,a.out)
