"""Freeze nationwide repeated fish events and audit exact-name trait coverage.
No ecological effect fitting or geographic snapping.
"""
import argparse,csv,hashlib,json,math
from collections import Counter,defaultdict
from pathlib import Path
import numpy as np
import pandas as pd
import requests
from federal_fish_flow import obtain_fish,pairs,rank,NAME,write
from federal_full_flow import MATRIX_SHA,add_metadata

TRAITS={
 "FISHMORPH_Database.csv":("https://rodare.hzdr.de/api/files/e751e174-235b-4ab3-89a6-682be3d30bc8/FISHMORPH_Database.csv","3ccac8902244dccf51b3050301df1dd0"),
 "FISHMORPH_Readme.csv":("https://rodare.hzdr.de/api/files/e751e174-235b-4ab3-89a6-682be3d30bc8/FISHMORPH_Readme.csv","5de12601b765ceac938bbb5f240a4e99")}
FIELDS=("MBl","BEl","VEp","REs","OGp","RMl","BLs","PFv","PFs","CPt")
def read(p):return json.loads(p.read_text())
def parse_csv(p):
    import io
    raw=p.read_bytes()
    for enc in ("utf-8-sig","cp1252","latin-1"):
        try:
            decoded=raw.decode(enc,errors="strict")
        except UnicodeDecodeError:
            continue
        # Preserve all bytes, including non-ASCII taxon-reference text.
        if decoded.encode(enc)!=raw and not (enc=="utf-8-sig" and decoded.encode("utf-8")==raw):
            continue
        f=io.StringIO(decoded,newline="")
        rr=csv.DictReader(f,dialect=csv.Sniffer().sniff(decoded[:8192],delimiters=",;\t"))
        rows=list(rr)
        if any(None in r for r in rows) or not rr.fieldnames:raise ValueError("Malformed CSV rows")
        print("TRAIT_CSV_ENCODING "+json.dumps({"file":p.name,"encoding":enc,"rows":len(rows),"columns":rr.fieldnames}),flush=True)
        return rows,list(rr.fieldnames),enc
    raise ValueError("CSV encoding unresolved")
def finite(x):
    try:return math.isfinite(float(x))
    except (ValueError,TypeError):return False
def frame(fish,west,out):
    df,receipt=obtain_fish(fish)
    if receipt["csv_sha256"]!=MATRIX_SHA or df.shape!=(6044,708):raise ValueError("Frozen fish matrix changed")
    taxa=[k for k in df if NAME.fullmatch(k)]
    a=df[taxa].apply(pd.to_numeric,errors="coerce").to_numpy(float)
    invalid=~np.isfinite(a).all(axis=1)
    if int(invalid.sum())!=7 or len(taxa)!=685:raise ValueError("Finite-value audit mismatch")
    clean=df.loc[~invalid].reset_index(drop=True)
    com=pd.to_numeric(clean.COMID,errors="coerce")
    ids=set(int(x) for x in com.dropna() if math.isfinite(x) and x==int(x))
    rows,rec=pairs(clean,ids)
    if len(rows)!=535 or len({r["comid"] for r in rows})!=157 or rec["eligible_fish_rows"]!=1930:
        raise ValueError("Nationwide audit mismatch")
    old=read(west/"candidate_frame.json")
    if len(old)!=86:raise ValueError("Western source frame mismatch")
    previous={rank(r):r for r in old};current={rank(r):r for r in rows}
    if not set(previous)<=set(current) or any(previous[k]!=current[k] for k in previous):
        raise ValueError("Western original cohort not reproduced")
    m=add_metadata(rows,df)
    west_reaches={r["comid"] for r in old}
    for r in m:r["previous_western_reach"]=r["comid"] in west_reaches
    if sum(r["previous_western_reach"] for r in m)!=86:raise ValueError("Western reach overlap discrepancy")
    # Unique public sample identifiers are sufficient for the selected
    # USGS electrofishing events; validate explicit identity again.
    lookup=defaultdict(list)
    for j,v in clean[clean.SampleMethod.eq("Shocking")&clean.Agency.eq("USGS")].iterrows():
        lookup[str(v.SampleID)].append(j)
    observed={};events={}
    for r in m:
        for t in (0,1):
            k=r[f"sample{t}"];hit=[]
            for j in lookup[k]:
                v=clean.loc[j]
                if str(v.CollectionDate)==r[f"date{t}"] and str(v.SiteNumber)==r["site"] and str(v.StudyReachName)==r["reach_name"] and str(v.ProjectLabel)==r["project"] and float(v.COMID)==r["comid"] and float(v.MethodEffort)==r[f"effort{t}"]:
                    hit.append(j)
            if len(hit)!=1:raise ValueError("National event identity ambiguous")
            present=pd.to_numeric(clean.loc[hit[0],taxa],errors="raise").to_numpy(float)>0
            sp=[k.replace("."," ") for k,b in zip(taxa,present) if b]
            e={"sample_id":k,"comid":r["comid"],"date":r[f"date{t}"],"species":sp}
            if k in events and events[k]!=e:raise ValueError("Sample identity conflict")
            events[k]=e
    for r in m:
        a,b=(set(events[r[f"sample{t}"]]["species"]) for t in (0,1))
        if (len(a),len(b),len(b-a),len(a-b))!=(r["richness0"],r["richness1"],r["gained"],r["lost"]):
            raise ValueError("Occurrence inventory did not reproduce archived counts")
    out.mkdir(parents=True,exist_ok=True)
    # JSON omits NA via add_metadata's strict converters.
    write(out/"national_frame.json",m)
    write(out/"national_events.json",list(events.values()))
    result={"matrix_sha256":MATRIX_SHA,"national_intervals":len(m),"national_reaches":157,"national_events":len(events),
            "previous_western_intervals":86,"previous_western_reaches":24,
            "unopened_reach_intervals":sum(not r["previous_western_reach"] for r in m),
            "unopened_reaches":len({r["comid"] for r in m if not r["previous_western_reach"]}),
            "ecoregions":dict(Counter(r["ecoregion"] for r in m)),"observed_species":len({s for v in events.values() for s in v["species"]}),
            "finite_source_frame":rec,"scope":"frozen fish matrix only, not a national hydrograph join"}
    write(out/"national_frame_receipt.json",result)
    print("NATIONAL_FRAME "+json.dumps(result,allow_nan=False),flush=True)
def traits(src,out):
    rr=read(src/"national_frame.json");ee=read(src/"national_events.json")
    out.mkdir(parents=True,exist_ok=True)
    hashes={}
    for name,(url,md5) in TRAITS.items():
        r=requests.get(url,timeout=(20,90));r.raise_for_status()
        b=r.content
        if hashlib.md5(b).hexdigest()!=md5:raise ValueError("FISHMORPH fingerprint mismatch: "+name)
        (out/name).write_bytes(b);hashes[name]={"md5":md5,"sha256":hashlib.sha256(b).hexdigest(),"bytes":len(b)}
    data,cols,enc=parse_csv(out/"FISHMORPH_Database.csv")
    hashes["FISHMORPH_Database.csv"]["encoding"]=enc
    cb,cbcols,cbenc=parse_csv(out/"FISHMORPH_Readme.csv")
    hashes["FISHMORPH_Readme.csv"]["encoding"]=cbenc
    print("FISHMORPH_CODEBOOK "+json.dumps({"columns":cbcols,"rows":cb},ensure_ascii=True),flush=True)
    write(out/"fishmorph_codebook.json",{"columns":cbcols,"rows":cb})
    if len(data)!=8342 or not {"Genus species","SpecCode",*FIELDS}<=set(cols):raise ValueError("FISHMORPH schema mismatch")
    # Keep only unambiguous exact binomial name entries. Duplicate names
    # remain unresolved, even if trait values happen to agree.
    by=defaultdict(list)
    for r in data:by[" ".join(r["Genus species"].strip().split())].append(r)
    unique={k:v[0] for k,v in by.items() if len(v)==1}
    allsp={s for e in ee for s in e["species"]}
    exact=allsp&set(unique)
    complete={s for s in exact if all(finite(unique[s][k]) for k in FIELDS)}
    ev={e["sample_id"]:set(e["species"]) for e in ee}
    def fraction(a,b):return len(a&b)/len(a) if a else None
    def describe(rows):
        ids={r[f"sample{t}"] for r in rows for t in (0,1)}
        u={s for k in ids for s in ev[k]}
        def counts(k):
            n=[fraction(ev[i],k) for i in ids if ev[i]]
            return {"species_covered":len(u&k),"species_total":len(u),"events":len(n),
                    "median_event_coverage":float(np.median(n)) if n else None,
                    "events_coverage_ge80pct":sum(v>=.8 for v in n),
                    "all_species_covered_events":sum(v==1 for v in n)}
        # Counts are descriptive feasibility, not selection of outcome
        # model or ranking species by drought sensitivity.
        return {"intervals":len(rows),"reaches":len({r["comid"] for r in rows}),
                "exact_name":counts(exact),"all_ten_numeric_traits":counts(complete),
                "intervals_both_endpoints_ge80pct_all_ten":sum(bool(ev[r["sample0"]]) and bool(ev[r["sample1"]]) and fraction(ev[r["sample0"]],complete)>=.8 and fraction(ev[r["sample1"]],complete)>=.8 for r in rows)}
    result={"doi":"10.14278/rodare.1316","source_files":hashes,"database_rows":len(data),"trait_columns":list(FIELDS),
            "duplicate_observed_names":sorted(s for s in allsp if len(by.get(s,[]))>1),
            "unmatched_observed_names":sorted(allsp-set(by)),
            "exact_name_observed_species":len(exact),"observed_species":len(allsp),
            "trait_numeric_coverage":{k:sum(finite(unique[s][k]) for s in exact) for k in FIELDS},
            "national":describe(rr),"previous_west":describe([r for r in rr if r["previous_western_reach"]]),
            "unopened_reaches":describe([r for r in rr if not r["previous_western_reach"]]),
            "scope":"exact-name linkage and numeric field audit only; no synonym guessing, trait functional interpretation, imputation, or trait-effect fit"}
    write(out/"national_trait_receipt.json",result)
    print("NATIONAL_TRAIT_RECEIPT "+json.dumps(result,allow_nan=False),flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--mode",choices=["frame","traits"],required=True)
    p.add_argument("--fish",type=Path);p.add_argument("--west",type=Path);p.add_argument("--source",type=Path);p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    if a.mode=="frame":frame(a.fish,a.west,a.out)
    else:traits(a.source,a.out)
