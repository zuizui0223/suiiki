"""Recover exact morphology linkage without requiring a rectangular readme."""
import argparse,hashlib,json,math
from pathlib import Path
from collections import defaultdict
import numpy as np
import requests
from federal_national_frame import TRAITS,FIELDS,parse_csv,finite,read,write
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
    raw=(out/"FISHMORPH_Readme.csv").read_bytes()
    for cbenc in ("utf-8-sig","cp1252","latin-1"):
        try: cb=raw.decode(cbenc,errors="strict");break
        except UnicodeDecodeError:continue
    hashes["FISHMORPH_Readme.csv"]["encoding"]=cbenc
    # Published readme is not a rectangular table. Preserve decoded text,
    # do not force delimiters or infer column definitions from abbreviations.
    write(out/"fishmorph_codebook.json",{"encoding":cbenc,"text":cb})
    print("FISHMORPH_CODEBOOK_TEXT "+json.dumps(cb,ensure_ascii=True),flush=True)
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
    write(out/"national_trait_values.json",{"source_doi":"10.14278/rodare.1316","fields":list(FIELDS),"species":{s:{k:float(unique[s][k]) if finite(unique[s][k]) else None for k in FIELDS} for s in sorted(exact)}})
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
    p=argparse.ArgumentParser();p.add_argument("--source",type=Path,required=True);p.add_argument("--out",type=Path,required=True);a=p.parse_args();traits(a.source,a.out)
