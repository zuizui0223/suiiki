"""Public, direct individual tracking data receipt.
Do not infer direction from a distance-to-home variable; inspect source definitions.
Archive only aggregate schema and source fingerprints; no raw redistribution."""
import argparse,csv,hashlib,io,json,re
from pathlib import Path
from collections import Counter
import requests
ROOT="https://researchers.cdu.edu.au/files/"
SOURCES={
    "telemetry":("25879719/Telemetry_data_catfish_barramundi_Crook_et_al_JAE.csv","csv"),
    "environment":("25879718/Environmental_data_catfish_barramundi_Crook_et_al_JAE.csv","csv"),
    "model":("25879717/Model_code_catfish_barramundi_Crook_et_al_JAE.R","r")}
def acquire(out):
    out.mkdir(parents=True,exist_ok=True);receipt={"doi":"10.25913/5db7c250a2437","files":{}}
    failed=[]
    for name,(path,fmt) in SOURCES.items():
        try:
            r=requests.get(ROOT+path,timeout=(20,60));r.raise_for_status()
            body=r.content;text=body.decode("utf-8-sig",errors="strict")
            if not body or text.lstrip().lower().startswith(("<html","<!doctype")):raise ValueError("Not source data")
            q={"url":r.url,"bytes":len(body),"sha256":hashlib.sha256(body).hexdigest()}
            if fmt=="csv":
                dialect=csv.Sniffer().sniff(text[:8192],delimiters=",;\t")
                reader=csv.DictReader(io.StringIO(text),dialect=dialect);rows=list(reader)
                if not reader.fieldnames or not rows:raise ValueError("Empty table")
                q.update({"rows":len(rows),"columns":reader.fieldnames,
                    "column_profiles":{k:{"nonmissing":sum(bool((v.get(k) or "").strip()) and (v.get(k) or "").strip().lower() not in ("na","nan","null") for v in rows),
                    "unique_values":len({v.get(k) for v in rows})} for k in reader.fieldnames}})
                # No coordinates or individual IDs in the logs. Categorical
                # species and date/occasion values only if schema names explicit.
                q["labels"]={k:sorted({str(v.get(k)) for v in rows})[:40] for k in reader.fieldnames
                    if re.sub(r"[^a-z]","",k.lower()) in ("species","sp","date","surveydate","survey","occasion","day","days","doy") and len({v.get(k) for v in rows})<=40}
            else:
                # Source analysis model expressions only, not a republished script.
                q["model_expression_hints"]=[v.strip()[:260] for v in text.splitlines()
                    if re.search(r"\b(gam|gamm|lme|glmer|read\.csv|merge|as\.Date|read_csv)\s*\(",v)][:35]
            receipt["files"][name]=q
            # Keep temporary source files local within the job for future audit.
            (out/("source_"+name+"."+fmt)).write_bytes(body)
        except Exception as e:
            failed.append(name);receipt["files"][name]={"error":str(e)}
    receipt["status"]="ACQUIRED" if not failed else "INCOMPLETE"
    receipt["scope"]="single flood season, published tracking data and environmental covariates; not newly measured movement or independent replication"
    (out/"telemetry_receipt.json").write_text(json.dumps(receipt,indent=2,allow_nan=False)+"\n")
    print("TELEMETRY_RECEIPT "+json.dumps(receipt,allow_nan=False),flush=True)
    if failed:raise RuntimeError("Source acquisition incomplete: "+",".join(failed))
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path,required=True);a=p.parse_args();acquire(a.out)
