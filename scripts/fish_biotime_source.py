"""Pinned BioTIME 2.0 metadata and raw RDS acquisition; no fish outcome fitting."""
import hashlib,json,requests
from pathlib import Path
import pandas as pd
o=Path("biotime_source");o.mkdir(exist_ok=True)
base="https://zenodo.org/records/15222193/files/"
files={"biotime_v2_metadata_15April25.csv":"3daed71ed554888309f9f2443a847bea","references_biotime_v2_15April25.csv":"3c963064177e4369ccb730cee536651e","biotime_v2_query_15April25.rds":"2fed9f6c8028d4c44d80769c594be056"}
ledger=[]
for name,md5 in files.items():
    dest=o/name;h=hashlib.md5();sha=hashlib.sha256();n=0
    try:
        with requests.get(base+name,params={"download":1},stream=True,timeout=(30,180)) as r:
            r.raise_for_status()
            with dest.open("wb") as f:
                for c in r.iter_content(2<<20):f.write(c);h.update(c);sha.update(c);n+=len(c)
        assert h.hexdigest()==md5
        ledger.append({"file":name,"status":"VERIFIED","bytes":n,"sha256":sha.hexdigest(),"md5":md5})
    except Exception as e:
        dest.unlink(missing_ok=True);ledger.append({"file":name,"status":"FAILED","error":repr(e),"bytes":n})
    (o/"ledger.json").write_text(json.dumps(ledger,indent=2))
    print("BIOTIME_FILE "+json.dumps(ledger[-1]),flush=True)
m=o/"biotime_v2_metadata_15April25.csv"
if m.exists():
    a=pd.read_csv(m,low_memory=False,encoding="utf-8-sig");a.columns=a.columns.str.strip().str.upper()
    assert {"STUDY_ID","REALM","TAXA","HABITAT"}<=set(a)
    freshwater=a.REALM.astype(str).str.strip().str.lower().eq("freshwater")
    fish=a.TAXA.astype(str).str.contains(r"\bfish(?:es)?\b",case=False,regex=True)
    cand=a[freshwater&fish].copy();cand.to_csv(o/"candidate_studies.csv",index=False)
    summary={"metadata_rows":len(a),"candidate_rows":len(cand),"candidate_studies":int(cand.STUDY_ID.nunique()),"habitats":cand.HABITAT.value_counts(dropna=False).to_dict(),"columns":a.columns.tolist(),"scope":"Candidate freshwater fish studies; protocol, repeated-site support, basin overlaps and source independence not yet qualified."}
    (o/"candidate_summary.json").write_text(json.dumps(summary,indent=2,default=str))
    print("BIOTIME_CANDIDATES "+json.dumps(summary,default=str),flush=True)
