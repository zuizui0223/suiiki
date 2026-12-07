"""Independently verify the published tailwater CSV after XML integrity failure.
Do not interpret unverified metadata, infer field definitions, or fit outcomes.
"""
import argparse,hashlib,io,json
from pathlib import Path
import pandas as pd
import stream_lifestage_acquire as gate
PIN={"item":"556cb83ae4b0d9246a9f979e","name":"USGS_2015_KDibble_Fishery_Monitoring_Western_US_Data.csv","size":148408,"checksum":{"value":"c4cabd4cf2df4a6f93360c5403891fd8","type":"MD5"},"url":"https://www.sciencebase.gov/catalog/file/get/556cb83ae4b0d9246a9f979e?f=__disk__a8%2F5b%2F08%2Fa85b08e8e562b225d2516eeb1ca85e1b189dd626","contentType":"text/csv"}
def run(out,raw):
    out.mkdir(parents=True,exist_ok=True);raw.mkdir(parents=True,exist_ok=True)
    # Only the exact CSV already advertised by the official catalog.
    # The independent XML checksum failure is archived, not retried.
    b=gate.download(PIN["url"],PIN["size"])
    gate.require(len(b)==PIN["size"] and hashlib.md5(b).hexdigest()==PIN["checksum"]["value"],"Pinned CSV size/MD5 mismatch")
    (raw/PIN["name"]).write_bytes(b)
    result={"source_doi":"10.5066/F79P2ZQ2","file":PIN,"sha256":hashlib.sha256(b).hexdigest(),"metadata_status":"XML_INTEGRITY_FAILED_UNRESOLVED","fit_performed":False}
    gate.save(out/"source_receipt.json",result);gate.emit("TAILWATER_CSV_RECEIPT",result)
    d=None
    for enc in ("utf-8-sig","cp1252"):
        try:d=pd.read_csv(io.BytesIO(b),encoding=enc,low_memory=False);break
        except UnicodeError:pass
    gate.require(d is not None,"Unrecognized CSV encoding")
    # Inspect full row count, column names, missingness and declared
    # text labels; no fish outcome estimates or assumed units.
    schema={"rows":len(d),"columns":list(map(str,d.columns)),"missing":{str(k):int(v) for k,v in d.isna().sum().items()},
      "dtypes":{str(k):str(v) for k,v in d.dtypes.items()},"distinct_nonmissing":{str(k):int(d[k].nunique(dropna=True)) for k in d.columns},
      "text_labels":{str(k):[str(v)[:120] for v in d[k].dropna().unique()[:40]] for k in d.columns if d[k].dtype==object}}
    result["schema"]=schema;gate.save(out/"source_receipt.json",result);gate.emit("TAILWATER_SCHEMA",schema)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path,required=True);p.add_argument("--raw",type=Path,required=True)
    a=p.parse_args();run(a.out,a.raw)
