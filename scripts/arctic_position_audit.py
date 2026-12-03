"""Independent public VPS source: two salmonids in two lakes, no interpolation.

Verify official Dryad data, construct outcome-blind daily representative states,
record feasibility only. No individual IDs or coordinates in aggregate output.
"""
import argparse,csv,datetime as dt,hashlib,json,math,re
from collections import Counter,defaultdict
from pathlib import Path
from urllib.parse import quote,urljoin,urlparse
import requests
import numpy as np
import pandas as pd

ROOT="https://datadryad.org"
DOI="10.5061/dryad.3bk3j9kzm"
NAME="Clean_positions_ARCH_and_LKTR_both_lakes.csv"
EXPECTED=661943
FIELDS={"TRANSMITTER","DATETIME","LAT","LON","HPE","TEMP","DEPTH","SPECIES","LAKE"}
LAKES={"Inuhuktok","Nakyulik"}
SPECIES={"ARCH","LKTR"}
def write(p,z):p.write_text(json.dumps(z,indent=2,allow_nan=False)+"\n")
def req(s,u):
    r=s.get(u,timeout=(25,120));r.raise_for_status();return r
def official_url(u):
    p=urlparse(urljoin(ROOT,u))
    if p.scheme!="https" or p.hostname!="datadryad.org":raise ValueError("Unexpected Dryad API link")
    return p.geturl()
def download(out):
    s=requests.Session();s.headers["User-Agent"]="suiiki-academic-data-audit/1.0"
    d=req(s,ROOT+"/api/v2/datasets/"+quote("doi:"+DOI,safe="")).json()
    latest=d.get("_links",{}).get("stash:version",{}).get("href")
    if not latest:
        v=req(s,ROOT+"/api/v2/datasets/"+quote("doi:"+DOI,safe="")+"/versions").json()
        vs=v.get("_embedded",{}).get("stash:versions",[])
        if len(vs)!=1:raise ValueError("Need frozen unique dataset version")
        latest=vs[0].get("_links",{}).get("self",{}).get("href")
    if not latest:raise ValueError("Dataset version missing")
    v=req(s,official_url(latest)).json()
    fl=v.get("_links",{}).get("stash:files",{}).get("href")
    if not fl:fl=latest.rstrip("/")+"/files"
    f=req(s,official_url(fl)).json().get("_embedded",{}).get("stash:files",[])
    q=[x for x in f if x.get("path")==NAME]
    if len(q)!=1:raise ValueError("Expected CSV not uniquely identified")
    q=q[0]
    url=q.get("_links",{}).get("stash:download",{}).get("href")
    if not url:raise ValueError("Published download link missing")
    p=out/"source.csv"
    with s.get(official_url(url),timeout=(25,180),stream=True) as r:
        r.raise_for_status()
        h=hashlib.sha256();n=0
        with p.open("wb") as f:
            for b in r.iter_content(1024*1024):
                if b:f.write(b);h.update(b);n+=len(b)
    if q.get("size") is not None and n!=q["size"]:raise ValueError("Published size mismatch")
    return p,{"doi":DOI,"version_link":latest,"file_metadata":{k:q.get(k) for k in ("path","size","digest","digestType")},
              "bytes":n,"sha256":h.hexdigest()}

def states(df,grain):
    # Report only counts. Choose closest actually recorded detection to 12:00
    # in the source time convention, within 2h, independent of movement outcome.
    # No guessed timezone conversion or daily interpolation.
    q=df.copy();q["date"]=q.time.dt.floor("D")
    q["noon_distance"]=(q.time-q.date-pd.Timedelta(hours=12)).abs().dt.total_seconds()
    q=q[q.noon_distance<=7200].copy()
    q=q.sort_values(["LAKE","SPECIES","TRANSMITTER","date","noon_distance","HPE","time","LAT","LON"])
    q=q.drop_duplicates(["LAKE","SPECIES","TRANSMITTER","date"])
    # Global fixed longitude origin, per-lake latitude median rounded to one
    # degree for distance scaling, no data-adaptive cell size or boundaries.
    # Absolute cell IDs are opaque, not exported.
    lat0=df.groupby("LAKE").LAT.median().round().to_dict()
    q["x"]=(q.LON*111195*np.cos(np.radians(q.LAKE.map(lat0)))/grain).apply(np.floor).astype(int)
    q["z"]=(q.LAT*111195/grain).apply(np.floor).astype(int)
    return q

def inspect(p,receipt):
    df=pd.read_csv(p)
    if len(df)!=EXPECTED or set(df.columns)!=FIELDS:raise ValueError("Frozen data schema/rows differ")
    if not set(df.SPECIES.dropna())<=SPECIES or not set(df.LAKE.dropna())<=LAKES:raise ValueError("Unexpected species/lake")
    # Accept only unambiguous ISO-like dates; POSIXct timezone not specified
    # in the data dictionary. Treat supplied timestamps as their own clock.
    raw=df.DATETIME.astype(str)
    if not raw.str.match(r"^\d{4}-\d{2}-\d{2}[ T]\d{2}:\d{2}:\d{2}").all():
        raise ValueError("Timestamp format requires explicit audit")
    df["time"]=pd.to_datetime(raw,format="ISO8601",errors="raise",utc=True).dt.tz_localize(None)
    valid=df.TRANSMITTER.notna()&df.SPECIES.notna()&df.LAKE.notna()&df.LAT.between(-90,90)&df.LON.between(-180,180)&df.HPE.notna()&df.HPE.ge(0)
    q=df[valid].copy()
    receipt.update({"raw_rows":len(df),"valid_rows":len(q),"excluded_invalid":int((~valid).sum()),
                    "timestamp_note":"ISO source clock, normalized by pandas; timezone provenance not assumed",
                    "recorded_date_range":[q.time.min().date().isoformat(),q.time.max().date().isoformat()],"panels":{}})
    for g in (250,500):
        ss=states(q,g);panels=[]
        for (lake,sp),gg in ss.groupby(["LAKE","SPECIES"]):
            look={(r.TRANSMITTER,r.date):(r.x,r.z) for r in gg.itertuples()}
            n=changed=contrast=0;fish=set();dates=set()
            for (i,d),origin in look.items():
                future=look.get((i,d+pd.Timedelta(days=1)))
                past=[look.get((i,d-pd.Timedelta(days=k))) for k in range(7,0,-1)]
                if future is None or any(s is None for s in past):continue
                n+=1;changed+=int(origin!=future);fish.add(i);dates.add(d)
                alt=past[3:]+past[:3]
                def features(s):
                    run=0
                    for a in reversed(s):
                        if a!=origin:break
                        run+=1
                    seq=s+[origin]
                    return (run,sum(a!=b for a,b in zip(seq[:-1],seq[1:])))
                contrast+=int(features(past)!=features(alt))
            panels.append({"lake":lake,"species":sp,"daily_observations":len(gg),"complete_history_rows":n,
                           "fish":len(fish),"dates":len(dates),"recorded_changes":changed,"reference_feature_different_rows":contrast})
        receipt["panels"][str(g)]=panels
    receipt["scope"]="independent noninterpolated positions, feasibility only; no prediction fit, no reconstruction of withheld data"
    return receipt

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path,required=True);a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
    file,receipt=download(a.out);z=inspect(file,receipt);write(a.out/"arctic_position_receipt.json",z)
    print("ARCTIC_POSITION_RECEIPT "+json.dumps(z,allow_nan=False),flush=True)
