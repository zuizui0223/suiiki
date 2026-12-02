"""Audit original Toronto waterfront fish catch effort and reported coordinates.
No relocation of survey stations; no biological test on this audit."""
import argparse,datetime as dt,hashlib,io,json,math,re
from collections import defaultdict,Counter
from pathlib import Path
import openpyxl
import requests
from scipy.spatial import cKDTree
import numpy as np

URL="https://data.trca.ca/dataset/93e6a388-f095-43d3-81df-5307003e436b/resource/4dfb6b06-8117-428b-94a2-7b9b0a38c49a/download/trca-electrofishing-data-2000-2018-for-open-data.xlsx"
REQUIRED=("runuid","siteid","latitude","longitude","date","year","efishingsec","habitattype","species","noindividuals")
def norm(s):return re.sub(r"[^a-z0-9]","",str(s).lower())
def number(x):
    try:
        a=float(x);return a if math.isfinite(a) else None
    except (ValueError,TypeError):return None
def date(v,y):
    if isinstance(v,dt.datetime):v=v.date()
    if isinstance(v,dt.date):return v if v.year==y else None
    if not isinstance(v,str):return None
    # ISO and unambiguous month/day strings only; reject ambiguous dates.
    try:
        x=dt.date.fromisoformat(v.strip()[:10])
        return x if x.year==y else None
    except ValueError:pass
    opts=set()
    for p in ("%m/%d/%Y","%d/%m/%Y","%m/%d/%y","%d/%m/%y","%d-%b-%Y"):
        try:
            x=dt.datetime.strptime(v.strip(),p).date()
            if x.year==y:opts.add(x)
        except ValueError:pass
    return next(iter(opts)) if len(opts)==1 else None
def xyz(lat,lon):
    p,q=np.radians([lat,lon]);return np.array([np.cos(p)*np.cos(q),np.cos(p)*np.sin(q),np.sin(p)])
R=6371008.8
def arc(chord):return float(2*R*np.arcsin(min(1,chord/2)))
def read(p):return json.loads(p.read_text())
def write(p,x):p.write_text(json.dumps(x,indent=2,allow_nan=False)+"\n")
def audit(frame,out):
    response=requests.get(URL,timeout=120);response.raise_for_status()
    if not response.content.startswith(b"PK"):raise ValueError("Official file is not XLSX")
    receipt={"url":response.url,"sha256":hashlib.sha256(response.content).hexdigest(),"bytes":len(response.content),
             "license":"TRCA Open Data License v1.0","schemas":[]}
    wb=openpyxl.load_workbook(io.BytesIO(response.content),read_only=True,data_only=True)
    runs=defaultdict(lambda:{"lat":set(),"lon":set(),"date":set(),"effort":set(),"site":set(),"habitat":set()})
    counts=Counter();n_sheets=0
    for sh in wb:
        it=iter(sh.iter_rows(values_only=True));header=None
        for r in itertools_islice(it,10):
            labels=[norm(v) if v is not None else "" for v in r]
            if set(REQUIRED)<=set(labels):
                header={s:labels.index(s) for s in REQUIRED}
                receipt["schemas"].append({"sheet":sh.title,"columns":[str(v) for v in r if v is not None],"selected":True});break
        if header is None:
            receipt["schemas"].append({"sheet":sh.title,"selected":False});continue
        n_sheets+=1
        for row in it:
            if not any(v is not None for v in row):continue
            counts["raw_catch_rows"]+=1
            val=lambda k:row[header[k]] if len(row)>header[k] else None
            y=number(val("year"))
            if y is None or y!=int(y) or not 2017<=int(y)<=2018:continue
            counts["overlap_rows"]+=1
            uid=val("runuid");d=date(val("date"),int(y));lat=number(val("latitude"));lon=number(val("longitude"))
            if uid is None or d is None or lat is None or lon is None or not (-90<=lat<=90 and -180<=lon<=180):
                counts["invalid_event_rows"]+=1;continue
            z=runs[str(uid)]
            z["lat"].add(lat);z["lon"].add(lon);z["date"].add(d.isoformat())
            v=number(val("efishingsec"))
            if v is not None and v>0:z["effort"].add(v)
            if val("siteid") is not None:z["site"].add(str(val("siteid")))
            if val("habitattype") is not None:z["habitat"].add(str(val("habitattype")))
    wb.close()
    if not n_sheets or not runs:raise ValueError("Expected official event schema or overlap not found")
    valid=[];bad=0
    for k,z in runs.items():
        if any(len(z[f])!=1 for f in ("lat","lon","date")):bad+=1;continue
        r={f:next(iter(z[f])) for f in ("lat","lon","date")}
        r.update({"id":k,"effort":next(iter(z["effort"])) if len(z["effort"])==1 else None,
                  "site":next(iter(z["site"])) if len(z["site"])==1 else None,
                  "habitat":next(iter(z["habitat"])) if len(z["habitat"])==1 else None})
        valid.append(r)
    if not valid:raise ValueError("No unique original survey events")
    grouped=defaultdict(list)
    for r in valid:
        d=dt.date.fromisoformat(r["date"]);grouped[(d.year,d.month)].append(r)
    indices={k:cKDTree([xyz(r["lat"],r["lon"]) for r in v]) for k,v in grouped.items()}
    events=[e for e in read(frame/"events.json") if e["study"]=="644"]
    pairs=[r for r in read(frame/"pairs.json") if r["study"]=="644"]
    if len(events)!=194 or len(pairs)!=2194:raise ValueError("Frozen study 644 panel mismatch")
    results=[]
    for e in events:
        k=(int(e["year"]),int(e["month"]));v=grouped[k];a=xyz(float(e["lat"]),float(e["lon"]))
        if not v:
            results.append({"event_id":e["event_id"],"exact_runs":0,"nearest_m":None,"within_100m_runs":0,"complete_exact_effort":False});continue
        dist,_=indices[k].query(a);near=indices[k].query_ball_point(a,2*math.sin(100/(2*R)))
        # Exact coordinate tolerance <=1e-6 degrees on both axes; no buffer
        # matching allowed in the primary effort audit.
        exact=[r for r in v if abs(r["lat"]-float(e["lat"]))<=1e-6 and abs(r["lon"]-float(e["lon"]))<=1e-6]
        complete=bool(exact) and all(r["effort"] is not None for r in exact)
        results.append({"event_id":e["event_id"],"exact_runs":len(exact),"nearest_m":arc(dist),
                        "within_100m_runs":len(near),"complete_exact_effort":complete,
                        "effort_seconds_sum":sum(r["effort"] for r in exact) if complete else None,
                        "single_habitat":len({r["habitat"] for r in exact})==1 and bool(exact) and exact[0]["habitat"] is not None})
    lookup={e["event_id"]:e for e in results}
    complete=[r for r in pairs if all(lookup[k]["complete_exact_effort"] for k in r["events"])]
    intervals=lambda rr:{tuple(r[k] for k in ("target_lat","target_lon","t0_year","t0_month","t1_year","t1_month")) for r in rr}
    receipt.update({"counts":dict(counts),"distinct_run_ids":len(runs),"valid_run_ids":len(valid),"inconsistent_run_ids":bad,
         "valid_runs_with_effort":sum(r["effort"] is not None for r in valid),
         "event_months":len(events),"event_months_with_exact_runs":sum(r["exact_runs"]>0 for r in results),
         "event_months_with_complete_exact_effort":sum(r["complete_exact_effort"] for r in results),
         "event_months_with_run_within_100m":sum(r["within_100m_runs"]>0 for r in results),
         "candidate_pairs_with_complete_exact_effort":len(complete),"target_intervals_with_complete_exact_effort":len(intervals(complete)),
         "scope":"coordinate-month original-record correspondence only; species/catch event identity and completeness not yet verified"})
    out.mkdir(parents=True,exist_ok=True)
    write(out/"trca_original_summary.json",receipt);write(out/"trca_event_effort_audit.json",results)
    print("TRCA_ORIGINAL_SUMMARY "+json.dumps(receipt,allow_nan=False),flush=True)

def itertools_islice(it,n):
    from itertools import islice
    return islice(it,n)

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--frame",type=Path,required=True);p.add_argument("--out",type=Path,required=True)
    a=p.parse_args();audit(a.frame,a.out)
