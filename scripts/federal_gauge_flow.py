"""Independent observed USGS daily discharge at the identical fish survey site ID.

Use source site identifiers, not nearest gauges. No gap fill or modeled/gauge
mixing. Exact daily windows and quality checks before fitting.
"""
import argparse,hashlib,json,math,re,traceback
from collections import Counter,defaultdict
from pathlib import Path
import numpy as np
import pandas as pd
import requests
from federal_fish_flow import obtain_fish,features,REFERENCE,HISTORY,rank,write
from federal_full_flow import MATRIX_SHA,attach,fit

SHARDS=8
API="https://waterservices.usgs.gov/nwis/dv/"
ID=re.compile(r"^USGS-([0-9]{8,15})$")
FT3=0.028316846592
MAX_DISTANCE=1000.0
APPROVED={"A"}
def read(p):return json.loads(p.read_text())
def distance(a,b,c,d):
    x,y,z,w=np.radians([a,b,c,d])
    k=np.sin((z-x)/2)**2+np.cos(x)*np.cos(z)*np.sin((w-y)/2)**2
    return 6371008.8*2*np.arcsin(np.sqrt(np.clip(k,0,1)))
def load_frame(folder):
    rr=read(folder/"national_frame.json")
    if len(rr)!=535 or len({r["comid"] for r in rr})!=157 or len({rank(r) for r in rr})!=535:
        raise ValueError("Frozen national frame mismatch")
    if sum(not r["previous_western_reach"] for r in rr)!=449:raise ValueError("New-reach frame mismatch")
    if read(folder/"national_frame_receipt.json")["matrix_sha256"]!=MATRIX_SHA:raise ValueError("National provenance mismatch")
    return rr

def prepare(folder,fish):
    rr=load_frame(folder);df,receipt=obtain_fish(fish)
    if receipt["csv_sha256"]!=MATRIX_SHA:raise ValueError("Fish source changed")
    q=df[df.Agency.eq("USGS")&df.SampleMethod.eq("Shocking")]
    lookup=defaultdict(list)
    for j,r in q.iterrows():lookup[str(r.SampleID)].append(j)
    groups=defaultdict(list);unsupported=[]
    for r in rr:
        k=rank(r);m=ID.fullmatch(r["site"])
        if not m:
            unsupported.append({"case_id":k,"status":"unsupported_site_identifier"});continue
        coordinates=[]
        for t in (0,1):
            hits=[]
            for j in lookup[r[f"sample{t}"]]:
                x=df.loc[j]
                if str(x.SiteNumber)==r["site"] and str(x.StudyReachName)==r["reach_name"] and str(x.CollectionDate)==r[f"date{t}"] and str(x.ProjectLabel)==r["project"] and float(x.COMID)==r["comid"] and float(x.MethodEffort)==r[f"effort{t}"]:
                    hits.append(j)
            if len(hits)!=1:raise ValueError("Ambiguous survey identity")
            x=df.loc[hits[0]]
            try:
                lat,lon=float(x.Latitude_dd),float(x.Longitude_dd)
            except (ValueError,TypeError):
                lat=lon=float("nan")
            datum=str(x.CoordinateDatum).strip().upper().replace(" ","").replace("_","").replace("-","")
            if not math.isfinite(lat) or not math.isfinite(lon) or not -90<=lat<=90 or not -180<=lon<=180 or datum not in ("NAD83","WGS84","NORTHAMERICANDATUMOF1983","WORLDGEODETICSYSTEM1984"):
                coordinates=[];break
            coordinates.append((lat,lon))
        if len(coordinates)!=2:
            unsupported.append({"case_id":k,"status":"unverified_fish_coordinates_or_datum"});continue
        groups[m.group(1)].append((r,coordinates))
    # Exact public station identity should not be used to cover multiple
    # reach IDs. Refuse this ambiguous crosswalk, not nearest-site matching.
    for site in list(groups):
        if len({r["comid"] for r,_ in groups[site]})>1:
            unsupported.extend({"case_id":rank(r),"status":"site_multiple_comids"} for r,_ in groups.pop(site))
    return rr,groups,unsupported

def series(obj,site):
    ts=obj.get("value",{}).get("timeSeries")
    if not isinstance(ts,list):raise ValueError("Unexpected USGS response schema")
    out=[];notes=Counter()
    for z in ts:
        si=z.get("sourceInfo",{});v=z.get("variable",{})
        if not any(str(x.get("value"))==site and x.get("agencyCode")=="USGS" for x in si.get("siteCode",[])):
            notes["site_identity_mismatch"]+=1;continue
        if not any(x.get("value")=="00060" for x in v.get("variableCode",[])):
            notes["parameter_mismatch"]+=1;continue
        if not any(str(x.get("optionCode"))=="00003" for x in v.get("options",{}).get("option",[])):
            notes["statistic_mismatch"]+=1;continue
        if v.get("unit",{}).get("unitCode") not in ("ft3/s","ft^3/s"):
            notes["units_mismatch"]+=1;continue
        loc=si.get("geoLocation",{}).get("geogLocation",{})
        if str(loc.get("srs","")).upper() not in ("EPSG:4326","EPSG:4269"):
            notes["gauge_coordinate_datum_unknown"]+=1;continue
        try:lat,lon=float(loc["latitude"]),float(loc["longitude"])
        except (KeyError,TypeError,ValueError):notes["gauge_coordinate_missing"]+=1;continue
        if not math.isfinite(lat) or not math.isfinite(lon) or not -90<=lat<=90 or not -180<=lon<=180:
            notes["invalid_gauge_coordinate"]+=1;continue
        values={};duplicate=False
        for block in z.get("values",[]):
            for q in block.get("value",[]):
                date=str(q.get("dateTime",""))[:10]
                if not re.fullmatch(r"\d{4}-\d{2}-\d{2}",date):raise ValueError("Invalid daily date")
                try:val=float(q["value"])
                except (ValueError,TypeError,KeyError):val=float("nan")
                flags=set(q.get("qualifiers",[]))
                # Use approved measurements only; keep zero, drop sentinel,
                # missing, provisional and any unknown quality qualifiers.
                ok=math.isfinite(val) and val>=0 and flags==APPROVED
                if date in values:
                    duplicate=True
                values[date]=val*FT3 if ok else None
        if duplicate:
            notes["duplicate_dates_within_series"]+=1;continue
        if values:out.append((lat,lon,values))
    return out,dict(notes),len(ts)

def collect_window(ss,r,coords,day):
    end=pd.Timestamp(day)-pd.Timedelta(days=1);start=end-pd.Timedelta(days=HISTORY+REFERENCE-1)
    days=[x.strftime("%Y-%m-%d") for x in pd.date_range(start,end,freq="D")]
    good=[];close=0;best=0
    for lat,lon,values in ss:
        distances=[float(distance(x,y,lat,lon)) for x,y in coords]
        if max(distances)>MAX_DISTANCE:continue
        close+=1
        v=[values.get(d) for d in days]
        n=sum(x is not None for x in v);best=max(best,n)
        if n==len(days):good.append((distances,np.array(v,float)))
    if len(good)!=1:
        return {"status":"ambiguous_complete_series" if len(good)>1 else ("incomplete_approved_days" if close else "no_coordinate_verified_series"),
                "close_series":close,"max_approved_days":best,"required_days":len(days)}
    d,v=good[0]
    return {"status":"ok","max_fish_gauge_distance_m":max(d),"flow":features(v),
            "window_sha256":hashlib.sha256(v.astype("<f8").tobytes()).hexdigest()}

def acquire(site,items,s):
    start=min(pd.Timestamp(r["date0"])-pd.Timedelta(days=REFERENCE+HISTORY) for r,_ in items)
    end=max(pd.Timestamp(r["date1"])-pd.Timedelta(days=1) for r,_ in items)
    if (end-start).days>12000:raise ValueError("Site query span unexpectedly large")
    resp=s.get(API,params={"format":"json","sites":site,"startDT":start.strftime("%Y-%m-%d"),"endDT":end.strftime("%Y-%m-%d"),
                          "parameterCd":"00060","statCd":"00003","siteStatus":"all"},timeout=(15,75))
    resp.raise_for_status()
    ss,notes,ns=series(resp.json(),site)
    cases=[]
    for r,coords in items:
        windows={k:collect_window(ss,r,coords,r[k]) for k in ("date0","date1")}
        cases.append({"case_id":rank(r),"status":"ok" if all(q["status"]=="ok" for q in windows.values()) else "window_incomplete",
                      "windows":windows})
    return {"site":site,"request_url":resp.url,"response_sha256":hashlib.sha256(resp.content).hexdigest(),
            "returned_series":ns,"usable_series":len(ss),"series_exclusions":notes,"cases":cases}

def shard(folder,fish,out,index):
    rr,groups,unsupported=prepare(folder,fish);out.mkdir(parents=True,exist_ok=True)
    names=sorted(groups);s=requests.Session();s.headers["User-Agent"]="suiiki-academic-hydrology/1.0"
    cases=[];receipts=[]
    if index==0:cases.extend(unsupported)
    for site in names[index::SHARDS]:
        items=groups[site]
        try:
            a=acquire(site,items,s)
            cases.extend(a.pop("cases"));receipts.append(a)
        except Exception as e:
            status=getattr(getattr(e,"response",None),"status_code",None)
            cases.extend({"case_id":rank(r),"status":"request_error","http_status":status,"reason":str(e)} for r,_ in items)
            receipts.append({"site":site,"error":str(e),"http_status":status})
    result={"shard":index,"site_count":len(names[index::SHARDS]),"cases":cases,"source_receipts":receipts}
    write(out/f"gauge_shard_{index}.json",result)
    print("GAUGE_SHARD "+json.dumps({"shard":index,"sites":len(receipts),"case_status":dict(Counter(z["status"] for z in cases)),
          "window_status":dict(Counter(w["status"] for z in cases for w in z.get("windows",{}).values())),
          "request_errors":dict(Counter(str(z.get("http_status")) for z in receipts if "error" in z))},allow_nan=False),flush=True)

def summarize(src,cases,out):
    rr=load_frame(src)
    files=[read(p) for p in sorted(cases.glob("**/gauge_shard_*.json"))]
    if len(files)!=SHARDS or {q["shard"] for q in files}!=set(range(SHARDS)):raise ValueError("Incomplete shard set")
    zz=[z for q in files for z in q["cases"]]
    if len(zz)!=len(rr) or {z["case_id"] for z in zz}!={rank(r) for r in rr}:raise ValueError("Incomplete case accounting")
    lookup={z["case_id"]:z for z in zz};rows=[]
    for r in rr:
        z=lookup[rank(r)]
        if z["status"]=="ok":
            rows.append(attach(r,{k:v["flow"] for k,v in z["windows"].items()}))
    new=[r for r in rows if not r["previous_western_reach"]]
    old=[r for r in rows if r["previous_western_reach"]]
    result={"source":"USGS historical daily mean discharge, 00060/00003; approved-only, exact fish station ID",
            "intended_intervals":len(rr),"exact_gauge_joined_intervals":len(rows),
            "exact_gauge_joined_reaches":len({r["comid"] for r in rows}),
            "unopened_joined_intervals":len(new),"unopened_joined_reaches":len({r["comid"] for r in new}),
            "previous_west_joined_intervals":len(old),"previous_west_joined_reaches":len({r["comid"] for r in old}),
            "case_status":dict(Counter(z["status"] for z in zz)),
            "window_status":dict(Counter(w["status"] for z in zz for w in z.get("windows",{}).values())),
            "site_requests":sum(len(q["source_receipts"]) for q in files),
            "request_errors":dict(Counter(str(z.get("http_status")) for q in files for z in q["source_receipts"] if "error" in z)),
            "models":{"unopened_reach_primary":fit(new,"reach"),"unopened_ecoregion":fit(new,"ecoregion"),
                      "all_gauge_reaches":fit(rows,"reach"),"unopened_length_comparable":fit([r for r in new if r["length_comparable"]],"reach")},
            "scope":"separate measured-gauge subset; previous western reaches excluded in primary; no merging modeled flow, no true extinction/colonization or causal effect"}
    out.mkdir(parents=True,exist_ok=True);write(out/"national_gauge_summary.json",result)
    # Preserve case receipts, not raw gauge tables or duplicated coordinates.
    write(out/"national_gauge_cases.json",zz)
    print("NATIONAL_GAUGE_SUMMARY "+json.dumps(result,allow_nan=False),flush=True)

def tests():
    # Check exact identity, approval and unit conversion with synthetic
    # WaterML-JSON-shaped data. No real source or user data in test.
    ts={"sourceInfo":{"siteCode":[{"value":"00000001","agencyCode":"USGS"}],
        "geoLocation":{"geogLocation":{"srs":"EPSG:4326","latitude":40,"longitude":-100}}},
        "variable":{"variableCode":[{"value":"00060"}],"options":{"option":[{"optionCode":"00003"}]},"unit":{"unitCode":"ft3/s"}},
        "values":[{"value":[{"dateTime":str(d.date())+"T00:00:00.000","value":"100","qualifiers":["A"]} for d in pd.date_range("2000-01-01",periods=455)]}]}
    a,n,k=series({"value":{"timeSeries":[ts]}},"00000001")
    assert len(a)==1 and abs(a[0][2]["2000-01-01"]-100*FT3)<1e-10
    r=collect_window(a,{},[(40,-100),(40,-100)],"2001-03-31")
    assert r["status"]=="ok"
    ts["values"][0]["value"][0]["qualifiers"]=["P"]
    a,_,_=series({"value":{"timeSeries":[ts]}},"00000001")
    assert collect_window(a,{},[(40,-100),(40,-100)],"2001-03-31")["status"]=="incomplete_approved_days"
    assert collect_window(a,{},[(41,-100),(40,-100)],"2001-03-31")["status"]=="no_coordinate_verified_series"
    print("Exact gauge identity, complete approved days, and unit tests passed",flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--mode",choices=["test","shard","summary"],required=True)
    p.add_argument("--source",type=Path);p.add_argument("--fish",type=Path);p.add_argument("--cases",type=Path);p.add_argument("--out",type=Path);p.add_argument("--shard",type=int);a=p.parse_args()
    if a.mode=="test":tests()
    elif a.mode=="shard":shard(a.source,a.fish,a.out,a.shard)
    else:summarize(a.source,a.cases,a.out)
