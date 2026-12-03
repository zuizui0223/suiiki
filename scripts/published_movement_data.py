"""Acquire published Tonkin et al. anonymized fish-zone observations and gauge data.
Inspect only released fields. Do not reconstruct locations or withheld attributes.
"""
import argparse,csv,datetime as dt,hashlib,io,json,math,re
from collections import Counter,defaultdict
from pathlib import Path
import requests

ARTICLES={"fish":16945750,"hydrology":16945771}
API="https://api.figshare.com/v2/articles/"
def norm(x):return re.sub(r"[^a-z0-9]","",str(x).lower())
def value(x):
    try:
        v=float(x);return v if math.isfinite(v) else None
    except (ValueError,TypeError):return None
def nonempty(x):return x is not None and str(x).strip().lower() not in ("","na","nan","null","none")
def column(fields,aliases):
    lookup={norm(x):x for x in fields}
    return next((lookup[x] for x in aliases if x in lookup),None)
def date(x):
    if not nonempty(x):return None
    s=str(x).strip()
    try:return dt.date.fromisoformat(s[:10])
    except ValueError:pass
    options=set()
    for fmt in ("%d/%m/%Y","%m/%d/%Y","%d/%m/%y","%m/%d/%y","%d-%b-%Y","%Y/%m/%d","%d-%m-%Y"):
        try:options.add(dt.datetime.strptime(s,fmt).date())
        except ValueError:pass
    return next(iter(options)) if len(options)==1 else None
def profile(rows,fields):
    p={}
    for k in fields:
        vals=[str(r.get(k,"")).strip() for r in rows if nonempty(r.get(k))]
        num=[value(x) for x in vals]
        q={"nonmissing":len(vals),"unique":len(set(vals))}
        # Never export coordinate bounds or individual identifiers.
        sensitive=any(x in norm(k) for x in ("lat","lon","easting","northing","coord","location","position","tag","fishid","receiver","zone","site"))
        if not sensitive and num and all(x is not None for x in num):
            q["numeric_min"]=min(num);q["numeric_max"]=max(num)
        p[k]=q
    return p
def inspect(body,kind):
    txt=body.decode("utf-8-sig",errors="strict")
    if txt.lstrip().lower().startswith(("<html","<!doctype")):raise ValueError("HTML instead of data")
    dialect=csv.Sniffer().sniff(txt[:8192],delimiters=",;\t")
    reader=csv.DictReader(io.StringIO(txt),dialect=dialect);rows=list(reader)
    fields=reader.fieldnames
    if not fields or not rows or len(set(fields))!=len(fields):raise ValueError("Invalid CSV schema")
    q={"rows":len(rows),"columns":fields,"profiles":profile(rows,fields)}
    dates=column(fields,("date","datetime","timestamp","observationdate","detectiondate","sampledate","day","dateandtime"))
    q["date_field_candidate"]=dates
    parsed=[date(r[dates]) for r in rows] if dates else []
    valid=[x for x in parsed if x is not None]
    q["unambiguously_parsed_date_rows"]=len(valid)
    if valid:q["date_range"]=[min(valid).isoformat(),max(valid).isoformat()]
    if kind=="fish":
        ident=column(fields,("fishid","individualid","fish","tagid","tag","transmitterid","transmitter","id"))
        zone=column(fields,("zone","zoneid","habitat","habitatclass","locationzone"))
        q["individual_field_candidate"]=ident;q["coarse_state_field_candidate"]=zone
        if ident:
            q["individual_count"]=len({r[ident] for r in rows if nonempty(r.get(ident))})
        if ident and zone and dates:
            days=defaultdict(set)
            for r,d in zip(rows,parsed):
                if d is not None and nonempty(r.get(ident)) and nonempty(r.get(zone)):
                    days[(r[ident],d)].add(r[zone])
            q["individual_days"]=len(days)
            q["single_recorded_state_days"]=sum(len(x)==1 for x in days.values())
            q["multiple_recorded_state_days"]=sum(len(x)>1 for x in days.values())
            # These are feasibility counts, not movements or a residence estimate.
            q["consecutive_single_state_day_pairs"]=sum(len(v)==1 and len(days.get((i,d+dt.timedelta(days=1)),set()))==1 for (i,d),v in days.items())
    else:
        q["flow_column_candidates"]=[k for k in fields if any(t in norm(k) for t in ("flow","discharge"))]
        q["stage_column_candidates"]=[k for k in fields if any(t in norm(k) for t in ("level","stage","waterheight"))]
    return q

def run(out):
    out.mkdir(parents=True,exist_ok=True);summary={"source":"Tonkin et al. 2022 Ecosphere doi:10.1002/ecs2.3916","datasets":{}}
    session=requests.Session();session.headers["User-Agent"]="suiiki-academic-data-audit/1.0"
    errors=[]
    for name,id in ARTICLES.items():
        try:
            response=session.get(API+str(id),timeout=(15,45));response.raise_for_status();meta=response.json()
            if meta.get("id")!=id or not meta.get("is_public",True):raise ValueError("Article identity/public status mismatch")
            files=[f for f in meta.get("files",[]) if f["name"].lower().endswith(".csv")]
            if not files:raise ValueError("No published CSV")
            record={"article_id":id,"title":meta.get("title"),"doi":meta.get("doi"),
                 "version":meta.get("version"),"license":meta.get("license",{}),"files":[]}
            for f in files:
                url=f"https://api.figshare.com/v2/file/download/{int(f['id'])}"
                r=session.get(url,timeout=(20,90));r.raise_for_status();body=r.content
                if f.get("size") is not None and len(body)!=f["size"]:raise ValueError("Published byte count mismatch")
                md5=hashlib.md5(body).hexdigest()
                expected=f.get("computed_md5") or f.get("supplied_md5")
                if expected and md5!=expected:raise ValueError("Published fingerprint mismatch")
                q={"file_id":f["id"],"name":f["name"],"url":url,"bytes":len(body),
                   "md5":md5,"sha256":hashlib.sha256(body).hexdigest(),**inspect(body,name)}
                record["files"].append(q)
            summary["datasets"][name]=record
        except Exception as e:
            errors.append(name);summary["datasets"][name]={"article_id":id,"error":str(e)}
    summary["status"]="ACQUIRED" if not errors else "INCOMPLETE"
    summary["scope"]="public anonymized observation and hydrology feasibility only; no restored locations, no inferred path or new effect"
    (out/"movement_data_receipt.json").write_text(json.dumps(summary,indent=2,allow_nan=False)+"\n")
    print("MOVEMENT_DATA_RECEIPT "+json.dumps(summary,allow_nan=False),flush=True)
    if errors:raise RuntimeError("Acquisition failed: "+",".join(errors))

def tests():
    q=inspect(b"fish_id,date,zone\nA,2019-01-01,X\nA,2019-01-02,Y\nA,2019-01-02,Z\nA,2019-01-03,Y\nB,2019-01-01,X\nB,2019-01-02,X\n","fish")
    assert q["individual_count"]==2 and q["individual_days"]==5
    assert q["multiple_recorded_state_days"]==1 and q["consecutive_single_state_day_pairs"]==1
    assert date("01/02/2019") is None
    print("Published-zone feasibility tests passed",flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path);p.add_argument("--self-test",action="store_true")
    a=p.parse_args()
    if a.self_test:tests()
    else:run(a.out)
