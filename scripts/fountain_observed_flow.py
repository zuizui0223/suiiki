"""Retrieve approved daily discharge at the two published Fountain Creek gages.
No fish outcome read. Fixed station identities from USGS SIR 2024-5074.
"""
import argparse,hashlib,json,math
from pathlib import Path
from collections import Counter
import numpy as np
import pandas as pd
import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry
GAGES=("07105800","07106000")
START="1983-01-01";END="2025-12-31"
DV="https://waterservices.usgs.gov/nwis/dv/"
S=requests.Session()
S.mount("https://",HTTPAdapter(max_retries=Retry(total=1,connect=1,read=1,backoff_factor=.5,status_forcelist=[429,500,502,503,504],allowed_methods={"GET"})))
def clean(x):return json.loads(json.dumps(x,allow_nan=False,default=lambda v:v.item() if isinstance(v,np.generic) else str(v)))
def emit(k,v):print(k+" "+json.dumps(clean(v)),flush=True)
def write(p,v):p.write_text(json.dumps(clean(v),indent=2)+"\n")
def req(b,msg):
    if not b:raise ValueError(msg)
def fetch(gage,out):
    b=bytearray()
    with S.get(DV,params={"format":"json","sites":gage,"startDT":START,"endDT":END,"parameterCd":"00060","statCd":"00003","siteStatus":"all"},timeout=(15,80),stream=True) as r:
        emit("FOUNTAIN_FLOW_HTTP",{"gage":gage,"status":r.status_code,"url":r.url})
        r.raise_for_status()
        for c in r.iter_content(65536):
            b.extend(c);req(len(b)<=25*1024**2,"Byte cap")
    j=json.loads(b);series=j.get("value",{}).get("timeSeries",[])
    rc={"gage":gage,"source":"USGS NWIS daily values","source_sha256":hashlib.sha256(b).hexdigest(),"bytes":len(b),"series":len(series),"series_details":[]}
    rows=[];qcodes=Counter();invalid=Counter()
    for s in series:
        info=s.get("sourceInfo",{});v=s.get("variable",{})
        ids={str(x.get("value")) for x in info.get("siteCode",[]) if x.get("agencyCode")=="USGS"}
        param={str(x.get("value")) for x in v.get("variableCode",[])}
        stat={str(x.get("optionCode")) for x in v.get("options",{}).get("option",[]) if x.get("name")=="Statistic"}
        unit=v.get("unit",{}).get("unitCode")
        ds={"ids":sorted(ids),"parameter":sorted(param),"statistic":sorted(stat),"unit":unit,"site_name":info.get("siteName"),"position":info.get("geoLocation",{}),"series_name":s.get("name"),"no_data":v.get("noDataValue")}
        rc["series_details"].append(ds)
        if ids!={gage} or param!={"00060"} or stat!={"00003"} or unit not in ("ft3/s","ft^3/s"):
            ds["accepted"]=False;continue
        ds["accepted"]=True
        sentinel=float(v.get("noDataValue",-999999))
        for group in s.get("values",[]):
            for x in group.get("value",[]):
                quals=set(x.get("qualifiers",[]));qcodes[";".join(sorted(quals))]+=1
                if "A" not in quals or "P" in quals:invalid["not_approved"]+=1;continue
                try:val=float(x["value"]);date=pd.Timestamp(str(x["dateTime"])[:10])
                except (ValueError,TypeError,KeyError):invalid["invalid_value_or_date"]+=1;continue
                if not math.isfinite(val) or val==sentinel or val<0 or not pd.Timestamp(START)<=date<=pd.Timestamp(END):
                    invalid["invalid_discharge_or_range"]+=1;continue
                rows.append((date,val))
    d=pd.DataFrame(rows,columns=["date","flow_cfs"])
    if len(d):
        conflict=d.groupby("date").flow_cfs.nunique()
        bad=set(conflict[conflict>1].index)
        d=d[~d.date.isin(bad)].drop_duplicates("date").sort_values("date")
    else:bad=set()
    rc.update({"qualifier_counts":dict(qcodes),"invalid":dict(invalid),"conflicting_days":len(bad),"approved_days":len(d),"date_range":[str(d.date.min().date()),str(d.date.max().date())] if len(d) else None})
    if len(d):
        d.insert(0,"gage",gage);d.to_csv(out/(gage+"_daily.csv"),index=False,date_format="%Y-%m-%d")
    # A fixed pre-fish reference interval for low flow. Require >=90%
    # coverage in each calendar month; retain unavailable months.
    ref=d[(d.date>=pd.Timestamp("1983-01-01"))&(d.date<=pd.Timestamp("2002-12-31"))] if len(d) else d
    thresholds={}
    for month in range(1,13):
        days=sum(pd.Period(year=y,month=month,freq="M").days_in_month for y in range(1983,2003))
        v=ref.loc[ref.date.dt.month==month,"flow_cfs"] if len(ref) else pd.Series(dtype=float)
        thresholds[str(month)]={"expected":days,"observed":len(v),"q20_cfs":float(v.quantile(.2)) if len(v)>=.9*days else None}
    rc["reference_monthly_q20"]=thresholds
    annual=[]
    for y in range(2003,2026):
        lo=pd.Timestamp(y,5,1);hi=pd.Timestamp(y,8,31)
        z=d[(d.date>=lo)&(d.date<=hi)].copy() if len(d) else d.copy()
        n=(hi-lo).days+1;days=len(z);r={"year":y,"expected_days":n,"approved_days":days}
        if days>=.9*n:
            r["mean_cfs"]=float(z.flow_cfs.mean())
            r["high_flow_days_gt_20m3s"]=int((z.flow_cfs>20/.028316846592).sum())
            q=z.date.dt.month.map({int(k):v["q20_cfs"] for k,v in thresholds.items()})
            if q.notna().all():
                r["low_flow_days_at_or_below_reference_q20"]=int((z.flow_cfs<=q).sum())
                r["low_flow_fraction"]=r["low_flow_days_at_or_below_reference_q20"]/days
        annual.append(r)
    rc["may_august_support"]=annual
    write(out/(gage+"_receipt.json"),rc);emit("FOUNTAIN_FLOW_RECEIPT",rc)
    return rc
def run(out):
    out.mkdir(parents=True,exist_ok=True);rr=[]
    for g in GAGES:
        try:rr.append(fetch(g,out))
        except (requests.RequestException,ValueError,KeyError,TypeError) as e:
            r={"gage":g,"status":"SOURCE_ERROR","error":str(e)[:600]};rr.append(r);emit("FOUNTAIN_FLOW_ERROR",r)
    write(out/"flow_support_summary.json",{"gages":rr,"scope":"Approved daily mean discharge at two published gages, not fish-site/year support until verified. Low-flow reference fixed 1983–2002; not drought extent or biological effect."})
    emit("FOUNTAIN_FLOW_GATE",{"gages_with_approved_days":sum(r.get("approved_days",0)>0 for r in rr),"gages":len(rr),"flow_years":{r["gage"]:sum("mean_cfs" in v for v in r.get("may_august_support",[])) for r in rr},"low_flow_years":{r["gage"]:sum("low_flow_fraction" in v for v in r.get("may_august_support",[])) for r in rr}})
    req(any(r.get("approved_days",0)>0 for r in rr),"No approved daily records")
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path,required=True);a=p.parse_args();run(a.out)
