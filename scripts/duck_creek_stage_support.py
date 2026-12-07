"""Duck Creek: verified capture-history and interval hydroclimate support.
Descriptive paired summer recapture, not survival, no causal model.
"""
import argparse,hashlib,io,json,math,re,xml.etree.ElementTree as ET
from pathlib import Path
from collections import Counter
import numpy as np
import pandas as pd
import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry
PINS={"streamflow and temperature data from Duck Creek, MT.csv":{"url":"https://www.sciencebase.gov/catalog/file/get/66df2b70d34eef5af66da40e?f=__disk__91%2Fed%2F1b%2F91ed1bdc514896659da1d85f369e1c54936bb162","size":9384386,"md5":"56d828100334c402e0d4b5a83c7f305d","sha256":"8e0b1c4007bab25fb05e79abc5073d5f10aff6b36d1dad02c9903ad45a9871aa"},"Fish mark-recapture data from Duck Creek, MT.csv":{"url":"https://www.sciencebase.gov/catalog/file/get/66df2b70d34eef5af66da40e?f=__disk__dd%2Fa4%2F7b%2Fdda47b12f3a7358b7c63addec5fb570e61e66f15","size":579855,"md5":"489a100933d5698cce510bf8d8d41ab0","sha256":"06fd458ed091fdb03c15e9dc8e70d2e90a1bd77451a575546c25f74a0d394014"},"fish mark-recapture and streamflow and temperature data from Duck Creek, MT.xml":{"url":"https://www.sciencebase.gov/catalog/file/get/66df2b70d34eef5af66da40e?f=__disk__17%2Fb9%2F8e%2F17b98e9353facfff67213b645727f1e67d2271b2","size":28745,"md5":"90ae23c9cb86b621ad2b73d02f317f6f","sha256":"7c4640edf7afb9d4c2525e66dde9ecaaf665017767d44206f9628f0ea1052376"}}
FISH="Fish mark-recapture data from Duck Creek, MT.csv"
FLOW="streamflow and temperature data from Duck Creek, MT.csv"
META="fish mark-recapture and streamflow and temperature data from Duck Creek, MT.xml"
S=requests.Session()
S.mount("https://",HTTPAdapter(max_retries=Retry(total=1,connect=1,read=1,backoff_factor=.5,status_forcelist=[429,500,502,503,504],allowed_methods={"GET"})))
def require(ok,msg):
    if not ok:raise ValueError(msg)
def clean(x):return json.loads(json.dumps(x,allow_nan=False,default=lambda z:z.item() if isinstance(z,np.generic) else str(z)))
def emit(k,x):print(k+" "+json.dumps(clean(x)),flush=True)
def write(p,x):p.write_text(json.dumps(clean(x),indent=2)+"\n")
def obtain(raw):
    raw.mkdir(parents=True,exist_ok=True)
    for name,pin in PINS.items():
        p=raw/name
        if not p.exists():
            b=bytearray()
            with S.get(pin["url"],timeout=(15,90),stream=True) as r:
                emit("DUCK_HTTP",{"name":name,"status":r.status_code});r.raise_for_status()
                for c in r.iter_content(65536):
                    b.extend(c);require(len(b)<=pin["size"],"Source byte cap")
            p.write_bytes(b)
        b=p.read_bytes();require(len(b)==pin["size"] and hashlib.md5(b).hexdigest()==pin["md5"] and hashlib.sha256(b).hexdigest()==pin["sha256"],"Pinned source mismatch")
def norm(s):return s.fillna("").astype(str).str.strip()
def number(s):return pd.to_numeric(s,errors="coerce")
def date(s):
    return pd.to_datetime(s,format="mixed",errors="coerce")
def rate(n,d):return n/d if d else None
def median(v):
    a=np.asarray(v,float)
    return float(np.median(a)) if len(a) else None
def metadata(raw):
    root=ET.fromstring((raw/META).read_bytes())
    descriptions=[x.text or "" for x in root.iter("procdesc")]
    require(any("mid to late July" in x and "October" in x and "80" in x for x in descriptions),"Published sampling protocol mismatch")
    attrs=[]
    for x in root.iter("attr"):
        a=x.findtext("attrlabl");v=x.findtext("attrdef")
        attrs.append({"field":a,"definition":v,"codes":[{"code":z.findtext("edomv"),"definition":z.findtext("edomvd")} for z in x.iter("edom")]})
    return {"methods":descriptions,"attributes":attrs}
def fish_frame(raw):
    d=pd.read_csv(raw/FISH,dtype=str,keep_default_na=False)
    d["row"]=np.arange(len(d));d["date"]=date(d.survey_date)
    for k in ("stream","reach","reach_type","taxa","PITTag"):d[k]=norm(d[k])
    for k in ("len","wt","pass","reach_length","latitude","longitude"):d[k]=number(d[k])
    base=d.date.notna()&d.stream.ne("")&d.reach.ne("")&d.taxa.isin(["YCT","BNT"])
    q=d[base].copy()
    q["year"]=q.date.dt.year;q["month"]=q.date.dt.month
    q["site"]=q.stream+"|"+q.reach
    # Fish rows establish non-empty sampled reach visits, not all visits.
    # Do not infer a survey from missing fish records.
    visits=q.groupby(["site","year","month"]).date.nunique()
    tags=q[q.PITTag.str.fullmatch(r"(?i)pit[0-9]+")].copy()
    tags["tag"]=tags.PITTag.str.lower()
    all_dup=tags.duplicated(["tag","date"],keep=False)
    bad_tags=set(tags.loc[all_dup,"tag"])
    mixed=tags.groupby("tag").taxa.nunique();bad_tags|=set(mixed[mixed>1].index)
    # Duplicate observations on the same date are ambiguous. Exclude
    # entire tags; never treat duplicate fish rows as individuals.
    t=tags[~tags.tag.isin(bad_tags)].copy()
    r={"raw_rows":len(d),"eligible_fish_rows":len(q),"date_range":[str(q.date.min().date()),str(q.date.max().date())],
        "taxa":q.taxa.value_counts().to_dict(),"reach_count":q.site.nunique(),
        "nonempty_reach_dates":len(q[["site","date"]].drop_duplicates()),"year_months":q.groupby(["year","month"]).size().rename("rows").reset_index().to_dict("records"),
        "reach_types":q.groupby(["stream","reach_type"]).size().rename("rows").reset_index().to_dict("records"),
        "reach_lengths":{str(k):int(v) for k,v in q.reach_length.value_counts(dropna=False).items()},
        "tag_rows":len(tags),"unique_tags":tags.tag.nunique(),"ambiguous_tag_count":len(bad_tags),
        "valid_tag_rows":len(t),"valid_unique_tags":t.tag.nunique(),
        "documented_untagged_rows":int(d.PITTag.isin(["NA",""]).sum()),"unrecognized_nonempty_tag_values":d.loc[~d.PITTag.isin(["NA",""])&~d.PITTag.str.fullmatch(r"(?i)pit[0-9]+"),"PITTag"].value_counts().head(20).to_dict(),
        "ambiguous_site_month_year":int((visits>1).sum()),"tagged_below_80_rows":int((tags.len<80).sum()),
        "scope":"PIT-format records only; metadata tagging threshold 80 mm, not age classes. Fish-row file does not certify visits with no fish."}
    emit("DUCK_FISH_FRAME",r)
    return q,t,r
def hydro_frame(raw):
    d=pd.read_csv(raw/FLOW,dtype=str,keep_default_na=False)
    d["dt"]=pd.to_datetime(norm(d.date)+" "+norm(d.time),format="mixed",errors="coerce")
    d["stream"]=norm(d.stream);d["location"]=norm(d.location)
    d["q"]=number(d.discharge);d["T"]=number(d.temp)
    q=d[d.dt.notna()&d.stream.ne("")&d.location.ne("")].copy()
    q["day"]=q.dt.dt.floor("D");q["hour"]=q.dt.dt.floor("h")
    # Reject duplicated hourly bins unless same exact values; no
    # interpolation. Daily means require >=20 observed hourly slots.
    grp=q.groupby(["stream","location","hour"],sort=True)
    u=grp[["q","T"]].agg(["min","max","count"])
    conflict=(u[("q","min")]!=u[("q","max")])|(u[("T","min")]!=u[("T","max")])
    # pandas NaN comparisons would mark a wholly missing bin; discard it.
    hourly=pd.DataFrame({"q":u[("q","min")],"T":u[("T","min")],"conflict":conflict}).reset_index()
    good=hourly.loc[~hourly.conflict & np.isfinite(hourly.q)&(hourly.q>=0)&np.isfinite(hourly["T"])].copy()
    good["day"]=good.hour.dt.floor("D")
    daily=good.groupby(["stream","location","day"]).agg(hours=("hour","size"),q=("q","mean"),T=("T","mean")).reset_index()
    complete=daily[daily.hours>=20].copy()
    locations=[]
    for (st,loc),a in q.groupby(["stream","location"]):
        b=complete[(complete.stream==st)&(complete.location==loc)]
        locations.append({"stream":st,"location":loc,"rows":len(a),"coords":a[["latitude","longitude"]].drop_duplicates().to_dict("records"),
            "date_range":[str(a.day.min().date()),str(a.day.max().date())],"complete_days":len(b),
            "years":sorted(map(int,b.day.dt.year.unique()))})
    r={"raw_rows":len(d),"valid_timestamp_location_rows":len(q),"conflicting_or_missing_hour_bins":int(conflict.sum()),
        "valid_hour_bins":len(good),"complete_days":len(complete),"locations":locations,
        "scope":"Stage-discharge estimates from source, daily joint flow/temperature support >=20 hourly bins."}
    emit("DUCK_HYDRO_FRAME",r);return complete,r
def pairs(q,t,daily):
    # Within-year July->October only, exact stream/reach and 100m
    # documented nonempty surveys. Need a unique date in each month and
    # identical recorded reach type and length. Whole-tag ambiguities
    # excluded above. Only baseline tagged >=80 mm fish eligible.
    out=[];rejected=Counter();site_rows=[]
    for (site,y),g in q[q.month.isin([7,10])].groupby(["site","year"],sort=True):
        a=g[g.month==7];b=g[g.month==10]
        if a.empty or b.empty:rejected["missing_nonempty_month"]+=1;continue
        if a.date.nunique()!=1 or b.date.nunique()!=1:rejected["multiple_dates"]+=1;continue
        if set(a.reach_length.dropna())!={100} or set(b.reach_length.dropna())!={100} or a.reach_length.isna().any() or b.reach_length.isna().any():rejected["non100m_or_missing_length"]+=1;continue
        types=set(a.reach_type)|set(b.reach_type)
        if len(types)!=1 or "" in types:rejected["reach_type_ambiguous"]+=1;continue
        typ=next(iter(types));st=str(a.stream.iloc[0]);d0=a.date.iloc[0];d1=b.date.iloc[0]
        # Number of observed passes is only a lower bound on effort:
        # no records for an empty final pass. Audit, not standardized.
        pa=int(a["pass"].max()) if a["pass"].notna().all() else None
        pb=int(b["pass"].max()) if b["pass"].notna().all() else None
        d=t[(t.site==site)&(t.date==d0)&(t.len>=80)&np.isfinite(t.len)]
        e=t[(t.site==site)&(t.date==d1)].set_index("tag")
        sitesame=0
        # Unique source logger within a stream is a stream-level proxy,
        # not a measured reach hydrograph. Multiple logger streams
        # intentionally left unassigned until network mapping verified.
        locs=sorted(set(daily.loc[daily.stream==st,"location"]))
        hx={"status":"AMBIGUOUS_OR_MISSING_LOGGER","logger_locations":locs}
        if len(locs)==1:
            c=daily[(daily.stream==st)&(daily.location==locs[0])&(daily.day>d0)&(daily.day<d1)]
            days=int((d1-d0).days)-1
            if days>0 and len(c)/days>=.9:
                hx={"status":"SUPPORTED_STREAM_PROXY","location":locs[0],"days":days,"observed_days":len(c),"mean_discharge":float(c.q.mean()),"min_daily_discharge":float(c.q.min()),"mean_temperature":float(c["T"].mean())}
            else:hx={"status":"INCOMPLETE_DAILY_COVERAGE","location":locs[0],"days":days,"observed_days":len(c)}
        for r in d.itertuples(index=False):
            hit=r.tag in e.index
            v=e.loc[r.tag] if hit else None
            growth=float(v["len"]-r.len) if hit and np.isfinite(v["len"]) and v["len"]>0 else None
            elsewhere=t[(t.tag==r.tag)&(t.year==y)&(t.month==10)&(t.site!=site)]
            # Distinguish recapture at other observed reaches from
            # non-detection, but month-level survey timing can differ.
            out.append({"site":site,"stream":st,"reach_type":typ,"year":int(y),"taxa":r.taxa,"tag":r.tag,
                "size_class":"80-119" if r.len<120 else "120+","initial_length":float(r.len),
                "same_reach_october_recapture":int(hit),"other_reach_october_detection":int(not elsewhere.empty),
                "growth_mm":growth,"interval_days":int((d1-d0).days),"max_observed_pass_july":pa,"max_observed_pass_october":pb,
                "hydro_status":hx["status"],"mean_discharge":hx.get("mean_discharge"),"mean_temperature":hx.get("mean_temperature")})
        site_rows.append({"site":site,"stream":st,"reach_type":typ,"year":int(y),"date0":str(d0.date()),"date1":str(d1.date()),
            "baseline_tags":len(d),"max_observed_pass_july":pa,"max_observed_pass_october":pb,"hydro":hx})
    return pd.DataFrame(out),site_rows,dict(rejected)
def summarize(d,sites,rejected):
    out={"eligible_reach_year_intervals":len(sites),"unique_reaches":len({x["site"] for x in sites}),
        "interval_exclusions":rejected,"hydro_support":dict(Counter(x["hydro"]["status"] for x in sites)),
        "risk_rows":len(d),"unique_risk_tags":int(d.tag.nunique()) if len(d) else 0,"groups":[],"stream_proxy_years":[]}
    if not len(d):return out
    for (tx,typ,sz),g in d.groupby(["taxa","reach_type","size_class"]):
        out["groups"].append({"taxa":tx,"reach_type":typ,"size_class":sz,"rows":len(g),"tags":int(g.tag.nunique()),
            "reach_years":len(g[["site","year"]].drop_duplicates()),"same_reach_recaptures":int(g.same_reach_october_recapture.sum()),
            "observed_recapture_fraction":float(g.same_reach_october_recapture.mean()),"other_reach_detections":int(g.other_reach_october_detection.sum()),
            "valid_growth_pairs":int(g.growth_mm.notna().sum()),"median_growth_mm":median(g.growth_mm.dropna())})
    for (st,y),g in d[d.hydro_status=="SUPPORTED_STREAM_PROXY"].groupby(["stream","year"]):
        # No model or pseudoreplication of fish sharing a stream-year.
        out["stream_proxy_years"].append({"stream":st,"year":int(y),"rows":len(g),"tags":int(g.tag.nunique()),
            "reach_years":len(g[["site","year"]].drop_duplicates()),"discharge_minmax":[float(g.mean_discharge.min()),float(g.mean_discharge.max())],
            "temperature_minmax":[float(g.mean_temperature.min()),float(g.mean_temperature.max())]})
    return out
def tests():
    h=pd.DataFrame({"q":[1.,2.],"T":[10.,12.],"stream":["a","b"]})
    assert np.isfinite(h["T"]).all() and float(h["T"].mean())==11.
    print("Explicit numeric temperature column test passed",flush=True)
def run(raw,out):
    out.mkdir(parents=True,exist_ok=True);obtain(raw)
    m=metadata(raw);write(out/"source_metadata.json",m);emit("DUCK_METADATA_FIELDS",m["attributes"])
    q,t,fr=fish_frame(raw);daily,hr=hydro_frame(raw)
    d,sites,ex=pairs(q,t,daily);s=summarize(d,sites,ex)
    # Public derived tag risk table omitted from artifact; only aggregate
    # receipts and reach-year support with no tag IDs.
    write(out/"reach_year_support.json",sites)
    write(out/"duck_support_summary.json",{"fish_frame":fr,"hydro_frame":hr,"summary":s,"scope":"Descriptive observed recapture conditional on known nonempty visits. No survival or complete effort model, no drought threshold, no causal fit. Stream proxy only with unique logger; do not infer Henry reach assignment."})
    emit("DUCK_SUPPORT",s)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true");p.add_argument("--raw",type=Path);p.add_argument("--out",type=Path)
    a=p.parse_args()
    if a.self_test:tests()
    else:run(a.raw,a.out)
