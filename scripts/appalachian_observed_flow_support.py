"""Observed USGS flow support on frozen Appalachian survey pairs.
No model until gauge correspondence and historical coverage are audited.
"""
import argparse,hashlib,io,json,math,re,zipfile,xml.etree.ElementTree as ET
from pathlib import Path,PurePosixPath
from collections import Counter
from urllib.parse import urlparse
import numpy as np
import pandas as pd
import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry
SWIM_ID="5ebe92af82ce476925e44b8f"
DOI="10.5066/P9J5CK2Y"
ROOT="https://www.sciencebase.gov/catalog/item/"+SWIM_ID
NLDI="https://api.water.usgs.gov/nldi/linked-data/nwissite/"
DV="https://waterservices.usgs.gov/nwis/dv/"
PAIR_HASH="51f7fa74c0acb1076eeae8d757c35fb5a8536026f27d8a84f5ef78d5ba543327"
SUMMARY_HASH="a166d8c6140f8a2ba83d6e943ade4457ecfd9b3bf29a6a82a38fe51fc83b2a1a"
S=requests.Session()
S.mount("https://",HTTPAdapter(max_retries=Retry(total=1,connect=1,read=1,backoff_factor=.5,status_forcelist=[429,500,502,503,504],allowed_methods={"GET"})))
def require(b,msg):
    if not b:raise ValueError(msg)
def clean(x):return json.loads(json.dumps(x,allow_nan=False,default=lambda z:z.item() if isinstance(z,np.generic) else str(z)))
def emit(k,x):print(k+" "+json.dumps(clean(x)),flush=True)
def write(p,x):p.write_text(json.dumps(clean(x),indent=2)+"\n")
def sha(b):return hashlib.sha256(b).hexdigest()
def fetch(url,params=None,cap=25*1024**2):
    b=bytearray()
    with S.get(url,params=params,stream=True,timeout=(15,75)) as r:
        emit("GAUGE_HTTP",{"host":urlparse(r.url).hostname,"path":urlparse(r.url).path,"status":r.status_code})
        r.raise_for_status()
        require(urlparse(r.url).scheme=="https" and (urlparse(r.url).hostname or "").endswith((".usgs.gov",".sciencebase.gov",".amazonaws.com")),"Unexpected source redirect")
        for c in r.iter_content(65536):
            b.extend(c);require(len(b)<=cap,"Response byte cap")
    return bytes(b)
def prior_frame(prior,expected):
    p=prior/"exact_coordinates_pairs.csv";q=prior/"appalachian_width_stage_summary.json"
    require(sha(p.read_bytes())==PAIR_HASH and sha(q.read_bytes())==SUMMARY_HASH,"Frozen artifact byte mismatch")
    j=json.loads(expected.read_text());require(j["run_id"]==47792065015 and json.loads(q.read_text())==j["summary"],"Prior identity")
    d=pd.read_csv(p,dtype={"site":str,"date0":str,"date1":str,"state":str,"source":str})
    require(len(d)==1114 and d.site.nunique()==201 and d.comid.nunique()==132 and not d.duplicated(["site","year0","month"]).any(),"Frozen pair support")
    for k in ("YOY","Adult"):
        v=np.log1p(100*d[k+"_count1"]/d.length)-np.log1p(100*d[k+"_count0"]/d.length)
        require(np.allclose(v,d[k+"_log1p_length_change"],rtol=0,atol=1e-12),"Frozen stage outcome changed")
    xy=[json.loads(v) for v in d.site]
    require(all(len(v)==6 for v in xy),"Frozen site key")
    d["lat"]=[float(v[4]) for v in xy];d["lon"]=[float(v[5]) for v in xy]
    for k in ("date0","date1"):d[k]=pd.to_datetime(d[k],errors="raise")
    require((d.date0.dt.year==d.year0).all() and (d.date1.dt.year==d.year0+1).all() and (d.date0.dt.month==d.date1.dt.month).all(),"Prior date gate")
    emit("GAUGE_PRIOR",{"pairs":len(d),"sites":d.site.nunique(),"comids":d.comid.nunique(),"sha256":PAIR_HASH})
    return d
def md_fields(b):
    r=ET.fromstring(b)
    return [{"field":a.findtext("attrlabl"),"definition":a.findtext("attrdef"),"codes":[{"code":x.findtext("edomv"),"definition":x.findtext("edomvd")} for x in a.iter("edom")]} for a in r.iter("attr")]
# Attribute-only audit: the earlier run verified all four geometry
# components, but the XML did not match its published MD5. Do not
# read or interpret the mismatching XML. The DBF already contains
# both sets of coordinates and the COMID, so no geometry download
# is needed for the fixed attribute-only candidate count.
PINNED_DBF={"url":"https://www.sciencebase.gov/catalog/file/get/5ebe92af82ce476925e44b8f?f=__disk__4c%2F16%2Fe5%2F4c16e587516531269ee2fe3e78e3fc79319f02bf","size":16295810,"sha256":"ddc9081a6a1280407617c121ad1b8c8f213ed65a451d0cd1be038d189d7efa6e","md5":"a1ec88ff2096c67afd56bedf053db2b7"}
def acquire(raw,out):
    from dbfread import DBF
    raw.mkdir(parents=True,exist_ok=True)
    p=raw/"SWIM_gage_loc.dbf"
    b=p.read_bytes() if p.exists() else fetch(PINNED_DBF["url"],cap=PINNED_DBF["size"])
    require(len(b)==PINNED_DBF["size"] and sha(b)==PINNED_DBF["sha256"] and hashlib.md5(b).hexdigest()==PINNED_DBF["md5"],"Pinned DBF changed")
    p.write_bytes(b)
    g=pd.DataFrame(iter(DBF(str(p),encoding="latin1",char_decode_errors="strict")))
    g.columns=[str(c).lower() for c in g]
    require({"gage_no","comid","lat_nwis","long_nwis","lat_snap","long_snap","qc_final","gage_type"}<=set(g.columns),"SWIM attributes: "+str(g.columns.tolist()))
    g["comid"]=pd.to_numeric(g.comid,errors="coerce")
    g["gage_no"]=g.gage_no.astype(str).str.strip()
    # Record inventory before applying the source identity guard.
    counts={k:{str(a):int(b) for a,b in g[k].value_counts(dropna=False).items()} for k in ("qc_final","gage_type")}
    receipt={"rows":len(g),"indexed":int((g.comid>0).sum()),"fields":list(g.columns),"duplicate_gage_rows":int(g.gage_no.duplicated(keep=False).sum()),"code_counts":counts,"pinned_dbf":PINNED_DBF,"metadata_status":"UNVERIFIED_XML_NO_QC_INTERPRETATION"}
    emit("GAUGE_SWIM_FRAME",receipt);write(out/"dbf_receipt.json",receipt)
    require(len(g)==13248 and int((g.comid>0).sum())==12422,"SWIM published indexed inventory discrepancy")
    require(receipt["duplicate_gage_rows"]==12,"Pinned duplicate inventory changed")
    # The official source has duplicate IDs. Keep all rows in the
    # inventory, quarantine entire duplicate identities and malformed
    # IDs rather than choose a record or halt unrelated reaches.
    g["duplicate_id"]=g.gage_no.duplicated(keep=False)
    g["malformed_id"]=~g.gage_no.str.fullmatch(r"\d{8,15}")
    g["id_eligible"]=~(g.duplicate_id|g.malformed_id)
    conflicts=g.loc[~g.id_eligible,["gage_no","comid","gage_type","qc_final","lat_nwis","long_nwis","lat_snap","long_snap","duplicate_id","malformed_id"]]
    diagnosis={"duplicate_rows":int(g.duplicate_id.sum()),"duplicate_ids":int(g.loc[g.duplicate_id,"gage_no"].nunique()),
        "malformed_indexed_rows":int((g.malformed_id&(g.comid>0)).sum()),"indexed_quarantined_rows":int((~g.id_eligible&(g.comid>0)).sum()),
        "conflicts":json.loads(conflicts.to_json(orient="records"))}
    write(out/"gage_id_diagnosis.json",diagnosis);emit("GAUGE_ID_DIAGNOSIS",diagnosis)
    return g,[]
def distance(lat1,lon1,lat2,lon2):
    a,b,c,d=map(math.radians,(lat1,lon1,lat2,lon2))
    x=math.sin((c-a)/2)**2+math.cos(a)*math.cos(c)*math.sin((d-b)/2)**2
    return 6371.0088*2*math.asin(min(1,math.sqrt(x)))
def match(p,g):
    sites=p[["site","comid","lat","lon","state"]].drop_duplicates()
    require(not sites.site.duplicated().any(),"Site identity")
    target=g[g.comid.isin(set(p.comid))].copy()
    keep=[x for x in ("gage_no","gage_name","gage_type","comid","comid_meas","state","qc_final","movedcomid","checked","reviewed","qc_notes1","rev_notes2","ver_notes3","gage_info","lat_nwis","long_nwis","lat_snap","long_snap","id_eligible") if x in target]
    tab=json.loads(target[keep].to_json(orient="records"))
    emit("GAUGE_EXACT_COMID_CANDIDATES",{"records_count":len(target),"unique_ids":int(target.gage_no.nunique()),"comids":int(target.comid.nunique()),"records":tab})
    r=[];unknown_sites=set()
    for v in sites.itertuples(index=False):
        a=target[target.comid==v.comid]
        for x in a.itertuples(index=False):
            try:coords=[float(x.lat_nwis),float(x.long_nwis),float(x.lat_snap),float(x.long_snap)]
            except (ValueError,TypeError):
                unknown_sites.add(v.site);continue
            if not np.isfinite(coords).all() or not (-90<=coords[0]<=90 and -90<=coords[2]<=90 and -180<=coords[1]<=180 and -180<=coords[3]<=180):
                unknown_sites.add(v.site);continue
            dn=distance(v.lat,v.lon,*coords[:2]);ds=distance(v.lat,v.lon,*coords[2:])
            r.append({"site":v.site,"comid":int(v.comid),"gage":x.gage_no,"distance_nwis_km":dn,"distance_snap_km":ds,
                "within_2km_both":dn<=2 and ds<=2,"qc_final":str(x.qc_final),"gage_type":str(x.gage_type),"id_eligible":bool(x.id_eligible)})
    z=pd.DataFrame(r,columns=["site","comid","gage","distance_nwis_km","distance_snap_km","within_2km_both","qc_final","gage_type","id_eligible"])
    near=z[z.within_2km_both==True].copy()
    ambiguous=set(near.loc[near.site.duplicated(keep=False),"site"])
    disputed=set(near.loc[near.id_eligible!=True,"site"])
    strict=near[~near.site.isin(ambiguous|disputed|unknown_sites)]
    q=p.merge(strict[["site","gage","distance_nwis_km","distance_snap_km","qc_final","gage_type"]],on="site",how="left",validate="many_to_one")
    exact_sites=set(sites.loc[sites.comid.isin(set(target.comid)),"site"])
    support={"input_sites":len(sites),"input_pairs":len(p),"input_comids":p.comid.nunique(),
        "exact_comid_gages":int(target.gage_no.nunique()),"exact_comid_records":len(target),"exact_comid_reaches":int(target.comid.nunique()),
        "exact_comid_sites":len(exact_sites),"exact_comid_pairs":int(p.site.isin(exact_sites).sum()),
        "exact_comid_valid_coordinate_sites":int(z.site.nunique()),
        "unique_near_gages":int(strict.gage.nunique()),"unique_near_sites":len(strict),"unique_near_reaches":int(strict.comid.nunique()),"unique_near_pairs":int(q.gage.notna().sum()),
        "ambiguous_near_sites":len(ambiguous),"invalid_id_near_sites":len(disputed),"unresolved_coordinate_sites":len(unknown_sites),
        "duplicate_id_records_on_target_reaches":int(target.duplicate_id.sum()),
        "upper_bound_gate":{"required_gages":10,"required_reaches":20,"required_pairs":40,
            "passed":bool(strict.gage.nunique()>=10 and strict.comid.nunique()>=20 and q.gage.notna().sum()>=40)},
        "scope":"Same SWIM COMID, unique undisputed station and raw/snap distance <=2 km; unknown coordinates block uniqueness; candidates only. No outcome-based selection."}
    emit("GAUGE_MATCH_SUPPORT",support)
    return q,z,strict,support
def corroborate(strict):
    rr=[]
    for gauge,g in strict.groupby("gage"):
        require(g.comid.nunique()==1,"Gauge assigned to multiple COMIDs")
        comid=int(g.comid.iloc[0]);r={"gage":gauge,"swim_comid":comid,"status":"UNKNOWN"}
        try:
            raw=fetch(NLDI+"USGS-"+gauge,{"f":"json"},cap=512*1024)
            j=json.loads(raw);f=j.get("features",[])
            props=[v.get("properties",{}) for v in f]
            r["nldi_properties"]=props;r["nldi_sha256"]=sha(raw)
            exact=[a for a in props if str(a.get("identifier",""))=="USGS-"+gauge and str(a.get("comid",""))==str(comid)]
            r["status"]="AGREES" if len(props)==len(exact)==1 else "NLDI_NOT_EXACT"
        except (requests.RequestException,ValueError,KeyError) as e:r["error"]=str(e)[:300]
        rr.append(r);emit("GAUGE_NLDI",r)
    return rr
def daily(gauge,start,end):
    raw=fetch(DV,{"format":"json","sites":gauge,"startDT":start,"endDT":end,"parameterCd":"00060","statCd":"00003","siteStatus":"all"},cap=18*1024**2)
    j=json.loads(raw);series=j.get("value",{}).get("timeSeries",[])
    rr=[];bad_series=[]
    for s in series:
        source=s.get("sourceInfo",{});var=s.get("variable",{})
        ids={str(x.get("value")) for x in source.get("siteCode",[]) if x.get("agencyCode")=="USGS"}
        code={str(x.get("value")) for x in var.get("variableCode",[])}
        stat={str(x.get("optionCode")) for x in var.get("options",{}).get("option",[]) if x.get("name")=="Statistic"}
        unit=var.get("unit",{}).get("unitCode")
        if ids!={gauge} or code!={"00060"} or stat!={"00003"} or unit not in ("ft3/s","ft^3/s"):
            bad_series.append({"site_ids":sorted(ids),"codes":sorted(code),"stats":sorted(stat),"unit":unit});continue
        nodata=float(var.get("noDataValue",-999999))
        for group in s.get("values",[]):
            for v in group.get("value",[]):
                try:value=float(v["value"])
                except (TypeError,ValueError):continue
                if not math.isfinite(value) or value<0 or value==nodata:continue
                # Approved historical daily mean only. No substitution of
                # missing/provisional values, preserve observed zero.
                qual=set(v.get("qualifiers",[]))
                if "A" not in qual or "P" in qual:continue
                day=pd.Timestamp(str(v["dateTime"])[:10])
                rr.append((day,value))
    d=pd.DataFrame(rr,columns=["day","flow_cfs"])
    if len(d):
        conflicts=d.groupby("day").flow_cfs.nunique()
        bad=set(conflicts[conflicts>1].index);d=d[~d.day.isin(bad)].drop_duplicates("day").sort_values("day")
    else:bad=set()
    receipt={"gage":gauge,"start":start,"end":end,"sha256":sha(raw),"series":len(series),"ignored_series":bad_series,"conflicting_days":len(bad),
        "approved_nonnegative_unique_days":len(d),"date_range":[str(d.day.min().date()),str(d.day.max().date())] if len(d) else None}
    return d,receipt
def support_dates(q,confirmed):
    # Freeze two exposure supports before any outcome inspection:
    # daily data in the three complete months preceding each survey
    # (same window as prior PDSI); and strictly intervening dates.
    # Request only the required historical interval for each gage.
    rows=[];series=[]
    for gauge,g in q[q.gage.isin(confirmed)].groupby("gage"):
        start=(g.date0.min().to_period("M")-3).start_time
        end=g.date1.max()-pd.Timedelta(days=1)
        try:d,rc=daily(gauge,str(start.date()),str(end.date()))
        except (requests.RequestException,ValueError,KeyError) as e:
            series.append({"gage":gauge,"status":"SOURCE_ERROR","error":str(e)[:350]});continue
        series.append(rc);emit("GAUGE_DAILY_RECEIPT",rc)
        lookup=dict(zip(d.day,d.flow_cfs))
        def period(a,b):
            n=int((b-a).days)+1
            v=np.array([lookup[x] for x in pd.date_range(a,b,freq="D") if x in lookup],float) if n>0 else np.array([])
            return {"expected_days":n,"days":len(v),"coverage":len(v)/n if n>0 else None,"mean_cfs":float(v.mean()) if len(v) and len(v)/n>=.9 else None}
        for v in g.itertuples(index=False):
            r={"site":v.site,"comid":int(v.comid),"gage":gauge,"date0":str(v.date0.date()),"date1":str(v.date1.date())}
            for k,t in (("pre0",v.date0),("pre1",v.date1)):
                m=t.to_period("M");r[k]=period((m-3).start_time,m.start_time-pd.Timedelta(days=1))
            r["between"]=period(v.date0+pd.Timedelta(days=1),v.date1-pd.Timedelta(days=1))
            r["endpoint_support"]=r["pre0"]["mean_cfs"] is not None and r["pre1"]["mean_cfs"] is not None
            r["gap_support"]=r["between"]["mean_cfs"] is not None
            rows.append(r)
    result={"confirmed_gages":len(confirmed),"series_receipts":series,"candidate_pairs_evaluated":len(rows),"endpoint_supported_pairs":sum(r["endpoint_support"] for r in rows),
        "endpoint_supported_reaches":len({r["comid"] for r in rows if r["endpoint_support"]}),"endpoint_supported_gages":len({r["gage"] for r in rows if r["endpoint_support"]}),
        "gap_supported_pairs":sum(r["gap_support"] for r in rows),"gap_supported_reaches":len({r["comid"] for r in rows if r["gap_support"]}),
        "scope":"Observed approved daily mean at gauge, candidate same-COMID stream-level proxy; no actual survey microhabitat flow, no model."}
    emit("GAUGE_DAILY_SUPPORT",result)
    return rows,result
def run(prior,expected,raw,out):
    out.mkdir(parents=True,exist_ok=True)
    p=prior_frame(prior,expected);g,meta=acquire(raw,out)
    q,candidates,strict,support=match(p,g)
    candidates.to_csv(out/"candidate_matches.csv",index=False)
    write(out/"match_support.json",support)
    # No automatic model even if supported: audit QC code definitions
    # and exact matching before the ecological fit. Independent NLDI
    # corroboration required for all flow support. Bound request count.
    require(strict.gage.nunique()<=30,"Candidate gauge query cap")
    # If even the optimistic strict-candidate upper bound fails, no
    # amount of NLDI or daily data acquisition can meet the macro gate.
    corr=corroborate(strict) if support["upper_bound_gate"]["passed"] else []
    confirmed={r["gage"] for r in corr if r["status"]=="AGREES"}
    # XML failed the published checksum; even an NLDI match cannot
    # replace the outstanding QC metadata. Do not run daily acquisition
    # or use any station for biological flow estimation in this audit.
    result={"source_doi":DOI,"match":support,"nldi":corr,
        "confirmed_candidate_gages":len(confirmed) if support["upper_bound_gate"]["passed"] else None,
        "candidate_pairs_with_nldi_agreement":int(q.gage.isin(confirmed).sum()) if support["upper_bound_gate"]["passed"] else None,
        "daily_status":"NOT_RUN_UNVERIFIED_QC_METADATA" if support["upper_bound_gate"]["passed"] else "NOT_EVALUABLE_INSUFFICIENT_CANDIDATE_UPPER_BOUND",
        "scope":"Attribute-only candidate support. No QC certification, flow or stage model. Do not call no candidates absence of local streamflow."}
    write(out/"gauge_support_summary.json",result)
    emit("GAUGE_FINAL_SUPPORT",result)
def tests():
    assert distance(35,-80,35,-80)==0
    assert 1<distance(35,-80,35.01,-80)<1.2
    print("Geodesic and identity checks passed",flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true")
    for k in ("prior","expected","raw","out"):p.add_argument("--"+k,type=Path)
    a=p.parse_args()
    if a.self_test:tests()
    else:run(a.prior,a.expected,a.raw,a.out)
