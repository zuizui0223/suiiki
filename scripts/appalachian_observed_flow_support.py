"""Observed USGS flow support on frozen Appalachian survey pairs.
No model until gauge correspondence and historical coverage are audited.
"""
import argparse,hashlib,io,json,math,re,zipfile,xml.etree.ElementTree as ET
from pathlib import Path,PurePosixPath
from collections import Counter
from urllib.parse import urlparse
import numpy as np
import pandas as pd
import geopandas as gpd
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
def acquire(raw,out):
    raw.mkdir(parents=True,exist_ok=True)
    m=json.loads(fetch(ROOT,{"format":"json"},cap=2*1024**2))
    require(m.get("id")==SWIM_ID and "streamgages" in str(m.get("title","")).lower() and "nhdplus" in str(m.get("title","")).lower() and DOI.lower() in json.dumps(m).lower(),"SWIM title/DOI identity")
    # USGS sbtools item_list_files documentation explicitly uses
    # this exact item as an example of files stored in extension facets:
    # https://doi-usgs.github.io/sbtools/reference/item_list_files.html
    # Traverse only advertised public file records in the official item.
    files=[];seen=set()
    pools=[("root",m.get("files") or [])]
    facets=m.get("facets") or []
    require(isinstance(facets,list),"Unexpected facet structure")
    for ft in facets:
        label=str(ft.get("className",""))
        pools.append((label,ft.get("files") or []))
    emit("GAUGE_FACETS",{"root_keys":sorted(m.keys()),"facets":[{"class":ft.get("className"),"keys":sorted(ft.keys()),"file_count":len(ft.get("files") or [])} for ft in facets]})
    for origin,ff in pools:
        require(isinstance(ff,list),"Unexpected advertised file inventory")
        for f in ff:
            r={k:f.get(k) for k in ("name","url","size","checksum","contentType")}
            require(isinstance(r["name"],str),"Missing advertised file name")
            identity=(r["name"],r["url"])
            if identity in seen:continue
            seen.add(identity);files.append({**r,"facet":origin})
    emit("GAUGE_MANIFEST",{"id":SWIM_ID,"title":m["title"],"doi":DOI,"files":files,"has_children":m.get("hasChildren")})
    require(0<len(files)<=30,"Unexpected root/facet SWIM manifest")
    write(out/"source_manifest.json",{"id":SWIM_ID,"doi":DOI,"title":m["title"],"files":files})
    got=[];budget=0;meta=[];shape_zips=[]
    for f in files:
        name=f["name"];size=f["size"];u=f["url"];ext=Path(name).suffix.lower()
        if ext not in (".zip",".xml",".shp",".shx",".dbf",".prj",".cpg"):continue
        require(Path(name).name==name and isinstance(size,int) and 0<size<=35*1024**2,"SWIM file identity/size")
        require(budget+size<=70*1024**2,"SWIM total byte cap")
        require(isinstance(u,str) and urlparse(u).scheme=="https" and urlparse(u).hostname in ("www.sciencebase.gov","sciencebase.gov","prod-is-usgs-sb-prod-publish.s3.amazonaws.com"),"Unexpected file URL")
        b=fetch(u,cap=size);require(len(b)==size,"SWIM published byte count")
        ck=f.get("checksum") or {};alg=str(ck.get("type","")).lower().replace("-","")
        require(alg in ("md5","sha1","sha256") and ck.get("value"),"Missing supported published checksum")
        require(hashlib.new(alg,b).hexdigest().lower()==str(ck["value"]).lower(),"SWIM checksum mismatch")
        p=raw/name;p.write_bytes(b);budget+=size
        r={"name":name,"size":size,"sha256":sha(b),"published_checksum":ck}
        if ext==".xml":
            fields=md_fields(b);r["fields"]=fields;meta.extend(fields)
        elif ext==".zip":
            with zipfile.ZipFile(p) as z:
                ff=[i for i in z.infolist() if not i.is_dir()]
                require(len(ff)<=100 and sum(i.file_size for i in ff)<=180*1024**2,"SWIM zip cap")
                require(all(not PurePosixPath(i.filename).is_absolute() and ".." not in PurePosixPath(i.filename).parts for i in ff),"Unsafe archive")
                shp=[i.filename for i in ff if Path(i.filename).suffix.lower()==".shp"]
                r["members"]=[{"name":i.filename,"bytes":i.file_size} for i in ff]
                if len(shp)==1:shape_zips.append(p)
                for i in ff:
                    if Path(i.filename).suffix.lower()==".xml" and i.file_size<2*1024**2:
                        try:meta.extend(md_fields(z.read(i)))
                        except ET.ParseError:pass
        got.append(r);write(out/"source_receipt.json",{"files":got,"metadata_fields":meta});emit("GAUGE_FILE",{k:v for k,v in r.items() if k!="fields"})
    emit("GAUGE_FIELD_DEFINITIONS",[a for a in meta if str(a["field"]).lower() in ("gage_no","gage_type","comid","qc_final","movedcomid","checked","reviewed","lat_nwis","long_nwis","lat_snap","long_snap","qc_notes1","rev_notes2","ver_notes3","gage_info")])
    standalone=list(raw.glob("*.shp"))
    require(len(shape_zips)+len(standalone)==1,"Need exactly one verified SWIM shapefile")
    g=gpd.read_file("zip://"+str(shape_zips[0].resolve()) if shape_zips else standalone[0],ignore_geometry=True)
    g.columns=[str(c).lower() for c in g]
    require({"gage_no","comid","lat_nwis","long_nwis","lat_snap","long_snap","qc_final","gage_type"}<=set(g.columns),"SWIM attributes: "+str(g.columns.tolist()))
    g["comid"]=pd.to_numeric(g.comid,errors="coerce")
    g["gage_no"]=g.gage_no.astype(str).str.strip()
    require(not g.gage_no.duplicated().any(),"Duplicate streamgage ID")
    require(len(g)==13248 and int((g.comid>0).sum())==12422,"SWIM published indexed inventory discrepancy")
    require(g.loc[g.comid>0,"gage_no"].str.fullmatch(r"\d{8,15}").all(),"Malformed gage identifiers")
    counts={k:{str(a):int(b) for a,b in g[k].value_counts(dropna=False).items()} for k in ("qc_final","gage_type")}
    emit("GAUGE_SWIM_FRAME",{"rows":len(g),"indexed":int((g.comid>0).sum()),"fields":list(g.columns),"code_counts":counts})
    return g,meta
def distance(lat1,lon1,lat2,lon2):
    a,b,c,d=map(math.radians,(lat1,lon1,lat2,lon2))
    x=math.sin((c-a)/2)**2+math.cos(a)*math.cos(c)*math.sin((d-b)/2)**2
    return 6371.0088*2*math.asin(min(1,math.sqrt(x)))
def match(p,g):
    sites=p[["site","comid","lat","lon","state"]].drop_duplicates()
    require(not sites.site.duplicated().any(),"Site identity")
    target=g[g.comid.isin(set(p.comid))].copy()
    keep=[x for x in ("gage_no","gage_name","gage_type","comid","comid_meas","state","qc_final","movedcomid","checked","reviewed","qc_notes1","rev_notes2","ver_notes3","gage_info","lat_nwis","long_nwis","lat_snap","long_snap") if x in target]
    tab=json.loads(target[keep].to_json(orient="records"))
    emit("GAUGE_EXACT_COMID_CANDIDATES",{"gages":len(target),"comids":int(target.comid.nunique()),"records":tab})
    r=[]
    for s in sites.itertuples(index=False):
        a=target[target.comid==s.comid]
        for v in a.itertuples(index=False):
            coords=[float(v.lat_nwis),float(v.long_nwis),float(v.lat_snap),float(v.long_snap)]
            if not np.isfinite(coords).all() or not (-90<=coords[0]<=90 and -90<=coords[2]<=90 and -180<=coords[1]<=180 and -180<=coords[3]<=180):continue
            dn=distance(s.lat,s.lon,*coords[:2]);ds=distance(s.lat,s.lon,*coords[2:])
            r.append({"site":s.site,"comid":int(s.comid),"gage":v.gage_no,"distance_nwis_km":dn,"distance_snap_km":ds,
                "within_2km_both":dn<=2 and ds<=2,"qc_final":str(v.qc_final),"gage_type":str(v.gage_type)})
    z=pd.DataFrame(r,columns=["site","comid","gage","distance_nwis_km","distance_snap_km","within_2km_both","qc_final","gage_type"])
    strict=z[z.within_2km_both==True].copy()
    ambiguous=set(strict.loc[strict.site.duplicated(keep=False),"site"])
    strict=strict[~strict.site.isin(ambiguous)]
    q=p.merge(strict[["site","gage","distance_nwis_km","distance_snap_km","qc_final","gage_type"]],on="site",how="left",validate="many_to_one")
    support={"input_sites":len(sites),"input_pairs":len(p),"input_comids":p.comid.nunique(),"exact_comid_gages":len(target),
        "exact_comid_reaches":int(target.comid.nunique()),"exact_comid_sites":int(z.site.nunique()),"exact_comid_pairs":int(p.site.isin(z.site).sum()),
        "unique_near_gages":int(strict.gage.nunique()),"unique_near_sites":len(strict),"unique_near_reaches":int(strict.comid.nunique()),"unique_near_pairs":int(q.gage.notna().sum()),"ambiguous_near_sites":len(ambiguous),
        "scope":"Same SWIM COMID, unique station and raw/snap distance <=2 km; candidates, not certified local flow. No outcome-based station selection."}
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
    corr=corroborate(strict)
    confirmed={r["gage"] for r in corr if r["status"]=="AGREES"}
    dates,flow=support_dates(q,confirmed)
    result={"source_doi":DOI,"match":support,"nldi":corr,"daily":flow,
        "scope":"No stage outcome estimates. Candidate observed-flow support; SWIM QC codes must be reviewed before any model. Nonmatches are not evidence of no flow or biological equivalence."}
    write(out/"gauge_support_summary.json",result);write(out/"interval_support.json",dates)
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
