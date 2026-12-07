"""Independent 2022 McRae Creek low-flow/warming manipulation (EDI AS014 v3).
Verified public EML and CSVs; no treatment replication or causal p-values.
"""
import argparse, hashlib, io, json, math, re, xml.etree.ElementTree as ET
from pathlib import Path
from urllib.parse import urlparse,urljoin,parse_qs
from html.parser import HTMLParser
import numpy as np
import pandas as pd
import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry
from scipy.special import gammaln,xlogy,xlog1py

ROOT="https://pasta.lternet.edu/package"
PKG="knb-lter-and/12112/3"
DOI="10.6073/pasta/75ff37f814062249c02f27173e0efdce"
EXPECTED={
 "AS01401_v1.csv":(19169,268,"9c85e7d3d92dbdd8e62229c3a6e1b583"),
 "AS01402_v1.csv":(4325,62,"195dd9bcc6618665c8a7888865af7545"),
 "AS01403_v1.csv":(1761,31,"d61b856ae971b00b62f9825d21ca4040"),
 "AS01404_v1.csv":(1994794,44731,"e2d62ce628404dd424d1224a52d8c346"),
}
RCH={"R":45.,"Q":50.,"T":45.}
TIMES=("Before","After")
SPECIES=("CT","DC")
S=requests.Session()
S.mount("https://",HTTPAdapter(max_retries=Retry(total=2,connect=2,backoff_factor=.5,status_forcelist=[429,500,502,503,504],allowed_methods={"GET"})))
def require(b,msg):
    if not b:raise ValueError(msg)
def clean(v):
    return json.loads(json.dumps(v,allow_nan=False,default=lambda z:z.item() if isinstance(z,np.generic) else str(z)))
def write(p,v):p.write_text(json.dumps(clean(v),indent=2,ensure_ascii=False)+"\n")
def emit(tag,v):print(tag+" "+json.dumps(clean(v),ensure_ascii=False),flush=True)
def download(url,cap):
    require(urlparse(url).scheme=="https","Source HTTPS required")
    b=bytearray()
    with S.get(url,stream=True,timeout=(15,60)) as r:
        print("MCRAE_HTTP",r.status_code,urlparse(url).hostname,urlparse(url).path,flush=True)
        r.raise_for_status()
        for c in r.iter_content(65536):
            b.extend(c);require(len(b)<=cap,"Byte cap")
    return bytes(b)
def local(tag):return tag.rsplit("}",1)[-1]
def descendants(e,k):return [x for x in e.iter() if local(x.tag)==k]
def one(e,k):
    x=descendants(e,k);require(len(x)==1,"Nonunique EML field "+k);return x[0]
def acquire_edi(raw,out):
    raw.mkdir(parents=True,exist_ok=True)
    meta=download(ROOT+"/metadata/eml/"+PKG,2*1024**2)
    root=ET.fromstring(meta)
    require(root.attrib.get("packageId","") in ("knb-lter-and.12112.3","knb-lter-and/12112/3"),"EML package identifier")
    tables=descendants(root,"dataTable")
    names={}
    for t in tables:
        physical=one(t,"physical");name=one(physical,"objectName").text
        require(name not in names,"Duplicate physical object");names[name]=(t,physical)
    require(set(names)==set(EXPECTED),"EML physical object inventory")
    # EDI's public list-data-entities endpoint returns exact entity IDs.
    # Data-table order is NOT assumed; match each downloaded entity by MD5.
    inventory=download(ROOT+"/data/eml/"+PKG,128*1024).decode("utf-8")
    ids=[x.strip() for x in inventory.splitlines() if x.strip()]
    require(len(ids)==4 and len(set(ids))==4 and all(re.fullmatch("[A-Za-z0-9._-]{1,128}",x) for x in ids),"Entity identifier list")
    files=[];seen=set()
    for e in ids:
        b=download(ROOT+"/data/eml/"+PKG+"/"+e,3*1024**2)
        digest=hashlib.md5(b).hexdigest()
        matches=[k for k,(n,rows,h) in EXPECTED.items() if h==digest and len(b)==n]
        require(len(matches)==1,"Published MD5/size mismatch for entity "+e)
        name=matches[0];require(name not in seen,"Duplicate verified entity");seen.add(name)
        d=pd.read_csv(io.BytesIO(b),dtype=str,keep_default_na=False,encoding="utf-8-sig")
        require(len(d)==EXPECTED[name][1],"Published row count mismatch")
        # Read EML attributes and code definitions alongside table contents.
        t,_=names[name];attributes=[]
        for attr in descendants(t,"attribute"):
            nm=one(attr,"attributeName").text
            defs=[{"code":one(x,"code").text,"definition":one(x,"definition").text} for x in descendants(attr,"codeDefinition")]
            attributes.append({"name":nm,"definition":one(attr,"attributeDefinition").text,"codes":defs})
        require(set(d.columns)=={x["name"] for x in attributes},"EML column mismatch "+name)
        (raw/name).write_bytes(b)
        rc={"name":name,"entity_id":e,"bytes":len(b),"rows":len(d),"md5":digest,"sha256":hashlib.sha256(b).hexdigest(),
            "attributes":attributes,"column_examples":{k:d[k].drop_duplicates().head(6).tolist() for k in d.columns}}
        files.append(rc);emit("MCRAE_ENTITY",{"name":name,"rows":len(d),"md5":digest,"columns":list(d.columns)})
        write(out/"source_receipt.json",{"doi":DOI,"package":PKG,"eml_sha256":hashlib.sha256(meta).hexdigest(),"files":files})
    require(seen==set(EXPECTED),"Source missing")
class PublicLinks(HTMLParser):
    def __init__(self):
        super().__init__();self.links=[];self.current=None
    def handle_starttag(self,tag,attrs):
        if tag=="a":
            h=dict(attrs).get("href")
            if h:self.current={"href":h,"text":""}
    def handle_data(self,data):
        if self.current is not None:self.current["text"]+=data
    def handle_endtag(self,tag):
        if tag=="a" and self.current is not None:
            self.links.append(self.current);self.current=None
def acquire_catalog(raw,out):
    # Separate primary custodian catalog, no bypass of the EDI denial.
    # Only follow publicly advertised data links on its official pages.
    hosts={"andrewsforest.oregonstate.edu","andlter.forestry.oregonstate.edu",
        "pasta.lternet.edu","portal.edirepository.org","www.andrewsforest.oregonstate.edu"}
    pages=["https://andrewsforest.oregonstate.edu/data/datacatalog/AS014",
           "https://andlter.forestry.oregonstate.edu/data/abstract.aspx?dbcode=AS014"]
    inventory=[];candidates={}
    for page in pages:
        try:
            response=S.get(page,timeout=(15,40))
            emit("MCRAE_CATALOG_HTTP",{"status":response.status_code,"url":page})
            if response.status_code!=200:continue
            require(len(response.content)<=3*1024**2,"Catalog byte cap")
            parser=PublicLinks();parser.feed(response.text)
            for row in parser.links:
                u=urljoin(response.url,row["href"])
                if urlparse(u).scheme!="https" or urlparse(u).hostname not in hosts:continue
                t=" ".join(row["text"].split());q=urlparse(u);ll=u.lower()
                if t.lower() in ("data","download data") or re.search(r"as0140[1-4].*\.csv",ll) or "/package/data/" in ll:
                    candidates[u]=t
                if "as014" in ll or t.lower() in ("data","metadata","eml","go to data downloads"):
                    inventory.append({"page":page,"url":u,"text":t})
        except requests.RequestException as e:
            emit("MCRAE_CATALOG_ERROR",{"page":page,"error":str(e)[:300]})
    write(out/"catalog_link_receipt.json",{"inventory":inventory,"candidates":candidates})
    emit("MCRAE_CATALOG_LINKS",{"inventory":inventory,"candidates":candidates})
    require(0<len(candidates)<=24,"No bounded publicly advertised data links")
    raw.mkdir(parents=True,exist_ok=True);found={}
    for u,t in candidates.items():
        # Do not retry the previously denied service.
        if urlparse(u).hostname=="pasta.lternet.edu":continue
        try:b=download(u,3*1024**2)
        except requests.RequestException as e:
            emit("MCRAE_PUBLIC_LINK_ERROR",{"url":u,"error":str(e)[:300]});continue
        md5=hashlib.md5(b).hexdigest()
        matches=[name for name,(size,n,h) in EXPECTED.items() if size==len(b) and h==md5]
        if len(matches)!=1:
            emit("MCRAE_PUBLIC_LINK_UNMATCHED",{"url":u,"bytes":len(b),"md5":md5});continue
        name=matches[0]
        d=pd.read_csv(io.BytesIO(b),dtype=str,keep_default_na=False,encoding="utf-8-sig")
        require(len(d)==EXPECTED[name][1],"Catalog CSV rows mismatch")
        (raw/name).write_bytes(b)
        found[name]={"name":name,"url":u,"bytes":len(b),"rows":len(d),"md5":md5,"sha256":hashlib.sha256(b).hexdigest(),
            "columns":list(d.columns),"column_examples":{k:d[k].drop_duplicates().head(5).tolist() for k in d.columns}}
        emit("MCRAE_CATALOG_ENTITY",{"name":name,"rows":len(d),"md5":md5,"columns":list(d.columns)})
        write(out/"source_receipt.json",{"doi":DOI,"package":PKG,"source":"official Andrews catalog, pinned published MD5/size","files":list(found.values())})
        if set(found)==set(EXPECTED):break
    require(set(found)==set(EXPECTED),"Public catalog did not provide all four pinned files")
def acquire(raw,out):
    # Run 47730037313 established EDI metadata access 403. The independent
    # official catalog is the only recovery path attempted in this run.
    acquire_catalog(raw,out)
def read_csv(raw,k):
    name=list(EXPECTED)[k-1];b=(raw/name).read_bytes()
    require(len(b)==EXPECTED[name][0] and hashlib.md5(b).hexdigest()==EXPECTED[name][2],"Raw identity")
    d=pd.read_csv(io.BytesIO(b),dtype=str,keep_default_na=False,encoding="utf-8-sig")
    require(len(d)==EXPECTED[name][1],"Rows")
    return d
def nums(s):
    return pd.to_numeric(s.replace({"":"NaN","NA":"NaN","NULL":"NaN"}),errors="raise").astype(float)
def ratio(a,b):return float(a/b) if a is not None and b is not None and b>0 else None
def depletion(c):
    """Fixed two-pass closed depletion MLE; null if finite maximum unsupported.
    Integer N profile, conditional independent capture with common p.
    """
    c=np.asarray(c,dtype=int);n=int(c.sum());k=len(c)
    if n==0 or k!=2 or c[1]>=c[0]:return {"N":None,"p":None,"status":"UNRESOLVED"}
    # P(observed on pass j) = p(1-p)^j; unseen = (1-p)^k.
    # Profile p_hat(N) = n/[sum((j+1)c_j) + k(N-n)].
    bound=max(n+1000,100*n)
    Ns=np.arange(n,bound+1,dtype=float)
    trials=float(np.dot(np.arange(1,k+1),c))+k*(Ns-n)
    p=n/trials
    ll=gammaln(Ns+1)-gammaln(Ns-n+1)-sum(gammaln(c+1))+xlogy(n,p)+xlog1py(trials-n,-p)
    idx=int(np.nanargmax(ll))
    if idx>=len(Ns)-2:return {"N":None,"p":None,"status":"PROFILE_CAP"}
    return {"N":int(Ns[idx]),"p":float(p[idx]),"status":"FINITE_PROFILE","passes":c.tolist()}
def analyze(raw,out):
    f,h,p,temp=[read_csv(raw,i) for i in range(1,5)]
    for d in (f,h,p,temp):
        require(set(d.STREAM)=={"MCTW"} and set(d.REACH)==set(RCH),"Stream/reach identity")
    for d in (f,h,p):require(set(d.BACI)==set(TIMES),"BACI coding")
    require(not f.duplicated(["PASS","REACH","SAMPLEDATE","STREAM","VERT_INDEX"]).any(),"Duplicate vertebrate measurement")
    require(not h.duplicated(["DATE","POSITION","REACH","STREAM"]).any(),"Duplicate cross-section")
    require(set(f.SPECIES)==set(SPECIES),"Species code")
    f["PASS"]=nums(f.PASS);h["POSITION"]=nums(h.POSITION);h["WETTED_WIDTH"]=nums(h.WETTED_WIDTH)
    require(f.PASS.isin([1,2,3]).all(),"Pass code")
    depth=[f"DEPTH_{i}" for i in range(1,6)]
    for k in depth:h[k]=nums(h[k])
    require(h[["POSITION","WETTED_WIDTH"]].notna().all().all() and (h.WETTED_WIDTH>0).all(),"Wetted width support")
    # Treat each cross section as a measured position, not a replicate treatment.
    # Use identical positions pre/post and site length. Depth is a secondary
    # index; five depths are measured in centimetres, not a validated volume.
    areas={};sections=[]
    for reach,L in RCH.items():
        a=h[h.REACH==reach];b=a[a.BACI=="Before"].set_index("POSITION");c=a[a.BACI=="After"].set_index("POSITION")
        require(not b.index.duplicated().any() and not c.index.duplicated().any(),"Repeated section")
        common=sorted(set(b.index)&set(c.index));require(len(common)>=5,"Common position support")
        require(all(0<=x<=L for x in common),"Outside reach")
        for t,d in zip(TIMES,(b,c)):
            z=d.loc[common]
            widths=z.WETTED_WIDTH.to_numpy(float);pos=np.array(common,float)
            # Primary: fixed 5-m-grid matched transects, mean width × length.
            # Alternative: endpoint-extended trapezoid integration of
            # matched widths, no extrapolation beyond reach boundaries.
            xp=pos.copy();yp=widths.copy()
            if xp[0]>0:xp=np.r_[0,xp];yp=np.r_[yp[0],yp]
            if xp[-1]<L:xp=np.r_[xp,L];yp=np.r_[yp,yp[-1]]
            dep=z[depth].to_numpy(float)
            valid=np.isfinite(dep)&(dep>=0)
            rr={"reach":reach,"time":t,"common_positions_m":common,"recorded_sections":len(d),"common_sections":len(z),
                "area_proxy_m2":float(L*widths.mean()),"trapezoid_area_m2":float(np.trapezoid(yp,xp)),
                "mean_width_m":float(widths.mean()),"mean_recorded_depth_cm":float(dep[valid].mean()) if valid.any() else None,
                "recorded_depth_cells":int(valid.sum()),"depth_cells":int(dep.size)}
            areas[(reach,t)]=rr;sections.append(rr)
    # Fish and salamander records represent catches by depletion pass.
    # Missing pass-specific records equal zero only for the documented
    # conducted passes. Before=3, after=2 for all reaches (field metadata).
    # Primary comparison uses first pass in both surveys; two-pass pooled
    # catch, two-pass profile estimate and body mass are distinct sensitivities.
    captures=[];rows=[]
    for reach in RCH:
        for t in TIMES:
            g=f[(f.REACH==reach)&(f.BACI==t)]
            require(len(g)>0 and g.SAMPLEDATE.nunique()==1,"Reach-period survey identity")
            require(g.PASS.max()<=(3 if t=="Before" else 2),"Unexpected pass")
            for sp in SPECIES:
                z=g[g.SPECIES==sp];c=[int((z.PASS==k).sum()) for k in (1,2,3)]
                rr={"reach":reach,"time":t,"species":sp,"pass_counts":c if t=="Before" else c[:2],
                    "first_pass":c[0],"first_two_passes":sum(c[:2]),"all_recorded_passes":sum(c),
                    "depletion_first_two":depletion(c[:2]),"first_pass_by_stage":z[z.PASS==1].LIFESTAGE.value_counts().to_dict()}
                area=areas[(reach,t)]["area_proxy_m2"]
                rr["first_pass_per_m2"]=ratio(c[0],area)
                rr["first_two_per_m2"]=ratio(sum(c[:2]),area)
                rr["estimated_N_per_m2"]=ratio(rr["depletion_first_two"]["N"],area)
                wt=nums(z[z.PASS==1].WEIGHT);rr["first_pass_mass_g"]=float(wt.sum()) if wt.notna().all() else None
                captures.append(rr)
    by={(x["reach"],x["time"],x["species"]):x for x in captures}
    for reach in RCH:
        a=areas[(reach,"Before")];b=areas[(reach,"After")]
        ar=ratio(b["area_proxy_m2"],a["area_proxy_m2"]);atr=ratio(b["trapezoid_area_m2"],a["trapezoid_area_m2"])
        for sp in SPECIES:
            u,v=[by[(reach,t,sp)] for t in TIMES]
            r1=ratio(v["first_pass"],u["first_pass"]);r2=ratio(v["first_two_passes"],u["first_two_passes"])
            rn=ratio(v["depletion_first_two"]["N"],u["depletion_first_two"]["N"])
            rows.append({"reach":reach,"species":sp,"area_ratio":ar,"trapezoid_area_ratio":atr,"first_pass_count_ratio":r1,
                "first_two_count_ratio":r2,"two_pass_N_ratio":rn,
                "first_pass_density_ratio":ratio(r1,ar),"first_two_density_ratio":ratio(r2,ar),"two_pass_N_density_ratio":ratio(rn,ar),
                "constant_N_expected_density_ratio":1/ar})
    # Compare Q/T changes to R; descriptive BACI ratios, no statistical
    # treatment variance from transects or individual fish.
    contrasts=[]
    for sp in SPECIES:
        ref=next(x for x in rows if x["species"]==sp and x["reach"]=="R")
        for x in [z for z in rows if z["species"]==sp and z["reach"]!="R"]:
            contrasts.append({"species":sp,"reach":x["reach"],
                **{k+"_vs_R":ratio(x[k],ref[k]) for k in ("area_ratio","first_pass_count_ratio","first_two_count_ratio","two_pass_N_ratio","first_pass_density_ratio","two_pass_N_density_ratio")}})
    # VIE is an origin batch, not an individual ID. PIT tag matches
    # are conditional on recapture; no survival or emigration estimates.
    color={"red":"T","yellow":"Q","orange":"R"}
    tr=f[f.SPECIES=="CT"].copy();tr["origin"]=tr.ELASTOMER_COLOR.str.strip().str.lower().map(color)
    tags=tr[tr.TAG.str.strip().str.lower().isin(["","na","nan","null","none"])==False].copy()
    before=tags[tags.BACI=="Before"];after=tags[tags.BACI=="After"]
    require(not before.TAG.duplicated().any() and not after.TAG.duplicated().any(),"PIT duplicate within survey")
    v=tr[tr.BACI=="After"];vr=v[v.origin.notna()]
    matched=before[["TAG","REACH"]].merge(after[["TAG","REACH"]],on="TAG",suffixes=("_before","_after"),validate="one_to_one")
    tag_summary={"after_CT_catches":len(v),"after_known_origin_color":len(vr),"same_origin_reach_VIE":int((vr.REACH==vr.origin).sum()),
        "VIE_origin_destination":vr.groupby(["origin","REACH"]).size().rename("events").reset_index().to_dict("records"),
        "PIT_before_records":len(before),"PIT_after_records":len(after),"PIT_matched_records":len(matched),
        "PIT_same_reach":int((matched.REACH_before==matched.REACH_after).sum()),
        "scope":"tag recaptures only; no survival or movement probability"}
    for k in ("POOL_LENGTH","POOL_WIDTH","MAX_POOL_DEPTH","POOL_OUTFLOW"):p[k]=nums(p[k])
    pool=[]
    for (reach,t),g in p.groupby(["REACH","BACI"]):
        require(g[["POOL_LENGTH","POOL_WIDTH","MAX_POOL_DEPTH","POOL_OUTFLOW"]].notna().all().all(),"Missing pool dimensions")
        pool.append({"reach":reach,"time":t,"pool_records":len(g),"rectangular_pool_area_sum_m2":float((g.POOL_LENGTH*g.POOL_WIDTH).sum()),
            "mean_max_depth_cm":float(g.MAX_POOL_DEPTH.mean()),"mean_outflow_depth_cm":float(g.POOL_OUTFLOW.mean())})
    temp["dt"]=pd.to_datetime(temp.DATETIME,errors="raise");temp["c"]=nums(temp.STREAM_TEMP)
    require(temp.c.notna().all() and np.isfinite(temp.c).all(),"Temperature missing")
    # Common treatment interior dates; exclude manipulation/sampling boundary.
    temp=temp[(temp.dt>=pd.Timestamp("2022-07-23"))&(temp.dt<pd.Timestamp("2022-09-08"))]
    daily=temp.assign(day=temp.dt.dt.date).groupby(["REACH","POSITION","day"]).c.agg(["count","mean","max"]).reset_index()
    complete=daily[daily["count"]==96]
    temps=[]
    for reach,g in complete.groupby("REACH"):
        temps.append({"reach":reach,"complete_logger_days":len(g),"loggers":g.POSITION.nunique(),"mean_daily_temp_C":float(g["mean"].mean()),"mean_daily_max_C":float(g["max"].mean())})
    result={"doi":DOI,"package":PKG,"source_rows":{"vertebrates":len(f),"sections":len(h),"pools":len(p)},
        "area":sections,"captures":captures,"ratios":rows,"descriptive_BACI":contrasts,"tag":tag_summary,"pools":pool,"temperature":temps,
        "scope":"One ordered reach per treatment, one before and after. Counts and two-pass closed model estimates (not demonstrated absolute abundance); no treatment inference, no cross-river generality. Area is fixed matched-width proxy."}
    write(out/"mcrae_summary.json",result)
    emit("MCRAE_RESULT",result)
def tests():
    assert depletion([10,0])["N"]==10
    assert depletion([10,10])["N"] is None
    assert depletion([20,10])["N"]>=30
    assert ratio(2,0) is None
    print("Depletion and conditional ratio checks passed",flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true")
    p.add_argument("--raw",type=Path);p.add_argument("--out",type=Path)
    a=p.parse_args()
    if a.self_test:tests()
    else:
        a.out.mkdir(parents=True,exist_ok=True)
        acquire(a.raw,a.out);analyze(a.raw,a.out)
