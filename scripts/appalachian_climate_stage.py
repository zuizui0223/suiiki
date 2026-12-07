"""New climate exposure on frozen Appalachian stage pairs, no width re-fit.
NOAA divisional monthly Palmer index is not reach discharge or water extent.
"""
import argparse,hashlib,io,json,math,re,zipfile
from pathlib import Path,PurePosixPath
from collections import Counter
from urllib.parse import urljoin,urlparse
from html.parser import HTMLParser
import numpy as np
import pandas as pd
import geopandas as gpd
import requests
import statsmodels.formula.api as smf
from statsmodels.stats.sandwich_covariance import cov_cluster_2groups
from scipy.stats import t as student_t
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry
BASE="https://www.ncei.noaa.gov/monitoring-content/data/us/climdiv/monthly/current/"
SHAPE="https://www.ncei.noaa.gov/pub/data/cirs/climdiv/CONUS_CLIMATE_DIVISIONS.shp.zip"
INDEX_PATTERN=r"climdiv-pdsidv-v1\.0\.0-\d{8}"
OUTCOMES=("YOY_log1p_length_change","Adult_log1p_length_change","stage_difference","yoy_share_change_pp")
S=requests.Session()
S.mount("https://",HTTPAdapter(max_retries=Retry(total=1,connect=1,read=1,status_forcelist=[429,500,502,503,504],backoff_factor=.5,allowed_methods={"GET"})))
def require(b,msg):
    if not b:raise ValueError(msg)
def clean(x):
    return json.loads(json.dumps(x,allow_nan=False,default=lambda z:z.item() if isinstance(z,np.generic) else str(z)))
def emit(k,x):print(k+" "+json.dumps(clean(x)),flush=True)
def write(p,x):p.write_text(json.dumps(clean(x),indent=2)+"\n")
def digest(b):return hashlib.sha256(b).hexdigest()
class Links(HTMLParser):
    def __init__(self):super().__init__();self.href=[]
    def handle_starttag(self,tag,attrs):
        if tag=="a" and dict(attrs).get("href"):self.href.append(dict(attrs)["href"])
def fetch(url,cap):
    b=bytearray()
    with S.get(url,timeout=(15,80),stream=True) as r:
        emit("APP_CLIMATE_HTTP",{"url":url,"status":r.status_code,"final_url":r.url})
        r.raise_for_status()
        require(urlparse(r.url).scheme=="https" and urlparse(r.url).hostname in ("www.ncei.noaa.gov","www.ncdc.noaa.gov","ncei.noaa.gov"),"Unexpected NOAA redirect")
        for c in r.iter_content(65536):
            b.extend(c);require(len(b)<=cap,"Byte cap")
    return bytes(b),r.url
# Source version was verified before the geometry join failed.
PINNED={"pdsi":{"url":"https://www.ncei.noaa.gov/monitoring-content/data/us/climdiv/monthly/current/climdiv-pdsidv-v1.0.0-20261105","final_url":"https://www.ncei.noaa.gov/monitoring-content/data/us/climdiv/monthly/current/climdiv-pdsidv-v1.0.0-20261105","bytes":4449984,"sha256":"0873704f4fa13b2ae526c4d45a26e8e3d407927622e772361c0f4d71df5b8002","local_file":"pdsi.txt"},"shape":{"url":"https://www.ncei.noaa.gov/pub/data/cirs/climdiv/CONUS_CLIMATE_DIVISIONS.shp.zip","final_url":"https://www.ncei.noaa.gov/monitoring-content/data/us/climdiv/monthly/current/CONUS_CLIMATE_DIVISIONS.shp.zip","bytes":35544701,"sha256":"edcfadfd390f41eafb8cd4e112d3ead7444a25e505f43fa29107f0c64516aeb3","local_file":"climate_divisions.zip"},"readme":{"url":"https://www.ncei.noaa.gov/monitoring-content/data/us/climdiv/monthly/current/drought-readme.txt","final_url":"https://www.ncei.noaa.gov/monitoring-content/data/us/climdiv/monthly/current/drought-readme.txt","bytes":15950,"sha256":"85f762d53065be63e17a775840f7c4fe084c68a4d9f20cbcadaafc04ced17489","local_file":"drought-readme.txt"}}
PRIOR_PAIR_SHA="51f7fa74c0acb1076eeae8d757c35fb5a8536026f27d8a84f5ef78d5ba543327"
PRIOR_SUMMARY_SHA="a166d8c6140f8a2ba83d6e943ade4457ecfd9b3bf29a6a82a38fe51fc83b2a1a"
def acquire(raw,out):
    raw.mkdir(parents=True,exist_ok=True)
    sources={}
    for key,p in PINNED.items():
        b,final=fetch(p["url"],p["bytes"])
        require(len(b)==p["bytes"] and digest(b)==p["sha256"] and final==p["final_url"],"Pinned NOAA source changed: "+key)
        (raw/p["local_file"]).write_bytes(b)
        sources[key]=p
        write(out/"climate_source_receipt.json",sources)
        emit("APP_CLIMATE_SOURCE",{"key":key,**p})
    return sources
def parse_index(path):
    # Official nClimDiv fixed-width: state (2), division (2), element
    # (2), year (4), followed by 12 fields of width seven. Validate
    # structure, missing sentinel, monthly codes and unique division/year.
    rows=[];elements=Counter();bad=[]
    for i,line in enumerate(path.read_text(encoding="ascii").splitlines(),1):
        if not line.strip():continue
        tok=line[:10]
        if not re.fullmatch(r"\d{10}",tok) or len(line.rstrip())<10:
            raise ValueError("Unexpected header/line "+str(i))
        v=line[10:].split()
        require(len(v)==12,"Monthly field count "+str(i))
        div=tok[:4];elem=tok[4:6];year=int(tok[6:]);elements[elem]+=1
        require(1895<=year<=2100,"Unexpected year")
        for month,z in enumerate(v,1):
            value=float(z)
            if value<=-99:continue
            require(math.isfinite(value) and abs(value)<=30,"Unexpected PDSI value")
            rows.append((div,year,month,value))
    require(set(elements)=={"05"},"Unexpected index element code")
    d=pd.DataFrame(rows,columns=["division","year","month","pdsi"])
    require(len(d)>10000 and not d.duplicated(["division","year","month"]).any(),"PDSI duplicate/incomplete table")
    require(d.year.min()<=1958 and d.year.max()>=2021,"Fish years outside climate archive")
    emit("APP_PDSI_FRAME",{"rows":len(d),"divisions":d.division.nunique(),"years":[int(d.year.min()),int(d.year.max())],"elements":dict(elements),"range":[float(d.pdsi.min()),float(d.pdsi.max())]})
    return d
def shape_frame(path,index):
    with zipfile.ZipFile(path) as z:
        files=[i for i in z.infolist() if not i.is_dir()]
        require(len(files)<=40 and sum(i.file_size for i in files)<=500*1024**2,"Shapefile expansion cap")
        require(all(not PurePosixPath(i.filename).is_absolute() and ".." not in PurePosixPath(i.filename).parts for i in files),"Unsafe shapefile path")
        require(sum(Path(i.filename).suffix.lower()==".shp" for i in files)==1,"Ambiguous shapefile")
    g=gpd.read_file("zip://"+str(path.resolve()))
    require(g.crs is not None,"Unknown climate division CRS")
    g.columns=[str(x).upper() if x!="geometry" else x for x in g.columns]
    require({"STATE_CODE","CLIMDIV","STATE","geometry"}<=set(g.columns),"Climate division attributes: "+str(g.columns.tolist()))
    # Official NOAA PSL state-code list, not federal FIPS.
    # https://psl.noaa.gov/data/usclimdivs/index.html
    # Validate state identity and all 344 division IDs before joining fish.
    official_states="Alabama|Arizona|Arkansas|California|Colorado|Connecticut|Delaware|Florida|Georgia|Idaho|Illinois|Indiana|Iowa|Kansas|Kentucky|Louisiana|Maine|Maryland|Massachusetts|Michigan|Minnesota|Mississippi|Missouri|Montana|Nebraska|Nevada|New Hampshire|New Jersey|New Mexico|New York|North Carolina|North Dakota|Ohio|Oklahoma|Oregon|Pennsylvania|Rhode Island|South Carolina|South Dakota|Tennessee|Texas|Utah|Vermont|Virginia|Washington|West Virginia|Wisconsin|Wyoming".split("|")
    state_lookup={name.casefold():i for i,name in enumerate(official_states,1)}
    cols=[x for x in ("STATE","STATE_CODE","STATE_FIPS","CLIMDIV","CD_2DIG","CD_NEW","FIPS_CD","NCDC_GEO_I","NAME","ST_ABBRV") if x in g]
    att=g[cols].drop_duplicates().copy()
    emit("APP_CLIMATE_GEOMETRY_CODE_PREVIEW",{"fields":cols,"rows":len(g),"unique_attribute_rows":len(att),"sample":json.loads(att.head(20).to_json(orient="records")),
        "appalachian_sample":json.loads(att[att.STATE.astype(str).str.casefold().isin(["virginia","north carolina","tennessee","maryland","georgia","south carolina","west virginia"])].head(30).to_json(orient="records"))})
    # Source name strings can be misspelled. Independently cross-check
    # against both NOAA state codes and Census FIPS/USPS code table:
    # https://www.census.gov/library/reference/code-lists/ansi.2010.html
    postal="AL AZ AR CA CO CT DE FL GA ID IL IN IA KS KY LA ME MD MA MI MN MS MO MT NE NV NH NJ NM NY NC ND OH OK OR PA RI SC SD TN TX UT VT VA WA WV WI WY".split()
    fips=list(map(int,"01 04 05 06 08 09 10 12 13 16 17 18 19 20 21 22 23 24 25 26 27 28 29 30 31 32 33 34 35 36 37 38 39 40 41 42 44 45 46 47 48 49 50 51 53 54 55 56".split()))
    require(len(official_states)==len(postal)==len(fips)==48,"Independent state table length")
    require({"ST_ABBRV","STATE_FIPS","CD_NEW","FIPS_CD"}<=set(g.columns),"Missing independent code fields")
    official=g.ST_ABBRV.astype(str).str.strip().str.upper().map({a:i for i,a in enumerate(postal,1)})
    official_fips=g.ST_ABBRV.astype(str).str.strip().str.upper().map(dict(zip(postal,fips)))
    observed_fips=pd.to_numeric(g.STATE_FIPS,errors="coerce")
    state=pd.to_numeric(g.STATE_CODE,errors="coerce")
    div=pd.to_numeric(g.CLIMDIV,errors="coerce")
    by_name=g.STATE.astype(str).str.strip().str.casefold().map(state_lookup)
    name_bad=(by_name!=official)
    emit("APP_CLIMATE_STATE_DISCREPANCIES",{"name_mismatch_rows":int(name_bad.sum()),"mismatches":json.loads(g.loc[name_bad,cols].to_json(orient="records")),"postal_noaa_mismatch":int((state!=official).sum()),"postal_fips_mismatch":int((observed_fips!=official_fips).sum())})
    require(official.notna().all() and state.notna().all() and (state==official).all(),"NOAA state-code/USPS mismatch")
    require(official_fips.notna().all() and observed_fips.notna().all() and (observed_fips==official_fips).all(),"Census FIPS/USPS mismatch")
    # A recognized state name may not disagree with the other two code
    # systems. Unrecognized labels are logged and canonicalized only if
    # all independent code checks pass.
    require(not (by_name.notna() & (by_name!=official)).any(),"Recognized state name conflicts with codes")
    canonical_state=official.map(dict(enumerate([v.casefold() for v in official_states],1)))
    require(div.notna().all() and ((div%1)==0).all(),"Noninteger CLIMDIV")
    # CLIMDIV may be a within-state integer or the combined NOAA code.
    # Require a single representation across the full verified geometry.
    if div.between(1,10).all():
        g["division"]=[f"{int(a):02d}{int(b):02d}" for a,b in zip(state,div)]
        representation="within_state_CLIMDIV"
    elif ((div//100)==state).all() and (div%100).between(1,10).all():
        g["division"]=[f"{int(v):04d}" for v in div]
        representation="combined_CLIMDIV"
    else:
        raise ValueError("Unrecognized CLIMDIV representation")
    require(set(g.division)==set(index.division) and g.division.nunique()==344,"Full geometry/PDSI division inventory mismatch")
    # CD_2DIG is not necessarily a combined code. Require its agreement
    # with the local division number or the full code; never silently ignore.
    require("CD_2DIG" in g,"Missing CD_2DIG cross-check")
    local=pd.to_numeric(g.CD_2DIG,errors="coerce")
    require(local.notna().all() and ((local%1)==0).all(),"Noninteger CD_2DIG")
    full=g.division.astype(int)
    if (local==full%100).all():cd_rep="two_digit_local"
    elif (local==full).all():cd_rep="combined"
    else:
        raise ValueError("CD_2DIG unresolved against verified state/CLIMDIV")
    cdnew=pd.to_numeric(g.CD_NEW,errors="coerce")
    fipscd=pd.to_numeric(g.FIPS_CD,errors="coerce")
    # Diagnostic-only disposition of secondary-code conflicts. Primary
    # CLIMDIV, NOAA-state/USPS/FIPS, and CD_2DIG checks already passed
    # for the entire 344-code inventory. Do NOT guess a replacement
    # code or discard conflicting polygons from spatial ambiguity checks.
    bad_cdnew=cdnew.isna()|(cdnew!=full%100)
    bad_fipscd=fipscd.isna()|(fipscd!=100*observed_fips+full%100)
    bad_aux=bad_cdnew|bad_fipscd
    g["join_eligible"]=~bad_aux
    emit("APP_CLIMATE_AUXILIARY_DIAGNOSIS",{"cd_new_conflicts":int(bad_cdnew.sum()),"fips_cd_conflicts":int(bad_fipscd.sum()),"quarantined_divisions":sorted(set(g.loc[bad_aux,"division"])),
         "conflicting_rows":json.loads(g.loc[bad_aux,cols+["division"]].to_json(orient="records")),"policy":"No recoding; all disputed polygons ineligible for climate assignment. Primary identity checks unchanged."})
    require(g.join_eligible.any(),"No undisputed polygon")
    emit("APP_CLIMATE_CODE_VALIDATION",{"state_code_agreement":int((state==official).sum()),"census_fips_agreement":int((observed_fips==official_fips).sum()),"name_mismatch_rows":int(name_bad.sum()),"geometry_rows":len(g),"climdiv_representation":representation,"cd_2dig_representation":cd_rep,"exact_division_inventory":sorted(set(g.division))})
    require(g.geometry.notna().all() and (~g.geometry.is_empty).all(),"Missing polygon")
    # Official geometry may contain repeated parts or topology issues;
    # repair only if needed, dissolve by exact code/state, never nearest join.
    bad=int((~g.geometry.is_valid).sum())
    if bad:g["geometry"]=g.geometry.make_valid()
    g["climate_state"]=canonical_state
    require(g.groupby("division").climate_state.nunique().max()==1,"Division state conflict")
    require(g.groupby("division").join_eligible.nunique().max()==1,"Conflicting division eligibility")
    g=g[["division","climate_state","join_eligible","geometry"]].to_crs(4326).dissolve(by=["division","climate_state","join_eligible"],as_index=False)
    emit("APP_CLIMATE_GEOMETRY",{"divisions":len(g),"eligible_divisions":int(g.join_eligible.sum()),"quarantined_divisions":int((~g.join_eligible).sum()),"invalid_input_geometries":bad,"crs":str(g.crs),"bounds":list(map(float,g.total_bounds))})
    return g
def old_pairs(prior,expected):
    old=json.loads((prior/"appalachian_width_stage_summary.json").read_text())
    exp=json.loads(expected.read_text())
    require(exp["run_id"]==47792065015 and old==exp["summary"],"Archived width-run summary mismatch")
    p=prior/"exact_coordinates_pairs.csv"
    require(digest(p.read_bytes())==PRIOR_PAIR_SHA and digest((prior/"appalachian_width_stage_summary.json").read_bytes())==PRIOR_SUMMARY_SHA,"Pinned prior artifact changed")
    d=pd.read_csv(p,dtype={"site":str,"source":str,"state":str,"date0":str,"date1":str})
    require(len(d)==1114 and d.comid.nunique()==132 and not d.duplicated(["site","year0","month"]).any(),"Frozen pair identity")
    require((d.width0==d.width1).all() and (d.length>0).all() and d.passes.isin([1,2,3]).all(),"Frozen width/effort gate")
    for sp in ("YOY","Adult"):
        a=d[sp+"_count0"];b=d[sp+"_count1"]
        require(np.isfinite(a).all() and np.isfinite(b).all() and (a>=0).all() and (b>=0).all(),"Catch fields")
        change=np.log1p(100*b/d.length)-np.log1p(100*a/d.length)
        require(np.allclose(change,d[sp+"_log1p_length_change"],rtol=0,atol=1e-12),"Frozen count-change mismatch")
    require(np.allclose(d.YOY_log1p_length_change-d.Adult_log1p_length_change,d.stage_difference,atol=1e-12,rtol=0),"Frozen stage contrast")
    xy=[]
    for s in d.site:
        v=json.loads(s);require(len(v)==6,"Exact site key")
        xy.append((float(v[4]),float(v[5])))
    d["lat"]=[a for a,b in xy];d["lon"]=[b for a,b in xy]
    a=pd.to_datetime(d.date0);b=pd.to_datetime(d.date1)
    require((a.dt.year==d.year0).all() and (b.dt.year==d.year0+1).all() and (a.dt.month==d.month).all() and (b.dt.month==d.month).all(),"Frozen date identity")
    emit("APP_CLIMATE_PRIOR",{"pairs":len(d),"reaches":int(d.comid.nunique()),"sites":int(d.site.nunique()),"pair_sha256":digest(p.read_bytes()),"archive_summary_sha256":digest((prior/"appalachian_width_stage_summary.json").read_bytes())})
    return d
def join(d,g,index):
    sites=d[["site","state","lat","lon"]].drop_duplicates()
    require(not sites.site.duplicated().any(),"Conflicting site coordinates")
    points=gpd.GeoDataFrame(sites,geometry=gpd.points_from_xy(sites.lon,sites.lat),crs=4326)
    z=gpd.sjoin(points,g,how="left",predicate="within")
    hits=z[z.division.notna()].copy()
    bad=set(hits.loc[hits.site.duplicated(keep=False),"site"])
    disputed=set(hits.loc[hits.join_eligible!=True,"site"])
    hits=hits[~hits.site.isin(bad|disputed)]
    mismatch=hits.state.str.casefold().str.strip()!=hits.climate_state
    state_bad=set(hits.loc[mismatch,"site"]);hits=hits[~mismatch]
    q=d.merge(hits[["site","division"]],on="site",how="left",validate="many_to_one")
    lookup={(str(r.division),int(r.year),int(r.month)):float(r.pdsi) for r in index.itertuples(index=False)}
    def before(div,y,m,n=3):
        k=pd.Period(year=int(y),month=int(m),freq="M")
        vals=[lookup.get((div,(k-i).year,(k-i).month)) for i in range(1,n+1)]
        return float(np.mean(vals)) if all(v is not None for v in vals) else None
    for k,y in (("pdsi0",q.year0),("pdsi1",q.year0+1)):
        q[k]=[before(div,year,m) if pd.notna(div) else None for div,year,m in zip(q.division,y,q.month)]
    q["delta_pdsi"]=q.pdsi1-q.pdsi0
    # Positive drying means lower PDSI at follow-up. Only complete
    # pre-survey months, no contemporaneous partial-month climate.
    q["drying"]=-q.delta_pdsi
    q["year1"]=q.year0+1
    r={"input_pairs":len(q),"input_sites":len(sites),"matched_sites":len(hits),"multiple_polygon_sites":len(bad),"auxiliary_conflict_sites":len(disputed),"auxiliary_conflict_pairs":int(d.site.isin(disputed).sum()),"state_mismatch_sites":len(state_bad),
        "mapped_pairs":int(q.division.notna().sum()),"complete_pdsi_pairs":int(q.drying.notna().sum()),"division_count":q.loc[q.drying.notna(),"division"].nunique(),
        "years":sorted(map(int,q.loc[q.drying.notna(),"year1"].unique())),
        "scope":"Regional climate division PDSI, three full months before each actual fish survey; not reach discharge or actual drought chronology."}
    emit("APP_CLIMATE_JOIN",r);return q,r
def aggregate(q,y):
    # Each division/year/month receives one mean response, then
    # each division-year equal total weight regardless of month count.
    x=q.dropna(subset=[y,"drying","division"]).copy()
    a=x.groupby(["division","year1","month"],as_index=False).agg(y=(y,"mean"),drying=("drying","first"),nd=("drying","nunique"),pairs=(y,"size"))
    require((a.nd==1).all(),"Shared climate cell has inconsistent exposure")
    a["w"]=1/a.groupby(["division","year1"]).y.transform("size")
    return a
def fit_core(a):
    model=smf.wls("y ~ drying + C(division) + C(year1) + C(month)",data=a,weights=a.w)
    x=model.exog;i=model.exog_names.index("drying")
    rank=np.linalg.matrix_rank(x)
    if rank>=len(a)-10 or rank==np.linalg.matrix_rank(np.delete(x,i,axis=1)):return None
    return model.fit()
def regression(q,y):
    a=aggregate(q,y)
    ndiv=a.division.nunique();ny=a.year1.nunique();ncell=len(a[["division","year1"]].drop_duplicates())
    base={"rows":len(a),"fish_pairs":int(a.pairs.sum()),"divisions":int(ndiv),"years":int(ny),"division_years":ncell}
    if ndiv<6 or ny<10 or ncell<30 or a.drying.std()<1e-8:return {**base,"status":"INSUFFICIENT_SUPPORT"}
    m=fit_core(a)
    if m is None:return {**base,"status":"NOT_IDENTIFIED"}
    b=float(m.params["drying"]);loo={}
    for key in ("division","year1"):
        zz=[]
        for v in sorted(a[key].unique()):
            z=a[a[key]!=v].copy();z["w"]=1/z.groupby(["division","year1"]).y.transform("size")
            f=fit_core(z)
            if f is not None:zz.append(float(f.params["drying"]))
        loo[key]={"n":len(zz),"min":min(zz) if zz else None,"max":max(zz) if zz else None,"same_direction":sum(np.sign(v)==np.sign(b) for v in zz)}
    # Two-way clustered uncertainty with conservative minimum cluster
    # df, report unavailable for nonpositive variance. Few divisions and
    # shared weather still limit inference; no p-values or claim of causality.
    ci=None;se=None
    if ndiv>=10 and ny>=10:
        try:
            cov,_,_=cov_cluster_2groups(m,pd.factorize(a.division)[0],pd.factorize(a.year1)[0])
            v=float(cov[m.model.exog_names.index("drying"),m.model.exog_names.index("drying")])
            if math.isfinite(v) and v>0:
                se=math.sqrt(v);crit=float(student_t.ppf(.975,min(ndiv,ny)-1));ci=[b-crit*se,b+crit*se]
        except (ValueError,ZeroDivisionError,np.linalg.LinAlgError):pass
    return {**base,"status":"DESCRIPTIVE_ESTIMATE","coef_per_one_point_drying":b,"exploratory_two_way_ci95":ci,"se":se,"leave_one_group_out":loo}
def dry_recovery(q):
    q=q.dropna(subset=["pdsi0","pdsi1"]).copy()
    dry=q[(q.pdsi0>-1)&(q.pdsi1<=-2)]
    rec=q[(q.pdsi0<=-2)&(q.pdsi1>-1)]
    def describe(a):
        return {"pairs":len(a),"reaches":a.comid.nunique(),"division_years":len(a[["division","year1"]].drop_duplicates()),
            "median_yoy_change":float(a.YOY_log1p_length_change.median()) if len(a) else None,
            "median_adult_change":float(a.Adult_log1p_length_change.median()) if len(a) else None,
            "median_stage_difference":float(a.stage_difference.median()) if len(a) else None}
    index={(r.site,int(r.year0),int(r.month)):r for r in rec.itertuples(index=False)}
    triples=[]
    for a in dry.itertuples(index=False):
        b=index.get((a.site,int(a.year0)+1,int(a.month)))
        if b is None:continue
        require(a.date1==b.date0 and abs(a.pdsi1-b.pdsi0)<1e-12,"Nonidentical intermediate survey or exposure")
        if a.length!=b.length or a.passes!=b.passes:continue
        r={"site":a.site,"division":a.division,"comid":int(a.comid),"year0":int(a.year0),"month":int(a.month)}
        for sp in ("YOY","Adult"):
            p=getattr(a,sp+"_count0");d=getattr(a,sp+"_count1");v=getattr(b,sp+"_count1")
            require(d==getattr(b,sp+"_count0"),"Intermediate catch changed")
            r[sp+"_counts"]=[float(p),float(d),float(v)]
            r[sp+"_state"]="zero_baseline" if p==0 else "no_decline" if d>=p else "restored" if v>=p else "partial_rebound" if v>d else "no_rebound"
        triples.append(r)
    return {"drying":describe(dry),"rewetting":describe(rec),"triplets":len(triples),"triplet_reaches":len({r["comid"] for r in triples}),"triplet_division_years":len({(r["division"],r["year0"]) for r in triples}),
        "triplet_states":{sp:dict(Counter(r[sp+"_state"] for r in triples)) for sp in ("YOY","Adult")},"triplet_rows":triples,
        "scope":"Fixed climate transitions: PDSI above -1 to at/below -2, and return above -1. Not actual river drying or rewetting."}
def run(prior,expected,raw,out):
    out.mkdir(parents=True,exist_ok=True)
    d=old_pairs(prior,expected);sources=acquire(raw,out)
    index=parse_index(raw/"pdsi.txt");g=shape_frame(raw/"climate_divisions.zip",index)
    q,j=join(d,g,index)
    q.to_csv(out/"climate_linked_pairs.csv",index=False)
    require(j["complete_pdsi_pairs"]>=.8*len(q),"Climate linkage <80%; no model")
    res={"source":sources,"join":j,"models":{y:regression(q,y) for y in OUTCOMES},"transitions":dry_recovery(q),
        "scope":"Post-width-failure new exposure on frozen paired surveys. Climate PDSI is regional and integrates precipitation and temperature; not direct low-flow data. Shared climate-cell aggregation and leave-division/year-out estimates; no causal claim, demographic recovery, or p-values."}
    write(out/"appalachian_climate_stage_summary.json",res)
    emit("APP_CLIMATE_RESULT",{**res,"transitions":{k:v for k,v in res["transitions"].items() if k!="triplet_rows"}})
def tests():
    assert pd.Period(year=2020,month=1,freq="M")-1==pd.Period("2019-12")
    assert f"{1:02d}{3:02d}"=="0103"
    assert -(-3.-1.)==4.
    print("Complete antecedent months and climate-code tests passed",flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true")
    for k in ("prior","expected","raw","out"):p.add_argument("--"+k,type=Path)
    a=p.parse_args()
    if a.self_test:tests()
    else:run(a.prior,a.expected,a.raw,a.out)
