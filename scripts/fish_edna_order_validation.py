"""Independent eDNA validation of water amount vs time organization.
GLAD Collection 2 monthly observed-water percentages, pre-survey only.
Published TPD redundancy is a different functional readout from FDis.
"""
import argparse
import hashlib
import io
import json
import math
import re
from pathlib import Path
from urllib.parse import quote
import numpy as np
import pandas as pd
import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

SHA = "c0acf66792790133395f2c215e311ed03183693a"
BASE = f"https://raw.githubusercontent.com/Laura61616/GRiversFisheDNA_Main/{SHA}/data/"
GLAD_API = "https://storage.googleapis.com/storage/v1/b/earthenginepartners-hansen/o"
PREFIX = "waterC2/"
FRAME = Path("edna_frame")
OBS = Path("edna_observations")
OUT = Path("edna_results")
SHARDS = 24
RADIUS = 15
SIDE = RADIUS*2+1
NMONTH = 36
FILL = 255
TERMS = ["dry6_excess", "wet3_excess", "calendar_excess", "continuity"]
MARGINAL = ["mean_amount", "wet_fraction", "variable_fraction", "dry6_null", "wet3_null", "annual_variance", "coverage"]
BASE_COLS = ["log_catch_area", "log_discharge", "bio01", "log_precip", "HFP2009", "log_volume",
             "year", "sinmonth", "cosmonth", "volume_missing"]
S = requests.Session()
S.mount("https://", HTTPAdapter(max_retries=Retry(total=3, backoff_factor=1,
    status_forcelist=[429,500,502,503,504], allowed_methods=["GET"])))

def dump(path, value):
    path.write_text(json.dumps(value, indent=2, allow_nan=False, default=lambda x: x.item() if hasattr(x,"item") else str(x))+"\n")

def tile(lon, lat):
    x = int(np.floor(lon/10)*10)
    y = int(np.ceil(lat/10)*10)
    return f"{abs(y)}{'N' if y>=0 else 'S'}_{abs(x)}{'E' if x>=0 else 'W'}"

def months(year, month):
    end = pd.Period(year=int(year),month=int(month),freq="M")
    return [str(end-i).replace("-","_") for i in range(NMONTH,0,-1)]

def download_csv(name):
    r=S.get(BASE+name,timeout=(20,90));r.raise_for_status()
    payload=r.content
    df=pd.read_csv(io.BytesIO(payload),low_memory=False)
    return df,{"url":BASE+name,"bytes":len(payload),"sha256":hashlib.sha256(payload).hexdigest()}

def frame():
    FRAME.mkdir(exist_ok=True)
    d,rd=download_csv("Use_All_Sites_Multifacet_Div_all.csv")
    e,re=download_csv("Use_All_Sites_Env_BioDiv.csv")
    assert d.samID.is_unique and e.samID.is_unique
    ec=["samID","catch_area","discharge","bio01","bio12","HFP2009","SamVolume","TotVolume","SamReps"]
    d=d.merge(e[ec].rename(columns={"SamVolume":"env_volume"}),on="samID",how="left",validate="one_to_one")
    for k in ["Year","Month","Lon","Lat","SR_Re","Redundancy_Re","SR_Ori","Redundancy_Ori"]:
        d[k]=pd.to_numeric(d[k],errors="coerce")
    geo=d.Year.between(2002,2025)&d.Month.between(1,12)&d.Lat.between(-60,80)&d.Lon.between(-179.999,179.999)&d.RivID.notna()&d.SiteID.notna()
    def pair(mode):
        return d["SR_"+mode].ge(1)&d["Redundancy_"+mode].ge(-1e-8)
    a=d[geo&(pair("Re")|pair("Ori"))].copy()
    for m in ["Re","Ori"]:
        a.loc[a["Redundancy_"+m].between(-1e-8,0),"Redundancy_"+m]=0.
    a["site"]=a.RivID.astype(str)+"|"+a.SiteID.astype(str)
    a["series"]=a.samID.astype(str)
    a["tile"]=[tile(x,y) for x,y in zip(a.Lon,a.Lat)]
    a["months"]=[";".join(months(y,m)) for y,m in zip(a.Year,a.Month)]
    a.to_csv(FRAME/"samples.csv",index=False)
    # Same physical coordinate/month is requested once; a single shared observation is reused.
    a["point"]=[hashlib.sha256(f"{x:.7f}|{y:.7f}".encode()).hexdigest()[:20] for x,y in zip(a.Lon,a.Lat)]
    points=a[["point","Lon","Lat","tile"]].drop_duplicates("point")
    a[["series","point","months"]].to_csv(FRAME/"sample_windows.csv",index=False)
    points.to_csv(FRAME/"points.csv",index=False)
    req=pd.DataFrame([(r.point,m) for r in a.itertuples() for m in r.months.split(";")],columns=["point","month"]).drop_duplicates().merge(points,on="point",validate="many_to_one")
    req.to_csv(FRAME/"requests.csv",index=False)
    summary={"source_commit":SHA,"sources":[rd,re],"csv_rows":len(d),"eligible":len(a),"sites":a.site.nunique(),
        "rivers":a.RivID.nunique(),"paired_unified":int((a.SR_Re.ge(1)&a.Redundancy_Re.ge(0)).sum()),
        "paired_original":int((a.SR_Ori.ge(1)&a.Redundancy_Ori.ge(0)).sum()),"points":len(points),
        "point_months":len(req),"tile_months":len(req[["tile","month"]].drop_duplicates()),"tiles":req.tile.nunique()}
    # Discover the archive for a subsequent same-FDis analysis; don't infer matrix semantics.
    try:
        u="https://datadryad.org/api/v2/datasets/"+quote("doi:10.5061/dryad.gf1vhhn2h",safe="")
        r=S.get(u,timeout=(15,45));r.raise_for_status()
        meta=r.json();dump(FRAME/"dryad_metadata.json",meta)
        v=meta.get("_links",{}).get("stash:version",{}).get("href")
        if v:
            r=S.get("https://datadryad.org"+v if v.startswith("/") else v,timeout=(15,45));r.raise_for_status()
            version=r.json();dump(FRAME/"dryad_version.json",version)
            link=version.get("_links",{}).get("stash:files",{}).get("href")
            if link:
                r=S.get("https://datadryad.org"+link if link.startswith("/") else link,timeout=(15,45));r.raise_for_status()
                dump(FRAME/"dryad_file_index.json",r.json())
                print("EDNA_DRYAD_FILE_INDEX "+json.dumps([{"path":x.get("path"),"size":x.get("size"),"id":x.get("id")} for x in r.json().get("_embedded",{}).get("stash:files",[])]),flush=True)
        summary["dryad_metadata"]="OK"
    except Exception as ex:summary["dryad_metadata"]="UNAVAILABLE: "+repr(ex)[:180]
    dump(FRAME/"summary.json",summary);print("EDNA_FRAME "+json.dumps(summary,default=str),flush=True)
    assert len(a)>0 and len(req)>0

def listing(prefix, delimiter=None):
    args={"prefix":prefix,"maxResults":1000}
    if delimiter:args["delimiter"]=delimiter
    items=[];folders=[];seen=set()
    for _ in range(100):
        r=S.get(GLAD_API,params=args,timeout=(20,90));r.raise_for_status();j=r.json()
        items.extend(j.get("items",[]));folders.extend(j.get("prefixes",[]))
        token=j.get("nextPageToken")
        if not token:return items,sorted(set(folders))
        if token in seen:raise RuntimeError("Repeated catalog token")
        seen.add(token);args["pageToken"]=token
    raise RuntimeError("Catalog page limit")

def catalog():
    _, roots=listing(PREFIX,"/")
    picks=[p for p in roots if "individual" in p.lower() and "month" in p.lower()]
    if len(picks)!=1:
        raise RuntimeError(f"Collection 2 individual-month root unresolved: {roots}")
    root=picks[0]
    _, folders=listing(root,"/")
    # C2 nests the 10-degree rasters one level deeper than the legacy product.
    if len(folders)==1 and folders[0].rstrip("/").endswith("10deg"):
        root=folders[0];_,folders=listing(root,"/")
    print("EDNA_C2_CATALOG "+json.dumps({"root":root,"folder_sample":folders[:12],"total":len(folders)}),flush=True)
    result={}
    for p in folders:
        m=re.fullmatch(r"(\d+)([NS])_(\d+)([EW])/",p[len(root):])
        if not m:continue
        y=int(m[1])*(-1 if m[2]=="S" else 1);x=int(m[3])*(-1 if m[4]=="W" else 1)
        key=f"{abs(y)}{'N' if y>=0 else 'S'}_{abs(x)}{'E' if x>=0 else 'W'}"
        assert key not in result;result[key]=p
    if not result:raise RuntimeError(f"No recognized tile folders: {folders[:20]}")
    return result

def acquire(shard, preflight=False):
    import rasterio
    from rasterio.windows import Window
    OBS.mkdir(exist_ok=True)
    p=pd.read_csv(FRAME/"requests.csv",dtype={"point":str,"month":str})
    prefixes=catalog();tiles=sorted(p.tile.unique())
    chosen=tiles[shard::SHARDS]
    if preflight:
        chosen=sorted(set(tiles)&set(prefixes))[:3]
        if not chosen:raise RuntimeError("No overlapping C2 tiles")
    ledger=[]
    for t in chosen:
        q=p[p.tile.eq(t)]
        prefix=prefixes.get(t)
        if prefix is None:
            ledger.extend({"tile":t,"month":m,"status":"NO_TILE"} for m in q.month.unique());continue
        try:
            objects={}
            for z in listing(prefix)[0]:
                # Existing Collection 1 nomenclature uses YYYY_MM_percent.tif. C2
                # suffix is accepted only when uniquely identified as a monthly water-percent raster.
                name=z["name"].rsplit("/",1)[-1]
                mt=re.search(r"((?:19|20)\d{2})[_-](0[1-9]|1[0-2])(?:[_-]|\.)",name)
                if mt and name.lower().endswith(".tif") and "percent" in name.lower():
                    k=mt[1]+"_"+mt[2];objects.setdefault(k,[]).append(z)
            if not objects:raise ValueError("No monthly percent files in "+prefix)
        except Exception as ex:
            ledger.extend({"tile":t,"month":m,"status":"CATALOG_ERROR","error":repr(ex)[:240]} for m in q.month.unique());continue
        groups=list(q.groupby("month",sort=True))
        if preflight:groups=[(m,g.head(3)) for m,g in groups if len(objects.get(m,[]))==1][:2]
        for m,g in groups:
            oo=objects.get(m,[])
            if len(oo)!=1:
                ledger.append({"tile":t,"month":m,"status":"MISSING_OR_AMBIGUOUS","count":len(oo)});continue
            z=oo[0];url="https://storage.googleapis.com/earthenginepartners-hansen/"+quote(z["name"],safe="/")+"?generation="+z["generation"]
            try:
                arr=[];ids=[]
                with rasterio.Env(GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR",GDAL_HTTP_TIMEOUT="45",GDAL_HTTP_MAX_RETRY="2"):
                    with rasterio.open("/vsicurl/"+url) as ds:
                        assert ds.count==1 and ds.crs.to_epsg()==4326 and ds.dtypes[0]=="uint8"
                        assert abs(ds.transform.a-.00025)<1e-8 and abs(ds.transform.e+.00025)<1e-8
                        assert ds.transform.b==0 and ds.transform.d==0
                        rr,cc=rasterio.transform.rowcol(ds.transform,g.Lon.to_numpy(),g.Lat.to_numpy())
                        for point,i,j in zip(g.point,rr,cc):
                            # No tile-border imputation or wrap; retain missing.
                            a=np.full((SIDE,SIDE),FILL,np.uint8)
                            if i-RADIUS>=0 and j-RADIUS>=0 and i+RADIUS<ds.height and j+RADIUS<ds.width:
                                a=ds.read(1,window=Window(j-RADIUS,i-RADIUS,SIDE,SIDE))
                                assert a.shape==(SIDE,SIDE) and ((a<=100)|(a==FILL)).all()
                            ids.append(point);arr.append(a.reshape(-1))
                np.savez_compressed(OBS/f"{t}_{m}.npz",point=np.array(ids),values=np.array(arr,dtype=np.uint8))
                ledger.append({"tile":t,"month":m,"status":"OK","generation":z["generation"],"name":z["name"],"rows":len(ids),"known":int((np.asarray(arr)!=FILL).sum())})
            except Exception as ex:
                ledger.append({"tile":t,"month":m,"status":"ERROR","error":repr(ex)[:240]})
            if len(ledger)%50==0:print("EDNA_WATER_PROGRESS "+json.dumps({"shard":shard,"records":len(ledger),"last":ledger[-1]}),flush=True)
        dump(OBS/"ledger.json",ledger)
    dump(OBS/"ledger.json",ledger)
    counts=pd.Series([x["status"] for x in ledger]).value_counts().to_dict()
    print("EDNA_WATER_SHARD "+json.dumps({"shard":shard,"tiles":len(chosen),"statuses":counts,"known_pixels":sum(x.get("known",0) for x in ledger)}),flush=True)
    if preflight and not sum(x.get("known",0) for x in ledger):raise RuntimeError("C2 preflight has no known water states")

def window_probability(k,n,h):
    # Vectorized exact probability of h specified available dates being all state.
    p=np.ones_like(k,dtype=float)
    for i in range(h):
        p*=np.divide(np.maximum(k-i,0),n-i,out=np.zeros_like(k,dtype=float),where=n>i)
    return p

def measures(raw, mm):
    assert raw.shape==(NMONTH,SIDE*SIDE)
    valid=raw!=FILL
    coverage=float(valid.mean())
    keep=valid.sum(axis=0)>=24
    if keep.sum()<int(.6*raw.shape[1]):return {"status":"LOW_PIXEL_COVERAGE","coverage":coverage}
    raw=raw[:,keep];v=raw!=FILL
    if v.mean(axis=1).min()<.35:return {"status":"LOW_MONTH_COVERAGE","coverage":coverage}
    wet=(raw>=50)&v # observed-water majority, not a physical flow measurement
    rates=wet.sum(0)/v.sum(0)
    # Amount on the whole fixed window, including never-wet cells.
    z={"status":"OK","coverage":coverage,"mean_amount":float(np.sum(np.where(v,raw,0))/v.sum()/100),
       "wet_fraction":float(wet.sum()/v.sum()),"variable_fraction":float(((rates>0)&(rates<1)).mean())}
    # Same marginal support for chronology; conditioning on ever observing water is order-invariant.
    variable=(rates>0)&(rates<1)
    if variable.sum()<3:return {**z,"status":"LOW_VARIABLE_PIXELS"}
    v=v[:,variable];b=wet[:,variable].astype(np.int8)
    years=np.array([m[:4] for m in mm]);ys=np.unique(years)
    n={y:v[years==y].sum(0) for y in ys};k={y:(b[years==y]*v[years==y]).sum(0) for y in ys}
    with np.errstate(invalid="ignore",divide="ignore"):
        ps=np.array([np.divide(k[y],n[y],out=np.full(len(k[y]),np.nan),where=n[y]>0) for y in ys])
    z["annual_variance"]=float(np.nanmean(np.nanvar(ps,axis=0)))
    for state,h,label in [(0,6,"dry6"),(1,3,"wet3")]:
        kk={y:k[y] if state else n[y]-k[y] for y in ys}
        on=od=en=ed=0.
        for i in range(NMONTH-h+1):
            ok=v[i:i+h].all(0);yy,cnt=np.unique(years[i:i+h],return_counts=True)
            od+=np.sum(ok&(b[i]==state));on+=np.sum(ok&(b[i:i+h]==state).all(0))
            ed+=np.sum(ok*window_probability(kk[years[i]],n[years[i]],1))
            pr=np.ones(len(ok))
            for y,c in zip(yy,cnt):pr*=window_probability(kk[y],n[y],int(c))
            en+=np.sum(ok*pr)
        if od<12 or ed<=0:return {**z,"status":"LOW_SPELL_SUPPORT"}
        z[label+"_null"]=float(en/ed);z[label+"_excess"]=float(on/od-en/ed)
    obs=exp=den=0.
    for lag in (12,24):
        for i in range(NMONTH-lag):
            j=i+lag;ok=v[i]&v[j];p=ps[np.where(ys==years[i])[0][0]];q=ps[np.where(ys==years[j])[0][0]]
            obs+=np.sum(ok&(b[i]==b[j]));exp+=np.sum(np.where(ok,p*q+(1-p)*(1-q),0));den+=ok.sum()
    z["calendar_excess"]=float((obs-exp)/den) if den>0 else np.nan
    # Pooled same-pixel lag-one phi on variable pixels; no missing as dry.
    ok=v[1:]&v[:-1];x=b[:-1][ok];y=b[1:][ok]
    z["continuity"]=float(np.corrcoef(x,y)[0,1]) if len(x)>=20 and x.std()>0 and y.std()>0 else np.nan
    return z

def reduce():
    OUT.mkdir(exist_ok=True)
    d=pd.read_csv(FRAME/"samples.csv",low_memory=False)
    windows=pd.read_csv(FRAME/"sample_windows.csv",dtype=str)
    paths=sorted(Path("edna_shards").glob("**/*.npz"))
    ledgers=sorted(Path("edna_shards").glob("**/ledger.json"))
    receipt=[x for p in ledgers for x in json.loads(p.read_text())]
    # All expected shards must leave ledgers for an actual full-panel interpretation.
    status={"shards":len(ledgers),"files":len(paths),"rows":len(d),"status":"INCOMPLETE" if len(ledgers)!=SHARDS else "ACQUIRED",
        "ledger_counts":pd.Series([x["status"] for x in receipt]).value_counts().to_dict()}
    lookup={}
    for p in paths:
        m=p.stem[-7:]
        with np.load(p,allow_pickle=False) as f:
            for pt,v in zip(f["point"],f["values"]):
                key=(str(pt),m)
                if key in lookup:raise ValueError("Duplicate point-month")
                lookup[key]=v
    res=[]
    missing=np.full(SIDE*SIDE,FILL,np.uint8)
    for w in windows.itertuples():
        mm=w.months.split(";");a=np.stack([lookup.get((w.point,m),missing) for m in mm])
        res.append({"series":w.series,**measures(a,mm)})
    r=pd.DataFrame(res);r.to_csv(OUT/"water_metrics.csv",index=False)
    status["water_status"]=r.status.value_counts().to_dict()
    if not r.status.eq("OK").any():
        status["status"]="NO_QUALIFIED_WATER";dump(OUT/"summary.json",status);print("EDNA_RESULT "+json.dumps(status));return
    d=d.merge(r[r.status.eq("OK")],on="series",validate="one_to_one")
    d.to_csv(OUT/"common_input.csv",index=False)
    status["fits"]=fit_panel(d)
    status["status"]=("EVALUATED" if len(ledgers)==SHARDS else "PARTIAL_EVALUATED") if status["fits"]["models"]>0 else "INSUFFICIENT_MODEL_SUPPORT"
    dump(OUT/"summary.json",status);print("EDNA_RESULT "+json.dumps(status,default=str),flush=True)

def fit_panel(d):
    import statsmodels.api as sm
    from statsmodels.stats.multitest import multipletests
    d=d.copy()
    for k in ["catch_area","discharge","bio01","bio12","HFP2009","env_volume","TotVolume"]:
        d[k]=pd.to_numeric(d[k],errors="coerce")
    for a,b in [("log_catch_area","catch_area"),("log_discharge","discharge"),("log_precip","bio12")]:
        d[a]=np.log1p(d[b].where(d[b]>=0))
    vol=d.TotVolume.where(d.TotVolume>0,d.env_volume.where(d.env_volume>0))
    d["volume_missing"]=vol.isna().astype(int)
    d["log_volume"]=np.log1p(vol.fillna(vol.median() if vol.notna().any() else 0))
    d["year"]=d.Year.astype(float);d["sinmonth"]=np.sin(2*np.pi*d.Month/12);d["cosmonth"]=np.cos(2*np.pi*d.Month/12)
    d["method"]=d.DataID.astype(str)+"|"+d.Primer.fillna("unknown").astype(str)
    effects=[];frames=[]
    cols=BASE_COLS+MARGINAL+TERMS
    for mode in ["Re","Ori"]:
        d["richness"]=np.log1p(d["SR_"+mode].where(d["SR_"+mode]>=1))
        d["redundancy"]=np.log1p(d["Redundancy_"+mode].where(d["Redundancy_"+mode]>=0))
        g0=d.replace([np.inf,-np.inf],np.nan).dropna(subset=cols+["richness","redundancy","RivID","site","method"]).copy()
        # Same rows and equal site total weight for all outcomes; one river cluster.
        g0=g0[g0.groupby("method").method.transform("size")>=3].copy()
        if len(g0)<50 or g0.RivID.nunique()<8:
            frames.append({"mode":mode,"n":len(g0),"rivers":g0.RivID.nunique(),"status":"INSUFFICIENT"});continue
        for scope,g in [("all",g0)]+[(f"leave_out:{c}",g0[g0.Continent.ne(c)]) for c in sorted(g0.Continent.dropna().unique())]:
            g=g.copy()
            if g.RivID.nunique()<8:continue
            weight=1/g.groupby("site").site.transform("size")
            def std(col):
                x=g[col].astype(float);mu=np.average(x,weights=weight);sd=np.sqrt(np.average((x-mu)**2,weights=weight))
                return (x-mu)/sd if sd>1e-12 else x*0.
            X=pd.DataFrame({k:std(k) for k in cols},index=g.index)
            X=X.loc[:,X.std()>1e-10]
            X=pd.concat([X,pd.get_dummies(g.method,drop_first=True,dtype=float)],axis=1)
            X=sm.add_constant(X,has_constant="add")
            # Keep terms explicit; remove only exact linear dependencies in order, not outcome-based.
            # Method/year/volume can be collinear: prioritise focal terms by column ordering.
            order=["const"]+[k for k in TERMS if k in X]+[k for k in X if k not in ["const"]+TERMS]
            chosen=[]
            for col in order:
                if np.linalg.matrix_rank(X[chosen+[col]].to_numpy())>len(chosen):chosen.append(col)
            X=X[chosen]
            if not all(t in X for t in TERMS) or len(g)<X.shape[1]+15:continue
            y1=std("richness");y2=std("redundancy")
            frames.append({"mode":mode,"scope":scope,"n":len(g),"sites":g.site.nunique(),"rivers":g.RivID.nunique(),"methods":g.method.nunique(),"status":"FIT"})
            for endpoint,y in [("richness",y1),("tpd_redundancy",y2),("richness_minus_tpd_redundancy",y1-y2),("tpd_redundancy_given_richness",y2)]:
                xx=X.copy()
                if endpoint.endswith("given_richness"):xx["richness_control"]=y1
                if np.linalg.matrix_rank(xx.to_numpy())<xx.shape[1]:continue
                model=sm.WLS(y,xx,weights=weight).fit(cov_type="cluster",cov_kwds={"groups":g.RivID},use_t=True)
                ci=model.conf_int()
                for k in TERMS:
                    if not np.isfinite([model.params[k],ci.loc[k,0],ci.loc[k,1],model.pvalues[k]]).all():continue
                    effects.append({"mode":mode,"scope":scope,"endpoint":endpoint,"term":k,"beta":float(model.params[k]),"lo":float(ci.loc[k,0]),"hi":float(ci.loc[k,1]),"p":float(model.pvalues[k]),"n":len(g),"sites":g.site.nunique(),"rivers":g.RivID.nunique()})
    f=pd.DataFrame(effects)
    if len(f):
        f["holm_p"]=f.groupby(["mode","scope","endpoint"]).p.transform(lambda v:multipletests(v,method="holm")[1])
        f.to_csv(OUT/"effects.csv",index=False)
    pd.DataFrame(frames).to_csv(OUT/"frames.csv",index=False)
    if len(f):
        show=f[(f.scope=="all")&f.endpoint.isin(["richness","tpd_redundancy","richness_minus_tpd_redundancy","tpd_redundancy_given_richness"])]
        print("EDNA_EFFECTS "+show.to_json(orient="records"),flush=True)
    return {"models":len(frames) if len(f) else 0,"global":f[f.scope.eq("all")].to_dict("records") if len(f) else [],"frames":frames}

def selftest():
    mm=[f"{2018+i//12}_{i%12+1:02d}" for i in range(36)]
    x=np.tile(np.tile(np.r_[np.zeros(6),np.full(6,100)],3)[:,None],(1,SIDE*SIDE)).astype(np.uint8)
    y=np.tile(np.tile(np.array([0,100]),18)[:,None],(1,SIDE*SIDE)).astype(np.uint8)
    a,b=measures(x,mm),measures(y,mm)
    assert a["status"]==b["status"]=="OK"
    assert a["mean_amount"]==b["mean_amount"]==.5 and a["dry6_excess"]>b["dry6_excess"] and a["wet3_excess"]>b["wet3_excess"]
    assert np.allclose(window_probability(np.array([2]),np.array([4]),2),1/6)
    assert months(2020,1)[-1]=="2019_12" and months(2020,1)[0]=="2017_01"
    assert measures(np.full_like(x,FILL),mm)["status"]=="LOW_PIXEL_COVERAGE"
    assert tile(-80.2,43.1)=="50N_90W"
    print("EDNA_SELFTEST passed: equal amount, distinct ordering; no lookahead; missingness")

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("mode",choices=["frame","preflight","acquire","reduce","test"]);p.add_argument("--shard",type=int,default=0);a=p.parse_args()
    if a.mode=="frame":frame()
    elif a.mode=="preflight":acquire(0,True)
    elif a.mode=="acquire":acquire(a.shard)
    elif a.mode=="reduce":reduce()
    else:selftest()
