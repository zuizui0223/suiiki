"""Matched-basin water amount, persistence, and RiverATLAS isolation; no agents."""
import hashlib,json,zipfile
from pathlib import Path
import numpy as np,pandas as pd,geopandas as gpd,statsmodels.api as sm
from sklearn.linear_model import Ridge
from sklearn.preprocessing import StandardScaler,OneHotEncoder
from statsmodels.stats.multitest import multipletests
o=Path("matched_basin");o.mkdir(exist_ok=True)
F=["amount","persistence","isolation"]
I=["amount_x_persistence","amount_x_isolation","persistence_x_isolation"]
C=["log_area","abs_lat","bio1","bio4","bio12","bio15","log_river_density","stable_snap_coverage","dynamic_snap_coverage","straight_far20","dynamic_share"]
D=["log_pairs","log_sites","log_n0","mean_year"]
Y=["log_native_species","jaccard","gain_rate","loss_rate"]
def finite(z,cols):
    return z.dropna(subset=cols).loc[lambda t:np.isfinite(t[cols]).all(axis=1)].copy()
def blockfold(b):
    return int(hashlib.sha256(("suiiki_matched_basin_v1:"+str(b)).encode()).hexdigest()[:12],16)%5
def matrix(z,control,terms,group):
    cols=control+F
    a=z[cols].astype(float);sd=a.std(ddof=0);a=(a-a.mean())/sd.where(sd>1e-12,1)
    for k,(u,v) in zip(I,[(F[0],F[1]),(F[0],F[2]),(F[1],F[2])]):a[k]=a[u]*a[v]
    a=a[control+terms];a=a.loc[:,a.std(ddof=0)>1e-12]
    if group: a=pd.concat([a,pd.get_dummies(z[group].astype(str),drop_first=True,dtype=float)],axis=1)
    return sm.add_constant(a,has_constant="add")
def association(z,y,control,group,terms=F+I):
    z=finite(z,[y]+F+control)
    if group=="block_region":z=z[z.groupby(group)[group].transform("size")>=3].copy()
    r={"n":len(z),"blocks":int(z.block.nunique()),"regions":z.region.value_counts().to_dict(),"group":group or "none"}
    if len(z)<60 or r["blocks"]<10:return {**r,"status":"INSUFFICIENT"}
    X=matrix(z,control,terms,group);yy=z[y]
    if yy.std(ddof=0)<1e-12 or not set(terms)<=set(X) or len(z)<5*X.shape[1] or np.linalg.matrix_rank(X.to_numpy())<X.shape[1]:return {**r,"status":"DESIGN","parameters":X.shape[1]}
    yy=(yy-yy.mean())/yy.std(ddof=0)
    fit=sm.OLS(yy,X).fit(cov_type="cluster",cov_kwds={"groups":z.block,"use_correction":True,"df_correction":True},use_t=True)
    out={}
    for k in terms:
        ci=fit.conf_int().loc[k]
        reduced=sm.OLS(yy,X.drop(columns=k)).fit()
        out[k]={"beta":float(fit.params[k]),"ci95":ci.tolist(),"p":float(fit.pvalues[k]),"delta_r2":float(fit.rsquared-reduced.rsquared)}
    return {**r,"status":"FIT","terms":out,"r2":float(fit.rsquared),"parameters":X.shape[1]}
def correction(records):
    vals=[v for r in records if r.get("status")=="FIT" for v in r["terms"].values() if np.isfinite(v["p"])]
    if vals:
        for v,p in zip(vals,multipletests([v["p"] for v in vals],method="holm")[1]):v["holm_p"]=float(p)
def heterogeneity(z,y,control):
    z=finite(z,[y]+F+control)
    regions=[k for k,g in z.groupby("region") if len(g)>=60 and g.block.nunique()>=10]
    z=z[z.region.isin(regions)].copy()
    if len(regions)<2:return {"status":"INSUFFICIENT","regions":regions}
    X=matrix(z,control,F+I,"region")
    names=[]
    for k in sorted(regions)[1:]:
        for v in F:
            n="realm:"+k+":"+v;X[n]=X[v]*z.region.eq(k);names.append(n)
    yy=z[y];n=len(z)
    if yy.std(ddof=0)<1e-12 or n<5*X.shape[1] or np.linalg.matrix_rank(X.to_numpy())<X.shape[1]:return {"status":"DESIGN","n":n,"regions":regions}
    fit=sm.OLS((yy-yy.mean())/yy.std(ddof=0),X).fit(cov_type="cluster",cov_kwds={"groups":z.block,"use_correction":True,"df_correction":True},use_t=True)
    R=np.zeros((len(names),X.shape[1]))
    for i,k in enumerate(names):R[i,X.columns.get_loc(k)]=1
    if np.linalg.matrix_rank(R@fit.cov_params().to_numpy()@R.T)<len(names):return {"status":"COVARIANCE_RANK","n":n,"regions":regions}
    w=fit.wald_test(R,scalar=True)
    return {"status":"FIT","n":n,"regions":regions,"p":float(w.pvalue),"statistic":float(w.statistic)}
def cv(z,y,control,scope):
    z=finite(z,[y]+F+control).sort_values("basin").reset_index(drop=True)
    if len(z)<60 or z.block.nunique()<10:return []
    spec={"controls":[],"amount":[F[0]],"main":F,"full":F+I}
    spec.update({"without_"+k:[v for v in F if v!=k] for k in F})
    spec.update({"without_"+k:F+[v for v in I if v!=k] for k in I})
    contrasts=[("amount","controls"),("main","amount"),("full","main"),("full","amount")]
    contrasts += [("main","without_"+k) for k in F]+[("full","without_"+k) for k in I]
    predrows=[];scores=[]
    def predict(tr,te):
        assert not set(z.loc[tr,"block"])&set(z.loc[te,"block"])
        scale=StandardScaler().fit(z.loc[tr,control+F])
        def design(ix):
            a=pd.DataFrame(scale.transform(z.loc[ix,control+F]),columns=control+F)
            for k,(u,v) in zip(I,[(F[0],F[1]),(F[0],F[2]),(F[1],F[2])]):a[k]=a[u]*a[v]
            return a
        x,t=design(tr),design(te)
        enc=OneHotEncoder(handle_unknown="ignore",sparse_output=False).fit(z.loc[tr,["region"]])
        e0=enc.transform(z.loc[tr,["region"]]);e1=enc.transform(z.loc[te,["region"]])
        return pd.DataFrame({k:Ridge(alpha=10.).fit(np.column_stack((x[control+v],e0)),z.loc[tr,y]).predict(np.column_stack((t[control+v],e1))) for k,v in spec.items()},index=te)
    def score(pr,split,region,train_n):
        ix=pr.index;actual=z.loc[ix,y];err=pr.sub(actual,axis=0)**2
        by=err.groupby(z.loc[ix,"block"]).mean()
        for k,b in contrasts:
            g=(by[b]-by[k]).to_numpy();ci=np.quantile(np.random.default_rng(20261230).choice(g,size=(2000,len(g)),replace=True).mean(axis=1),[.025,.975]).tolist() if len(g)>=10 else [None,None]
            scores.append({"scope":scope,"response":y,"split":split,"region":region,"n":len(ix),"blocks":len(g),"train_n":train_n,"candidate":k,"reference":b,"gain":float(g.mean()),"ci95":ci,"candidate_mse":float(by[k].mean()),"reference_mse":float(by[b].mean())})
        p=pr.copy();p["basin"]=z.loc[ix,"basin"];p["block"]=z.loc[ix,"block"];p["actual"]=actual;p["split"]=split;p["region"]=region;predrows.append(p)
    folds=[]
    for f in range(5):
        tr=np.flatnonzero(z.fold.ne(f));te=np.flatnonzero(z.fold.eq(f))
        if len(tr)>=40 and len(te)>=10:folds.append((f,predict(tr,te),len(tr)))
    if len(folds)==5:score(pd.concat([p for _,p,_ in folds]),"block_cv","ALL",None)
    for f,p,n in folds:
        if f==0:score(p,"fixed_fold0","ALL",n)
    for realm,g in z.groupby("region"):
        te=g.index.to_numpy();tr=np.flatnonzero(~z.region.eq(realm)&~z.block.isin(g.block))
        if len(te)>=20 and g.block.nunique()>=5 and len(tr)>=60:score(predict(tr,te),"leave_realm_out",realm,len(tr))
    if "prior_network_basin" in z and scope!="richness_all":
        test=~z.prior_network_basin;te=np.flatnonzero(test);tr=np.flatnonzero(~test&~z.block.isin(z.loc[te,"block"]))
        if len(te)>=20 and z.loc[te,"block"].nunique()>=5 and len(tr)>=60:score(predict(tr,te),"not_in_prior_network","ALL",len(tr))
        else:scores.append({"scope":scope,"response":y,"split":"not_in_prior_network","status":"INSUFFICIENT","n":len(te),"train_n":len(tr),"blocks":int(z.loc[te,"block"].nunique())})
    if predrows:pd.concat(predrows).to_csv(o/f"pred_{scope}_{y}.csv",index=False)
    return scores
def temporal_modulation(p,a,common):
    # Time-varying local water contrast; basin features are static and absorbed by series-quarter FE.
    q=p[p.basin.isin(common.basin)].merge(a[["basin","block"]+F],on="basin",validate="many_to_one")
    cols=["before0_5","before1_5","before0_coverage_5","before1_coverage_5"]+F
    q=finite(q,cols);q["group"]=q.series+":"+q.quarter.astype(str)
    q=q[q.groupby("group").group.transform("size")>=3].copy()
    q["delta"]=q.before1_5-q.before0_5;q["coverage_delta"]=q.before1_coverage_5-q.before0_coverage_5
    out={}
    for y in Y[1:]:
        z=q.copy();z["water_change"]=z.delta.abs() if y=="jaccard" else z.delta
        r={"n":len(z),"basins":int(z.basin.nunique()),"blocks":int(z.block.nunique()),"groups":int(z.group.nunique())}
        if len(z)<100 or r["blocks"]<10:out[y]={**r,"status":"INSUFFICIENT"};continue
        X=z[["water_change","before0_5","coverage_delta","before0_coverage_5"]].copy()
        for k in F:
            X["change_x_"+k]=z.water_change*(z[k]-z[k].mean())/max(z[k].std(ddof=0),1e-12)
        X=pd.concat([X,pd.get_dummies(z.year,drop_first=True,dtype=float)],axis=1)
        X=X-X.groupby(z.group).transform("mean");yy=z[y]-z.groupby("group")[y].transform("mean")
        X=X.loc[:,X.std(ddof=0)>1e-12]
        terms=["water_change"]+["change_x_"+k for k in F]
        if not set(terms)<=set(X) or yy.std(ddof=0)<1e-12 or np.linalg.matrix_rank(X.to_numpy())<X.shape[1]:out[y]={**r,"status":"DESIGN"};continue
        X=X/X.std(ddof=0);yy=yy/yy.std(ddof=0)
        fit=sm.OLS(yy,X).fit(cov_type="cluster",cov_kwds={"groups":z.block,"df_correction":True},use_t=True)
        out[y]={**r,"status":"FIT","terms":{k:{"beta":float(fit.params[k]),"ci95":fit.conf_int().loc[k].tolist(),"p":float(fit.pvalues[k])} for k in terms}}
    correction(list(out.values()))
    return out
def main():
    a=pd.read_csv("water_network/network_integrated_panel.csv")
    assert len(a)==2530 and a.basin.is_unique
    a["amount"]=a.log_water_fraction;a["persistence"]=1-a.occurrence_instability;a["isolation"]=a.graph_far20
    a["fold"]=a.block.map(blockfold)
    assert a.persistence.between(0,1+1e-8).all() and a.isolation.between(0,1+1e-8).all()
    f=Path("raw_fish/figshare/5245072/data to Figshare.zip")
    with f.open("rb") as h:assert hashlib.file_digest(h,"sha256").hexdigest()=="27a98c143876a446136c7dbeb9d091981ad5b9ad14de16bcf350746c3e47ffba"
    with zipfile.ZipFile(f) as zz:zz.extractall("fish_original")
    b=gpd.read_file("fish_original/Basin042017_3119.shp").rename(columns={"BasinName":"basin"})
    assert len(b)==3119 and b.basin.is_unique and b.crs.to_epsg()==4326
    b=b[b.is_valid&~b.is_empty&((b.bounds.maxx-b.bounds.minx)<180)][["basin","geometry"]]
    p=pd.read_csv("historical_results/paired_surveys.csv",dtype={"series":str,"source":str,"site":str})
    assert len(p)==25670 and not p.duplicated(["series","year","quarter"]).any()
    old=pd.read_csv("graph_mechanism/paired.csv",dtype={"series":str},usecols=["series"])
    pts=p[["series","lon","lat"]].drop_duplicates()
    assert pts.series.is_unique
    pts=pts[np.isfinite(pts[["lon","lat"]]).all(axis=1)]
    g=gpd.GeoDataFrame(pts,geometry=gpd.points_from_xy(pts.lon,pts.lat),crs="EPSG:4326")
    j=gpd.sjoin(g,b,how="left",predicate="within")[["series","basin"]]
    count=j.groupby("series").basin.count()
    j=j[j.series.map(count).eq(1)].dropna().copy();assert j.series.is_unique
    prior=set(j.loc[j.series.isin(old.series),"basin"])
    j["prior_network_basin"]=j.basin.isin(prior)
    j.to_csv(o/"station_basin_map.csv",index=False)
    p=p.rename(columns={"basin":"source_hydrobasin","region":"survey_region"}).merge(j,on="series",validate="many_to_one")
    p=p[p.basin.isin(a.basin)&p.n0.gt(0)&p.jaccard.between(0,1)].copy()
    p["gain_rate"]=p.gains/p.n0;p["loss_rate"]=p.losses/p.n0
    assert p.loss_rate.between(0,1).all() and p.gain_rate.ge(0).all()
    p["site_key"]=p.source.astype(str)+":"+p.site.astype(str)
    # Avoid assuming same SiteID across sources. Missing site IDs fall back to series.
    p.loc[p.site.isna(),"site_key"]="series:"+p.loc[p.site.isna(),"series"]
    p.to_csv(o/"mapped_pairs.csv",index=False)
    def aggregate(p,local=False):
        cols=Y[1:]+["n0","year"]
        if local:
            p=p.dropna(subset=["before0_5","before1_5"]).copy();p["local_absdelta"]=(p.before1_5-p.before0_5).abs();p["local_water"]=p.before0_5;cols+=["local_absdelta","local_water"]
        site=p.groupby(["basin","site_key"])[cols].mean()
        v=site.groupby("basin").mean().rename(columns={"n0":"mean_n0","year":"mean_year"})
        info=p.groupby("basin").agg(n_pairs=("series","size"),n_sites=("site_key","nunique"),n_years=("year","nunique"),n_sources=("source","nunique"))
        v=v.join(info).reset_index();v=v[(v.n_pairs>=3)&(v.n_years>=2)].copy()
        v["log_pairs"]=np.log1p(v.n_pairs);v["log_sites"]=np.log1p(v.n_sites);v["log_n0"]=np.log1p(v.mean_n0)
        return a.merge(v,on="basin",validate="one_to_one").assign(prior_network_basin=lambda t:t.basin.isin(prior))
    full=finite(a,["log_native_species"]+F+C)
    common=finite(aggregate(p),Y+F+C+D)
    strict=common[common.n_sites>=2].copy()
    local=finite(aggregate(p,True),Y+F+C+D+["local_absdelta","local_water"])
    full.to_csv(o/"richness_panel.csv",index=False);common.to_csv(o/"common_panel.csv",index=False);local.to_csv(o/"local_water_panel.csv",index=False)
    panels={"richness_all":(full,[Y[0]]),"common":(common,Y),"common_two_sites":(strict,Y),"local_water":(local,Y[1:])}
    assoc={};pred=[];het={};coverage={}
    for scope,(z,ys) in panels.items():
        coverage[scope]={"basins":len(z),"blocks":int(z.block.nunique()),"regions":z.region.value_counts().to_dict(),"prior_gauge":int(z.prior_gauge_frame.sum()),"not_prior_gauge":int((~z.prior_gauge_frame).sum()),"fold0":int(z.fold.eq(0).sum()),"prior_network":int(z.prior_network_basin.sum()) if "prior_network_basin" in z else None}
        assoc[scope]={};het[scope]={}
        for y in ys:
            ctrl=C+([] if y==Y[0] else D)+(["local_absdelta","local_water"] if scope=="local_water" else [])
            ar={"region":association(z,y,ctrl,"region"),"local_block":association(z,y,ctrl,"block_region"),"main_only":association(z,y,ctrl,"region",F)}
            if scope in ["richness_all","common"]:
                ar["regional"]={k:association(g,y,ctrl,None) for k,g in z.groupby("region")}
                correction(list(ar["regional"].values()))
                pred.extend(cv(z,y,ctrl,scope));het[scope][y]=heterogeneity(z,y,ctrl)
            assoc[scope][y]=ar
    correction([assoc["common"][y]["region"] for y in Y[:2]])
    correction([assoc["common"][y]["local_block"] for y in Y[:2]])
    correction([assoc["common"][y]["region"] for y in Y[2:]])
    correction([assoc["richness_all"][Y[0]]["region"]])
    temporal=temporal_modulation(p,a,common)
    summary={"temporal_modulation":temporal,"scope":"Retrospective spatial comparison; no Boids. Same basin panel for native richness and repeated-survey dynamics, not a causal or prospective time forecast. Fixed geographic blocks are withheld from fitting, not historically unexamined data. Site-equally averaged pair outcomes within basin. GSW full archive overlaps fish surveys.","mapping":{"input_pairs":25670,"stations":len(pts),"unique_polygon_matches":len(j),"ambiguous":int((count>1).sum()),"outside":int((count==0).sum()),"mapped_qualified_pairs":len(p),"mapped_qualified_basins":int(p.basin.nunique()),"prior_network_basins":len(prior)},"coverage":coverage,"associations":assoc,"heterogeneity":het,"prediction":pred}
    def safe(x):
        if isinstance(x,dict):return {str(k):safe(v) for k,v in x.items()}
        if isinstance(x,(list,tuple)):return [safe(v) for v in x]
        if isinstance(x,np.generic):return safe(x.item())
        if isinstance(x,float) and not np.isfinite(x):return None
        return x
    summary=safe(summary);(o/"summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False))
    print("MATCHED_BASIN_FRAME "+json.dumps(safe({"mapping":summary["mapping"],"coverage":coverage})),flush=True)
    print("MATCHED_BASIN_PRIMARY "+json.dumps(safe({s:{y:{k:v for k,v in r.items() if k!="regional"} for y,r in assoc[s].items()} for s in ["richness_all","common"]})),flush=True)
    print("MATCHED_BASIN_REGION "+json.dumps(safe({"heterogeneity":het,"regional":{y:r["regional"] for y,r in assoc["common"].items()}})),flush=True)
    print("MATCHED_BASIN_TRANSFER "+json.dumps(safe([v for v in pred if (v.get("candidate") in ["main","full"] and v.get("reference") in ["amount","main"]) or v.get("status")=="INSUFFICIENT"])),flush=True)
    print("MATCHED_BASIN_TIME "+json.dumps(safe(temporal)),flush=True)

if __name__=="__main__":main()
