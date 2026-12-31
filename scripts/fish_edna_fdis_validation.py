"""Independent eDNA same-nine-trait FDis; fixed basin scale, paired richness.
No inferred taxa, no imputation; published TPD redundancy is separate.
"""
from pathlib import Path
import json,re,hashlib
import numpy as np,pandas as pd
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
from fish_edna_order_validation import TERMS,MARGINAL,BASE_COLS,dump

A=["bel","pfv","pfs","cpt","vep","res","ogp","rml","bls"]
L=A[:4]; F=A[4:]
OUT=Path("edna_fdis_results");OUT.mkdir(exist_ok=True)
def key(x):
    return x.astype("string").str.lower().str.replace(r"[._]+"," ",regex=True).str.replace(r"\s+"," ",regex=True).str.strip()
def fdis(x):
    return float(np.linalg.norm(x-x.mean(0),axis=1).mean()/np.sqrt(x.shape[1]))

def metrics():
    pa=pd.read_csv("edna_tech/presence.csv",dtype={"taxon":str,"samID":str})
    audit=pd.read_csv("edna_tech/matrix_audit.csv")
    source=Path("morph_raw/FISHMORPH_Database.csv")
    assert hashlib.md5(source.read_bytes()).hexdigest()=="3ccac8902244dccf51b3050301df1dd0"
    raw=pd.read_csv(source,sep=None,engine="python",encoding="latin-1")
    raw=raw.rename(columns={k:re.sub(r"[^a-z0-9]","",str(k).lower()) for k in raw})
    name=next(k for k in ["genusspecies","scientificname","species","genusspeciesname"] if k in raw)
    raw["key"]=key(raw[name]);raw["code"]=pd.to_numeric(raw.speccode,errors="coerce")
    for k in A:raw[k]=pd.to_numeric(raw[k],errors="coerce")
    raw=raw.dropna(subset=["key","code"]+A)
    # Exclude ambiguity or discordant measured ratios, rather than selecting one record.
    u=raw.groupby("key")[["code"]+A].agg(["first","nunique"])
    ok=np.logical_and.reduce([u[(k,"nunique")].eq(1).to_numpy() for k in ["code"]+A])
    u=pd.DataFrame({k:u.loc[ok,(k,"first")] for k in ["code"]+A}).reset_index()
    base=pd.read_csv("morph_raw/matched_morph.csv")
    base=base.dropna(subset=A+["SpecCode"])
    assert base.groupby("SpecCode")[A].nunique().max().max()==1
    base=base.drop_duplicates("SpecCode")
    assert len(base)==4083, len(base)
    scale=base[A].std(ddof=0);assert (scale>0).all()
    u[A]=(u[A]-base[A].mean())/scale
    pa["key"]=key(pa.taxon)
    # Exact binomial matches only; unresolved/malformed taxa in total denominator remain visible.
    pa=pa.drop_duplicates(["mode","samID","key"])
    a=pa.merge(u,on="key",how="left",validate="many_to_one")
    rows=[]
    for (m,s),g in a.groupby(["mode","samID"]):
        q=g.dropna(subset=["code"]+A).drop_duplicates("code")
        n=len(q);total=g.key.nunique()
        r={"mode":m,"series":s,"source_taxa":total,"matched":n,"coverage":n/total if total else np.nan}
        if n>=2:
            for k,c in [("all",A),("locomotion",L),("feeding",F)]:r[k+"_fdis"]=fdis(q[c].to_numpy())
        rows.append(r)
    d=pd.DataFrame(rows);d.to_csv(OUT/"fdis_metrics.csv",index=False)
    report={"matrices":int(audit.table_id.nunique()),"mapped_records":len(d),"unique_samples":d.series.nunique(),
            "trait_scaling_species":len(base),"exact_trait_names":len(u),"modes":{}}
    for m,g in d.groupby("mode"):
        report["modes"][m]={"sites_records":len(g),"at_least3":int(g.matched.ge(3).sum()),
             "at_least5_half":int((g.matched.ge(5)&g.coverage.ge(.5)).sum()),
             "at_least10_half":int((g.matched.ge(10)&g.coverage.ge(.5)).sum()),
             "median_coverage":float(g.coverage.median())}
    dump(OUT/"source_summary.json",report);print("EDNA_FDIS_SOURCE "+json.dumps(report),flush=True)

def get_design(g,cols):
    weight=1/g.groupby("site").site.transform("size")
    def std(x):
        x=x.astype(float);mu=np.average(x,weights=weight);sd=np.sqrt(np.average((x-mu)**2,weights=weight))
        return (x-mu)/sd if sd>1e-12 else x*0.
    X=pd.DataFrame({k:std(g[k]) for k in cols},index=g.index)
    X=X.loc[:,X.std()>1e-10]
    X=pd.concat([X,pd.get_dummies(g.method,drop_first=True,dtype=float)],axis=1)
    X=sm.add_constant(X,has_constant="add")
    order=["const"]+[k for k in TERMS if k in X]+[k for k in X if k not in ["const"]+TERMS]
    chosen=[]
    for col in order:
        if np.linalg.matrix_rank(X[chosen+[col]].to_numpy())>len(chosen):chosen.append(col)
    return X[chosen],weight,std

def fits():
    d=pd.read_csv("water_results/common_input.csv",low_memory=False)
    p=pd.read_csv("edna_fdis_results/fdis_metrics.csv")
    d=d.merge(p,on="series",validate="one_to_many",suffixes=("","_trait"))
    if "coverage_trait" in d:d["trait_coverage"]=d.coverage_trait
    else:raise ValueError("Expected distinct water and morphological coverage")
    for k in ["catch_area","discharge","bio01","bio12","HFP2009","env_volume","TotVolume"]:
        d[k]=pd.to_numeric(d[k],errors="coerce")
    for a,b in [("log_catch_area","catch_area"),("log_discharge","discharge"),("log_precip","bio12")]:
        d[a]=np.log1p(d[b].where(d[b]>=0))
    vol=d.TotVolume.where(d.TotVolume>0,d.env_volume.where(d.env_volume>0))
    d["volume_missing"]=vol.isna().astype(int)
    d["log_volume"]=np.log1p(vol.fillna(vol.median() if vol.notna().any() else 0))
    d["year"]=d.Year.astype(float);d["sinmonth"]=np.sin(2*np.pi*d.Month/12);d["cosmonth"]=np.cos(2*np.pi*d.Month/12)
    d["method"]=d.DataID.astype(str)+"|"+d.Primer.fillna("unknown").astype(str)
    d["richness"]=np.log(d.matched.where(d.matched>0))
    d["source_richness"]=np.log(d.source_taxa.where(d.source_taxa>0))
    ys=["richness","source_richness","all_fdis","locomotion_fdis","feeding_fdis"]
    cols=BASE_COLS+MARGINAL+TERMS
    d.to_csv(OUT/"matched_water_input.csv",index=False)
    effects=[];frames=[]
    for mode in ["Re","Ori"]:
        for setting,minn,mincov in [("primary",5,.5),("local_small",3,.5),("strict10",10,.5)]:
            g0=d[(d["mode"]==mode)&d.matched.ge(minn)&d.trait_coverage.ge(mincov)].replace([np.inf,-np.inf],np.nan).dropna(subset=cols+ys+["RivID","site","method"])
            g0=g0[g0.groupby("method").method.transform("size")>=3].copy()
            frames.append({"mode":mode,"support":setting,"scope":"candidate","n":len(g0),"sites":g0.site.nunique(),"rivers":g0.RivID.nunique()})
            if len(g0)<50 or g0.RivID.nunique()<8:continue
            scopes=[("all",g0)] 
            if setting=="primary":
                scopes += [(f"leave_out:{c}",g0[g0.Continent.ne(c)]) for c in sorted(g0.Continent.dropna().unique())]
            for scope,g in scopes:
                if g.RivID.nunique()<8:continue
                for coverage_adj in ([False,True] if setting=="primary" and scope=="all" else [False]):
                    X,w,std=get_design(g,cols+["trait_coverage"]*coverage_adj)
                    if not all(k in X for k in TERMS) or len(g)<X.shape[1]+15:continue
                    y={k:std(g[k]) for k in ys}
                    y.update({"rich_minus_"+k:y["richness"]-y[k+"_fdis"] for k in ["all","locomotion","feeding"]})
                    frames.append({"mode":mode,"support":setting,"scope":scope,"coverage_adjusted":coverage_adj,"n":len(g),"sites":g.site.nunique(),"rivers":g.RivID.nunique()})
                    for endpoint,v in y.items():
                        if v.std()<1e-12:continue
                        f=sm.WLS(v,X,weights=w).fit(cov_type="cluster",cov_kwds={"groups":g.RivID},use_t=True)
                        ci=f.conf_int()
                        for t in TERMS:
                            if not np.isfinite([f.params[t],ci.loc[t,0],ci.loc[t,1],f.pvalues[t]]).all():continue
                            effects.append({"mode":mode,"support":setting,"coverage_adjusted":coverage_adj,"scope":scope,"endpoint":endpoint,"term":t,
                                            "beta":float(f.params[t]),"lo":float(ci.loc[t,0]),"hi":float(ci.loc[t,1]),"p":float(f.pvalues[t]),"n":len(g),"sites":g.site.nunique(),"rivers":g.RivID.nunique()})
    q=pd.DataFrame(effects)
    if len(q):
        q["holm_p"]=q.groupby(["mode","support","scope","coverage_adjusted","endpoint"]).p.transform(lambda p:multipletests(p,method="holm")[1])
    q.to_csv(OUT/"effects.csv",index=False);pd.DataFrame(frames).to_csv(OUT/"frames.csv",index=False)
    main=q[(q["mode"]=="Re")&(q.support=="primary")&(q.scope=="all")&~q.coverage_adjusted] if len(q) else q
    # Focal comparisons frozen before seeing true biological associations.
    target=[("rich_minus_locomotion","dry6_excess"),("all_fdis","wet3_excess"),("locomotion_fdis","continuity")]
    focal=main[[(a,b) in target for a,b in zip(main.endpoint,main.term)]] if len(main) else main
    dump(OUT/"fit_summary.json",{"status":"FIT" if len(main) else "INSUFFICIENT_PRIMARY_SUPPORT","frames":frames,"primary":main.to_dict("records"),"focal":focal.to_dict("records")})
    print("EDNA_FDIS_FOCAL "+focal.to_json(orient="records"),flush=True)
    print("EDNA_FDIS_FRAMES "+json.dumps(frames),flush=True)

if __name__=="__main__":
    import sys
    if sys.argv[1]=="metrics":metrics()
    elif sys.argv[1]=="fit":fits()
    elif sys.argv[1]=="test":
        x=np.array([[0.,0.],[2.,0.]])
        assert np.isclose(fdis(x),1/np.sqrt(2))
        assert list(key(pd.Series(["Genus_species","Genus.species"])))==["genus species"]*2
        print("FDis definition and exact name match self-test passed")
