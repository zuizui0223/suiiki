"""Measured FISHMORPH external traits; same frozen water cohorts.
Functional dispersion, Rao Q, and rarefied 3-PC convex hull richness.
No imputations, exact species ID + binomial check, no physical swimming rate inference.
"""
from pathlib import Path
import hashlib,json,re
import requests,pandas as pd,numpy as np,statsmodels.api as sm
from scipy.spatial.distance import pdist
from scipy.spatial import ConvexHull,QhullError
from sklearn.decomposition import PCA
from statsmodels.stats.multitest import multipletests
from fish_habitat_amount import C,safe
o=Path("fishmorph_results");o.mkdir(exist_ok=True)
for name,md5 in [("FISHMORPH_Database.csv","3ccac8902244dccf51b3050301df1dd0"),("FISHMORPH_Readme.csv","5de12601b765ceac938bbb5f240a4e99")]:
    url="https://rodare.hzdr.de/record/1316/files/"+name+"?download=1"
    r=requests.get(url,timeout=120);r.raise_for_status()
    assert hashlib.md5(r.content).hexdigest()==md5,(name,len(r.content))
    (o/name).write_bytes(r.content)
    print("SOURCE "+json.dumps(dict(url=url,md5=md5,sha256=hashlib.sha256(r.content).hexdigest(),bytes=len(r.content))),flush=True)
m=pd.read_csv(o/"FISHMORPH_Database.csv",sep=None,engine="python",encoding="utf-8-sig")
print("MORPH_SCHEMA "+json.dumps(dict(rows=len(m),columns=list(m.columns),sample=json.loads(m.head(2).to_json(orient="records")))),flush=True)
def norm(k):return re.sub(r"[^a-z0-9]","",str(k).lower())
m=m.rename(columns={k:norm(k) for k in m})
name=next(k for k in ["genusspecies","scientificname","species","genusspeciesname"] if k in m)
def binomial(x):return x.astype("string").str.lower().str.replace(r"[._]+"," ",regex=True).str.replace(r"\s+"," ",regex=True).str.strip()
m["key"]=binomial(m[name]);m["SpecCode"]=pd.to_numeric(m.speccode,errors="coerce")
features=["mbl","bel","vep","res","ogp","rml","bls","pfv","pfs","cpt"]
for k in features:m[k]=pd.to_numeric(m[k],errors="coerce")
m["mbl"]=np.log(m.mbl.where(m.mbl>0))
# If duplicates disagree, do not arbitrarily select one; only exact consensuses.
m=m.dropna(subset=["SpecCode","key"])
a=m.groupby(["SpecCode","key"])[features].agg(["first","nunique"])
m=pd.DataFrame({k:a[(k,"first")].where(a[(k,"nunique")].eq(1)) for k in features}).reset_index()
p=pd.read_csv("trait_input/fixed_basin_traits.csv");p["key"]=binomial(p.valid_name)
assert not p.duplicated(["basin","sp"]).any()
p=p.merge(m,on=["SpecCode","key"],how="left",validate="many_to_one")
z=pd.read_csv("gate_input/full_gate.csv");orig=pd.read_csv("spell_input/early_spell_panel.csv")
assert len(z)==541
p=p[p.basin.isin(z.basin)].copy()
total=p.groupby("basin").sp.size()
p.to_csv(o/"matched_morph.csv",index=False)
B=[v for v in C if v!="bio12"]+["low_precip","mean_amount","mean_fraction","observed_fraction","within_pixel_variance","variable_draw_share","straight_far20","graph_far20","dry6_null","wet3_null","interannual_variance","recurrence","continuity"]
T=["dry6_excess","wet3_excess","calendar_excess"]
Q=["path_wet_fraction","distance","static_path_access","log_gate_routes","gate_observed_share","dynamic_wet_rate","expected_opportunity"]
metrics=[];frames=[];effects=[]
def scope(g):
    late=g[~g.basin.isin(orig.basin)]
    return [("global",g),("early",g[g.basin.isin(orig.basin)]),("late",late),("late_disjoint",late[~late.block.isin(orig.block)])]+[("region:"+str(r),v) for r,v in g.groupby("region")]
def fdis(x):return np.linalg.norm(x-x.mean(axis=0),axis=1).mean()
def hull(x):
    if len(x)<4:return np.nan
    try:return ConvexHull(x).volume
    except QhullError:return 0.
for group,ff in [("all",features),("locomotion",["bel","pfv","pfs","cpt"]),("feeding",["vep","res","ogp","rml","bls"]),("all_no_length",features[1:])]:
    d=p.dropna(subset=ff+["SpecCode"]).copy()
    u=d.drop_duplicates("SpecCode").set_index("SpecCode")
    assert len(u)>100
    center=u[ff].mean();scale=u[ff].std(ddof=0);assert (scale>0).all()
    u=(u[ff]-center)/scale
    pc=PCA(n_components=3).fit(u)
    pcdata=pd.DataFrame(pc.transform(u),index=u.index)
    regionmap=z.set_index("basin").region
    d["region"]=d.basin.map(regionmap)
    pools={r:u.loc[v.SpecCode.unique()].to_numpy() for r,v in d.groupby("region")}
    rng=np.random.default_rng(20261231)
    rows=[]
    for basin,v in d.groupby("basin"):
        ids=v.SpecCode.unique();n=len(ids);coverage=n/total.loc[basin]
        if n<10 or coverage<.2:continue
        X=u.loc[ids].to_numpy();P=pcdata.loc[ids].to_numpy();pool=pools[v.region.iloc[0]]
        observed=fdis(X)
        null=np.array([fdis(pool[rng.choice(len(pool),n,replace=False)]) for _ in range(199)])
        rare=np.array([hull(P[rng.choice(n,10,replace=False)]) for _ in range(99)])
        rows.append(dict(basin=basin,group=group,known=n,coverage=coverage,log_known=np.log(n),log_total=np.log(total.loc[basin]),fdis=observed,rao=pdist(X).mean()*(n-1)/n,fric10=rare.mean(),ses_fdis=(observed-null.mean())/null.std(ddof=1) if null.std(ddof=1)>1e-10 else np.nan))
    a=pd.DataFrame(rows);metrics.extend(rows)
    h=z.merge(a,on="basin",validate="one_to_one")
    print("MORPH_COVERAGE "+json.dumps(safe(dict(group=group,matched_species=len(u),matched_basins=d.basin.nunique(),qualified=len(h),pca_variance=pc.explained_variance_ratio_.tolist()))),flush=True)
    for setting,base,terms,pairs in [("static",B+["coverage","log_known","log_total"],T,[(t,"graph_far20") for t in T]),("route",B+Q+["coverage","log_known","log_total"],T+["gate_excess"],[(t,"gate_excess") for t in T])]:
        cols=list(dict.fromkeys(base+terms))
        gg=h.replace([np.inf,-np.inf],np.nan).dropna(subset=cols+["fdis","rao","fric10","ses_fdis"]).copy()
        mu=gg[cols].mean();sd=gg[cols].std(ddof=0).replace(0,1)
        for lab,g in scope(gg):
            frames.append(dict(group=group,setting=setting,scope=lab,n=len(g),blocks=g.block.nunique()))
            for mode,pp in [("additive",[]),("interaction",pairs)]:
                x=(g[cols]-mu)/sd
                for t,k in pp:x[t+"*"+k]=x[t]*x[k]
                focal=terms if not pp else [t+"*"+k for t,k in pp]
                X=x.loc[:,x.std()>1e-10];X=pd.concat([X,pd.get_dummies(g.region,drop_first=True,dtype=float)],axis=1);X=sm.add_constant(X,has_constant="add")
                if len(g)<X.shape[1]+8 or g.block.nunique()<5 or np.linalg.matrix_rank(X)!=X.shape[1]:continue
                for y in ["fdis","rao","fric10","ses_fdis"]:
                    if g[y].std(ddof=0)<1e-10:continue
                    f=sm.OLS(g[y],X).fit(cov_type="cluster",cov_kwds={"groups":g.block},use_t=True);ci=f.conf_int()
                    for k in focal:
                        if k in f.params:effects.append(dict(group=group,setting=setting+":"+mode,scope=lab,outcome=y,n=len(g),blocks=g.block.nunique(),term=k,beta=f.params[k],lo=ci.loc[k,0],hi=ci.loc[k,1],p=f.pvalues[k]))
pd.DataFrame(metrics).to_csv(o/"fd_metrics.csv",index=False)
df=pd.DataFrame(effects)
if len(df):df["holm_p"]=df.groupby(["setting","scope","outcome"])["p"].transform(lambda a:multipletests(a,method="holm")[1])
df.to_csv(o/"fd_effects.csv",index=False);pd.DataFrame(frames).to_csv(o/"fd_frames.csv",index=False)
print("FD_FRAMES "+json.dumps(safe(frames)),flush=True)
print("FD_EFFECTS "+json.dumps(safe(df.to_dict("records"))),flush=True)
