"""Same-species taxonomic vs morphological diversity and functional replacement.
Direct paired response contrasts with identical covariates, no inferred absences.
"""
from pathlib import Path
import json,itertools
import numpy as np,pandas as pd,statsmodels.api as sm
from scipy.spatial.distance import cdist
from scipy.optimize import linear_sum_assignment
from statsmodels.stats.multitest import multipletests
from fish_habitat_amount import C,safe
o=Path("decoupling_results");o.mkdir(exist_ok=True)
p=pd.read_csv("morph_input/matched_morph.csv")
z=pd.read_csv("gate_input/full_gate.csv");orig=pd.read_csv("spell_input/early_spell_panel.csv")
assert len(z)==541 and not p.duplicated(["basin","sp"]).any()
L=["bel","pfv","pfs","cpt"];F=["vep","res","ogp","rml","bls"];A=L+F
q=p.dropna(subset=A+["SpecCode"]).copy()
assert q.groupby("SpecCode")[A].nunique().max().max()==1
u=q.drop_duplicates("SpecCode").set_index("SpecCode");assert len(u)==4083
u=(u[A]-u[A].mean())/u[A].std(ddof=0)
sets={k:set(g.SpecCode) for k,g in q.groupby("basin")}
total=p.groupby("basin").sp.size()
B=[v for v in C if v!="bio12"]+["low_precip","mean_amount","mean_fraction","observed_fraction","within_pixel_variance","variable_draw_share","straight_far20","graph_far20","dry6_null","wet3_null","interannual_variance","recurrence","continuity"]
T=["dry6_excess","wet3_excess","calendar_excess"]
Q=["path_wet_fraction","distance","static_path_access","log_gate_routes","gate_observed_share","dynamic_wet_rate","expected_opportunity"]
z=z.set_index("basin",drop=False)
def fdis(x):return np.linalg.norm(x-x.mean(0),axis=1).mean()/np.sqrt(x.shape[1])
rng=np.random.default_rng(9412)
rows=[]
pools={r:sorted(set().union(*(sets[b] for b in g.basin if b in sets))) for r,g in z.groupby("region")}
for b,ids in sets.items():
    n=len(ids);coverage=n/total[b]
    if n<10 or coverage<.2:continue
    ids=sorted(ids);a=dict(basin=b,known=n,coverage=coverage,richness=np.log(n),native_richness=np.log(total[b]))
    pool=pools[z.loc[b,"region"]]
    S=[rng.choice(pool,n,replace=False) for _ in range(299)]
    for k,c in [("all",A),("locomotion",L),("feeding",F)]:
        X=u.loc[ids,c].to_numpy();P=u.loc[pool,c].to_numpy();lookup={s:i for i,s in enumerate(pool)}
        v=fdis(X);null=np.array([fdis(P[[lookup[s] for s in j]]) for j in S])
        a[k+"_fdis"]=v;a[k+"_ses"]=(v-null.mean())/null.std(ddof=1) if null.std(ddof=1)>1e-10 else np.nan
    rows.append(a)
h=z.reset_index(drop=True).merge(pd.DataFrame(rows),on="basin",validate="one_to_one")
h.to_csv(o/"common_panel.csv",index=False)
def scopes(g):
    late=g[~g.basin.isin(orig.basin)]
    return [("global",g),("early",g[g.basin.isin(orig.basin)]),("late",late),("late_disjoint",late[~late.block.isin(orig.block)])]+[("region:"+str(r),v) for r,v in g.groupby("region")]
effects=[];frames=[]
def fit(g,cols,terms,pairs,scale,ys,yscale,scope,setting,group):
    mu,sd=scale
    x=(g[cols]-mu)/sd
    for a,b in pairs:x[a+"*"+b]=x[a]*x[b]
    x=x.loc[:,x.std()>1e-10]
    x=pd.concat([x,pd.get_dummies(g.region,drop_first=True,dtype=float)],axis=1);x=sm.add_constant(x,has_constant="add")
    if len(g)<x.shape[1]+8 or g.block.nunique()<5 or np.linalg.matrix_rank(x)!=x.shape[1]:return
    y=(g[ys]-yscale[0])/yscale[1]
    outcomes={k:y[k] for k in ys}
    if group=="alpha":
        for k in ["all","locomotion","feeding"]:
            outcomes["rich_minus_"+k]=y.richness-y[k+"_fdis"]
        outcomes["locomotion_minus_feeding"]=y.locomotion_fdis-y.feeding_fdis
        outcomes["locomotion_ses_minus_feeding_ses"]=y.locomotion_ses-y.feeding_ses
    else:
        for k in ["all","locomotion","feeding"]:
            outcomes["tax_minus_"+k]=y.tax_sim-y[k+"_distance"]
        outcomes["locomotion_minus_feeding"]=y.locomotion_distance-y.feeding_distance
        outcomes["locomotion_ses_minus_feeding_ses"]=y.locomotion_ses-y.feeding_ses
    for k,v in outcomes.items():
        if v.std()<1e-10:continue
        f=sm.OLS(v,x).fit(cov_type="cluster",cov_kwds={"groups":g.block},use_t=True);ci=f.conf_int()
        for t in terms:
            if t in f.params:effects.append(dict(group=group,setting=setting,scope=scope,outcome=k,term=t,n=len(g),blocks=g.block.nunique(),beta=f.params[t],lo=ci.loc[t,0],hi=ci.loc[t,1],p=f.pvalues[t]))
alpha_y=["richness","native_richness"]+[k+"_"+m for k in ["all","locomotion","feeding"] for m in ["fdis","ses"]]
for st,base,term,inter in [("static",B+["coverage"],T,[(a,"graph_far20") for a in T]),("route",B+Q+["coverage"],T+["gate_excess"],[(a,"gate_excess") for a in T])]:
    cols=list(dict.fromkeys(base+term));gg=h.replace([np.inf,-np.inf],np.nan).dropna(subset=cols+alpha_y)
    scale=(gg[cols].mean(),gg[cols].std(ddof=0).replace(0,1));yscale=(gg[alpha_y].mean(),gg[alpha_y].std(ddof=0).replace(0,1))
    for lab,g in scopes(gg):
        frames.append(dict(group="alpha",setting=st,scope=lab,n=len(g),blocks=g.block.nunique()))
        for mode,pp in [("additive",[]),("interaction",inter)]:
            fit(g,cols,term if not pp else [a+"*"+b for a,b in pp],pp,scale,alpha_y,yscale,lab,st+":"+mode,"alpha")
# Pairwise functional counterpart: dissimilarity of exclusive species to nearest species in opposite assemblage.
# Conditional null randomizes exclusive species allocation; shared species and exclusive counts fixed.
def nearest(D,shared,a,b):
    if not len(a) or not len(b):return np.nan
    return .5*(D[np.ix_(a,np.r_[shared,b])].min(1).mean()+D[np.ix_(b,np.r_[shared,a])].min(1).mean())
def mkpair(a,b,sd,base):
    sa,sb=sets[a.basin],sets[b.basin];j=sorted(sa&sb);aa=sorted(sa-sb);bb=sorted(sb-sa)
    if not aa or not bb:return
    ids=j+aa+bb;nc,na,nb=len(j),len(aa),len(bb);shared=np.arange(nc);ix=np.arange(nc,nc+na+nb)
    ra=ix[:na];rb=ix[na:];r=dict(high=a.basin,low=b.basin,region=a.region,block=a.block,tax_sim=min(na,nb)/(nc+min(na,nb)),shared=nc,only_a=na,only_b=nb)
    for k in base+T:r["delta_"+k]=abs(getattr(a,k)-getattr(b,k))/sd[k]
    # Difference in freshwater chronology, not geographic distance surrogate.
    if hasattr(a,"basin_lat") and hasattr(a,"basin_lon"):
        lat1,lon1,lat2,lon2=np.deg2rad([a.basin_lat,a.basin_lon,b.basin_lat,b.basin_lon]);v=np.sin((lat2-lat1)/2)**2+np.cos(lat1)*np.cos(lat2)*np.sin((lon2-lon1)/2)**2
        r["log_distance"]=np.log1p(6371*2*np.arcsin(np.sqrt(np.clip(v,0,1))))
    perms=[rng.permutation(ix) for _ in range(99)]
    for k,c in [("all",A),("locomotion",L),("feeding",F)]:
        D=cdist(u.loc[ids,c],u.loc[ids,c])/np.sqrt(len(c))
        ob=nearest(D,shared,ra,rb);nu=np.array([nearest(D,shared,v[:na],v[na:]) for v in perms])
        r[k+"_distance"]=ob;r[k+"_ses"]=(ob-nu.mean())/nu.std(ddof=1) if nu.std(ddof=1)>1e-10 else np.nan
    return r
base=B+["coverage","richness"]
g0=h.dropna(subset=base+T);sd=g0[base+T].std(ddof=0).replace(0,1)
pairs=[]
# Non-overlapping pairs globally, allocation fixed prior to looking at outcomes.
for _,g in g0.groupby(["block","region"]):
    n=len(g)//2
    if not n:continue
    v=g.sort_values(["dry6_excess","basin"]);lo=v.iloc[:n];hi=v.iloc[-n:]
    M=(((hi[base].to_numpy()[:,None,:]-lo[base].to_numpy()[None,:,:])/sd[base].to_numpy())**2).mean(2)
    i,j=linear_sum_assignment(M);a=list(hi.itertuples(index=False));b=list(lo.itertuples(index=False))
    for x,y in zip(i,j):
        w=mkpair(a[x],b[y],sd,base)
        if w:pairs.append(w)
p2=pd.DataFrame(pairs);p2.to_csv(o/"functional_pairs.csv",index=False)
beta_y=["tax_sim"]+[k+"_"+m for k in ["all","locomotion","feeding"] for m in ["distance","ses"]]
cols=["delta_"+k for k in base+T]+(["log_distance"] if "log_distance" in p2 else [])
p2=p2.dropna(subset=cols+beta_y);scale=(p2[cols].mean(),p2[cols].std(ddof=0).replace(0,1));yscale=(p2[beta_y].mean(),p2[beta_y].std(ddof=0).replace(0,1))
late=p2[~p2.high.isin(orig.basin)&~p2.low.isin(orig.basin)]
for lab,g in [("global",p2),("early",p2[p2.high.isin(orig.basin)&p2.low.isin(orig.basin)]),("late",late),("late_disjoint",late[~late.block.isin(orig.block)])]+[("region:"+str(r),v) for r,v in p2.groupby("region")]:
    frames.append(dict(group="beta",setting="matched",scope=lab,n=len(g),blocks=g.block.nunique(),mean_ses={k:float(g[k+"_ses"].mean()) for k in ["all","locomotion","feeding"]}))
    fit(g,cols,["delta_"+k for k in T],[],scale,beta_y,yscale,lab,"matched","beta")
df=pd.DataFrame(effects);df["holm_p"]=df.groupby(["group","setting","scope","outcome"])["p"].transform(lambda a:multipletests(a,method="holm")[1])
df.to_csv(o/"effects.csv",index=False);pd.DataFrame(frames).to_csv(o/"frames.csv",index=False)
print("DECOUPLE_FRAMES "+json.dumps(safe(frames)),flush=True)
print("DECOUPLE_EFFECTS "+json.dumps(safe(df.to_dict("records"))),flush=True)
