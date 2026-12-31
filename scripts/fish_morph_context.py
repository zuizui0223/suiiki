"""Frozen follow-up to morphology redundancy/FD analyses: context dependence.
Candidate effects selected from earlier results; new interaction tests are exploratory.
Pool packing uses only early-cohort incidence outside the focal geographic block.
"""
from pathlib import Path
import json,hashlib
import numpy as np,pandas as pd,statsmodels.api as sm
from scipy.spatial.distance import cdist
from scipy.stats import norm
from sklearn.linear_model import Ridge
from statsmodels.stats.multitest import multipletests
from fish_habitat_amount import C,safe
o=Path("context_results");o.mkdir(exist_ok=True)
h=pd.read_csv("common_input/common_panel.csv")
r=pd.read_csv("redundancy_input/redundancy_metrics.csv")
p=pd.read_csv("morph_input/matched_morph.csv")
g=pd.read_csv("gate_input/full_gate.csv")
e=pd.read_csv("spell_input/early_spell_panel.csv")
assert len(h)==361 and len(g)==541 and h.basin.is_unique and g.basin.is_unique
L=["bel","pfv","pfs","cpt"];F=["vep","res","ogp","rml","bls"];A=L+F
p=p.dropna(subset=A+["SpecCode"]).merge(g[["basin","region","block"]],on="basin",validate="many_to_one")
u=p.drop_duplicates("SpecCode").set_index("SpecCode")
assert len(u)==4083 and p.groupby("SpecCode")[A].nunique().max().max()==1
# Freeze axes using species recorded in early cohort only.
early=p[p.basin.isin(e.basin)]
ref=u.loc[early.SpecCode.unique(),A];u=(u[A]-ref.mean())/ref.std(ddof=0)
pool=[]
assert {"basin_lat","basin_lon"}<=set(g.columns)
# Local potential pool: nearest 20 early basins in same realm, excluding focal block.
source=g[g.basin.isin(early.basin)].copy()
sets=early.groupby("basin").SpecCode.agg(set).to_dict()
for (region,block),v in h.groupby(["region","block"]):
    cand=source[source.region.eq(region)&~source.block.eq(block)].copy()
    lat,lon=np.deg2rad(v[["basin_lat","basin_lon"]].mean().to_numpy())
    la,lo=np.deg2rad(cand.basin_lat),np.deg2rad(cand.basin_lon)
    cand["d"]=np.sin((la-lat)/2)**2+np.cos(la)*np.cos(lat)*np.sin((lo-lon)/2)**2
    near=cand.sort_values(["d","basin"]).head(20)
    ids=sorted(set().union(*(sets[b] for b in near.basin)))
    rng=np.random.default_rng(int(hashlib.sha256(str(ids).encode()).hexdigest()[:12],16))
    row=dict(region=region,block=block,pool_n=len(ids),pool_basins=len(near))
    if len(ids)>=40:
        X=u.loc[ids,A].to_numpy()/np.sqrt(len(A))
        ds=[]
        for _ in range(99):
            a=X[rng.choice(len(X),40,replace=False)]
            D=cdist(a,a);np.fill_diagonal(D,np.inf);ds.append(D.min(1).mean())
        row["pool_packing"]=-np.mean(ds)
    pool.append(row)
pool=pd.DataFrame(pool);pool.to_csv(o/"pool_context.csv",index=False)
h=h.merge(pool,on=["region","block"],validate="many_to_one")
for group,cols in [("all",["local_nnd_ses"]),("feeding",["red_ses","unique_ses"])]:
    h=h.merge(r.loc[r.group.eq(group),["basin"]+cols],on="basin",validate="one_to_one")
h["early"]=h.basin.isin(e.basin);h["disjoint"]=~h.early&~h.block.isin(e.block)
B=[v for v in C if v!="bio12"]+["low_precip","mean_amount","mean_fraction","observed_fraction","within_pixel_variance","variable_draw_share","straight_far20","graph_far20","dry6_null","wet3_null","interannual_variance","recurrence","continuity","coverage"]
T=["dry6_excess","wet3_excess","calendar_excess"]
Y=["local_nnd_ses","richness","locomotion_fdis","red_ses","unique_ses"]
mods=["low_precip","bio15","mean_amount","pool_packing"]
# Center pool within region by early reference, so no region-level pseudoreplication.
mu_pool=h[h.early].groupby("region").pool_packing.mean()
h["pool_packing"]=h.pool_packing-h.region.map(mu_pool)
cols=list(dict.fromkeys(B+T+mods))
h=h.replace([np.inf,-np.inf],np.nan).dropna(subset=cols+Y).reset_index(drop=True)
tr=h[h.early];mu=tr[cols+Y].mean();sd=tr[cols+Y].std(ddof=0).replace(0,1)
x=(h[cols]-mu[cols])/sd[cols];y=(h[Y]-mu[Y])/sd[Y]
y["rich_minus_loco"]=y.richness-y.locomotion_fdis
y["red_minus_unique"]=y.red_ses-y.unique_ses
specs=[("crowding","local_nnd_ses","wet3_excess",None),("tax_vs_locomotion","rich_minus_loco","dry6_excess",None),("feeding_replacement","red_minus_unique","calendar_excess","graph_far20")]
def make(a,b,m):
    z=x.copy()
    if b:
        z["focal"]=z[a]*z[b]
        z["a_mod"]=z[a]*z[m]
        z["b_mod"]=z[b]*z[m]
        term="focal_mod";z[term]=z["focal"]*z[m]
    else:
        term="focal_mod";z[term]=z[a]*z[m]
    return z,term
effects=[];scores=[];slopes=[]
def fit(z,v,idx):
    X=z.loc[idx].copy()
    X=X.loc[:,X.std()>1e-10]
    X=pd.concat([X,pd.get_dummies(h.loc[idx,"region"],drop_first=True,dtype=float)],axis=1)
    X=sm.add_constant(X,has_constant="add")
    if len(X)<X.shape[1]+8 or h.loc[idx,"block"].nunique()<5 or np.linalg.matrix_rank(X)!=X.shape[1]:return
    return sm.OLS(v.loc[idx],X).fit(cov_type="cluster",cov_kwds={"groups":h.loc[idx,"block"]},use_t=True)
def transfer(z,v,train,test,term,lab,mod,scope):
    if len(train)<50 or len(test)<10:return
    assert not set(h.loc[train,"block"])&set(h.loc[test,"block"])
    X=pd.concat([z,pd.get_dummies(h.region,dtype=float)],axis=1)
    center=X.loc[train].mean();scale=X.loc[train].std(ddof=0).replace(0,1)
    X=(X-center)/scale
    ds={}
    for name,xx in [("base",X.drop(columns=term)),("moderated",X)]:
        pred=Ridge(alpha=10).fit(xx.loc[train],v.loc[train]).predict(xx.loc[test])
        ds[name]=pd.Series((pred-v.loc[test].to_numpy())**2,index=test)
    ee=pd.DataFrame(ds).groupby(h.loc[test,"block"]).mean();d=(ee.base-ee.moderated).to_numpy()
    ci=np.quantile(np.random.default_rng(13).choice(d,(2000,len(d)),replace=True).mean(1),[.025,.975])
    scores.append(dict(endpoint=lab,moderator=mod,scope=scope,n=len(test),blocks=len(d),mse_base=ee.base.mean(),mse_moderated=ee.moderated.mean(),gain=d.mean(),lo=ci[0],hi=ci[1]))
for lab,yy,a,b in specs:
    for m in mods:
        z,term=make(a,b,m)
        for scope,idx in [("global",h.index),("early",h.index[h.early]),("late",h.index[~h.early]),("late_disjoint",h.index[h.disjoint])]:
            f=fit(z,y[yy],idx)
            if f is None or term not in f.params:continue
            ci=f.conf_int().loc[term]
            effects.append(dict(endpoint=lab,moderator=m,scope=scope,n=len(idx),blocks=h.loc[idx,"block"].nunique(),beta=f.params[term],lo=ci[0],hi=ci[1],p=f.pvalues[term],r2=f.rsquared))
            # Focal slope or pair interaction at moderator +/-1 early SD.
            key="focal" if b else a
            for level in [-1,0,1]:
                w=pd.Series(0.,index=f.params.index);w[key]=1;w[term]=level
                re=f.t_test(w.to_numpy());slo,shi=re.conf_int()[0]
                slopes.append(dict(endpoint=lab,moderator=m,scope=scope,level=level,beta=float(re.effect.item()),lo=slo,hi=shi))
        transfer(z,y[yy],h.index[h.early],h.index[h.disjoint],term,lab,m,"early_to_disjoint")
        # For climate/water moderators, genuinely omit species-pool predictor in leave-realm-out.
        if m!="pool_packing":
            z=z.drop(columns="pool_packing")
            for region,v in h.groupby("region"):
                test=v.index;train=h.index[~h.region.eq(region)&~h.block.isin(v.block)]
                transfer(z,y[yy],train,test,term,lab,m,"leave_region:"+str(region))
df=pd.DataFrame(effects);df["holm_p"]=df.groupby("scope").p.transform(lambda v:multipletests(v,method="holm")[1])
df.to_csv(o/"effects.csv",index=False);pd.DataFrame(scores).to_csv(o/"transfer.csv",index=False);pd.DataFrame(slopes).to_csv(o/"slopes.csv",index=False);h.to_csv(o/"analysis_panel.csv",index=False)
frame=dict(n=len(h),early=int(h.early.sum()),disjoint=int(h.disjoint.sum()),regions=h.region.value_counts().to_dict(),pool_n=pool.pool_n.describe().to_dict(),pool_packing_sd=float(h.pool_packing.std()),pool_within_region_sd=h.groupby("region").pool_packing.std().to_dict())
for k,v in [("CONTEXT_FRAME",frame),("CONTEXT_EFFECTS",df.to_dict("records")),("CONTEXT_SLOPES",[s for s in slopes if s["scope"]=="global"]),("CONTEXT_TRANSFER",scores)]:print(k+" "+json.dumps(safe(v)),flush=True)
