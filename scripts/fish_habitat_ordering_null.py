"""Ordering beyond calendar-year wet/dry totals: exact conditional permutation expectations.
No randomization of outcomes, no missing-data imputation. Fixed 541-basin cohort.
"""
from pathlib import Path
import json,math
import numpy as np,pandas as pd,statsmodels.api as sm
from fish_habitat_amount import C,Y,safe
from fish_mosaic_eval import evaluate
o=Path("ordering_results");o.mkdir(exist_ok=True)
files=sorted(Path("chronology_shards").glob("**/monthly.csv"));assert len(files)==24
keep={0,1,2,3,4,5,6,7,8,9,10,11,12,15,17,19}
months=[f"{y}_{m:02}" for y in [2022,2023,2024] for m in range(1,13)]
def qualified(g):
    for h in (2,3,6):g=g[(g[f"dry{h}_n"]>=12)&(g[f"wet{h}_n"]>=12)&(g[f"dry{h}_draws"]>=3)&(g[f"wet{h}_draws"]>=3)]
    return g.copy()
def prob(k,n,h):
    # Random assignment without replacement over the actually observed months in a pixel-year.
    if n<h or k<h:return 0.
    return math.comb(int(k),h)/math.comb(int(n),h)
assert abs(prob(2,4,2)-1/6)<1e-12 and prob(1,4,2)==0 and prob(4,4,3)==1
def extract(v):
    valid=np.isfinite(v);v=v[valid.sum(axis=1)>=12];valid=np.isfinite(v)
    n=valid.reshape(-1,3,12).sum(2);wet=(v.reshape(-1,3,12)==1).sum(2)
    rows={}
    for length in (2,3,6):
        for state,label in ((0,"dry"),(1,"wet")):
            k=wet if state==1 else n-wet
            obs_num=obs_den=0;exp_num=exp_den=0.
            for start in range(37-length):
                yrs,cnt=np.unique(np.arange(start,start+length)//12,return_counts=True)
                good=valid[:,start:start+length].all(axis=1)
                for j in np.flatnonzero(good):
                    obs_den+=int(v[j,start]==state)
                    obs_num+=int((v[j,start:start+length]==state).all())
                    exp_den+=prob(k[j,start//12],n[j,start//12],1)
                    exp_num+=math.prod(prob(k[j,y],n[j,y],int(c)) for y,c in zip(yrs,cnt))
            key=label+str(length)
            rows[key+"_direct_check"]=obs_num/obs_den if obs_den else np.nan
            rows[key+"_null"]=exp_num/exp_den if exp_den>0 else np.nan
            rows[key+"_excess"]=rows[key+"_direct_check"]-rows[key+"_null"]
    p=np.divide(wet,n,out=np.zeros_like(wet,dtype=float),where=n>0)
    a=b=0.;pairs=0
    for y1,y2 in ((0,1),(1,2),(0,2)):
        s=v[:,y1*12:(y1+1)*12];t=v[:,y2*12:(y2+1)*12]
        ok=np.isfinite(s)&np.isfinite(t);count=ok.sum(1)
        a+=np.sum(ok&(s==t));b+=np.sum(count*(p[:,y1]*p[:,y2]+(1-p[:,y1])*(1-p[:,y2])));pairs+=int(count.sum())
    rows["calendar_excess"]=(a-b)/pairs if pairs else np.nan
    rows["calendar_pairs"]=pairs
    # Variability of annual pixel-specific wet fractions (independent of sequence).
    p=np.where(n>0,p,np.nan)
    rows["interannual_variance"]=float(np.nanmean(np.nanvar(p,axis=1)))
    return rows
def toy():
    v=np.tile(np.r_[np.zeros(6),np.ones(6)],3)[None,:]
    a=extract(v);assert a["dry6_excess"]>0 and a["calendar_excess"]==.5
    v=np.ones((1,36));a=extract(v);assert a["wet3_excess"]==0 and a["calendar_excess"]==0
toy()
def derive(g,fs):
    s=pd.concat([pd.read_csv(f) for f in fs],ignore_index=True)
    assert not s.duplicated(["basin","draw","month"]).any() and s.state.isin([0,1,2,255]).all()
    s=s[s.basin.isin(g.basin)].copy();s["wet"]=s.state.map({1:0.,2:1.})
    a=s.pivot(index=["basin","draw"],columns="month",values="wet").reindex(columns=months)
    rows=[{"basin":basin,**extract(h.to_numpy())} for basin,h in a.groupby(level=0)]
    g=g.merge(pd.DataFrame(rows),on="basin",validate="one_to_one")
    for state in ("dry","wet"):
        for h in (2,3,6):
            k=state+str(h);assert np.allclose(g[k],g[k+"_direct_check"],atol=1e-10),k
    g["low_precip"]=-np.log1p(g.bio12)
    return g
early_original=pd.read_csv("spell_input/early_spell_panel.csv")
z=derive(qualified(pd.read_csv("spell_input/full_spell_panel.csv")),files)
e=derive(qualified(early_original),[f for f in files if int(f.parent.name.rsplit("-",1)[1]) in keep])
assert len(z)==541 and len(e)==365
z.to_csv(o/"full_ordering.csv",index=False);e.to_csv(o/"early_ordering.csv",index=False)
B=[k for k in C if k!="bio12"]+["low_precip","mean_amount","mean_fraction","observed_fraction","within_pixel_variance","variable_draw_share","straight_far20","graph_far20"]
N=["dry6_null","wet3_null","interannual_variance"];T=["dry6_excess","wet3_excess","calendar_excess"]
late=z[~z.basin.isin(early_original.basin)];disjoint=late[~late.block.isin(early_original.block)]
print("ORDERING_FRAME "+json.dumps(safe({"full":len(z),"early":len(e),"late":len(late),"disjoint":len(disjoint),"quantiles":z[N+T].quantile([0,.25,.5,.75,1]).to_dict()})),flush=True)
# Separate association, local structure and late-sample directional replication.
# Fixed effects on the same standardized scale, estimates not gated on CV improvement.
allcols=list(dict.fromkeys(B+N+T+["recurrence","continuity",Y]))
mu=z[allcols].mean();sd=z[allcols].std(ddof=0).replace(0,1)
records=[]
for scope,g0 in [("global",z),("early",e),("late",late),("late_disjoint",disjoint)]+[("region:"+r,g) for r,g in z.groupby("region")]:
    for label,base in [("amount",B),("annual_marginals",B+N),("beyond_lag",B+N+["recurrence","continuity"])]:
        cols=base+T
        g=g0.dropna(subset=cols+[Y]).copy()
        for group in (["region","block_region"] if scope=="global" else ["region"]):
            if group=="block_region":g=g[g.groupby(group)[group].transform("size")>=3]
            x=((g[cols]-mu[cols])/sd[cols]).copy()
            # Region results use the same controls and standardized scales, no pooling of responses.
            x=x.loc[:,x.std()>1e-10]
            x=pd.concat([x,pd.get_dummies(g[group],drop_first=True,dtype=float)],axis=1)
            x=sm.add_constant(x,has_constant="add")
            if len(g)<x.shape[1]+8 or g.block.nunique()<5 or np.linalg.matrix_rank(x)!=x.shape[1]:continue
            f=sm.OLS((g[Y]-mu[Y])/sd[Y],x).fit(cov_type="cluster",cov_kwds={"groups":g.block},use_t=True)
            ci=f.conf_int()
            for t in T+N:
                if t in f.params:records.append(dict(scope=scope,model=label,group=group,n=len(g),blocks=g.block.nunique(),term=t,beta=f.params[t],lo=ci.loc[t,0],hi=ci.loc[t,1],p=f.pvalues[t],r2=f.rsquared))
pd.DataFrame(records).to_csv(o/"effects.csv",index=False)
print("ORDERING_EFFECTS "+json.dumps(safe(records)),flush=True)
# Prediction comparison on common support, and moderation by isolation and climate.
P=[("dry6_excess","graph_far20"),("wet3_excess","graph_far20"),("calendar_excess","low_precip")]
spec={"water":[],"annual":N,"order":N+T,"lag":N+["recurrence","continuity"],"full":N+["recurrence","continuity"]+T,"moderated":N+["recurrence","continuity"]+T+[a+"*"+b for a,b in P]}
evaluate(z,e,B,N+T+["recurrence","continuity"],P,spec,[("annual","water"),("order","annual"),("full","lag"),("moderated","full")],o/"transfer","Exact year-wise conditional permutation: excess multi-month persistence and calendar repeat agreement over pixel-year observed marginals; same 541 and early/late panels.")
