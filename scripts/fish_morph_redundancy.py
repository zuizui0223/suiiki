"""Decompose freshwater morphology diversity on the frozen common basin/species support.
Regional species-pool distinctiveness, morphological extremeness, and local redundancy.
Presence-only, equal species weights; no functional equivalence or extinction inferred.
"""
from pathlib import Path
import json
import numpy as np,pandas as pd,statsmodels.api as sm
from scipy.spatial.distance import cdist
from statsmodels.stats.multitest import multipletests
from fish_habitat_amount import C,safe
o=Path("redundancy_results");o.mkdir(exist_ok=True)
p=pd.read_csv("morph_input/matched_morph.csv");z=pd.read_csv("common_input/common_panel.csv");orig=pd.read_csv("spell_input/early_spell_panel.csv")
L=["bel","pfv","pfs","cpt"];F=["vep","res","ogp","rml","bls"];A=L+F
q=p.dropna(subset=A+["SpecCode"]).copy()
assert q.groupby("SpecCode")[A].nunique().max().max()==1
u=q.drop_duplicates("SpecCode").set_index("SpecCode");assert len(u)==4083
u=(u[A]-u[A].mean())/u[A].std(ddof=0)
assert len(z)==361 and z.basin.is_unique
# Regional pool identical to prior FD: all matched species in 541 basins, not just qualified 361.
gate=pd.read_csv("gate_input/full_gate.csv");assert len(gate)==541
q=q.merge(gate[["basin","region"]],on="basin",validate="many_to_one")
sets={b:sorted(g.SpecCode.unique()) for b,g in q.groupby("basin")}
rng=np.random.default_rng(8042);rows=[];spec=[]
def nnd(D):return np.min(D,axis=1).mean()
def test():
    x=np.array([[0.,0.],[1.,0.],[2.,0.]])
    D=cdist(x,x);np.fill_diagonal(D,np.inf)
    assert nnd(D)==1
    assert np.allclose((x*x).sum(1).mean()-(x.mean(0)**2).sum(),((x-x.mean(0))**2).sum(1).mean())
test()
for r,g in q.groupby("region"):
    pool=sorted(g.SpecCode.unique());ix={s:i for i,s in enumerate(pool)}
    if len(pool)<10:continue
    for group,ff in [("all",A),("locomotion",L),("feeding",F)]:
        X=u.loc[pool,ff].to_numpy()/np.sqrt(len(ff));X=X-X.mean(0)
        D=cdist(X,X);np.fill_diagonal(D,np.inf)
        distinct=np.partition(D,4,axis=1)[:,:5].mean(1)
        rad2=(X**2).sum(1)
        # Fixed regional cutoffs; ties retain original values, not arbitrary species ordering.
        lo,hi=np.quantile(distinct,[.25,.75]);ext=np.quantile(rad2,.75)
        red=distinct<=lo;unique=distinct>=hi;extreme=rad2>=ext
        for i,s in enumerate(pool):spec.append(dict(region=r,group=group,SpecCode=s,distinct=distinct[i],rad2=rad2[i],redundant=bool(red[i]),distinctive=bool(unique[i]),extreme=bool(extreme[i])))
        for v in z[z.region.eq(r)].itertuples(index=False):
            ids=sets[v.basin];n=len(ids);assert n==v.known and n>=10
            j=np.array([ix[s] for s in ids]);a=X[j]
            obs=nnd(D[np.ix_(j,j)]);draw=np.array([nnd(D[np.ix_(k,k)]) for k in (rng.choice(len(pool),n,replace=False) for _ in range(199))])
            rd,ud,ex=red[j].sum(),unique[j].sum(),extreme[j].sum()
            radial=rad2[j].mean();shift=(a.mean(0)**2).sum();disp=((a-a.mean(0))**2).sum(1).mean()
            assert abs(radial-shift-disp)<1e-9
            # Hypergeometric SES counts: same richness, same regional pool.
            def ses(count,mask):
                f=mask.mean();var=n*f*(1-f)*(len(pool)-n)/(len(pool)-1)
                return (count-n*f)/np.sqrt(var) if var>1e-12 else np.nan
            rows.append(dict(basin=v.basin,group=group,n=n,pool_n=len(pool),local_nnd=obs,local_nnd_ses=(obs-draw.mean())/draw.std(ddof=1) if draw.std(ddof=1)>1e-12 else np.nan,regional_distinct=distinct[j].mean(),radial=radial,centroid_shift=shift,squared_dispersion=disp,red_count=rd,unique_count=ud,extreme_count=ex,red_ses=ses(rd,red),unique_ses=ses(ud,unique),extreme_ses=ses(ex,extreme),red_share=rd/n,unique_share=ud/n,extreme_share=ex/n,log_red=np.log1p(rd),log_unique=np.log1p(ud),log_extreme=np.log1p(ex),red_unique_logratio=np.log((rd+.5)/(ud+.5))))
pd.DataFrame(spec).to_csv(o/"regional_species_traits.csv",index=False)
metrics=pd.DataFrame(rows);metrics.to_csv(o/"redundancy_metrics.csv",index=False)
B=[v for v in C if v!="bio12"]+["low_precip","mean_amount","mean_fraction","observed_fraction","within_pixel_variance","variable_draw_share","straight_far20","graph_far20","dry6_null","wet3_null","interannual_variance","recurrence","continuity","coverage"]
T=["dry6_excess","wet3_excess","calendar_excess"]
Q=["path_wet_fraction","distance","static_path_access","log_gate_routes","gate_observed_share","dynamic_wet_rate","expected_opportunity"]
ys=["local_nnd_ses","regional_distinct","red_ses","unique_ses","extreme_ses","red_unique_logratio","log_red","log_unique","log_extreme","radial","centroid_shift","squared_dispersion"]
effects=[];frames=[]
def scopes(g):
    late=g[~g.basin.isin(orig.basin)]
    return [("global",g),("early",g[g.basin.isin(orig.basin)]),("late",late),("late_disjoint",late[~late.block.isin(orig.block)])]+[("region:"+str(r),v) for r,v in g.groupby("region")]
for group,d in metrics.groupby("group"):
    h=z.merge(d,on="basin",validate="one_to_one")
    assert len(h)==361
    for setting,base,terms,pairs in [("static",B,T,[(t,"graph_far20") for t in T]),("route",B+Q,T+["gate_excess"],[(t,"gate_excess") for t in T])]:
        cols=list(dict.fromkeys(base+terms));gg=h.replace([np.inf,-np.inf],np.nan).dropna(subset=cols+ys)
        mu=gg[cols].mean();sd=gg[cols].std(ddof=0).replace(0,1)
        ym=gg[ys].mean();yd=gg[ys].std(ddof=0).replace(0,1)
        for lab,g in scopes(gg):
            frames.append(dict(group=group,setting=setting,scope=lab,n=len(g),blocks=g.block.nunique()))
            for mode,pp in [("additive",[]),("interaction",pairs)]:
                x=(g[cols]-mu)/sd
                for a,b in pp:x[a+"*"+b]=x[a]*x[b]
                focal=terms if not pp else [a+"*"+b for a,b in pp]
                x=x.loc[:,x.std()>1e-10]
                X=pd.concat([x,pd.get_dummies(g.region,drop_first=True,dtype=float)],axis=1)
                X=sm.add_constant(X,has_constant="add")
                if len(g)<X.shape[1]+8 or g.block.nunique()<5 or np.linalg.matrix_rank(X)!=X.shape[1]:continue
                Y=(g[ys]-ym)/yd
                Y["red_minus_unique_count"]=Y.log_red-Y.log_unique
                Y["red_minus_extreme_count"]=Y.log_red-Y.log_extreme
                Y["red_minus_unique_ses"]=Y.red_ses-Y.unique_ses
                # Use a shared physical scale for exact variance decomposition, not separate z scores.
                for k in ["radial","centroid_shift","squared_dispersion"]:Y[k]=g[k]/yd.squared_dispersion
                for k in Y:
                    if Y[k].std()<1e-10:continue
                    f=sm.OLS(Y[k],X).fit(cov_type="cluster",cov_kwds={"groups":g.block},use_t=True);ci=f.conf_int()
                    for t in focal:
                        if t in f.params:effects.append(dict(group=group,setting=setting+":"+mode,scope=lab,outcome=k,term=t,n=len(g),blocks=g.block.nunique(),beta=f.params[t],lo=ci.loc[t,0],hi=ci.loc[t,1],p=f.pvalues[t]))
df=pd.DataFrame(effects);df["holm_p"]=df.groupby(["group","setting","scope","outcome"])["p"].transform(lambda a:multipletests(a,method="holm")[1])
df.to_csv(o/"effects.csv",index=False);pd.DataFrame(frames).to_csv(o/"frames.csv",index=False)
print("RED_FRAMES "+json.dumps(safe(frames)),flush=True)
print("RED_EFFECTS "+json.dumps(safe(df.to_dict("records"))),flush=True)
