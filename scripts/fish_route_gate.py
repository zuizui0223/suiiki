"""Threshold-free synchronization of observed route opportunity with temporary habitat.
Use exact within-year permutation means preserving route/refuge states and observed months.
Also separate the 318 route cohort selection from the fixed 541-basin associations.
"""
from pathlib import Path
import json
import numpy as np,pandas as pd,statsmodels.api as sm
from fish_habitat_amount import C,Y,safe
from fish_mosaic_eval import evaluate
o=Path("gate_results");o.mkdir(exist_ok=True)
months=[f"{y}_{m:02}" for y in (2022,2023,2024) for m in range(1,13)]
s=pd.read_csv("route_input/route_months.csv")
k=pd.read_csv("route_input/route_metrics.csv")
assert not s.duplicated(["path","month"]).any() and k.path.is_unique
def gate(g):
    x=g.set_index("month").reindex(months)
    f=x.fraction.where(x.cover>=.5).to_numpy();d=x.dynamic_wet.to_numpy();r=x.stable_wet.to_numpy()
    good=np.isfinite(f)&np.isfinite(d)&np.isfinite(r)
    if good.sum()<12:return {}
    event=good&(d==1);co=event&(r==1)
    if event.sum()<3:return {}
    # G = continuous route wetness times observed stable-refuge wet state.
    # Shuffle G as a paired quantity within each year, preserving its exact observed distribution
    # and stable-refuge/route dependence; do not shuffle the dynamic endpoint.
    G=f*r;obs=float(G[event].mean());expect=0.
    route_expect=0.;endpoint_expect=0.;co_expect=0.
    for y in range(3):
        yr=np.arange(36)//12==y;ok=good&yr;ev=event&yr;cw=co&yr
        if not ok.any():continue
        expect+=ev.sum()*float(G[ok].mean())
        route_expect+=ev.sum()*float(f[ok].mean())
        endpoint_expect+=ev.sum()*float(r[ok].mean())
        # Additional synchronization of route wetness with both endpoints, only where co-wet.
        co_expect+=cw.sum()*float(f[ok].mean())
    expect/=event.sum();route_expect/=event.sum();endpoint_expect/=event.sum()
    return dict(opportunity=obs,expected_opportunity=expect,gate_excess=obs-expect,
                route_align=float(f[event].mean()-route_expect),
                refuge_align=float(r[event].mean()-endpoint_expect),
                cowet_route_align=float(f[co].mean()-co_expect/co.sum()) if co.sum()>=3 else np.nan,
                event_n=int(event.sum()),cowet_n=int(co.sum()),gate_observed_share=float(good.mean()),
                dynamic_wet_rate=float(event.sum()/good.sum()))
def test():
    v=np.tile(np.r_[np.zeros(6),np.ones(6)],3)
    x=pd.DataFrame({"month":months,"fraction":v,"cover":1.,"dynamic_wet":v,"stable_wet":np.ones(36)})
    a=gate(x);assert abs(a["gate_excess"]-.5)<1e-12 and abs(a["cowet_route_align"]-.5)<1e-12
    x["fraction"]=.6;a=gate(x);assert abs(a["gate_excess"])<1e-12
test()
rec=[]
for pid,g in s.groupby("path"):
    d=gate(g)
    if d:rec.append({"path":pid,**d})
a=pd.DataFrame(rec).merge(k[["path","basin","cohort"]],on="path",validate="one_to_one")
a.to_csv(o/"path_gate.csv",index=False)
metrics=[v for v in a.columns if v not in ["path","basin","cohort"]]
h=a.groupby(["cohort","basin"],as_index=False)[metrics].mean()
h=h.merge(a.groupby(["cohort","basin"]).size().rename("gate_routes").reset_index(),on=["cohort","basin"],validate="one_to_one")
h.to_csv(o/"basin_gate.csv",index=False)
def panel(c):
    z=pd.read_csv("joint_input/"+c+"_joint.csv")
    assert z.basin.is_unique
    z=z.merge(h[h.cohort.eq(c)].drop(columns="cohort"),on="basin",how="left",validate="one_to_one")
    z["route_selected"]=z.path_wet_fraction.notna().astype(float)
    z["log_gate_routes"]=np.log1p(z.gate_routes)
    return z
z,e=panel("full"),panel("early");assert len(z)==541 and len(e)==365 and z.route_selected.sum()==318 and e.route_selected.sum()==220
early_original=pd.read_csv("spell_input/early_spell_panel.csv")
z.to_csv(o/"full_gate.csv",index=False);e.to_csv(o/"early_gate.csv",index=False)
B=[c for c in C if c!="bio12"]+["low_precip","mean_amount","mean_fraction","observed_fraction","within_pixel_variance","variable_draw_share","straight_far20","graph_far20","dry6_null","wet3_null","interannual_variance","recurrence","continuity"]
T=["dry6_excess","wet3_excess","calendar_excess"]
records=[]
def fit(z0,scope,base,terms,pairs,scale,group,model):
    cols=list(dict.fromkeys(base+terms));g=z0.replace([np.inf,-np.inf],np.nan).dropna(subset=cols+[Y]).copy()
    if group=="block_region":g=g[g.groupby(group)[group].transform("size")>=3]
    mu,sd=scale;x=(g[cols]-mu[cols])/sd[cols];x=x.loc[:,x.std()>1e-10]
    I=[]
    for a,b in pairs:
        if a in x and b in x:
            t=a+"*"+b;x[t]=x[a]*x[b];I.append(t)
    x=pd.concat([x,pd.get_dummies(g[group],drop_first=True,dtype=float)],axis=1);x=sm.add_constant(x,has_constant="add")
    if len(g)<x.shape[1]+8 or g.block.nunique()<5 or np.linalg.matrix_rank(x)!=x.shape[1]:return
    f=sm.OLS((g[Y]-mu[Y])/sd[Y],x).fit(cov_type="cluster",cov_kwds={"groups":g.block},use_t=True);ci=f.conf_int()
    for t in terms+I:
        if t in f.params:records.append(dict(scope=scope,model=model,group=group,n=len(g),blocks=g.block.nunique(),term=t,beta=f.params[t],lo=ci.loc[t,0],hi=ci.loc[t,1],p=f.pvalues[t],r2=f.rsquared))
# Selection contrast: compare identical covariates everywhere, not an added route proxy on one subset.
cols=B+T+["route_selected",Y];scale=(z[cols].mean(),z[cols].std(ddof=0).replace(0,1))
for label,g in [("all541",z),("selected318",z[z.route_selected.eq(1)]),("remaining223",z[z.route_selected.eq(0)])]:
    for group in ("region","block_region"):
        fit(g,label,B,T,[],scale,group,"selection_comparison")
fit(z,"all541",B,T+["route_selected"],[(t,"route_selected") for t in T[:2]],scale,"region","selection_interaction")
fit(z,"all541",B,T,[(t,"graph_far20") for t in T[:2]]+[(t,"low_precip") for t in T[:2]],scale,"region","static_climate_moderation")
# Threshold-free gate models, with annual route availability, spatial isolation, and path coverage held fixed.
Q=["path_wet_fraction","distance","static_path_access","log_gate_routes","gate_observed_share","dynamic_wet_rate","expected_opportunity"]
base=B+Q
for name,D in [("gate",["gate_excess"]),("components",["route_align","refuge_align"]),("cowet",["cowet_route_align"])]:
    cols=base+T+D+[Y]
    zz=z.replace([np.inf,-np.inf],np.nan).dropna(subset=cols);ee=e.replace([np.inf,-np.inf],np.nan).dropna(subset=cols)
    late=zz[~zz.basin.isin(early_original.basin)];dis=late[~late.block.isin(early_original.block)]
    frame={"metric":name,"full":len(zz),"early":len(ee),"late":len(late),"disjoint":len(dis),"regions":zz.region.value_counts().to_dict(),"quantiles":zz[D].quantile([0,.25,.5,.75,1]).to_dict()}
    print("GATE_FRAME "+json.dumps(safe(frame)),flush=True)
    scale=(zz[cols].mean(),zz[cols].std(ddof=0).replace(0,1))
    P=[(t,d) for t in T[:2] for d in D]
    for scope,g in [("global",zz),("early",ee),("late",late),("late_disjoint",dis)]+[("region:"+r,g) for r,g in zz.groupby("region")]:
        for group in (["region","block_region"] if scope=="global" else ["region"]):
            fit(g,scope,base,T+D,[],scale,group,name+"_additive")
            fit(g,scope,base,T+D,P,scale,group,name+"_interaction")
    if name=="gate":
        out=o/"transfer"
        # Paired common support. Wet/dry order effects and route timing are distinct candidate additions.
        specs={"baseline":[],"time":T,"gate":D,"joint":T+D,"interaction":T+D+[a+"*"+b for a,b in P]}
        evaluate(zz,ee,base,T+D,P,specs,[("time","baseline"),("gate","baseline"),("joint","time"),("joint","gate"),("interaction","joint")],out,"Threshold-free conditional route/refuge opportunity during temporary habitat wet months minus exact within-path annual conditional null; adjustment for opportunity expectation, annual basin water ordering, path average water, coverage and static isolation.")
pd.DataFrame(records).to_csv(o/"effects.csv",index=False)
(o/"effects.json").write_text(json.dumps(safe(records),indent=2,allow_nan=False))
print("GATE_EFFECTS "+json.dumps(safe(records)),flush=True)
