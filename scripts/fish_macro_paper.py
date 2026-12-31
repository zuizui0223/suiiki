"""Manuscript figures and focused coverage sensitivity; fixed synthesis data."""
from pathlib import Path
import json
import numpy as np,pandas as pd,statsmodels.api as sm
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import colors
from mpl_toolkits.basemap import Basemap
from sklearn.linear_model import Ridge
from sklearn.model_selection import GroupKFold
from statsmodels.stats.multitest import multipletests
from fish_habitat_amount import C,safe
O=Path("paper_results");O.mkdir(exist_ok=True)
P=O/"figures";P.mkdir(exist_ok=True)
d=pd.read_csv("synthesis_input/panel.csv")
f=pd.read_csv("synthesis_input/fits.csv")
ef=pd.read_csv("synthesis_input/effects.csv")
v=pd.read_csv("synthesis_input/transfer.csv")
early=pd.read_csv("spell_input/early_spell_panel.csv")
s=d[d.frame.eq("static")].copy().reset_index(drop=True)
r=d[d.frame.eq("route")].copy().reset_index(drop=True)
assert len(s)==361 and len(r)==206 and set(r.basin)<=set(s.basin)
assert s.basin.is_unique and r.basin.is_unique
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":10,"axes.titlesize":11,"axes.labelsize":10,"axes.spines.top":False,"axes.spines.right":False,"pdf.fonttype":42,"svg.fonttype":"none","figure.dpi":140})
pal={"native_richness":"#253d66","richness":"#5877a3","all_fdis":"#008778","locomotion_fdis":"#3c9954","feeding_fdis":"#c37832","local_nnd_ses":"#7363a4","rich_minus_loco":"#885d4e","red_minus_unique":"#9b4b70"}
labels={"native_richness":"Native richness","richness":"Matched richness","all_fdis":"All-shape FDis","locomotion_fdis":"Locomotion FDis","feeding_fdis":"Feeding FDis","local_nnd_ses":"NND SES","rich_minus_loco":"Richness − locomotion","red_minus_unique":"Feeding red. − distinct."}
terms={"mean_amount":"Long-term water amount","mean_fraction":"Recent mean water fraction","recurrence":"Annual recurrence (lag 12)","continuity":"Monthly continuity (lag 1)","dry6_excess":"Excess six-month dry spell","wet3_excess":"Excess three-month wet spell","calendar_excess":"Excess calendar repeat","straight_far20":"Straight-line isolation","graph_far20":"River-network isolation","gate_excess":"Route synchronization excess","calendar_excess*graph_far20":"Calendar × graph isolation"}
models={"M1_amount":"Amount","M2_time":"+ Time","M3_isolation":"+ Isolation","M3i_interaction":"+ Interactions","M4a_route_availability":"+ Route availability","M4b_route_timing":"+ Route timing","M5_interaction":"+ Interactions"}
def save(fig,n):
    fig.savefig(P/(n+".pdf"),bbox_inches="tight",pad_inches=.12)
    fig.savefig(P/(n+".png"),dpi=220,bbox_inches="tight",pad_inches=.12)
    fig.savefig(P/(n+".svg"),bbox_inches="tight",pad_inches=.12)
    plt.close(fig)
def title(ax,k,t):ax.set_title(k+"  "+t,loc="left",fontweight="bold",pad=10)
# Fig 1: true basin centroid coverage, not area or all geographic regions.
fig,axs=plt.subplots(2,1,figsize=(10.5,8.4),layout="constrained",gridspec_kw={"height_ratios":[2.8,1]})
ax=axs[0];m=Basemap(projection="cyl",llcrnrlon=-180,urcrnrlon=180,llcrnrlat=-60,urcrnrlat=85,resolution="c",ax=ax)
m.fillcontinents(color="#eeeeea",lake_color="#fafafa");m.drawcoastlines(color="#b4b7b3",linewidth=.45);m.drawparallels(np.arange(-60,90,30),color="#dddddd",linewidth=.4);m.drawmeridians(np.arange(-180,180,60),color="#dddddd",linewidth=.4)
only=s[~s.basin.isin(r.basin)]
m.scatter(only.basin_lon,only.basin_lat,latlon=True,s=13,alpha=.68,c="#7894ba",edgecolor="none",label="Static only (155)",zorder=5)
m.scatter(r.basin_lon,r.basin_lat,latlon=True,s=17,alpha=.78,c="#008778",edgecolor="none",label="Route subset (206)",zorder=6)
dis=s[~s.basin.isin(early.basin)&~s.block.isin(early.block)]
m.scatter(dis.basin_lon,dis.basin_lat,latlon=True,s=42,facecolors="none",edgecolors="#bc6d29",linewidths=.8,label="Geographically disjoint (82)",zorder=7)
ax.legend(loc="lower center",bbox_to_anchor=(.5,-.13),ncol=3,frameon=False,fontsize=9);title(ax,"a","Freshwater basin centroids")
ax=axs[1];ct=s.region.value_counts();rt=r.region.value_counts().reindex(ct.index).fillna(0);x=np.arange(len(ct))
ax.bar(x,ct,color="#7894ba",label="Static panel");ax.bar(x,rt,color="#008778",label="Route subset");ax.set_xticks(x,ct.index,rotation=18,ha="right");ax.set_ylabel("Basins");ax.legend(frameon=False,ncol=2);title(ax,"b","Sampling support by biogeographic realm")
save(fig,"Fig1_sampling")
# Fig 2: nested fit and genuinely paired held-out gain vs amount. Positive = lower MSE.
outcomes=["native_richness","richness","all_fdis","locomotion_fdis","feeding_fdis","local_nnd_ses"]
fig,axs=plt.subplots(2,2,figsize=(12.4,8),layout="constrained")
for j,frame in enumerate(["static","route"]):
    a=axs[0,j];q=f[f.frame.eq(frame)&f.scope.eq("global")];ms=q.model.drop_duplicates().tolist()
    for k in outcomes:
        t=q[q.outcome.eq(k)].set_index("model").reindex(ms);a.plot(range(len(ms)),t.r2,marker="o",ms=4,lw=1.6,color=pal[k],label=labels[k])
    a.set_xticks(range(len(ms)),[models[k] for k in ms],rotation=22,ha="right");a.set_ylim(0,.8);a.set_ylabel("In-sample R²");title(a,chr(97+j),frame.capitalize()+" panel")
    a=axs[1,j];q=v[v.frame.eq(frame)&v.split.eq("early_to_disjoint")&v.reference.eq("M1_amount")];ms=[z for z in ms if z!="M1_amount"];yp=np.arange(len(outcomes));off=np.linspace(-.30,.30,len(ms));cm=plt.get_cmap("viridis")
    for i,k in enumerate(ms):
        t=q[q.model.eq(k)].set_index("outcome").reindex(outcomes)
        yy=yp+off[i];a.errorbar(t.gain,yy,xerr=np.vstack([t.gain-t.lo,t.hi-t.gain]),fmt="o",color=cm(.15+.7*i/max(1,len(ms)-1)),capsize=2,ms=3.6,label=models[k])
    a.axvline(0,color="#888",lw=.8,ls="--");a.set_yticks(yp,[labels[k] for k in outcomes]);a.invert_yaxis();a.set_xlabel("Block MSE gain vs amount (95% CI)");a.legend(fontsize=8,frameon=False,ncol=2,loc="upper center",bbox_to_anchor=(.5,-.24));title(a,chr(99+j),"Disjoint transfer: "+("82 basins" if j==0 else "48 basins"))
axs[0,0].legend(frameon=False,fontsize=8,ncol=2);save(fig,"Fig2_nested_models")
# Fig 3: full effect spectrum, all endpoints shown rather than selecting significant cells.
fig,axs=plt.subplots(1,2,figsize=(13.8,6),layout="constrained")
for j,(frame,model) in enumerate([("static","M3_isolation"),("route","M4b_route_timing")]):
    q=ef[ef.frame.eq(frame)&ef.scope.eq("global")&ef.model.eq(model)]
    ts=list(terms)[:9]+(["gate_excess"] if j else [])
    ys=outcomes+["rich_minus_loco","red_minus_unique"]
    z=q.pivot(index="term",columns="outcome",values="beta").reindex(index=ts,columns=ys)
    p=q.pivot(index="term",columns="outcome",values="holm_p").reindex(index=ts,columns=ys)
    ax=axs[j];im=ax.imshow(z,cmap="RdBu_r",norm=colors.TwoSlopeNorm(vmin=-.55,vcenter=0,vmax=.55),aspect="auto")
    for i in range(len(ts)):
        for k in range(len(ys)):
            val=z.iloc[i,k];pv=p.iloc[i,k]
            if np.isfinite(val):ax.text(k,i,f"{val:.2f}"+("*" if pv<.05 else ""),ha="center",va="center",fontsize=7,color="white" if abs(val)>.35 else "#222")
    ax.set_xticks(range(len(ys)),[labels[k] for k in ys],rotation=51,ha="right")
    ax.set_yticks(range(len(ts)),[terms[k] for k in ts]);title(ax,chr(97+j),frame.capitalize()+" conditional effects")
fig.colorbar(im,ax=axs,shrink=.65,label="Standardized coefficient (* Holm p < .05)");save(fig,"Fig3_effect_spectrum")
# Model definitions frozen in earlier run.
B=[x for x in C if x!="bio12"]+["low_precip","coverage","observed_fraction","within_pixel_variance","variable_draw_share","dry6_null","wet3_null","interannual_variance","mean_amount","mean_fraction"]
T=["recurrence","continuity","dry6_excess","wet3_excess","calendar_excess"];S=["straight_far20","graph_far20"]
Q=["path_wet_fraction","distance","static_path_access","log_gate_routes","gate_observed_share","dynamic_wet_rate","expected_opportunity"];G=["gate_excess"]
I=[("calendar_excess","graph_far20"),("dry6_excess","graph_far20"),("wet3_excess","graph_far20")]
def std(tr,te,col,inter=(),realm=True):
    mu=tr[col].mean();sd=tr[col].std(ddof=0).replace(0,1)
    a=(tr[col]-mu)/sd;b=(te[col]-mu)/sd
    for x,y in inter:
        k=x+"*"+y;a[k]=a[x]*a[y];b[k]=b[x]*b[y];m=a[k].mean();z=a[k].std(ddof=0) or 1;a[k]=(a[k]-m)/z;b[k]=(b[k]-m)/z
    if realm:
        for reg in sorted(tr.region.unique()):
            a["realm:"+reg]=tr.region.eq(reg).astype(float);b["realm:"+reg]=te.region.eq(reg).astype(float)
    return a,b
def response(tr,te,k):
    if k=="rich_minus_loco":return response(tr,te,"richness")-response(tr,te,"locomotion_fdis")
    if k=="red_minus_unique":return response(tr,te,"red_ses")-response(tr,te,"unique_ses")
    return (te[k]-tr[k].mean())/tr[k].std(ddof=0)
def ols_frame(d,ref,cols,pairs,k):
    X=std(ref,d,cols,pairs,False)[1];X=X.loc[:,X.std()>1e-10];X=pd.concat([X,pd.get_dummies(d.region,drop_first=True,dtype=float)],axis=1);X=sm.add_constant(X,has_constant="add")
    assert np.linalg.matrix_rank(X)==X.shape[1]
    y=response(ref,d,k);fit=sm.OLS(y,X).fit(cov_type="cluster",cov_kwds={"groups":d.block},use_t=True)
    return X,y,fit
# Fig4: added-variable plots (both axes residualized against identical other terms). Slope line/CI from full fit.
fig,axs=plt.subplots(2,2,figsize=(10.9,8.2),layout="constrained");ref=s[s.basin.isin(early.basin)]
for i,(k,t,pairs) in enumerate([("locomotion_fdis","continuity",[]),("local_nnd_ses","wet3_excess",[]),("rich_minus_loco","dry6_excess",[]),("red_minus_unique","calendar_excess*graph_far20",I)]):
    ax=axs.flat[i];X,y,fit=ols_frame(s,ref,B+T+S,pairs,k);other=X.drop(columns=t)
    rx=sm.OLS(X[t],other).fit().resid;ry=sm.OLS(y,other).fit().resid
    ax.scatter(rx,ry,s=12,color=pal[k],alpha=.35,edgecolor="none")
    xx=np.linspace(rx.min(),rx.max(),100);lo,hi=fit.conf_int().loc[t];ax.plot(xx,xx*fit.params[t],color=pal[k],lw=2)
    ax.fill_between(xx,np.minimum(xx*lo,xx*hi),np.maximum(xx*lo,xx*hi),color=pal[k],alpha=.15)
    ax.axhline(0,color="#aaa",lw=.5);ax.axvline(0,color="#aaa",lw=.5)
    ax.set_xlabel(terms[t]+" (residualized)");ax.set_ylabel(labels[k]+" (partial residual)")
    title(ax,chr(97+i),f"β = {fit.params[t]:.2f} [{lo:.2f}, {hi:.2f}]")
    # The plotted coefficient must reproduce the frozen output (same frame, same standardization).
    z=ef[(ef.frame=="static")&(ef.scope=="global")&(ef.model==("M3i_interaction" if pairs else "M3_isolation"))&(ef.outcome==k)&(ef.term==t)]
    assert len(z)==1 and abs(z.beta.iloc[0]-fit.params[t])<1e-8
save(fig,"Fig4_temporal_contrasts")
# Fig 5: all region comparisons, including negative estimates. Nominal CIs not corrected.
fig,axs=plt.subplots(1,3,figsize=(15,6.7),layout="constrained")
for j,(frame,model,base) in enumerate([("static","M2_time","M1_amount"),("static","M3_isolation","M1_amount"),("route","M4b_route_timing","M4a_route_availability")]):
    ax=axs[j];q=v[v.frame.eq(frame)&v.split.str.startswith("leave_region:")&v.model.eq(model)&v.reference.eq(base)].copy();q["region"]=q.split.str.split(":").str[1]
    ys=outcomes;rs=sorted(q.region.unique());z=q.pivot(index="outcome",columns="region",values="pct_gain").reindex(index=ys,columns=rs);lo=q.pivot(index="outcome",columns="region",values="lo").reindex(index=ys,columns=rs);hi=q.pivot(index="outcome",columns="region",values="hi").reindex(index=ys,columns=rs)
    im=ax.imshow(z,cmap="BrBG",norm=colors.TwoSlopeNorm(vmin=-25,vcenter=0,vmax=25),aspect="auto")
    for i in range(len(ys)):
        for k in range(len(rs)):
            val=z.iloc[i,k]
            if np.isfinite(val):ax.text(k,i,f"{val:.1f}"+("*" if lo.iloc[i,k]>0 or hi.iloc[i,k]<0 else ""),ha="center",va="center",fontsize=8,color="white" if abs(val)>18 else "#222")
    ax.set_xticks(range(len(rs)),rs,rotation=45,ha="right");ax.set_yticks(range(len(ys)),[labels[k] for k in ys]);title(ax,chr(97+j),models[model]+" vs "+models[base])
fig.colorbar(im,ax=axs,shrink=.7,extend="both",label="MSE improvement (%)");save(fig,"Fig5_realm_transfer")
# Sensitivity: remove trait coverage (derived from both species counts), fixed observations and model stages.
records=[];trans=[]
for frame,d0 in [("static",s),("route",r)]:
    ref=d0[d0.basin.isin(early.basin)];dis=d0[~d0.basin.isin(early.basin)&~d0.block.isin(early.block)]
    ks=["native_richness","richness","all_fdis","locomotion_fdis","feeding_fdis","local_nnd_ses","rich_minus_loco","red_minus_unique"]
    # Secondary independently recorded richness if supplied by the source panel.
    if "log_native_species" in d0 and np.isfinite(d0.log_native_species).all():ks+=["log_native_species"]
    spec={"M1_amount":(B,[]),"M2_time":(B+T,[]),"M3_isolation":(B+T+S,[]),"M3i_interaction":(B+T+S,I)} if frame=="static" else {"M1_amount":(B,[]),"M2_time":(B+T,[]),"M3_isolation":(B+T+S,[]),"M4a_route_availability":(B+T+S+Q,[]),"M4b_route_timing":(B+T+S+Q+G,[])}
    for mode in ["with_coverage","without_coverage"]:
        dd={m:([x for x in cols if mode=="with_coverage" or x!="coverage"],pairs) for m,(cols,pairs) in spec.items()}
        for name,(cols,pairs) in dd.items():
            for k in ks:
                _,_,ff=ols_frame(d0,ref,cols,pairs,k);ci=ff.conf_int()
                for t in list(terms):
                    if t in ff.params:records.append(dict(frame=frame,mode=mode,model=name,outcome=k,term=t,beta=ff.params[t],lo=ci.loc[t,0],hi=ci.loc[t,1],p=ff.pvalues[t]))
        for lab,parts in [("disjoint",[(ref,dis)]),("block_cv",[(d0.iloc[a],d0.iloc[b]) for a,b in GroupKFold(n_splits=5).split(d0,groups=d0.block)])]:
            es=[]
            for tr,te in parts:
                assert not set(tr.block)&set(te.block)
                for name,(cols,pairs) in dd.items():
                    a,b=std(tr,te,cols,pairs)
                    y=pd.DataFrame({k:response(tr,tr,k) for k in ks});z=pd.DataFrame({k:response(tr,te,k) for k in ks})
                    pr=Ridge(alpha=10).fit(a,y).predict(b);err=(z-pr)**2;err["block"]=te.block;err["model"]=name;err["basin"]=te.basin;es.append(err)
            err=pd.concat(es);assert not err.duplicated(["model","basin"]).any();by=err.groupby(["model","block"])[ks].mean()
            names=list(dd)
            for j,m in enumerate(names[1:],1):
                for base in dict.fromkeys([names[0],names[j-1]]):
                    for k in ks:
                        a=by.loc[base,k];b=by.loc[m,k];delta=(a-b).to_numpy();ci=np.quantile(np.random.default_rng(404).choice(delta,(1999,len(delta)),replace=True).mean(1),[.025,.975])
                        trans.append(dict(frame=frame,mode=mode,split=lab,model=m,reference=base,outcome=k,blocks=len(delta),gain=delta.mean(),pct_gain=100*delta.mean()/a.mean(),lo=ci[0],hi=ci[1]))
E=pd.DataFrame(records);E["holm_p"]=E.groupby(["frame","mode","model","outcome"]).p.transform(lambda p:multipletests(p,method="holm")[1]);V=pd.DataFrame(trans)
E.to_csv(O/"coverage_effects.csv",index=False);V.to_csv(O/"coverage_transfer.csv",index=False)
# A direct check of all expected rendered files.
F=sorted(P.glob("*"));assert len(F)==15 and all(a.stat().st_size>1000 for a in F)
print("PAPER_FILES "+json.dumps([dict(name=a.name,bytes=a.stat().st_size) for a in F]),flush=True)
print("PAPER_EFFECTS "+json.dumps(safe(E[E.model.isin(["M3_isolation","M3i_interaction","M4b_route_timing"])&E.term.isin(["continuity","wet3_excess","dry6_excess","calendar_excess*graph_far20","gate_excess"])].to_dict("records"))),flush=True)
print("PAPER_TRANSFER "+json.dumps(safe(V[V.split.eq("disjoint")&V.model.isin(["M2_time","M3_isolation","M4b_route_timing"])].to_dict("records"))),flush=True)
