"""Nature Communications manuscript figures, from the unchanged frozen result tables."""
from pathlib import Path
import json, hashlib
import numpy as np
import pandas as pd
import statsmodels.api as sm
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import colors
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D
from mpl_toolkits.basemap import Basemap

root=Path("nc_results")
out=root/"figures"; source=root/"source_data"
out.mkdir(parents=True,exist_ok=True);source.mkdir(exist_ok=True)
s=pd.read_csv("frozen/synthesis/panel.csv").query("frame == 'static'").copy()
f=pd.read_csv("frozen/synthesis/fits.csv").query("frame == 'static' and scope == 'global'").copy()
e=pd.read_csv("frozen/synthesis/effects.csv").query("frame == 'static' and scope == 'global'").copy()
v=pd.read_csv("frozen/synthesis/transfer.csv").query("frame == 'static'").copy()
ce=pd.read_csv("frozen/paper/coverage_effects.csv").query("frame == 'static'").copy()
cv=pd.read_csv("frozen/paper/coverage_transfer.csv").query("frame == 'static'").copy()
assert len(s)==361 and s.basin.is_unique and s.block.nunique()==66 and s.region.nunique()==6
s=s.reset_index(drop=True)
early=pd.read_csv("frozen/spell/early_spell_panel.csv")
ref=s[s.basin.isin(early.basin)].copy()
assert len(ref)==256
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":9,"axes.titlesize":10,"axes.labelsize":9,"axes.spines.top":False,"axes.spines.right":False,"pdf.fonttype":42,"svg.fonttype":"none","figure.dpi":150,"legend.fontsize":8,"xtick.labelsize":8,"ytick.labelsize":8})
palette={"native_richness":"#253f68","richness":"#537795","all_fdis":"#008275","locomotion_fdis":"#217d45","feeding_fdis":"#ba6b26","local_nnd_ses":"#7862a2","rich_minus_loco":"#9b4c6e","red_minus_unique":"#9b4c6e"}
labels={"native_richness":"Native richness","richness":"Matched richness","all_fdis":"Overall FDis","locomotion_fdis":"Locomotion FDis","feeding_fdis":"Feeding FDis","local_nnd_ses":"NND SES","rich_minus_loco":"Richness − locomotion","red_minus_unique":"Feeding red. − distinct."}
ys=list(labels)[:-1]
stages=["M1_amount","M2_time","M3_isolation","M3i_interaction"]
stage_labels=["Amount","+ Temporal\norganization","+ Isolation","+ Interactions"]
realms=["Afrotropic","Australasia","Indo-Malay","Nearctic","Neotropic","Palearctic"]
realmcol=dict(zip(realms,["#5A7F47","#498FA4","#C86D37","#665C96","#007D70","#B6A64D"]))
def panel(ax,label,title):
    ax.set_title(f"{label}  {title}",loc="left",fontweight="bold",pad=9)
def save(fig,stem):
    for ext in ["pdf","png","svg"]:
        fig.savefig(out/(stem+"."+ext),bbox_inches="tight",pad_inches=.10,dpi=240)
    plt.close(fig)
def exactly(d,**fields):
    for k,val in fields.items():d=d[d[k]==val]
    assert len(d)==1,(fields,len(d))
    return d.iloc[0]
def write(d,stem):
    d.to_csv(source/(stem+".csv"),index=False)

# Figure 1: contrast equal seasonal amounts, without pretending these are measured sites.
fig=plt.figure(figsize=(8.2,7.4),layout="constrained")
gs=fig.add_gridspec(3,1,height_ratios=[1.2,2.2,1.05])
ax=fig.add_subplot(gs[0]);ax.set_xlim(-4.8,14.6);ax.set_ylim(-.4,3.2);ax.axis("off");panel(ax,"a","Same habitat amount, different temporal organization")
schemes={"Distributed":[1,0]*6,"Clustered":[1]*6+[0]*6,"Intermediate":[1,1,1,0,0,0]*2}
for i,(name,seq) in enumerate(schemes.items()):
    y=2.1-i*.91;ax.text(-.23,y+.3,name,ha="right",va="center",fontsize=9)
    for j,val in enumerate(seq):ax.add_patch(Rectangle((j,y),.86,.6,facecolor="#268bb4" if val else "#d7c9ad",edgecolor="none"))
    ax.text(12.14,y+.3,"6 wet / 12",va="center",fontsize=8,color="#555")
for j in range(12):ax.text(j+.43,2.88,str(j+1),ha="center",va="center",fontsize=7,color="#555")
ax.text(5.35,-.20,"Month",ha="center",fontsize=8)
ax.legend(handles=[Rectangle((0,0),1,1,color="#268bb4",label="Wet"),Rectangle((0,0),1,1,color="#d7c9ad",label="Dry")],loc="lower left",bbox_to_anchor=(0,-.05),ncol=2,frameon=False)
ax=fig.add_subplot(gs[1]);m=Basemap(projection="cyl",llcrnrlon=-180,urcrnrlon=180,llcrnrlat=-60,urcrnrlat=85,resolution="c",ax=ax)
m.fillcontinents(color="#ecece7",lake_color="white");m.drawcoastlines(color="#b2b5b2",linewidth=.4)
for reg in realms:
    z=s[s.region==reg];m.scatter(z.basin_lon,z.basin_lat,latlon=True,s=15,c=realmcol[reg],alpha=.85,edgecolor="white",linewidth=.25,label=reg,zorder=5)
panel(ax,"b","361 freshwater drainage basins")
ax=fig.add_subplot(gs[2]);counts=s.region.value_counts().reindex(realms)
bars=ax.bar(realms,counts,color=[realmcol[k] for k in realms],width=.69)
ax.bar_label(bars,padding=2,fontsize=8);ax.set_ylim(0,170);ax.set_ylabel("Basins");ax.tick_params(axis="x",rotation=15);panel(ax,"c","Biogeographic coverage")
save(fig,"Fig1_temporal_architecture")
write(pd.DataFrame([{"scheme":k,"month":i+1,"wet":v} for k,seq in schemes.items() for i,v in enumerate(seq)]),"Fig1a_schematic")
write(s[["basin","region","basin_lon","basin_lat","block"]],"Fig1bc_basins")

# Figure 2: separate in-sample fit and true spatial prediction errors.
fig=plt.figure(figsize=(8.3,7.2),layout="constrained");gs=fig.add_gridspec(2,2,height_ratios=[1,1.18])
ax=fig.add_subplot(gs[0,:]);outcomes=["native_richness","richness","all_fdis","locomotion_fdis","feeding_fdis","local_nnd_ses"]
ff=f[f.model.isin(stages)&f.outcome.isin(outcomes)]
for k in outcomes:
    z=ff[ff.outcome==k].set_index("model").reindex(stages);assert z.r2.notna().all()
    ax.plot(range(4),z.r2,marker="o",lw=1.8,ms=4,color=palette[k],label=labels[k])
ax.set_xticks(range(4),stage_labels);ax.set_ylim(0,.76);ax.set_ylabel("In-sample R²");ax.legend(loc="center left",bbox_to_anchor=(1.01,.5),frameon=False);panel(ax,"a","Complementary dimensions of habitat")
q=v[(v.split=="early_to_disjoint")&(v.reference=="M1_amount")&v.model.isin(stages[1:3])&v.outcome.isin(outcomes)].copy()
assert len(q)==2*len(outcomes) and (q.n==82).all() and (q.blocks==20).all()
ax=fig.add_subplot(gs[1,0])
for i,(mod,col) in enumerate(zip(stages[1:3],["#8c9faa","#007d70"])):
    z=q[q.model==mod].set_index("outcome").reindex(outcomes);y=np.arange(len(outcomes))+(-.12 if i==0 else .12)
    ax.errorbar(z.gain,y,xerr=np.vstack([z.gain-z.lo,z.hi-z.gain]),fmt="o",color=col,ms=4,capsize=2,label=["Time","Time + isolation"][i])
ax.axvline(0,color="#777",ls="--",lw=.8);ax.set_yticks(range(len(outcomes)),[labels[k] for k in outcomes]);ax.invert_yaxis();ax.set_xlabel("Absolute block-MSE gain (95% CI)");ax.legend(frameon=False,loc="lower center",bbox_to_anchor=(.5,-.29),ncol=2);panel(ax,"b","Geographically disjoint basins")
ax=fig.add_subplot(gs[1,1]);qc=cv[(cv.split=="disjoint")&(cv.outcome=="native_richness")&(cv.reference=="M1_amount")&(cv.model=="M3_isolation")].copy()
assert len(qc)==2 and (qc.blocks==20).all()
qc["mse_base"]=qc.gain/(qc.pct_gain/100);qc["lo_pct"]=100*qc.lo/qc.mse_base;qc["hi_pct"]=100*qc.hi/qc.mse_base
qc=qc.set_index("mode").loc[["with_coverage","without_coverage"]].reset_index()
for i,row in qc.iterrows():
    y=1-i;ax.errorbar(row.pct_gain,y,xerr=[[row.pct_gain-row.lo_pct],[row.hi_pct-row.pct_gain]],fmt="o",ms=7,color="#007d70",capsize=3)
    ax.annotate(f"{row.pct_gain:.1f}%",(row.pct_gain,y),xytext=(0,10),textcoords="offset points",ha="center",fontweight="bold")
ax.axvline(0,color="#777",ls="--",lw=.8);ax.set_yticks([1,0],["With trait coverage","Without trait coverage"]);ax.set_ylim(-.6,1.7);ax.set_xlabel("Richness MSE reduction (%)");panel(ax,"c","Richness prediction")
save(fig,"Fig2_amount_time_isolation")
write(ff,"Fig2a_in_sample");write(q,"Fig2b_transfer");write(qc,"Fig2c_coverage_sensitivity")

# Figure 3: full common-frame response spectrum for three focal temporal terms.
fig,axes=plt.subplots(1,3,figsize=(9.4,4.8),sharey=True,sharex=True,layout="constrained")
terms=["continuity","wet3_excess","dry6_excess"];tl=["Monthly continuity","Three-month wet excess","Six-month dry excess"]
q=e[(e.model=="M3_isolation")&e.term.isin(terms)&e.outcome.isin(ys)].copy()
assert len(q)==len(ys)*3
for i,(ax,t) in enumerate(zip(axes,terms)):
    z=q[q.term==t].set_index("outcome").loc[ys]
    for j,(k,r) in enumerate(z.iterrows()):
        col=palette[k];ax.errorbar(r.beta,j,xerr=[[r.beta-r.lo],[r.hi-r.beta]],fmt="o",color=col,mfc=col if r.holm_p<.05 else "white",mec=col,ms=5,capsize=2)
    ax.axvline(0,color="#999",lw=.8,ls="--");ax.set_yticks(range(len(ys)),[labels[k] for k in ys]);ax.set_xlabel("Standardized β");ax.set_xlim(-.52,.65);panel(ax,chr(97+i),tl[i])
axes[0].invert_yaxis();axes[-1].legend(handles=[Line2D([],[],marker="o",mfc="#333",mec="#333",color="none",label="Holm P < 0.05"),Line2D([],[],marker="o",mfc="white",mec="#333",color="none",label="Other estimate")],frameon=False,loc="upper center",bbox_to_anchor=(.5,-.22))
save(fig,"Fig3_response_spectrum");write(q,"Fig3_effects")

# Figures 4–5 reconstruct the *identical* standardized OLS design solely
# to display partial residuals and its model-implied interaction. All reported
# coefficients are checked against the frozen data, not selected or re-estimated as new models.
B=["log_area","abs_lat","bio1","bio4","bio15","log_river_density","stable_snap_coverage","dynamic_snap_coverage","low_precip","coverage","observed_fraction","within_pixel_variance","variable_draw_share","dry6_null","wet3_null","interannual_variance","mean_amount","mean_fraction"]
T=["recurrence","continuity","dry6_excess","wet3_excess","calendar_excess"]
S=["straight_far20","graph_far20"]
I=[("calendar_excess","graph_far20"),("dry6_excess","graph_far20"),("wet3_excess","graph_far20")]
def response(k):
    if k=="rich_minus_loco":return response("richness")-response("locomotion_fdis")
    if k=="red_minus_unique":return response("red_ses")-response("unique_ses")
    return (s[k]-ref[k].mean())/ref[k].std(ddof=0)
def design(pairs):
    cols=B+T+S;mean=ref[cols].mean();sd=ref[cols].std(ddof=0).replace(0,1)
    a=(ref[cols]-mean)/sd;b=(s[cols]-mean)/sd
    product_sd={}
    for x,y in pairs:
        k=x+"*"+y;ap=a[x]*a[y];bp=b[x]*b[y];z=ap.std(ddof=0) or 1;product_sd[k]=z;b[k]=(bp-ap.mean())/z
    b=b.loc[:,b.std()>1e-10]
    b=pd.concat([b,pd.get_dummies(s.region,drop_first=True,dtype=float)],axis=1)
    X=sm.add_constant(b,has_constant="add")
    assert np.linalg.matrix_rank(X)==X.shape[1]
    return X,mean,sd,product_sd
def reconstruct(k,pairs):
    X,m,sd,ps=design(pairs);y=response(k)
    fit=sm.OLS(y,X).fit(cov_type="cluster",cov_kwds={"groups":s.block},use_t=True)
    model="M3i_interaction" if pairs else "M3_isolation"
    z=e[(e.model==model)&(e.outcome==k)]
    for _,row in z.iterrows():
        if row.term in fit.params:
            assert abs(fit.params[row.term]-row.beta)<1e-8,(model,k,row.term)
            assert np.allclose(fit.conf_int().loc[row.term],[row.lo,row.hi],atol=1e-8,rtol=0),(model,k,row.term)
    return X,y,fit,m,sd,ps
def added_plot(ax,k,t,X,y,fit,tag,name):
    other=X.drop(columns=t);rx=sm.OLS(X[t],other).fit().resid;ry=sm.OLS(y,other).fit().resid
    col=palette[k];ax.scatter(rx,ry,s=12,alpha=.35,color=col,edgecolor="none")
    xx=np.linspace(rx.min(),rx.max(),100);lo,hi=fit.conf_int().loc[t];beta=fit.params[t]
    ax.plot(xx,xx*beta,color=col,lw=1.8);ax.fill_between(xx,np.minimum(xx*lo,xx*hi),np.maximum(xx*lo,xx*hi),color=col,alpha=.14)
    ax.axhline(0,color="#aaa",lw=.5);ax.axvline(0,color="#aaa",lw=.5)
    ax.set_xlabel(name+" (adjusted)");ax.set_ylabel(labels[k]+" (adjusted)")
    ax.text(.03,.97,f"β = {beta:+.3f}",transform=ax.transAxes,va="top",fontweight="bold",color=col)
    return pd.DataFrame({"panel":tag,"basin":s.basin,"x":rx,"y":ry,"beta":beta,"lo":lo,"hi":hi,"outcome":k,"term":t})
fig,axes=plt.subplots(2,2,figsize=(8.4,6.7),layout="constrained")
spec=[("locomotion_fdis","continuity","Continuity","Movement-related shape"),("all_fdis","wet3_excess","Wet-spell excess","Overall shape diversity"),("local_nnd_ses","wet3_excess","Wet-spell excess","Morphological packing"),("rich_minus_loco","dry6_excess","Dry-spell excess","Richness–locomotion contrast")]
data=[]
for i,(ax,(k,t,xname,name)) in enumerate(zip(axes.flat,spec)):
    X,y,fit,*_=reconstruct(k,[])
    data.append(added_plot(ax,k,t,X,y,fit,chr(97+i),xname));panel(ax,chr(97+i),name)
save(fig,"Fig4_temporal_associations");write(pd.concat(data,ignore_index=True),"Fig4_added_variable_data")

# Figure 5: visualize the negative interaction through its conditional slope
# over the observed isolation support, with cluster-robust model uncertainty.
from scipy.stats import t as student_t
k="red_minus_unique";term="calendar_excess*graph_far20"
X,y,fit,m,sd,ps=reconstruct(k,I)
fig,axes=plt.subplots(1,2,figsize=(8.5,3.8),layout="constrained")
ax=axes[0];vals=np.linspace(s.graph_far20.quantile(.05),s.graph_far20.quantile(.95),101)
g=(vals-m.graph_far20)/sd.graph_far20
w=g/ps[term];cov=fit.cov_params().loc[["calendar_excess",term],["calendar_excess",term]].to_numpy()
A=np.column_stack([np.ones(len(w)),w]);sl=A@fit.params[["calendar_excess",term]].to_numpy()
se=np.sqrt(np.einsum("ij,jk,ik->i",A,cov,A))
crit=student_t.ppf(.975,s.block.nunique()-1)
lo=sl-crit*se;hi=sl+crit*se
col=palette[k];ax.plot(100*vals,sl,color=col,lw=2);ax.fill_between(100*vals,lo,hi,color=col,alpha=.18)
ax.axhline(0,color="#888",lw=.7,ls="--")
ax.plot(100*s.graph_far20.to_numpy(),np.full(len(s),.02),"|",color="#aaa",alpha=.45,markersize=5,transform=ax.get_xaxis_transform(),clip_on=True)
ax.set_xlim(0,100);ax.set_xlabel("Dynamic water >20 km from high-occurrence water (%)")
ax.set_ylabel("Calendar-repeat slope on feeding contrast")
panel(ax,"a","Calendar repeat across network isolation")
ax=axes[1];q=added_plot(ax,k,term,X,y,fit,"b","Calendar repeat × graph isolation")
panel(ax,"b","Feeding morphology representation")
save(fig,"Fig5_network_isolation")
write(pd.DataFrame({"graph_far20":vals,"calendar_slope":sl,"lo":lo,"hi":hi}),"Fig5a_conditional_slopes")
write(s[["basin","graph_far20"]],"Fig5a_isolation_support");write(q,"Fig5b_interaction_partial_residuals")

files=sorted(out.glob("*"));assert len(files)==15 and all(p.stat().st_size>1000 for p in files)
summary={"basins":len(s),"blocks":s.block.nunique(),"realms":s.region.nunique(),"figures":5,"new_biological_models":0,"frozen_ols_reconstructions_for_visualization":5,
         "frozen_runs":[52948705297,52950437219],"files":[{"name":p.name,"sha256":hashlib.sha256(p.read_bytes()).hexdigest()} for p in files]}
(root/"figure_receipt.json").write_text(json.dumps(summary,indent=2)+"\n")
print("NC_FIGURES "+json.dumps(summary),flush=True)
