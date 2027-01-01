"""Nature Communications manuscript figures, from the unchanged frozen result tables."""
from pathlib import Path
import json, hashlib
import numpy as np
import pandas as pd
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

# Figure 4: only frozen focal model coefficients, plus independent coverage specification.
fig,axes=plt.subplots(2,2,figsize=(8.7,6.1),sharex=True,layout="constrained")
specs=[("Monthly continuity","continuity","M3_isolation",["locomotion_fdis"]),("Concentrated inundation","wet3_excess","M3_isolation",["all_fdis","local_nnd_ses"]),("Extended drying","dry6_excess","M3_isolation",["richness","locomotion_fdis","rich_minus_loco"]),("Calendar repeat × isolation","calendar_excess*graph_far20","M3i_interaction",["red_minus_unique"])]
ss=[]
for i,(ax,(name,t,model,keys)) in enumerate(zip(axes.flat,specs)):
    for j,k in enumerate(keys):
        frozen=exactly(e,model=model,term=t,outcome=k)
        for mode,dy,face in [("with_coverage",-.11,palette[k]),("without_coverage",.11,"white")]:
            if mode=="with_coverage":row=frozen
            else:row=exactly(ce,model=model,term=t,outcome=k,mode=mode)
            ss.append({"panel":chr(97+i),"mode":mode,**row.to_dict()})
            ax.errorbar(row.beta,j+dy,xerr=[[row.beta-row.lo],[row.hi-row.beta]],fmt="o",mfc=face,mec=palette[k],color=palette[k],ms=5,capsize=2)
    ax.axvline(0,color="#999",ls="--",lw=.8);ax.set_yticks(range(len(keys)),[labels[k] for k in keys]);ax.set_ylim(len(keys)-.45,-.55);ax.set_xlim(-.55,.65);panel(ax,chr(97+i),name)
    if i>=2:ax.set_xlabel("Standardized β (95% CI)")
axes[0,1].legend(handles=[Line2D([],[],marker="o",mfc="#555",mec="#555",color="none",label="With trait coverage"),Line2D([],[],marker="o",mfc="white",mec="#555",color="none",label="Without trait coverage")],loc="upper center",bbox_to_anchor=(.5,-.05),frameon=False,ncol=2)
save(fig,"Fig4_focal_associations");write(pd.DataFrame(ss),"Fig4_focal_associations")

# Figure 5: static-frame realm transfer, complete positive and negative comparisons.
fig,axes=plt.subplots(1,2,figsize=(8.8,4.5),layout="constrained",sharey=True)
q=v[v.split.str.startswith("leave_region:")&v.model.isin(stages[1:3])&(v.reference=="M1_amount")&v.outcome.isin(ys)].copy()
q["region"]=q.split.str.split(":").str[1];rs=[r for r in realms if r in q.region.unique()]
short={"Afrotropic":"Afrotropic","Australasia":"Australasia","Indo-Malay":"Indo-Malay","Nearctic":"Nearctic","Neotropic":"Neotropic","Palearctic":"Palearctic"}
for i,(ax,mod) in enumerate(zip(axes,stages[1:3])):
    z=q[q.model==mod].pivot(index="outcome",columns="region",values="pct_gain").reindex(index=ys,columns=rs)
    lo=q[q.model==mod].pivot(index="outcome",columns="region",values="lo").reindex(index=ys,columns=rs)
    hi=q[q.model==mod].pivot(index="outcome",columns="region",values="hi").reindex(index=ys,columns=rs)
    im=ax.imshow(z,cmap="BrBG",norm=colors.TwoSlopeNorm(vmin=-25,vcenter=0,vmax=25),aspect="auto")
    for j in range(len(ys)):
        for k in range(len(rs)):
            val=z.iloc[j,k]
            if np.isfinite(val):ax.text(k,j,f"{val:.1f}"+("*" if lo.iloc[j,k]>0 or hi.iloc[j,k]<0 else ""),ha="center",va="center",fontsize=7,color="white" if abs(val)>18 else "#222")
    ax.set_xticks(range(len(rs)),[short[k] for k in rs],rotation=45,ha="right");ax.set_yticks(range(len(ys)),[labels[k] for k in ys]);panel(ax,chr(97+i),["Time vs amount","Time + isolation vs amount"][i])
fig.colorbar(im,ax=axes,shrink=.68,extend="both",label="MSE improvement (%)")
save(fig,"Fig5_realm_transfer");write(q,"Fig5_realm_transfer")

files=sorted(out.glob("*"));assert len(files)==15 and all(p.stat().st_size>1000 for p in files)
summary={"basins":len(s),"blocks":s.block.nunique(),"realms":s.region.nunique(),"figures":5,"refitted_models":0,
         "frozen_runs":[52948705297,52950437219],"files":[{"name":p.name,"sha256":hashlib.sha256(p.read_bytes()).hexdigest()} for p in files]}
(root/"figure_receipt.json").write_text(json.dumps(summary,indent=2)+"\n")
print("NC_FIGURES "+json.dumps(summary),flush=True)
