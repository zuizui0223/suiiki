"""Reproduce v1.0 main figures from the accompanying derived CSVs."""
from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Circle
from matplotlib.lines import Line2D
from PIL import Image
from matplotlib.ticker import PercentFormatter
ROOT=Path(__file__).resolve().parent; D=ROOT/'source_data'; OUT=ROOT/'figures'; OUT.mkdir(exist_ok=True)
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.7,'pdf.fonttype':42,'savefig.dpi':400,'axes.labelsize':9,'xtick.labelsize':8,'ytick.labelsize':8,'legend.fontsize':8})
DRY='#AB5728'; FEED='#176D83'; GREY='#555D65'; OLD='#777777'; EARLY='#65789D'; RECENT='#152B43'; WET='#2684A4'; SAND='#D4C6AA'
def csv(n): return pd.read_csv(D/n)
def lab(ax,letter,title):
 ax.set_title(f'{letter}  {title}',loc='left',fontweight='bold',fontsize=10,pad=9)
def save(fig,n):
 fig.savefig(OUT/f'Fig{n}.png',dpi=400,bbox_inches='tight',pad_inches=.12,facecolor='white')
 fig.savefig(OUT/f'Fig{n}.pdf',bbox_inches='tight',pad_inches=.12,facecolor='white'); plt.close(fig)
def zero(ax): ax.axvline(0,color='#929292',ls='--',lw=.8,zorder=0)
def err(ax,r,y,color,marker='o',fill=True):
 ax.errorbar(r.beta,y,xerr=[[r.beta-r.lo],[r.hi-r.beta]],fmt=marker,color=color,mfc=color if fill else 'white',mec=color,ms=5,capsize=2.5,lw=1.25,zorder=3)
def added(ax,d,color,xlabel,ylabel):
 x=np.linspace(d.x.min(),d.x.max(),200); r=d.iloc[0]
 ax.scatter(d.x,d.y,s=10,c=color,alpha=.32,linewidths=0,rasterized=True)
 ax.fill_between(x,np.minimum(x*r.lo,x*r.hi),np.maximum(x*r.lo,x*r.hi),color=color,alpha=.16)
 ax.plot(x,x*r.beta,color=color,lw=1.8)
 ax.axhline(0,color='#aaa',lw=.55); ax.axvline(0,color='#aaa',lw=.55)
 ax.set(xlabel=xlabel,ylabel=ylabel)
 ax.text(.04,.95,f'β = {r.beta:+.3f}',transform=ax.transAxes,va='top',color=color,fontweight='bold',bbox=dict(fc='white',ec='none',alpha=.9,pad=2))
# Fig 1: two conceptual dimensions, original verified basin map retained.
f=plt.figure(figsize=(7.15,6.0)); g=f.add_gridspec(3,1,height_ratios=[1.0,1.34,2.2],hspace=.44,left=.06,right=.98,top=.94,bottom=.055)
a=f.add_subplot(g[0]); lab(a,'a','Interruption length at equal annual water availability')
a.set(xlim=(0,16),ylim=(-.12,2.3)); a.axis('off')
for y,seq,label in [(1.45,[1,0]*6,'Distributed'),(.55,[1]*6+[0]*6,'Long dry spell')]:
 a.text(2.55,y+.23,label,ha='right',va='center',fontsize=9)
 for j,s in enumerate(seq): a.add_patch(Rectangle((2.8+j*.83,y),.74,.45,color=WET if s else SAND,ec='none'))
 a.text(13.0,y+.22,'6 wet months',va='center',fontsize=8)
a.text(5.8,-.04,'Wet',color=WET,fontsize=8,fontweight='bold'); a.text(9.0,-.04,'Dry',color='#8B7958',fontsize=8,fontweight='bold')
b=f.add_subplot(g[1]); lab(b,'b','Seasonal recurrence in contrasting network settings')
b.set(xlim=(0,16),ylim=(0,3)); b.axis('off')
for y,far,title in [(2.1,False,'Low isolation'),(.65,True,'High isolation')]:
 b.text(.05,y,title,ha='left',va='center',fontweight='bold',fontsize=9)
 xstart=3.15; xend=7.3 if far else 5.15
 b.plot([xstart,xend],[y,y],c=GREY,lw=1.4,ls='--' if far else '-')
 b.add_patch(Circle((xstart,y),.17,fc=WET,ec=WET)); b.add_patch(Circle((xend,y),.17,fc='white',ec=WET,lw=1.5))
 b.text(xstart,y+.32,'Persistent',ha='center',fontsize=7.6); b.text(xend,y+.32,'Seasonal',ha='center',fontsize=7.6)
 b.text((xstart+xend)/2,y-.26,'Farther along network' if far else 'Nearby',ha='center',fontsize=7.6,color=GREY)
 for j,s in enumerate([1,1,0,0,1,1,0,0]):
  b.add_patch(Rectangle((9.3+j*.66,y-.18),.59,.36,fc=WET if s else SAND,ec='none'))
 b.text(11.65,y+.31,'Same repeating wet–dry sequence',ha='center',fontsize=7.7)
c=f.add_subplot(g[2]); lab(c,'c','361 freshwater drainage basins across six realms')
c.imshow(Image.open(D/'basin_map_original.png')); c.axis('off')
c.text(.5,-.03,'Afrotropic 39  •  Australasia 52  •  Indo-Malay 144  •  Nearctic 14  •  Neotropic 110  •  Palearctic 2',transform=c.transAxes,ha='center',va='top',fontsize=7.1)
save(f,1)
# Fig 2 dry
f,(a,b)=plt.subplots(1,2,figsize=(7.15,3.25),gridspec_kw={'width_ratios':[1,1.03]}); f.subplots_adjust(left=.26,right=.98,bottom=.22,top=.85,wspace=.51)
lab(a,'a','Divergent responses'); d=csv('Fig2_effects.csv'); d=d[d.term.eq('dry6_excess')].set_index('outcome')
for y,k,col,m in [(2,'richness',GREY,'o'),(1,'locomotion_fdis',DRY,'o'),(0,'rich_minus_loco',DRY,'D')]: err(a,d.loc[k],y,col,m)
zero(a); a.set(yticks=[2,1,0],yticklabels=['Matched richness','Locomotion FDis','Richness − locomotion'],xlabel='Standardized coefficient (95% CI)',ylim=(-.55,2.55),xlim=(-.51,.60))
lab(b,'b','Direct richness–locomotion contrast'); d=csv('Fig3_added_variable_data.csv').query("panel=='d'")
added(b,d,DRY,'Dry-spell excess (residual)','Richness − locomotion\n(residual)')
save(f,2)
# Fig 3 recurrence interaction
f,(a,b)=plt.subplots(1,2,figsize=(7.15,3.3)); f.subplots_adjust(left=.13,right=.98,bottom=.24,top=.85,wspace=.46)
lab(a,'a','Seasonal recurrence slope'); d=csv('Fig4a_conditional_slopes.csv')
a.fill_between(d.graph_far20,d.lo,d.hi,color=FEED,alpha=.19); a.plot(d.graph_far20,d.calendar_slope,c=FEED,lw=2)
a.axhline(0,c='#929292',ls='--',lw=.8)
support=csv('Fig4a_isolation_support.csv')
a.plot(support.graph_far20,np.full(len(support),.025),'|',transform=a.get_xaxis_transform(),color=GREY,alpha=.23,ms=4,clip_on=True)
a.set(xlabel='Dynamic water isolated from persistent water',ylabel='Calendar-repeat slope\n(feeding contrast)',xlim=(0,1)); a.xaxis.set_major_formatter(PercentFormatter(1)); 
a.scatter([d.graph_far20.iloc[0],d.graph_far20.iloc[-1]],[d.calendar_slope.iloc[0],d.calendar_slope.iloc[-1]],c=FEED,s=19,zorder=3)
lab(b,'b','Direct recurrence × isolation contrast'); added(b,csv('Fig4b_interaction_partial_residuals.csv'),FEED,'Calendar repeat × isolation (residual)','Feeding redundancy −\ndistinctiveness (residual)')
save(f,3)
# Fig 4 repeated observations 224 fixed
d=csv('Fig4_focal_remeasurement.csv'); f,axs=plt.subplots(1,2,figsize=(7.15,3.3),sharey=True)
f.subplots_adjust(left=.12,right=.98,top=.77,bottom=.20,wspace=.2)
for ax,k,title in zip(axs,['rich_minus_loco','red_minus_unique'],['Long dry spell','Seasonal recurrence × isolation']):
 lab(ax,'a' if k=='rich_minus_loco' else 'b',title); zero(ax)
 for y,c in zip([3,2,1],['fresh24_01','fresh96_01','fresh240']):
  for p,col,off,mark in [('2019-21',EARLY,.16,'o'),('2022-24',RECENT,-.16,'s')]:
   r=d[(d.outcome==k)&(d.condition==c)&(d.period==p)].iloc[0]; err(ax,r,y+off,col,mark)
 r=d[(d.outcome==k)&(d.condition=='common')].iloc[0]; err(ax,r,4,OLD,'D',False)
 ax.set(yticks=[4,3,2,1],yticklabels=['Original 24','Fresh 24','Fresh 96','Fresh 240'],ylim=(.55,4.45),xlim=(-.9,1.0),xlabel='Standardized coefficient (95% CI)')
f.legend(handles=[Line2D([0],[0],marker='D',mfc='white',color=OLD,label='Original exposure'),Line2D([0],[0],marker='o',color=EARLY,label='2019–2021'),Line2D([0],[0],marker='s',color=RECENT,label='2022–2024')],loc='upper center',ncol=3,frameon=False,bbox_to_anchor=(.56,.99))
save(f,4)
# Fig 5 reduced model, exact cohorts
d=csv('Fig5_focal_reduced.csv'); f,axs=plt.subplots(1,2,figsize=(7.15,3.5),sharey=True); f.subplots_adjust(left=.24,right=.98,top=.79,bottom=.19,wspace=.19)
rows=[('all361','archived','Original 361'),('paired260','archived','Matched 260 · original'),('paired260','240_2019-21','Matched 260 · 2019–21'),('paired260','240_2022-24','Matched 260 · 2022–24')]
for ax,k,title,col in zip(axs,['rich_minus_loco','red_minus_unique'],['Long dry spell','Seasonal recurrence × isolation'],[DRY,FEED]):
 lab(ax,'a' if k=='rich_minus_loco' else 'b',title); zero(ax)
 for y,(co,ex,_) in zip([4,3,2,1],rows):
  for s,off,mark,fill in [('full',.15,'o',False),('two_pillars',-.15,'D',True)]:
   r=d[(d.outcome==k)&(d.cohort==co)&(d.exposure==ex)&(d.spec==s)].iloc[0]
   err(ax,r,y+off,col,mark,fill)
 ax.set(yticks=[4,3,2,1],yticklabels=[v[2] for v in rows],ylim=(.53,4.45),xlim=(-.85,.9),xlabel='Standardized coefficient (95% CI)')
f.legend(handles=[Line2D([0],[0],marker='o',mfc='white',color=GREY,label='Full timing model'),Line2D([0],[0],marker='D',color=GREY,label='Two-timing model')],loc='upper center',ncol=2,frameon=False,bbox_to_anchor=(.64,.99))
save(f,5)
