"""Reproduce v1.1 main figures from the accompanying derived CSVs."""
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
DRY='#AB5728'; PACK='#6B589C'; DISTINCT='#176D83'; REDUNDANT='#AD5C33'; FEED='#176D83'; GREY='#555D65'; OLD='#777777'; EARLY='#65789D'; RECENT='#152B43'; WET='#2684A4'; SAND='#D4C6AA'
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
# Fig 2: three biological readouts: direct contrast and richness-conditioned packing.
f,axs=plt.subplots(2,2,figsize=(7.15,5.6))
f.subplots_adjust(left=.28,right=.98,bottom=.12,top=.91,hspace=.76,wspace=.75)
a,b,c,d=axs.ravel()
T=csv('Fig2_effects.csv')
lab(a,'a','Long dry spells'); v=T[T.term.eq('dry6_excess')].set_index('outcome')
for y,k,col,m in [(2,'richness',GREY,'o'),(1,'locomotion_fdis',DRY,'o'),(0,'rich_minus_loco',DRY,'D')]:err(a,v.loc[k],y,col,m)
zero(a);a.set(yticks=[2,1,0],yticklabels=['Matched richness','Locomotion FDis','Richness − locomotion'],xlabel='Standardized coefficient (95% CI)',ylim=(-.55,2.55),xlim=(-.51,.60))
lab(b,'b','Richness–locomotion contrast')
added(b,csv('Fig3_added_variable_data.csv').query("panel=='d'"),DRY,'Dry-spell excess (residual)','Richness − locomotion\n(residual)')
lab(c,'c','Clustered wet periods');v=T[T.term.eq('wet3_excess')].set_index('outcome')
for y,k,m in [(1,'all_fdis','o'),(0,'local_nnd_ses','D')]:err(c,v.loc[k],y,PACK,m)
zero(c);c.set(yticks=[1,0],yticklabels=['All-shape FDis','Richness-matched NND'],xlabel='Standardized coefficient (95% CI)',ylim=(-.55,1.55),xlim=(-.48,.13))
lab(d,'d','Closer packing at matched richness')
added(d,csv('Fig3_added_variable_data.csv').query("panel=='c'"),PACK,'Wet-spell excess (residual)','Nearest-neighbour SES\n(residual)')
save(f,2)
# Fig 3: separate feeding classes and direct contrast; both observation periods.
f,axs=plt.subplots(2,2,figsize=(7.15,6.2));f.subplots_adjust(left=.23,right=.975,bottom=.11,top=.92,hspace=.8,wspace=.63)
a,b,c,d=axs.ravel()
lab(a,'a','Opposing feeding-form responses');T=csv('Fig3_component_effects.csv').set_index('outcome')
for y,k,col,m in [(2,'red_ses',REDUNDANT,'o'),(1,'unique_ses',DISTINCT,'o'),(0,'red_minus_unique',GREY,'D')]:err(a,T.loc[k],y,col,m)
zero(a);a.set(yticks=[2,1,0],yticklabels=['Similar forms','Distinctive forms','Similar − distinctive'],xlabel='Interaction coefficient (95% CI)',ylim=(-.55,2.55),xlim=(-.40,.23))
lab(b,'b','Recurrence depends on isolation');T=csv('Fig4a_conditional_slopes.csv')
b.fill_between(T.graph_far20,T.lo,T.hi,color=FEED,alpha=.19);b.plot(T.graph_far20,T.calendar_slope,c=FEED,lw=2);b.axhline(0,c='#929292',ls='--',lw=.8)
support=csv('Fig4a_isolation_support.csv');b.plot(support.graph_far20,np.full(len(support),.025),'|',transform=b.get_xaxis_transform(),color=GREY,alpha=.23,ms=4,clip_on=True)
b.set(xlabel='Dynamic water isolated from persistent water',ylabel='Calendar-repeat slope\n(feeding contrast)',xlim=(0,1));b.xaxis.set_major_formatter(PercentFormatter(1))
b.scatter([T.graph_far20.iloc[0],T.graph_far20.iloc[-1]],[T.calendar_slope.iloc[0],T.calendar_slope.iloc[-1]],c=FEED,s=19,zorder=3)
lab(c,'c','Direct interaction contrast');added(c,csv('Fig4b_interaction_partial_residuals.csv'),FEED,'Recurrence × isolation (residual)','Similar − distinctive\n(residual)')
lab(d,'d','Opposing directions at 240 draws');T=csv('Fig3_components_240.csv')
for y,per in [(3,'archived'),(2,'2019-21'),(1,'2022-24')]:
 for k,col,off,m in [('red_ses',REDUNDANT,.16,'o'),('unique_ses',DISTINCT,-.16,'s')]:
  err(d,T[(T.period==per)&(T.outcome==k)].iloc[0],y+off,col,m)
zero(d);d.set(yticks=[3,2,1],yticklabels=['Original 24','2019–2021','2022–2024'],ylim=(.52,3.48),xlim=(-.4,.43),xlabel='Interaction coefficient (95% CI)')
d.legend(handles=[Line2D([0],[0],marker='o',color=REDUNDANT,label='Similar'),Line2D([0],[0],marker='s',color=DISTINCT,label='Distinctive')],loc='lower center',bbox_to_anchor=(.55,-.44),ncol=2,frameon=False)
save(f,3)
# Fig 4: 3 panels with common 224-basin panel; preserve all uncertainty.
T=csv('Fig4_three_patterns.csv')
f,axs=plt.subplots(1,3,figsize=(7.15,3.2),sharey=True);f.subplots_adjust(left=.13,right=.98,top=.76,bottom=.21,wspace=.15)
for ax,k,title,l in zip(axs,['rich_minus_loco','local_nnd_ses','red_minus_unique'],['Dry spells\nRichness − FDis','Wet spells\nTrait packing','Recurrence × isolation\nFeeding contrast'],['a','b','c']):
 lab(ax,l,title);zero(ax)
 for y,c in zip([3,2,1],['fresh24_01','fresh96_01','fresh240']):
  for p,col,off,m in [('2019-21',EARLY,.16,'o'),('2022-24',RECENT,-.16,'s')]:
   r=T[(T.outcome==k)&(T.condition==c)&(T.period==p)].iloc[0];err(ax,r,y+off,col,m)
 r=T[(T.outcome==k)&(T.condition=='common')].iloc[0];err(ax,r,4,OLD,'D',False)
 ax.set(yticks=[4,3,2,1],yticklabels=['Original 24','Fresh 24','Fresh 96','Fresh 240'],ylim=(.55,4.45),xlim=(-1.03,1.0),xticks=[-1,-.5,0,.5,1])
f.supxlabel('Standardized coefficient (95% CI)',y=.045,fontsize=9)
f.legend(handles=[Line2D([0],[0],marker='D',mfc='white',color=OLD,label='Original exposure'),Line2D([0],[0],marker='o',color=EARLY,label='2019–2021'),Line2D([0],[0],marker='s',color=RECENT,label='2022–2024')],loc='upper center',ncol=3,frameon=False,bbox_to_anchor=(.56,1.01))
save(f,4)
# Fig 5: two principal contrasts and the complementary packing signal, reduced models transparently distinct.
T=csv('Fig5_three_patterns.csv')
f,axs=plt.subplots(1,3,figsize=(7.15,3.4),sharey=True);f.subplots_adjust(left=.25,right=.98,top=.76,bottom=.22,wspace=.18)
rows=[('all361','archived','Original 361'),('paired260','archived','Matched 260 · original'),('paired260','240_2019-21','Matched 260 · 2019–21'),('paired260','240_2022-24','Matched 260 · 2022–24')]
for ax,k,title,col,l in zip(axs,['rich_minus_loco','local_nnd_ses','red_minus_unique'],['Dry spells\nRichness − FDis','Wet spells\nTrait packing','Recurrence × isolation\nFeeding contrast'],[DRY,PACK,FEED],['a','b','c']):
 lab(ax,l,title);zero(ax)
 for y,(co,ex,_) in zip([4,3,2,1],rows):
  for s,off,m,fill in [('full',.15,'o',False),('one_time' if k=='local_nnd_ses' else 'two_pillars',-.15,'D',True)]:
   r=T[(T.outcome==k)&(T.cohort==co)&(T.exposure==ex)&(T.spec==s)].iloc[0];err(ax,r,y+off,col,m,fill)
 ax.set(yticks=[4,3,2,1],yticklabels=[v[2] for v in rows],ylim=(.53,4.45),xlim=(-.9,.9),xticks=[-.5,0,.5])
f.supxlabel('Standardized coefficient (95% CI)',y=.055,fontsize=9)
f.legend(handles=[Line2D([0],[0],marker='o',mfc='white',color=GREY,label='Full model'),Line2D([0],[0],marker='D',color=GREY,label='Reduced model (two-timing a,c; one-time b)')],loc='upper center',ncol=2,frameon=False,bbox_to_anchor=(.6,1.01))
save(f,5)
