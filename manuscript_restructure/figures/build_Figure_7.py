import pandas as pd,numpy as np, matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from pathlib import Path
import os
MR = Path(__file__).resolve().parents[1]
input_dir = Path(os.environ.get("IBD_FIGURE_INPUT_DIR", MR))
root = Path(os.environ.get("IBD_FIGURE_OUTPUT_DIR", MR.parent / "build" / "figures"))
def read(f): return pd.read_csv(input_dir / f)
root.mkdir(parents=True, exist_ok=True)
a=read('phase4_step8a/baseline_median_differences.csv'); b=read('phase4_step9b/paired_change_summary.csv'); e=read('phase4_step9c/paired_change_summary.csv'); p=read('phase4_step9b/figure_individual_s2_source_data.csv')
mpl.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Arial','Arimo','DejaVu Sans'],'font.size':7,'axes.labelsize':7,'axes.titlesize':8,'xtick.labelsize':7,'ytick.labelsize':7,'svg.fonttype':'none','pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.6,'legend.fontsize':6.5})
D='#347CA5'; P='#D19A28'; names={'S2':'S2','Fibroblast_identity_25':'Generic fibroblasts','OSM':'OSM','OSMR':'OSMR','OSM_AXIS':'OSM axis','INFL_NOFIB':'Inflammation','EPITHELIAL_DIFFERENTIATION':'Epithelial differentiation'}; colors=dict(zip(names,['#C06B86','#64748B','#8855A5','#BFA6D0','#73518F','#C65C42','#659965'])); keys=list(names)
print(b.feature.unique())
fig=plt.figure(figsize=(180/25.4,235/25.4)); gs=fig.add_gridspec(4,6,left=.08,right=.98,top=.95,bottom=.06,hspace=.95,wspace=.75,height_ratios=[1.05,1,1.35,1.05]);
def label(ax,s): ax.text(-.13,1.2,s,transform=ax.transAxes,weight='bold',fontsize=12,va='top')
def grid(ax,axis='x'): ax.grid(axis=axis,color='#e7e7e7',lw=.5);ax.set_axisbelow(True)
def err(ax,x,y,lo,hi,c,marker='o',horizontal=True):
 if horizontal: ax.errorbar(x,y,xerr=[[x-lo],[hi-x]],fmt=marker,color=c,ms=3.5,lw=.9,capsize=2)
 else: ax.errorbar(x,y,yerr=[[y-lo],[hi-y]],fmt=marker,color=c,ms=3.5,lw=.9,capsize=2)
ax=fig.add_subplot(gs[0,:3]);label(ax,'A');ax.set_title('UNIFI | Previous anti-TNF exposure',loc='left',pad=10);aa=a.set_index('measure').loc[keys]; yy=np.arange(len(keys))[::-1];ax.barh(yy,aa.median_difference_exposed_minus_unexposed,color=[colors[k] for k in keys],height=.62);ax.set_yticks(yy,[names[k] for k in keys]);ax.axvline(0,color='.4',lw=.7);ax.set_xlabel('Median difference (exposed − unexposed)');ax.set_xlim(-.35,.48);grid(ax);ax.text(0,1.015,'Exposed n=281; unexposed n=269',transform=ax.transAxes,fontsize=6)
ax=fig.add_subplot(gs[0,3:]);label(ax,'B');ax.set_title('S2 | Paired changes by treatment',loc='left',pad=10); visits=[('PURSUIT','W6','Golimumab'),('ACT1','W8','Infliximab'),('ACT1','W30','Infliximab')];v=b.query('analysis_set=="Visit-specific pairs" and scope=="By arm" and feature=="S2"');
for i,(co,w,drug) in enumerate(visits):
 for j,arm in enumerate([drug,'Placebo']):
  r=v[(v.cohort==co)&(v.end_visit==w)&(v.analysis_arm==arm)].iloc[0]; y=5-i*2-j;err(ax,r.mean_change,y,r.mean_change_ci_low,r.mean_change_ci_high,[D,P][j]);ax.text(.98,y,f'n={r.n_patients}',transform=ax.get_yaxis_transform(),ha='right',va='center',fontsize=6)
ax.set_yticks([4.5,2.5,.5],['PURSUIT W6','ACT1 W8','ACT1 W30']);ax.set_xlim(-1.95,.85);ax.axvline(0,color='.4',lw=.7,ls='--');ax.set_xlabel('Mean paired change (95% CI)');grid(ax);ax.plot([],[],color=D,marker='o',label='Active treatment');ax.plot([],[],color=P,marker='o',label='Placebo');ax.legend(loc='lower center',bbox_to_anchor=(.5,-.46),ncol=2,frameon=False)
v=b.query('analysis_set=="Visit-specific pairs" and scope=="By outcome within arm" and feature=="S2"');
for i,(co,w,drug) in enumerate(visits):
 ax=fig.add_subplot(gs[1,i*2:(i+1)*2]);
 if i==0: label(ax,'C')
 ax.set_title(f'{co} {w} | S2',loc='left');
 for j,arm in enumerate([drug,'Placebo']):
  for k,o in enumerate(['Favourable','Unfavourable']):
   r=v[(v.cohort==co)&(v.end_visit==w)&(v.analysis_arm==arm)&(v.visit_specific_outcome==o)].iloc[0];x=j*3+k;err(ax,x,r.mean_change,r.mean_change_ci_low,r.mean_change_ci_high,[D,P][j],['o','s'][k],False);ax.text(x,-3.3,f'n={r.n_patients}',ha='center',fontsize=6)
 ax.set_xticks([.5,3.5],[drug,'Placebo']);ax.set_ylim(-3.55,2.15);ax.axhline(0,color='.4',lw=.7,ls='--');grid(ax,'y');
 if i==0:ax.set_ylabel('Mean paired change (95% CI)')
 else:ax.set_yticklabels([])
 if i==2: ax.plot([],[],marker='o',color='.4',ls='',label='Response');ax.plot([],[],marker='s',color='.4',ls='',label='No response');ax.legend(loc='upper right',frameon=False)
# baseline-relative paired means, exact intervals available for both baseline-relative timepoints. Use 6 profiles; no axis composite to reduce crowding.
v=b.query('analysis_set=="Complete three visits" and scope=="By arm" and start_visit=="W0"'); dk=[k for k in keys if k!='OSM_AXIS']; axes=[]
for i,arm in enumerate(['Infliximab','Placebo']):
 ax=fig.add_subplot(gs[2,i*3:(i+1)*3]);axes.append(ax)
 if i==0:label(ax,'D')
 ax.set_title(f'ACT1 | {arm} (n={16 if i==0 else 6})',loc='left');
 for k in dk:
  rows=v[(v.analysis_arm==arm)&(v.feature==k)].set_index('end_visit').loc[['W8','W30']]; ax.plot([0,8,30],[0,*rows.mean_change],color=colors[k],marker='o',ms=3,lw=1.3,label=names[k]);
 ax.axhline(0,color='.5',lw=.7,ls='--');ax.set_xticks([0,8,30],['Baseline','W8','W30']);grid(ax,'y');ax.set_ylabel('Mean change from baseline' if i==0 else '');
lo=min(x.get_ylim()[0] for x in axes);hi=max(x.get_ylim()[1] for x in axes)
for ax in axes:ax.set_ylim(lo,hi)
axes[0].legend(loc='upper left',bbox_to_anchor=(0,-.21),ncol=3,frameon=False)
ax=fig.add_subplot(gs[3,:]);label(ax,'E');ax.set_title('Supporting longitudinal cohorts | S2',loc='left'); ee=e.query('signature=="S2" and scope=="Visit overall"'); order=[('Leuven UC','W4–6','Infliximab · GSE16879'),('GSE73661 IFX','W4–6','Infliximab · GSE73661'),('GSE73661 vedolizumab','W6','Vedolizumab · W6'),('GSE73661 vedolizumab','W12','Vedolizumab · W12'),('GSE73661 vedolizumab','W52','Vedolizumab · W52'),('Tofacitinib bulk','W24','Tofacitinib · W24')];
for i,(ds,w,l) in enumerate(order):
 r=ee[(ee.dataset==ds)&(ee.visit==w)].iloc[0];err(ax,r.mean_change,5-i,r.change_ci_low,r.change_ci_high,'#C06B86');ax.text(.98,5-i,f'n={r.n_patients}',transform=ax.get_yaxis_transform(),ha='right',va='center',fontsize=7)
ax.set_yticks(range(5,-1,-1),[l for _,_,l in order]);ax.set_xlim(-1.7,.75);ax.axvline(0,color='.4',lw=.7,ls='--');grid(ax);ax.set_xlabel('Mean paired change (95% CI)');
# left margins for row labels
for ax in fig.axes:
 if ax in [fig.axes[0],fig.axes[-1]]:
  pos=ax.get_position();ax.set_position([.24,pos.y0,pos.x1-.24,pos.height])
for ext in ['svg','pdf','png']:fig.savefig(root/f'Figure_7.{ext}',dpi=300)
plt.close(fig)
fig,axs=plt.subplots(3,2,figsize=(180/25.4,170/25.4),sharey=True);fig.subplots_adjust(left=.1,right=.97,top=.93,bottom=.08,wspace=.24,hspace=.45)
for ax,(panel,g) in zip(axs.ravel(),p.groupby('panel',sort=False)):
 arm=panel.split('_')[-1]; c=P if arm=='placebo' else D
 for _,h in g.groupby('patient'):h=h.sort_values('week');ax.plot(h.week,h.score,color=c,alpha=.27,lw=.65,marker='o',ms=1.7)
 ax.set_title(f'{"PURSUIT" if panel.startswith("pursuit") else "ACT1"} | {arm.capitalize()} (n={g.patient.nunique()})',loc='left');ax.set_xticks(sorted(g.week.unique()));ax.set_xlabel('Week');ax.set_ylabel('S2 score (baseline SD)');grid(ax,'y')
for ext in ['svg','pdf','png']:fig.savefig(root/f'Supplementary_Figure_S13.{ext}',dpi=300)
