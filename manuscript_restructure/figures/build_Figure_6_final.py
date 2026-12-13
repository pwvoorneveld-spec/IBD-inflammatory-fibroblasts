import pandas as pd, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator,FixedFormatter,NullLocator
from pathlib import Path
import os
MR = Path(__file__).resolve().parents[1]
root = Path(os.environ.get("IBD_FIGURE_INPUT_DIR", MR))
out = Path(os.environ.get("IBD_FIGURE_OUTPUT_DIR", MR.parent / "build" / "figures"))
paths = {
    "comparative_outcome_models": "phase3_step6b/comparative_outcome_models.csv",
    "approved_signature_inventory": "phase3_step6b/approved_signature_inventory.csv",
    "scatterplot_source_data": "phase3_step7a/scatterplot_source_data.csv",
    "existing_score_correlations": "phase3_step7a/existing_score_correlations.csv",
    "shared_gene_sensitivity": "phase3_step7a/shared_gene_sensitivity.csv",
    "inflammation_partial_correlations": "phase3_step7a/inflammation_partial_correlations.csv",
    "joint_vs_separate_estimates": "phase3_step7b/joint_vs_separate_estimates.csv",
    "singlearm_validation": "../results/singlearm_validation.csv",
}
def read(n): return pd.read_csv(root / paths[n])
out.mkdir(parents=True, exist_ok=True)
m=read('comparative_outcome_models'); inv=read('approved_signature_inventory'); p=read('scatterplot_source_data'); cor=read('existing_score_correlations'); sh=read('shared_gene_sensitivity'); par=read('inflammation_partial_correlations'); j=read('joint_vs_separate_estimates'); h=read('singlearm_validation'); h=h[h.n.ne(23)]
plt.rcParams.update({'font.family':'Liberation Sans','font.size':7,'axes.titlesize':8,'axes.labelsize':7,'xtick.labelsize':6.5,'ytick.labelsize':6.5,'svg.fonttype':'none','pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.6,'xtick.major.width':.6,'ytick.major.width':.6})
blue='#347CA5'; gold='#D19A28'; rose='#C06B86'; purple='#8855A5'; slate='#64748B'; green='#659965'; grey='#9DA1A7'
order=inv.signature.tolist(); names=dict(zip(inv.signature,inv.display_name)); names.update({'OSM_AXIS':'OSM axis','INFLAMMATORY_MONOCYTE_MACROPHAGE':'Inflamm. mono./macrophage','STROMAL_ECM':'Stromal ECM','H_STAT3_noIFN':'STAT3 (no IFN)','STAT1_CUR':'STAT1','H_IFNG':'IFN-γ response'})
key='UNIFI_mucosal_healing'; combos=m.combination.unique(); cs=['UNIFI','PURSUIT','ACT1']; osm=['OSM','OSMR','OSM_AXIS']
def col(s): return rose if s in ['S2','S1','Li-5'] else purple if s in osm else slate if s=='Fibroblast_identity_25' else green if s=='EPITHELIAL_DIFFERENTIATION' else grey
def logax(ax,limits,ticks):
 ax.set_xscale('log');ax.set_xlim(*limits);ax.xaxis.set_major_locator(FixedLocator(ticks));ax.xaxis.set_major_formatter(FixedFormatter([str(x) for x in ticks]));ax.xaxis.set_minor_locator(NullLocator());ax.axvline(1,color='.45',ls='--',lw=.7,zorder=0);ax.grid(axis='x',alpha=.13)
def letter(ax,l): ax.text(-.14,1.08,l,transform=ax.transAxes,fontsize=11,fontweight='bold',va='top')
def save(fig,n):
 for ext in ['svg','pdf','png']: fig.savefig(out/f'{n}.{ext}',dpi=240,facecolor='white')
 plt.close(fig)
def forest(ax,d,contrast='arms',labels=True):
 d=d.set_index('signature').reindex(order); y=np.arange(len(order))[::-1];
 for typ,c,off,mark in ([('drug',blue,.17,'o'),('placebo',gold,-.17,'s')] if contrast=='arms' else [('interaction',slate,0,'o')]):
  for yy,(_,r) in zip(y,d.iterrows()):
   v=r['or_'+typ];lo=r['ci_low_'+typ];hi=r['ci_high_'+typ];
   if np.isfinite(v): ax.plot([lo,hi],[yy+off]*2,color=c,lw=.8);ax.plot(v,yy+off,marker=mark,color=c,ms=3,mew=0)
 ax.set_yticks(y, [names[s] for s in order] if labels else ['']*len(order));ax.tick_params(axis='y',length=0);ax.set_ylim(-.7,len(order)-.3)
 vals=d[[c for c in d.columns if c.startswith('ci_low_') or c.startswith('ci_high_')]].to_numpy(); lo=np.nanmin(vals);hi=np.nanmax(vals);lim=(min(.1,lo*.85),max(10,hi*1.15));ticks=[v for v in [.01,.03,.1,.3,1,3,10,30,100,300,1000] if lim[0]<=v<=lim[1]];logax(ax,lim,ticks);ax.set_xlabel('OR per SD (95% CI)' if contrast=='arms' else 'Interaction OR (95% CI)')
def scat(ax,model,trajectory=False):
 a=m[(m.combination==key)&(m.model==model)].set_index('signature'); b=m[(m.combination==key)&(m.model=='M0')].set_index('signature');
 vals=m[(m.combination==key)&m.model.isin(['M0','M4'])][['or_drug','or_placebo']].values; lim=(min(.2,vals.min()*.85),max(3,vals.max()*1.15)); ax.set_xscale('log');ax.set_yscale('log');ax.set_xlim(*lim);ax.set_ylim(*lim);ax.set_aspect('equal'); ax.plot(lim,lim,color='.5',lw=.7,ls='--');ax.axvline(1,color='.75',lw=.6);ax.axhline(1,color='.75',lw=.6)
 for s,r in a.iterrows():
  c=col(s); ax.scatter(r.or_placebo,r.or_drug,s=17 if c!=grey else 9,c=c,zorder=3)
  if s in ['S2','OSM_AXIS','Fibroblast_identity_25','EPITHELIAL_DIFFERENTIATION']:
   short={'S2':'S2','OSM_AXIS':'OSM axis','Fibroblast_identity_25':'Generic FB','EPITHELIAL_DIFFERENTIATION':'Epithelial'}[s]; ax.annotate(short,(r.or_placebo,r.or_drug),xytext={'S2':(-15,-9),'OSM_AXIS':(5,-9),'Fibroblast_identity_25':(-34,9),'EPITHELIAL_DIFFERENTIATION':(3,-9)}[s],textcoords='offset points',fontsize=6,color=c)
  if trajectory and s in ['S2','OSM','OSMR','OSM_AXIS','Fibroblast_identity_25','EPITHELIAL_DIFFERENTIATION']:
   t=b.loc[s];ax.annotate('',(r.or_placebo,r.or_drug),(t.or_placebo,t.or_drug),arrowprops={'arrowstyle':'->','color':c,'lw':1});ax.scatter(t.or_placebo,t.or_drug,facecolors='none',edgecolors=c,s=14)
 ticks=[v for v in [.2,.3,.5,1,2,3,5] if lim[0]<=v<=lim[1]]
 for axis in [ax.xaxis,ax.yaxis]:axis.set_major_locator(FixedLocator(ticks));axis.set_major_formatter(FixedFormatter([str(v) for v in ticks]));axis.set_minor_locator(NullLocator())
 ax.set_xlabel('Placebo OR');ax.set_ylabel('Ustekinumab OR');ax.set_title(model if not trajectory else 'M0 → M4 (selected programmes)')
def scatter(ax,c,s):
 d=p[p.cohort==c]; rr=cor[(cor.cohort==c)&(((cor.signature_1=='S2')&(cor.signature_2==s))|((cor.signature_2=='S2')&(cor.signature_1==s)))].iloc[0];ax.scatter(d[s],d.S2,s=6,color=purple,alpha=.35,edgecolors='none');ax.set_title(f'{names.get(s,s)}  |  ρ = {rr.spearman_rho:.2f}');ax.set_xlabel(names.get(s,s)+' (SD)');ax.set_ylabel('S2 (SD)');ax.grid(alpha=.12)
def sensitivity(ax,c='all'):
 for i,co in enumerate(cs):
  q=sh[(sh.cohort==co)&(sh.fibroblast_signature=='S2')].iloc[0];r=par[(par.cohort==co)&(par.osm_measure=='OSM_AXIS')].iloc[0];
  for k,v in enumerate([q.full_score_rho,q.shared_gene_removed_rho,r.partial_spearman_rho]): ax.bar(i+(k-1)*.23,v,.21,color=[purple,'#BFA6D0',slate][k]);ax.text(i+(k-1)*.23,v+.02,f'{v:.2f}',ha='center',fontsize=6)
 ax.set_xticks(range(3),cs);ax.set_ylim(0,1.12);ax.set_ylabel('Spearman ρ');ax.legend(handles=[plt.Rectangle((0,0),1,1,color=c) for c in [purple,'#BFA6D0',slate]],labels=['Full','Shared genes removed','Partial (inflammation)'],frameon=False,fontsize=6,loc='upper center',bbox_to_anchor=(.5,-.17),ncol=1)
def joint(ax,combo,model,contrast='interaction',measure=None):
 d=j[(j.combination==combo)&(j.separate_model==model)&(j.contrast==contrast)];d=d[d.osm_measure.isin(osm if measure is None else [measure])]; yy=np.arange(len(d))[::-1];labels=[]
 for y,(_,r) in zip(yy,d.iterrows()):
  c=rose if r.feature=='S2' else purple;labels.append(('S2 + '+names[r.osm_measure]) if r.feature=='S2' else names[r.feature]);
  for pref,off,mark in [('separate',.15,'o'),('joint',-.15,'s')]:
   v=r[pref+'_or'];lo=r[pref+'_ci_low'];hi=r[pref+'_ci_high'];
   if np.isfinite(v):ax.plot([lo,hi],[y+off]*2,color=c,lw=.8,alpha=.8);ax.plot(v,y+off,marker=mark,mfc='white' if pref=='separate' else c,mec=c,ms=3.5,mew=.8)
 ax.set_yticks(yy,labels);ax.tick_params(axis='y',length=0);ax.set_ylim(-.6,len(d)-.4);lo=d[['separate_ci_low','joint_ci_low']].min().min();hi=d[['separate_ci_high','joint_ci_high']].max().max();lim=(min(.1,lo*.85),max(10,hi*1.15));logax(ax,lim,[v for v in [.000001,.0001,.01,.1,1,10,100,10000,1000000] if lim[0]<=v<=lim[1]]);ax.set_xlabel('Interaction OR (95% CI)' if contrast=='interaction' else contrast.capitalize()+' OR (95% CI)')
def historic(ax,scores):
 cohorts=h.cohort.unique(); cols=[blue,'#8C6B45','#4D968B']; labels={'INFLAMMATORY_FIBROBLAST':'S1 (historical)','OSM_AXIS':'OSM axis (historical)','EPITHELIAL_DIFFERENTIATION':'Epithelial differentiation'}; ys=np.arange(len(scores))[::-1];
 for i,c in enumerate(cohorts):
  d=h[h.cohort==c].set_index('score');
  for y,s in zip(ys,scores):
   r=d.loc[s];ax.plot([r.lo,r.hi],[y+(1-i)*.23]*2,c=cols[i],lw=.8);ax.plot(r.OR,y+(1-i)*.23,marker=['o','s','^'][i],c=cols[i],ms=3)
 ax.set_yticks(ys,[labels.get(s,s.replace('_',' ').title()) for s in scores]);ax.tick_params(axis='y',length=0);ax.set_ylim(-.6,len(scores)-.4);d=h[h.score.isin(scores)];lim=(min(.03,d.lo.min()*.8),max(10,d.hi.max()*1.2));logax(ax,lim,[v for v in [.01,.03,.1,.3,1,3,10,30,100] if lim[0]<=v<=lim[1]]);ax.set_xlabel('Historical treated-only OR (95% CI)');ax.legend(handles=[plt.Line2D([0],[0],color=c,marker=mk,lw=1) for c,mk in zip(cols,['o','s','^'])],labels=['PROgECT GOL (84)','Leuven IFX (24)','GEMINI/Leuven VDZ (41)'],frameon=False,fontsize=6,loc='upper center',bbox_to_anchor=(.5,-.35),ncol=3)
# Final layout: compact forest, enlarged common trajectory, direct comparison of active-treatment ORs.
fig=plt.figure(figsize=(8.5,10.8));gs=fig.add_gridspec(4,1,height_ratios=[4.0,1.35,2.1,1.15],left=.18,right=.965,top=.955,bottom=.07,hspace=.66)
sub=gs[0].subgridspec(1,2,width_ratios=[.85,1.45],wspace=.46)
a=fig.add_subplot(sub[0]);forest(a,m[(m.combination==key)&(m.model=='M4')]);a.set_title('UNIFI mucosal healing · M4',pad=23);letter(a,'A');a.text(.0,-.18,'Inflammation: adjustment covariate',transform=a.transAxes,fontsize=6);a.legend(handles=[plt.Line2D([0],[0],color=blue,marker='o'),plt.Line2D([0],[0],color=gold,marker='s')],labels=['Ustekinumab','Placebo'],loc='upper center',bbox_to_anchor=(.5,1.11),ncol=2,frameon=False,fontsize=6)
a=fig.add_subplot(sub[1]);letter(a,'B');a.set_title('Change after adjustment (M0 → M4)',pad=10)
d0=m[(m.combination==key)&(m.model=='M0')].set_index('signature');d4=m[(m.combination==key)&(m.model=='M4')].set_index('signature');lims=(.23,3.3)
a.set(xscale='log',yscale='log',xlim=lims,ylim=lims,xlabel='Placebo OR',ylabel='Ustekinumab OR');a.set_aspect('equal');a.plot(lims,lims,'--',color='.55',lw=.8);a.axvline(1,color='.8',lw=.7);a.axhline(1,color='.8',lw=.7)
for axis in [a.xaxis,a.yaxis]:axis.set_major_locator(FixedLocator([.25,.5,1,2,3]));axis.set_major_formatter(FixedFormatter(['0.25','0.5','1','2','3']));axis.set_minor_locator(NullLocator())
sel={'S2':(rose,'o','S2',(1,-13)),'Fibroblast_identity_25':(slate,'s','Generic FB',(-26,12)),'OSM':(purple,'^','OSM',(8,-9)),'OSMR':('#785F9E','v','OSMR',(8,5)),'OSM_AXIS':('#B07CC2','D','OSM axis',(8,-11)),'EPITHELIAL_DIFFERENTIATION':(green,'o','Epithelial',(-30,12))}
for s,r in d4.iterrows():
 if s in sel:continue
 t=d0.loc[s];a.scatter(t.or_placebo,t.or_drug,s=9,facecolors='none',edgecolors='#C1C3C6',linewidths=.55);a.scatter(r.or_placebo,r.or_drug,s=9,c='#B4B7BB',linewidths=0)
for s,(c,mk,label,offset) in sel.items():
 t=d0.loc[s];r=d4.loc[s];a.annotate('',(r.or_placebo,r.or_drug),(t.or_placebo,t.or_drug),arrowprops=dict(arrowstyle='->',color=c,lw=1.5,shrinkA=3,shrinkB=3));a.scatter(t.or_placebo,t.or_drug,s=24,marker=mk,facecolors='white',edgecolors=c,linewidths=.9,zorder=4);a.scatter(r.or_placebo,r.or_drug,s=27,marker=mk,c=c,zorder=5);a.annotate(label,(r.or_placebo,r.or_drug),xytext=offset,textcoords='offset points',fontsize=7,color=c)
r=d0.loc['INFL_NOFIB'];a.scatter(r.or_placebo,r.or_drug,marker='o',facecolors='none',edgecolors='#C65C42',s=30,zorder=5);a.annotate('Inflammation*',(r.or_placebo,r.or_drug),xytext=(-48,12),textcoords='offset points',color='#C65C42',fontsize=7)
a.legend(handles=[plt.Line2D([0],[0],marker='o',mfc='white',mec='.4',ls='none'),plt.Line2D([0],[0],marker='o',color='.4',ls='none')],labels=['M0','M4'],frameon=False,loc='lower right',ncol=2,fontsize=7);a.text(0,-.17,'*M0 only: inflammation is the M4 covariate.',transform=a.transAxes,fontsize=6.5)
sub=gs[1].subgridspec(1,3,wspace=.55)
for i,s in enumerate(osm):
 a=fig.add_subplot(sub[i]);scatter(a,'UNIFI',s)
 if i==0:letter(a,'C')
sub=gs[2].subgridspec(1,2,width_ratios=[1,1.25],wspace=.65)
a=fig.add_subplot(sub[0]);sensitivity(a);letter(a,'D');a.set_title('S2 vs OSM axis')
a=fig.add_subplot(sub[1]);letter(a,'E');a.set_title('Ustekinumab outcome associations\nSeparate M4 vs joint J4',pad=7)
d=j[(j.combination==key)&(j.separate_model=='M4')&(j.contrast=='drug')];ys=[7,6,4,3,1,0];labs=[]
for i,s in enumerate(osm):
 for k,f in enumerate(['S2',s]):
  r=d[(d.osm_measure==s)&(d.feature==f)].iloc[0];y=ys[2*i+k];c=rose if f=='S2' else purple;labs.append('S2' if f=='S2' else names[f]);a.plot([r.separate_or,r.joint_or],[y+.16,y-.16],color=c,lw=1.25,zorder=2)
  for pref,off,filled in [('separate',.16,False),('joint',-.16,True)]:
   a.plot([r[pref+'_ci_low'],r[pref+'_ci_high']],[y+off]*2,color=c,lw=.75,alpha=.7,zorder=1);a.plot(r[pref+'_or'],y+off,'o',mfc=c if filled else 'white',mec=c,mew=.9,ms=4,zorder=3)
a.set_yticks(ys,labs);a.tick_params(axis='y',length=0);a.set_ylim(-.6,7.6);logax(a,(.12,1.8),[.15,.25,.5,1,1.5]);a.set_xlabel('OR per SD (95% CI)');a.legend(handles=[plt.Line2D([0],[0],marker='o',mfc='white',mec='.4',ls='none'),plt.Line2D([0],[0],marker='o',color='.4',ls='none')],labels=['Separate','Joint'],frameon=False,loc='upper center',bbox_to_anchor=(.5,-.20),ncol=2,fontsize=7)
a=fig.add_subplot(gs[3]);historic(a,['INFLAMMATORY_FIBROBLAST','OSM_AXIS','INFLAMMATION','EPITHELIAL_DIFFERENTIATION']);letter(a,'F');a.set_title('Historical treated-only cohorts');a.set_yticklabels(['S1 (historical)','OSM axis (historical)','Inflammation (20 genes)','Epithelial differentiation']);a.get_legend().set_bbox_to_anchor((.5,-.33));save(fig,'Figure_6_final')
