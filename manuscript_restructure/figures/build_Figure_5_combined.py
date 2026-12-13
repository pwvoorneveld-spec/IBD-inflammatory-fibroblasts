import pandas as pd,numpy as np,matplotlib.pyplot as plt
from pathlib import Path
from matplotlib.ticker import FixedLocator,FixedFormatter,NullLocator
import os
MR = Path(__file__).resolve().parents[1]
P = Path(os.environ.get("IBD_FIGURE_INPUT_DIR", MR))
O = Path(os.environ.get("IBD_FIGURE_OUTPUT_DIR", MR.parent / "build" / "figures"))
O.mkdir(parents=True, exist_ok=True)
read=lambda p:pd.read_csv(P/p)
m=read('phase2_step5c/M0_M4_complete_results.csv'); a=read('phase2_step5a/M0_interaction_results.csv'); a=a[a.cohort=='ACT1'].assign(model='M0'); m=pd.concat([m,a],ignore_index=True); t=read('phase2_step5c_supplementary/targeted_models_ABCD.csv'); p=read('phase2_step5d/predicted_outcome_probabilities.csv'); b=read('phase2_step5d/absolute_treatment_benefit.csv');
S=['S2','Fibroblast_identity_25']; C=['UNIFI_mucosal_healing','UNIFI_clinical_remission','PURSUIT_clinical_response','ACT1_clinical_response']; names=['UNIFI: mucosal healing','UNIFI: clinical remission','PURSUIT: clinical response','ACT1: clinical response']; colors=['#347CA5','#D19A28']; sc=['#C06B86','#64748B'];
plt.rcParams.update({'font.family':'Arimo','font.size':8,'axes.titlesize':9,'axes.labelsize':8,'xtick.labelsize':7,'ytick.labelsize':7,'svg.fonttype':'none','pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.6,'legend.fontsize':7,'legend.frameon':False})
def sel(c,s):return m[(m.combination==c)&(m.signature==s)].sort_values('model')
def label(ax,l):ax.text(-.13,1.08,l,transform=ax.transAxes,weight='bold',fontsize=12,va='bottom')
def logaxis(ax,axis,limits,ticks):
 getattr(ax,'set_'+axis+'scale')('log');getattr(ax,'set_'+axis+'lim')(*limits); q=getattr(ax,axis+'axis');q.set_major_locator(FixedLocator(ticks));q.set_major_formatter(FixedFormatter([str(x) for x in ticks]));q.set_minor_locator(NullLocator())
def progression(ax,c,s,interaction=False):
 if interaction: series=[(sel(c,k),'interaction',sc[i],('Generic FB' if i else 'S2'),(i-.5)*.12) for i,k in enumerate(S)]
 else:series=[(sel(c,s),k,colors[i],k,(-1 if i==0 else 1)*.065) for i,k in enumerate(['drug','placebo'])]
 for d,k,col,lab,off in series:
  x=np.array([int(v[1]) for v in d.model])+off;y=d['or_'+k].to_numpy();lo=d['ci_low_'+k].to_numpy();hi=d['ci_high_'+k].to_numpy();ax.errorbar(x,y,yerr=[y-lo,hi-y],color=col,fmt='o-',ms=3,lw=.9,capsize=2,label=lab)
 ax.axhline(1,color='.5',ls='--',lw=.6);ax.set_xticks(range(5),['M'+str(i) for i in range(5)]); ax.set_xlim(-.35,4.35); ax.set_yscale('log');ax.grid(axis='y',alpha=.15);ax.set_title('Interaction' if interaction else s);ax.set_ylabel('Interaction OR' if interaction else 'OR per SD')
 # choose shared sensible log ticks without clipping
 ax.yaxis.set_minor_locator(NullLocator()); lo,hi=ax.get_ylim(); ticks=[v for v in [.025,.05,.1,.2,.5,1,2,5,10,20,50] if lo<=v<=hi];ax.yaxis.set_major_locator(FixedLocator(ticks));ax.yaxis.set_major_formatter(FixedFormatter([str(v) for v in ticks]))
def curves(ax,c,s,models,benefit=False):
 for i,mod in enumerate(models):
  d=(b if benefit else p);d=d[(d.combination==c)&(d.signature==s)&(d.model==mod)].sort_values('score_value_sd'); x=d.score_value_sd.to_numpy();
  if benefit: specs=[('absolute_benefit','benefit_ci_low','benefit_ci_high',['#9295A3','#C06B86'][i],mod)]
  else:specs=[('p_'+k,'p_'+k+'_ci_low','p_'+k+'_ci_high',colors[j],['Ustekinumab','Placebo'][j]) for j,k in enumerate(['drug','placebo'])]
  for y,l,h,col,lab in specs:
   ax.plot(x,100*d[y].to_numpy(),color=col,lw=1.4,label=lab);ax.fill_between(x,100*d[l].to_numpy(),100*d[h].to_numpy(),color=col,alpha=.14,lw=0)
 if benefit:ax.axhline(0,color='.4',ls='--',lw=.7)
 else:ax.set_ylim(bottom=0)
 ax.set_xlabel(s+' score (SD)');ax.set_ylabel('Risk difference (pp)' if benefit else 'Probability (%)');ax.grid(axis='y',alpha=.12)
def save(fig,stem):
 for ext in ['svg','pdf','png']:fig.savefig(O/(stem+'.'+ext),dpi=220,facecolor='white')
 plt.close(fig)
fig=plt.figure(figsize=(9.4,10.6));g=fig.add_gridspec(5,12,height_ratios=[.83,1.45,1.6,1.55,1.85],left=.09,right=.97,top=.96,bottom=.06,hspace=.8,wspace=1.0)
ax=fig.add_subplot(g[0,:]);ax.axis('off');ax.text(-.035,1.02,'A',transform=ax.transAxes,weight='bold',fontsize=12); terms=['Signature + treatment\n+ signature × treatment','+ Mayo','+ Mayo × treatment','+ inflammation','+ inflammation × treatment'];
model_names=['Unadjusted','Clinical adjustment','Clinical interaction','Inflammation adjustment','Inflammation interaction']
for i,term in enumerate(terms):
 x=.1+i*.2;ax.text(x,.90,'M'+str(i),ha='center',weight='bold',transform=ax.transAxes,fontsize=10);ax.text(x,.65,model_names[i],ha='center',weight='bold',fontsize=7.6,transform=ax.transAxes);ax.text(x,.36,term,ha='center',va='center',fontsize=7.5,transform=ax.transAxes)
 if i<4:ax.annotate('',xy=(x+.115,.90),xytext=(x+.06,.90),xycoords='axes fraction',arrowprops={'arrowstyle':'->','lw':.7})
ax.text(.5,.02,'Models are cumulative. Treatment = randomized allocation (active treatment or placebo); × denotes an interaction.',ha='center',transform=ax.transAxes,fontsize=7)
BS=['S2','Fibroblast_identity_25']; BN=['S2 — inflammatory fibroblasts','Generic fibroblast identity']
for i,s in enumerate(BS):
 ax=fig.add_subplot(g[1,3*i:3*i+3]);d=sel(C[0],s);x=np.arange(5)
 for j,k in enumerate(['drug','placebo']):
  y=d['or_'+k].to_numpy();lo=d['ci_low_'+k].to_numpy();hi=d['ci_high_'+k].to_numpy();xp=x+(-.085 if j==0 else .085)
  ax.bar(xp,hi-lo,bottom=lo,width=.16,color=colors[j],alpha=.20,linewidth=0);ax.plot(xp,y,'o-',color=colors[j],ms=4,lw=1.3,label=['Ustekinumab','Placebo'][j])
 logaxis(ax,'y',(.12,2.7),[.15,.25,.5,1,2]);ax.axhline(1,color='.5',ls='--',lw=.6);ax.set_xticks(x,['M0','M1','M2','M3','M4']);ax.set_xlim(-.35,4.35);ax.set_title(['S2','Generic fibroblast identity'][i]);ax.grid(axis='y',alpha=.12)
 if i==0:label(ax,'B');ax.set_ylabel('OR per SD');ax.legend(loc='upper left',fontsize=6,ncol=1)
ax=fig.add_subplot(g[1:3,6:]);limits=(.20,2.1);ticks=[.2,.3,.5,1,2];logaxis(ax,'x',limits,ticks);logaxis(ax,'y',limits,ticks);ax.set_aspect('equal',adjustable='box');ax.plot(limits,limits,ls='--',color='.6',lw=.8);ax.axhline(1,color='.8',lw=.5);ax.axvline(1,color='.8',lw=.5);ax.grid(alpha=.12)
for i,sig in enumerate(BS):
 d=sel(C[0],sig);xx=d.or_placebo.to_numpy();yy=d.or_drug.to_numpy();col=sc[i];mark=['o','s'][i]
 for j in range(4):ax.annotate('',xy=(xx[j+1],yy[j+1]),xytext=(xx[j],yy[j]),arrowprops=dict(arrowstyle='->',color=col,lw=2 if j==3 else .85,shrinkA=2,shrinkB=2))
 offsets=[(-22,-7),(-10,22),(25,12),(-25,13),(10,-10)] if i==0 else [(16,15),(26,-4),(13,-25),(-27,-14),(-12,16)]
 for j in range(5):
  ax.plot(xx[j],yy[j],marker=mark,color=col,ms=5 if j==4 else 3.8,zorder=4);ax.annotate('M'+str(j),(xx[j],yy[j]),xytext=offsets[j],textcoords='offset points',ha='center',fontsize=7,color=col,arrowprops=dict(arrowstyle='-',color=col,lw=.5,shrinkA=2,shrinkB=2))
 ax.plot([],[],marker=mark,color=col,lw=1,label=['S2','Generic fibroblast identity'][i])
ax.set_xlabel('Placebo OR');ax.set_ylabel('Ustekinumab OR');ax.set_title('Adjustment trajectories');label(ax,'C');ax.legend(loc='upper left',fontsize=7)
# Keep formal interaction progression alongside the separate/joint comparison in D.
ax=fig.add_subplot(g[2,:3]);progression(ax,C[0],None,True);label(ax,'D');ax.set_title('Interaction progression',fontsize=8)
ax=fig.add_subplot(g[2,3:6]);d=t[(t.combination==C[0])&(t.fibroblast=='S2')&(t.inflammation=='infl17')].set_index('model'); rows=[('S2: M2','C','sig',sc[0]),('S2: M4','D','sig',sc[0]),('Inflammation + Mayo','B','infl','#C65C42'),('Inflammation + S2','D','infl','#C65C42')];
for i,(lab,k,f,col) in enumerate(rows):
 r=d.loc[k];y=3-i;v=r[f+'_interaction_or'];lo=r[f+'_interaction_ci_low'];hi=r[f+'_interaction_ci_high'];ax.errorbar(v,y,xerr=[[v-lo],[hi-v]],fmt='o',ms=4,capsize=2,color=col);ax.text(.03,y+.19,lab,transform=ax.get_yaxis_transform(),fontsize=6,va='bottom')
ax.set_yticks([]);ax.set_ylim(-.5,3.8);logaxis(ax,'x',(.15,4),[.2,.5,1,2,4]);ax.axvline(1,color='.5',ls='--',lw=.6);ax.set_xlabel('Interaction OR');ax.set_title('Separate / joint',fontsize=8)
for i,mod in enumerate(['M0','M4']):
 ax=fig.add_subplot(g[3,6*i:6*i+6]);curves(ax,C[0],'S2',[mod]);ax.set_ylim(0,55);ax.set_title(mod); 
 if i==0:label(ax,'E');ax.legend(loc='upper right')
ax=fig.add_subplot(g[4,:5]);label(ax,'F');curves(ax,C[0],'S2',['M0','M4'],True);ax.legend(loc='upper right');ax.set_title('Absolute treatment benefit')
ax=fig.add_subplot(g[4,7:]);label(ax,'G');y=0;ys=[];labs=[]
for i,c in enumerate(C):
 for j,s in enumerate(S):
  d=sel(c,s);ys.append(y);labs.append('Generic FB' if j else ['UNIFI MH','UNIFI remission','PURSUIT response','ACT1 response'][i]+'\n'+s)
  for mod,col,off,mk in [('M0','#9295A3',-.16,'o'),('M4','#C06B86',.16,'s')]:
   z=d[d.model==mod];
   if len(z):r=z.iloc[0];v=r.or_interaction;ax.errorbar(v,y+off,xerr=[[v-r.ci_low_interaction],[r.ci_high_interaction-v]],fmt=mk,color=col,ms=3,lw=.8,capsize=1.5)
  y+=1
 y+=.65
ax.set_yticks(ys,labs,fontsize=6);ax.invert_yaxis();ax.axvline(1,color='.5',ls='--',lw=.6);ax.set_xscale('log');ax.set_xlabel('Interaction OR');ax.plot([],[],'o',color='#9295A3',label='M0');ax.plot([],[],'s',color='#C06B86',label='M4');ax.legend(loc='upper center',bbox_to_anchor=(.5,1.19),ncol=2);ax.set_title('All endpoints',pad=26);ax.xaxis.set_minor_locator(NullLocator());lo,hi=ax.get_xlim();ticks=[v for v in [.01,.025,.05,.1,.2,.5,1,2,5,10,20,50,100] if lo<=v<=hi];ax.set_xticks(ticks,[str(v) for v in ticks]);
fig.text(.5,.985,'UNIFI mucosal healing (B–F)',fontsize=8,va='top',ha='center');save(fig,'Figure_5_combined')
