"""Build anonymised journal tables and monochrome vector plots from aggregate outputs."""
import json, numpy as np
from pathlib import Path
import matplotlib.pyplot as plt
from math import comb
import argparse
BASE=Path(__file__).resolve().parent
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--results-dir',type=Path,default=BASE/'results')
parser.add_argument('--output-dir',type=Path,default=BASE.parent/'paper')
args=parser.parse_args()
R=args.results_dir.resolve(); O=args.output_dir.resolve()
O.mkdir(parents=True,exist_ok=True)
def load(n):return json.loads((R/(n+'.json')).read_text())
a=load('actual_cohort_audit'); f=load('actual_model_audit'); decomp=load('fitted_decomposition')['cohorts']; lda=load('lda'); cov=load('coverage'); cv=load('cv'); leak=load('leakage')
g=[a[k] for k in ('F8','F9')]; fits=[f[k] for k in ('F8','F9')]
fmt=lambda x,d=3:f'{x:.{d}f}'
ci=lambda x,d=3: '['+', '.join(fmt(z,d) for z in x)+']'
def table(n,cap,lab,cols,headers,rows):
    s=[r'\begin{table}[htbp]',r'\centering\small',r'\caption{'+cap+'}',r'\label{'+lab+'}',r'\begin{tabular}{'+cols+'}',r'\toprule',' & '.join(headers)+r' \\',r'\midrule']
    s+=[' & '.join(str(z) for z in row)+r' \\' for row in rows];s+=[r'\bottomrule',r'\end{tabular}',r'\end{table}']
    (O/(n+'.tex')).write_text('\n'.join(s)+'\n')
def row(lbl,fn):return [lbl,*[fn(x) for x in g]]
def single(x):
    S=x['sizes']['1'];N=x['N'];return (comb(S,2)+S*(N-S))/(N*(N-1))
rows=[row('Severe / moderate',lambda x:f"{x['K']} / {x['N']-x['K']}"),row('Residues / mixed residues',lambda x:f"{x['R']} / {x['mixed']}"),row('Cluster sizes 1--6 (counts)',lambda x:', '.join(str(x['sizes'][str(i)]) for i in range(1,7))),row('Opposite-class pairs $T$',lambda x:x['K']*(x['N']-x['K'])),row('Within-residue pairs $W$',lambda x:x['W']),row(r'$100W/T$ (\%)',lambda x:fmt(100*x['W']/(x['K']*(x['N']-x['K'])),3)),row('Label-adaptive bound',lambda x:fmt(1-x['W']/(2*x['K']*(x['N']-x['K'])),5)),row(r'Label-adaptive maximum $C_{\max}$',lambda x:fmt(x['ceiling']['observed'],5)),row('Exact null mean',lambda x:fmt(x['exact_null_mean'],5)),row('Monte Carlo null mean',lambda x:fmt(x['ceiling']['mean'],5)),row('Null SD (Monte Carlo)',lambda x:fmt(x['ceiling']['sd'],5)),row(r'Central 95\% null interval',lambda x:ci(x['ceiling']['interval'],4)),row('Excess over exact null mean',lambda x:fmt(x['ceiling']['observed']-x['exact_null_mean'],5)),row('Singleton contribution to null excess',lambda x:fmt(single(x),5)),row('Exceedances / 19,999',lambda x:x['ceiling']['hits']),row('Monte Carlo $p$',lambda x:fmt(x['ceiling']['p'],5)),row(r'95\% MC tail-probability interval',lambda x:ci(x['ceiling']['mc_ci'],4))]
table('cohort_table','Restricted cluster-level statistics from mapped substitutions. The exact null mean is evaluated at the actual histogram; permutation intervals describe null variability.','tab:cluster','lrr',['Quantity','F8','F9'],rows)
rows=[]
for label,k,pk in [('Pooled','pooled','score_global'),('Within: equal residue','within_equal','score_within_equal'),('Within: pair weighted','within_pair','score_within_pair'),('Between residues','between',None)]:
    rows.append(row(label,lambda x:fmt(x['point'][k],4)))
    rows.append(row(r'\quad 95\% residue-bootstrap CI',lambda x:ci(x['bootstrap'][k])))
    if pk:rows.append(row(r'\quad permutation $p$',lambda x:fmt(x[pk]['p'],5)))
table('score_table','AlphaMissense fixed-score estimates; 4,999 cluster bootstrap draws and 19,999 permutations. Pooled test uses global exchangeability; within tests condition on every residue class count. Nominal exploratory inference.','tab:score','lrr',['Quantity','F8','F9'],rows)
def fr(lbl,k,interval=False):
    return [lbl,*[(fmt(x['observed'][k],4)+(' '+ci(x['bootstrap_ci'][k]) if interval else '')) for x in fits]]
rows=[fr('Fixed AlphaMissense','fixed',True),fr('Four-score apparent','apparent',True),fr('Grouped pooled OOF','grouped_cv',True),fr('Grouped within-fold','grouped_within_fold',True),fr('Fixed within-fold','fixed_within_fold',True),fr('Apparent minus pooled OOF','apparent_minus_cv',True),fr('Pooled OOF minus fixed','paired_difference',True),fr('Within-fold minus fixed within-fold','within_fold_difference',True),['Refit global-null mean',*[fmt(x['null']['mean'],4) for x in fits]],['Refit global-null $p$',*[fmt(x['null']['p'],3) for x in fits]]]
table('fit_table',r'Exploratory fixed-penalty four-feature logistic model. Point estimates and bracketed 95\% percentile refitting-bootstrap sensitivity intervals (499 draws); global-label permutation null refits 999 times. Pooled and within-fold estimands differ.','tab:fit','lrr',['Quantity','F8','F9'],rows)
rows=[[fmt(v['rho'],2),fmt(v['power'],3)+' '+ci(v['ci']),fmt(g[1]['power']['rows'][j]['power'],3)+' '+ci(g[1]['power']['rows'][j]['ci'])] for j,v in enumerate(g[0]['power']['rows'])]
table('power_table',r'Rejection probability under the fixed-histogram synthetic latent correlation design (600 replicates per cell); 95\% Monte Carlo binomial intervals.','tab:power','rrr',[r'$\rho$','F8','F9'],rows)
rows=[[fmt(x['tau'],1),x['m'],x['R'],fmt(x['naive']),fmt(x['cluster']),fmt(x['difference_se'])] for x in cov]
table('coverage_table','Coverage of nominal 95\\% percentile intervals in the factorial simulation; denominator 400 per design, with all intervals valid. Last column is paired Monte Carlo SE of the difference.','tab:coverage','rrrrrr',['ICC','$\\bar m$','$R$','Item','Cluster','SE diff.'],rows)
rows=[[x['q'],fmt(x['beta'],1),fmt(x['oracle']),fmt(x['apparent']),fmt(x['ungrouped']),fmt(x['grouped']),fmt(x['grouped_fold']),fmt(x['test']),fmt(x['optimism'])] for x in cv]
table('cv_table','Factorial fitting simulation: means across the same 48 datasets per cell. OOF = pooled out-of-fold; WF = pair-weighted within-fold; test uses independent new clusters. Gap = apparent minus grouped OOF. Full paired SEs and ungrouped WF results are in the JSON.','tab:cv','rrrrrrrrr',['$q$','$\\beta$','Oracle','App.','Item OOF','Grp OOF','Grp WF','Test','Gap'],rows)
# Retained independent Gaussian simulation design grid (in aggregate outputs).
n=next(x for x in lda if x['q']==17 and x['n1']==250 and x['n0']==136)
m={'Nlda':fmt(n['exact'],4),'Nproxy':fmt(n['approx'],4),
   'LogErr':fmt(max(abs(x['logistic']-x['exact']) for x in lda),4),
   'LdaErr':fmt(max(abs(x['lda']-x['exact']) for x in lda),4),
   'BootTrue':fmt(cov[0]['true'],4),'LeakDemo':fmt(leak['ungrouped'],3),
   'GroupDemo':fmt(leak['grouped'],3)}
for gene,prefix in [('F8','F'),('F9','N')]:
    z=decomp[gene]['grouped_four_feature']
    m.update({prefix+'FitWithinPair':fmt(z['within_pair'],4),
              prefix+'FitWithinEqual':fmt(z['within_equal'],4),
              prefix+'FitBetween':fmt(z['between'],4),
              prefix+'FitMixed':str(z['mixed_residues'])})
(O/'numbers.tex').write_text('% Generated simulation summaries\n'+''.join('\\newcommand{\\'+k+'}{'+v+'}\n' for k,v in m.items()))
plt.rcParams.update({'font.size':9,'axes.labelsize':9,'legend.fontsize':8,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'savefig.bbox':'tight'})
colors=['#111111','#666666','#999999','#333333']
def save(fig,n):fig.savefig(O/(n+'.pdf'),metadata={'Author':'','Creator':'Matplotlib'});plt.close(fig)
fig,ax=plt.subplots(1,2,figsize=(8.3,3.5),layout='constrained')
for i,x in enumerate(g):
    z=x['exact_null_mean'];l,u=x['ceiling']['interval']
    ax[0].errorbar(i,z,yerr=[[z-l],[u-z]],fmt='o',capsize=4,color='black',label='Exact mean & central 95% null' if i==0 else None)
    ax[0].plot(i,x['ceiling']['observed'],'D',mfc='white',mec='black',ms=6,label='Observed maximum' if i==0 else None)
ax[0].set(xticks=[0,1],xticklabels=['F8','F9'],xlim=(-.45,1.45),ylim=(.87,.965),ylabel='Restricted maximum AUROC',title='A   Observed and null maximum')
ax[0].legend(frameon=False,loc='lower left',fontsize=7)
for i,x in enumerate(g):
    v=x['power']['rows']; p=np.array([r['power'] for r in v]); lo=np.array([r['ci'][0] for r in v]); hi=np.array([r['ci'][1] for r in v])
    ax[1].errorbar([r['rho'] for r in v],p,yerr=[p-lo,hi-p],marker=['o','s'][i],ls=['-','--'][i],color=colors[i],capsize=3,label=['F8','F9'][i])
ax[1].axhline(.05,ls=':',color='.5');ax[1].set(xlabel='Synthetic latent correlation',ylabel='Rejection rate',ylim=(0,1.04),title='B   Actual-histogram sensitivity');ax[1].legend(frameon=False,loc='lower right')
save(fig,'Figure1_Null_and_power')
# The original simulation designs remain unchanged; tables are already retained.
fig,ax=plt.subplots(figsize=(5.4,4.1),layout='constrained')
x=np.array([r['exact'] for r in lda])
for k,se,label,col,marker in [('lda','lda_se','Mean-difference rule',colors[0],'o'),('logistic','logistic_se','Logistic regression',colors[1],'^')]:
    ax.errorbar(x,[r[k] for r in lda],yerr=[1.96*r[se] for r in lda],fmt=marker,capsize=2,label=label,color=col,alpha=.8)
ax.plot([.53,.78],[.53,.78],color='.5',ls='--',label='Identity')
ax.set(xlim=(.53,.78),ylim=(.53,.78),xlabel='Exact mean-difference null expectation',ylabel='Monte Carlo mean apparent AUROC')
ax.legend(frameon=False,loc='upper left');save(fig,'Figure2_LDA')
fig,axs=plt.subplots(1,3,figsize=(8.4,3.1),sharey=True,layout='constrained')
for ax,tau in zip(axs,[0,.6,.9]):
    v=[r for r in cov if r['tau']==tau]
    for j,(k,mark,lbl) in enumerate([('naive','o','Item'),('cluster','s','Cluster')]):
        x=np.log2([r['m'] for r in v])+(-.08 if j==0 else .08); y=np.array([r[k] for r in v]); lo=np.array([r[k+'_ci'][0] for r in v]); hi=np.array([r[k+'_ci'][1] for r in v])
        ax.errorbar(x,y,yerr=[y-lo,hi-y],marker=mark,ls=['-','--'][j],capsize=2,color=colors[j],label=lbl)
    ax.axhline(.95,ls=':',color='.5'); ax.set(xticks=[1,3,5],xticklabels=['2','8','32'],xlabel='Mean cluster size',title=f'ICC = {tau:.1f}',ylim=(.65,1.01))
axs[0].set_ylabel('Empirical coverage');axs[-1].legend(frameon=False,loc='lower left');save(fig,'Figure3_Coverage')
fig,axs=plt.subplots(1,3,figsize=(8.4,3.25),sharey=True,layout='constrained')
for ax,b in zip(axs,[0,.1,.9]):
    v=[r for r in cv if r['beta']==b];x=[r['q_over_n'] for r in v]
    for j,(k,ls,mark,lbl) in enumerate([('apparent','-','o','Apparent'),('grouped','-','s','Grouped OOF'),('ungrouped','--','^','Item OOF'),('test','--','D','New-cluster test')]):
        ax.errorbar(x,[r[k] for r in v],yerr=[1.96*r['se'][k] for r in v],ls=ls,marker=mark,ms=3,capsize=2,color=colors[j],label=lbl)
    ax.axhline(v[0]['oracle'],ls=':',color='.2',label='Oracle')
    ax.set(xlabel='Mean q/n',title=f'Signal = {b:.1f}',ylim=(.44,.96))
axs[0].set_ylabel('AUROC');axs[2].legend(frameon=False,fontsize=6.5,loc='lower right');save(fig,'Figure4_CV')

from extension_tables import emit
emit(table, load, fmt, ci)
