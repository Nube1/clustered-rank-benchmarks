"""Prespecified 4-predictor logistic audit of mapped substitutions (aggregate outputs).
All preprocessing in train folds, fixed C=1 (no tuning); residue grouping.
The full and CV fits use identical learning rules, not identical train sizes.
The global-label reference assumes item exchangeability; no claim of clinical validation.
"""
from pathlib import Path
import json,argparse
import pandas as pd,numpy as np
from sklearn.model_selection import GroupKFold
from analysis import model,auc,SEED,mc_interval
COLS=['AlphaMissense','REVEL','BLOSUM_damage','pLDDT']
def eval_model(X,y,g,full=True):
    o=np.full(len(y),np.nan);fixed=X[:,0];num=den=base=0.
    for tr,te in GroupKFold(10).split(X,y,g):
        if len(np.unique(y[tr]))!=2:raise ValueError('Training has one class')
        assert not set(g[tr])&set(g[te])
        s=model().fit(X[tr],y[tr]).predict_proba(X[te])[:,1]; o[te]=s
        w=y[te].sum()*(len(te)-y[te].sum())
        if w:
            num+=auc(y[te],s)*w;base+=auc(y[te],fixed[te])*w;den+=w
    assert np.isfinite(o).all() and den>0
    cv=auc(y,o); wf=num/den; f=auc(y,fixed)
    r=dict(grouped_cv=cv,grouped_within_fold=wf,fixed=f,fixed_within_fold=base/den,
           paired_difference=cv-f,within_fold_difference=wf-base/den)
    if full:
        app=auc(y,model().fit(X,y).predict_proba(X)[:,1])
        r.update(apparent=app,apparent_minus_cv=app-cv)
    return r
def run(d,seed,B,Bboot):
    rng=np.random.default_rng(seed);X=d[COLS].to_numpy(float);y=d.label.to_numpy(int);g=d.pos.to_numpy(int)
    obs=eval_model(X,y,g);keys=np.unique(g);ix={i:np.flatnonzero(g==i) for i in keys}
    null=[eval_model(X,rng.permutation(y),g,False)['grouped_cv'] for _ in range(B)]
    hit=int(sum(x>=obs['grouped_cv']-1e-12 for x in null))
    draws=[]
    for _ in range(Bboot):
        j=np.concatenate([ix[k] for k in rng.choice(keys,len(keys),replace=True)])
        draws.append(eval_model(X[j],y[j],g[j]))
    ci={k:np.quantile([v[k] for v in draws],[.025,.975]).tolist() for k in obs}
    return dict(observed=obs,bootstrap_ci=ci,bootstrap_B=Bboot,
                null=dict(B=B,hits=hit,mean=float(np.mean(null)),sd=float(np.std(null,ddof=1)),interval=np.quantile(null,[.025,.975]).tolist(),p=(1+hit)/(1+B),mc_ci=mc_interval(hit,B)))
def main():
    ap=argparse.ArgumentParser();ap.add_argument('mapped_csv');ap.add_argument('output');ap.add_argument('--permutations',type=int,default=999);ap.add_argument('--bootstrap',type=int,default=499);a=ap.parse_args()
    p=pd.read_csv(a.mapped_csv);p=p[(p.dataset=='CDC')&~p.mild_flag.eq(True)].dropna(subset=COLS)
    out={}
    for gene in ['F8','F9']:
        print('run',gene,flush=True);out[gene]=run(p[p.gene==gene],SEED+int(gene[1:]),a.permutations,a.bootstrap)
    Path(a.output).write_text(json.dumps(out,indent=2))
if __name__=='__main__':main()
