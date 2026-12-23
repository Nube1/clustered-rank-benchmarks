"""Reproduce revision using supplied aggregates; synthetic analyses are not clinical data."""
from pathlib import Path
from itertools import combinations
from collections import Counter
import json, math, os
import numpy as np
import pandas as pd
from scipy.stats import rankdata, norm, t, binom, hypergeom, beta, chi2
from scipy.integrate import quad
from scipy.special import expit
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import GroupKFold, KFold
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
P=Path(__file__).resolve().parent
SEED=20261223
def auc(y,s):
    y=np.asarray(y,dtype=bool); s=np.asarray(s)
    if not np.isfinite(s).all() or not y.any() or y.all(): return np.nan
    return float((rankdata(s)[y].sum()-y.sum()*(y.sum()+1)/2)/(y.sum()*(~y).sum()))
def ceiling(a,b):
    a=np.asarray(a,dtype=np.int64); b=np.asarray(b,dtype=np.int64)
    assert (a+b>0).all()
    T=a.sum()*b.sum()
    if not T: return np.nan
    ix=np.argsort(-a/(a+b),kind='stable')
    a,b=a[ix],b[ix]
    return float((np.dot(a,b.sum()-np.cumsum(b))+.5*np.dot(a,b))/T)
def singleton_excess(N,S):
    return (S*(S-1)/2+S*(N-S))/(N*(N-1))
def pair_null(N,K,u,v):
    """E|v A-u B| under fixed margins, using two successive hypergeom draws."""
    a=np.arange(max(0,K-(N-u)),min(u,K)+1)
    total=0.
    for x,pa in zip(a,hypergeom.pmf(a,N,K,u)):
        b=np.arange(max(0,K-x-(N-u-v)),min(v,K-x)+1)
        total+=pa*np.dot(hypergeom.pmf(b,N-u,K-x,v),abs(v*x-u*b))
    return float(total)
def exact_null(sizes,K):
    N=sum(sizes); counts=Counter(sizes); out=0.
    for u in counts:
        for v in counts:
            if v<u: continue
            mult=counts[u]*counts[v] if u!=v else counts[u]*(counts[u]-1)//2
            if mult: out+=mult*pair_null(N,K,u,v)
    return .5+out/(2*K*(N-K))
def equal_limit(m,p):
    k=np.arange(m+1); w=binom.pmf(k,m,p)
    return .5+np.sum(np.outer(w,w)*abs(k[:,None]-k))/(4*m*p*(1-p))
def lda_exact(q,n1,n0):
    c=1/n1+1/n0
    return 1. if c==2 else float(t.cdf(np.sqrt(q*c/(2-c)),q))
def lda_approx(q,n1,n0):
    return float(norm.cdf(np.sqrt(q*(1/n1+1/n0)/2)))
def mc_interval(b,B):
    return [float(beta.ppf(.025,b,B-b+1)) if b else 0.,float(beta.ppf(.975,b+1,B-b)) if b<B else 1.]
def profile(N,R,S,kind):
    # Deliberately synthetic: same known margins, unknown distribution among non-singletons.
    a=np.full(R-S,2,dtype=int); extra=N-S-a.sum()
    if kind=='spread':
        for j in range(extra): a[j%len(a)]+=1
    else:
        for j in range(extra): a[j//17]+=1  # cap at 19 possible substitutions per residue
    return np.r_[np.ones(S,dtype=int),a]
def draw_power(sizes,K,seed):
    rng=np.random.default_rng(seed); N=sum(sizes); g=np.repeat(np.arange(len(sizes)),sizes)
    def stat(rho):
        latent=np.sqrt(rho)*rng.normal(size=len(sizes))[g]+np.sqrt(1-rho)*rng.normal(size=N)
        y=np.zeros(N,dtype=int); y[np.argpartition(latent,-K)[-K:]]=1
        a=np.bincount(g,weights=y,minlength=len(sizes)).astype(int)
        return ceiling(a,sizes-a)
    B=4000; null=np.array([stat(0) for _ in range(B)])
    rows=[]
    for rho in [0,.1,.25,.5,.75]:
        vals=[stat(rho) for _ in range(600)]
        p=[(1+np.count_nonzero(null>=x))/(1+B) for x in vals]
        k=int(np.count_nonzero(np.array(p)<=.05))
        rows.append(dict(rho=rho,power=k/600,ci=mc_interval(k,600),mean=float(np.mean(vals))))
    return dict(histogram=dict(Counter(map(int,sizes))),exact_mean=exact_null(sizes.tolist(),K),
                simulated_mean=float(null.mean()),null_sd=float(null.std(ddof=1)),rows=rows)
def aggregates():
    d=json.loads((P/'inputs/maths_numbers.json').read_text())
    fixed=pd.read_csv(P/'inputs/paired_predictor_benchmark_v1.csv')
    within=pd.read_csv(P/'inputs/within_position.csv')
    cv=pd.read_csv(P/'inputs/model_cross_validation.csv')
    out={}
    for j,g in enumerate(['F8','F9']):
        c=d['cohort'][g]; z=d['thetamax_null'][g]; N=c['Np']+c['Nm']; S=round(z['R']*z['frac_singleton'])
        f=fixed[(fixed.group==f'CDC_{g}_severe_vs_moderate')&(fixed.score=='AlphaMissense')].iloc[0]
        w=within[(within.gene==g)&(within.endpoint=='severe_vs_moderate')&(within.score=='AlphaMissense')].iloc[0]
        v=cv[(cv.gene==g)&(cv.feature_set=='combined')].iloc[0]
        assert f.n==N and f.positive==c['Np'] and f.residues==z['R'] and w.opposite_label_pairs==c['W']
        assert abs(f.AUROC-c['pooled'])<1e-12 and abs(z['observed']-c['exactmax'])<1e-12
        # Exact twice-valued pair win sums recovered from full-precision aggregates.
        U2=round(2*c['T']*c['pooled']); B2=round(2*(c['T']-c['W'])*c['between'])
        assert abs(U2-2*c['T']*c['pooled'])<1e-7 and abs(B2-2*(c['T']-c['W'])*c['between'])<1e-7
        wp=(U2-B2)/(2*c['W'])
        hit=round(z['pval']*2001-1); se=singleton_excess(N,S)
        r=dict(**c,**z,N=N,S=S,within_equal=float(w.mean_residue_AUC),within_ci=[w.lcl,w.ucl],
               within_pair=wp,pooled_ci=[f.lcl,f.ucl],pooled_boot=int(f.valid_bootstraps),
               p_hits=hit,p_mc_ci=mc_interval(hit,2000),single_excess=se,other_excess=z['null_mean']-.5-se,
               fit_app=v.in_sample,fit_cv=v.CV_AUROC,fit_ci=[v.lo,v.hi],fit_gap=round(v.in_sample-v.CV_AUROC,3),
               fit_loo=v.leave_one_residue_out,fit_permuted=v.permuted_label_CV,
               lda_exact=lda_exact(17,c['Np'],c['Nm']),lda_proxy=lda_approx(17,c['Np'],c['Nm']))
        r['profiles']={kind:draw_power(profile(N,z['R'],S,kind),c['Np'],SEED+100*j+k) for k,kind in enumerate(['spread','concentrated'])}
        out[g]=r
    return out
def model(): return make_pipeline(StandardScaler(),LogisticRegression(C=1,max_iter=1000))
def simulate_lda():
    original=json.loads((P/'inputs/maths_numbers.json').read_text())['nulllaw']; out=[]
    for i,r in enumerate(original):
        q,n1,n0=[r[k] for k in ['q','n1','n0']]; rng=np.random.default_rng(SEED+i)
        y=np.r_[np.ones(n1,dtype=int),np.zeros(n0,dtype=int)]
        vals=[]
        for _ in range(100):
            X=rng.normal(size=(len(y),q)); D=X[y==1].mean(0)-X[y==0].mean(0)
            app=auc(y,X@D)
            log=auc(y,make_pipeline(StandardScaler(),LogisticRegression(C=1e6,max_iter=3000)).fit(X,y).decision_function(X))
            vals.append([app,log])
        v=np.array(vals)
        out.append(dict(q=q,n1=n1,n0=n0,exact=lda_exact(q,n1,n0),approx=lda_approx(q,n1,n0),
                        lda=float(v[:,0].mean()),lda_se=float(v[:,0].std(ddof=1)/10),
                        logistic=float(v[:,1].mean()),logistic_se=float(v[:,1].std(ddof=1)/10)))
    return out
def pop_auc(b):
    # X~N(0,1), Y|X~Bernoulli(expit(b X)); P(Y=1)=1/2
    if b==0:return .5
    def outer(x):
        inner=quad(lambda z: 2*norm.pdf(z)*expit(-b*z),-10,x,epsabs=1e-9)[0]
        return 2*norm.pdf(x)*expit(b*x)*inner
    return quad(outer,-10,10,epsabs=1e-8)[0]
def weighted_boot(y,x,g,rng,B,cluster):
    ix=np.argsort(x); y=y[ix]; g=g[ix]; n=len(y)
    # continuous scores; bootstrap repeats same original item, never opposite-label ties
    if cluster:
        R=int(g.max())+1; w=rng.multinomial(R,np.ones(R)/R,B)[:,g]
    else: w=rng.multinomial(n,np.ones(n)/n,B)
    pos=w*y; neg=w*(1-y)
    den=pos.sum(1)*neg.sum(1); ok=den>0
    v=(pos*np.cumsum(neg,axis=1)).sum(1)[ok]/den[ok]
    return (np.quantile(v,[.025,.975]) if len(v)>=.95*B else [np.nan,np.nan]),len(v)
def simulate_coverage():
    true=pop_auc(1.); out=[]
    for tau in [.0,.6,.9]:
      for m in [2,8,32]:
        rng=np.random.default_rng(SEED+round(tau*100)+m); R=round(400/m)
        hits=np.zeros(2,dtype=int); valid=np.zeros(2,dtype=int); paired=[]; B=499; reps=400
        for _ in range(reps):
            sizes=1+rng.poisson(m-1,R); g=np.repeat(np.arange(R),sizes); n=len(g)
            x=np.sqrt(tau)*rng.normal(size=R)[g]+np.sqrt(1-tau)*rng.normal(size=n)
            y=(rng.random(n)<expit(x)).astype(int); both=[]
            for i,c in enumerate([False,True]):
                interval,k=weighted_boot(y,x,g,rng,B,c); good=np.isfinite(interval).all()
                hit=int(good and interval[0]<=true<=interval[1]); valid[i]+=good; hits[i]+=hit; both.append(hit)
            paired.append(both[1]-both[0])
        out.append(dict(tau=tau,m=m,R=R,true=true,reps=reps,B=B,naive=hits[0]/reps,cluster=hits[1]/reps,
                        naive_ci=mc_interval(hits[0],reps),cluster_ci=mc_interval(hits[1],reps),
                        valid=valid.tolist(),difference_se=float(np.std(paired,ddof=1)/np.sqrt(reps))))
    return out
def draw_design(rng,q,b,R=200,m=2):
    g=np.repeat(np.arange(R),1+rng.poisson(m-1,R)); n=len(g); qr=max(2,q//2)
    X=np.c_[rng.normal(size=(R,qr))[g],rng.normal(size=(n,q-qr))]
    y=(rng.random(n)<expit(b*X[:,:2].sum(1))).astype(int)
    return g,X,y
def cv_scores(X,y,g,group,seed):
    sp=GroupKFold(10).split(X,y,g) if group else KFold(10,shuffle=True,random_state=seed).split(X)
    o=np.full(len(y),np.nan); num=0.; den=0
    for tr,te in sp:
        assert len(np.unique(y[tr]))==2
        s=model().fit(X[tr],y[tr]).decision_function(X[te]); o[te]=s
        w=int(y[te].sum()*(len(te)-y[te].sum()))
        if w: num+=w*auc(y[te],s); den+=w
    return auc(y,o),num/den
def simulate_cv():
    out=[]
    for q in [4,17,80]:
      for b in [0,.1,.9]:
        rng=np.random.default_rng(SEED+q+round(b*1000)); vals=[]
        for rep in range(48):
            g,X,y=draw_design(rng,q,b)
            fit=model().fit(X,y)
            h,Z,z=draw_design(rng,q,b,R=1200)
            ug,uf=cv_scores(X,y,g,False,rep); gr,gf=cv_scores(X,y,g,True,rep)
            ap=auc(y,fit.decision_function(X)); test=auc(z,fit.decision_function(Z))
            vals.append([len(y),q/len(y),ap,ug,gr,uf,gf,test,ap-gr,ug-gr])
        a=np.array(vals); keys=['n','q_over_n','apparent','ungrouped','grouped','ungrouped_fold','grouped_fold','test','optimism','leakage']
        r=dict(zip(keys,a.mean(0))); r.update(q=q,beta=b,oracle=pop_auc(b*np.sqrt(2)),reps=len(a))
        r['se']=dict(zip(keys,a.std(0,ddof=1)/np.sqrt(len(a)))); out.append(r)
    return out
def leakage_demo():
    # ID-only memorization, two items per cluster, perfectly correlated labels.
    rng=np.random.default_rng(SEED); out=[]
    for rep in range(200):
        g=np.repeat(np.arange(200),2); y=np.repeat(rng.integers(0,2,200),2)
        row=[]
        for grouped in [False,True]:
            sp=GroupKFold(10).split(g,y,g) if grouped else KFold(10,shuffle=True,random_state=rep).split(g)
            o=np.full(len(y),.5)
            for tr,te in sp:
                lookup=dict(zip(g[tr],y[tr])); o[te]=[lookup.get(k,.5) for k in g[te]]
            row.append(auc(y,o))
        out.append(row)
    a=np.array(out); return dict(ungrouped=float(a[:,0].mean()),grouped=float(a[:,1].mean()),reps=len(a))
def dump(name,x,output):
    (output/f'{name}.json').write_text(json.dumps(x,indent=2,allow_nan=False))
def run(output=P/'results'):
    output=Path(output)
    output.mkdir(parents=True,exist_ok=True)
    for name,func in [('cohorts',aggregates),('lda',simulate_lda),('coverage',simulate_coverage),('cv',simulate_cv),('leakage',leakage_demo)]:
        print(name,flush=True); dump(name,func(),output)
    print('done',flush=True)
if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output-dir',type=Path,default=P/'results')
    args=parser.parse_args()
    run(args.output_dir)
