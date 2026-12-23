"""Finite-sample diagnostics; exact aggregate moments and conditional nulls.
No row identifiers or prediction vectors are exported."""
from collections import Counter
from itertools import combinations, combinations_with_replacement, product
from math import comb, prod, sqrt
from pathlib import Path
import argparse, json
import numpy as np
from scipy.special import gammaln
from scipy.stats import rankdata, norm
from sklearn.model_selection import GroupKFold
from analysis import ceiling, auc, exact_null, pair_null, model, mc_interval, SEED
from source_contract import read_archive, PREDICTORS, SOURCE_SHA256

def moment_hist(sizes,K):
    """E sum of edge contrasts, E square from 2,3,4-vertex motifs."""
    h=Counter(map(int,sizes));N=sum(sizes);T=K*(N-K)
    e1=e2=0.; contrib={}
    def logc(n,k):
        k=np.asarray(k); valid=(k>=0)&(k<=n)
        z=np.full(k.shape,-np.inf)
        z[valid]=gammaln(n+1)-gammaln(k[valid]+1)-gammaln(n-k[valid]+1)
        return z
    for l in (2,3,4):
        for shape in combinations_with_replacement(sorted(h),l):
            mult=prod(comb(h[k],v) for k,v in Counter(shape).items())
            if not mult:continue
            x=np.indices(tuple(m+1 for m in shape)).reshape(l,-1)
            logs=sum(logc(m,x[i]) for i,m in enumerate(shape))+logc(N-sum(shape),K-x.sum(axis=0))-logc(N,np.array(K))
            p=np.exp(logs)
            d=lambda i,j:abs(shape[j]*x[i]-shape[i]*x[j])
            if l==2:
                mu=float(p@d(0,1))*mult;e1+=mu;e2+=float(p@(d(0,1)**2))*mult
                contrib[f"{shape[0]},{shape[1]}"]=mu/(2*T)
            elif l==3:
                v=d(0,1)*d(0,2)+d(0,1)*d(1,2)+d(0,2)*d(1,2)
                e2+=2*mult*float(p@v)
            else:
                v=d(0,1)*d(2,3)+d(0,2)*d(1,3)+d(0,3)*d(1,2)
                e2+=2*mult*float(p@v)
    var=max(0.,(e2-e1*e1)/(4*T*T))
    return dict(mean=.5+e1/(2*T),variance=var,sd=sqrt(var),size_pair_contribution=contrib)

def exact_within_pair(y,s,g):
    """Exact one-sided conditional tail of doubled Mann–Whitney sum.
    Convolve integer multiplicities, including tie credit."""
    pmf=[1];obs=0;W=0
    for k in np.unique(g):
        yy=y[g==k];ss=s[g==k];a=int(yy.sum());n=len(yy);w=a*(n-a)
        if not w:continue
        r=np.rint(2*rankdata(ss)).astype(int)
        offset=a*(a+1);u=int(r[yy==1].sum()-offset)
        obs+=u;W+=w;counts=[0]*(2*w+1)
        for pick in combinations(range(n),a):
            counts[sum(int(r[i]) for i in pick)-offset]+=1
        out=[0]*(len(pmf)+len(counts)-1)
        for i,v in enumerate(pmf):
            if v:
                for j,c in enumerate(counts):
                    if c:out[i+j]+=v*c
        pmf=out
    if not W:return None
    total=sum(pmf); tail=sum(pmf[obs:])
    return dict(W=W,observed=obs/(2*W),p=tail/total,variance=sum(((i-W)/(2*W))**2*v/total for i,v in enumerate(pmf)))

def holm(p):
    order=sorted(p,key=p.get);out={};last=0
    for j,k in enumerate(order):
        last=max(last,min(1.,(len(p)-j)*p[k]));out[k]=last
    return out

def summary(null,obs):
    null=np.asarray(null);b=int(np.count_nonzero(null>=obs-1e-12));B=len(null)
    return dict(observed=float(obs),mean=float(null.mean()),sd=float(null.std(ddof=1)),p=(1+b)/(B+1),B=B,hits=b,mc_ci=mc_interval(b,B))

def pair_indices(y,g):
    p=np.flatnonzero(y==1);q=np.flatnonzero(y==0)
    i=np.repeat(p,len(q));j=np.tile(q,len(p));same=g[i]==g[j]
    return i,j,same

def hscore(s,i,j):
    return (s[i]>s[j]).astype(float)+.5*(s[i]==s[j])

def cv_predictions(X,y,g,splits):
    o=np.empty(len(y)); intercept=np.empty(len(y));f=np.empty(len(y),int)
    for k,(tr,te) in enumerate(splits):
        assert not np.intersect1d(g[tr],g[te]).size
        o[te]=model().fit(X[tr],y[tr]).predict_proba(X[te])[:,1]
        intercept[te]=y[tr].mean();f[te]=k
    return o,intercept,f

def partitions(y,s,g,f):
    i,j,same=pair_indices(y,g);wf=f[i]==f[j];h=hscore(s,i,j)
    assert not np.any(same&~wf)
    groups=[same,wf&~same,~wf];n=[int(x.sum()) for x in groups]
    v=[float(h[z].mean()) if z.any() else None for z in groups]
    wf_auc=float(h[wf].mean()) if wf.any() else None
    return dict(count=n,auc=v,pooled=float(h.mean()),within_fold=wf_auc,within_fold_pairs=int(wf.sum()))

def within_fast(y,s,g):
    i,j,same=pair_indices(y,g);i=i[same];j=j[same]
    if not len(i):return None,None
    h=hscore(s,i,j);_,ix=np.unique(g[i],return_inverse=True)
    w=np.bincount(ix);v=np.bincount(ix,weights=h)
    return float(h.mean()),float(np.mean(v/w))

def clip_bounds(a,b):
    m=a+b;T=int(a.sum()*b.sum());W=int(a@b);R=len(a);p=a/m
    v=np.sum(m*(p-a.sum()/m.sum())**2)/m.sum()
    # Cauchy-Schwarz over distinct cluster pairs
    B=float(.5+np.sqrt((m.sum()**2-np.dot(m,m))/2*m.sum()**2*v)/(2*T))
    c=np.minimum(a,b); exact_loss=float((c.sum()**2-c@c)/(2*T))
    return dict(simple=1-W/(2*T),mixed_bound=1-W/(2*T)-exact_loss,gini_cauchy=min(1.,B))

def actual(d,gene,perms=19999,fitperms=399,boots=299):
    rng=np.random.default_rng(SEED+314+int(gene[1:]));X=d[PREDICTORS].to_numpy();y=d.label.to_numpy(int)
    _,g=np.unique(d.pos.to_numpy(),return_inverse=True);m=np.bincount(g);R=len(m);a=np.bincount(g,weights=y,minlength=R).astype(int);w=a*(m-a);N=len(y);K=int(y.sum())
    gg=[np.flatnonzero(g==i) for i in range(R)];size_item=m[g];strata=[np.flatnonzero(size_item==k) for k in sorted(set(m))]
    ns=m>1;obs=ceiling(a,m-a);obs_ns=ceiling(a[ns],m[ns]-a[ns]);mom=moment_hist(m.tolist(),K)
    null_ns=np.empty(perms);null_sz=np.empty(perms);size_null=np.empty(perms)
    def size_stat(yy):
        p=K/N
        return sum((yy[ix].sum()-len(ix)*p)**2/(len(ix)*p*(1-p)) for ix in strata)
    for t in range(perms):
        ap=np.bincount(g[ size_item>1],weights=rng.permutation(y[size_item>1]),minlength=R).astype(int)
        null_ns[t]=ceiling(ap[ns],m[ns]-ap[ns])
        yp=y.copy()
        for ix in strata:yp[ix]=rng.permutation(y[ix])
        ap=np.bincount(g,weights=yp,minlength=R).astype(int);null_sz[t]=ceiling(ap,m-ap)
        size_null[t]=size_stat(rng.permutation(y))
    spl=list(GroupKFold(10).split(X,y,g));pred,intercept,f=cv_predictions(X,y,g,spl);app=model().fit(X,y).predict_proba(X)[:,1]
    part={k:partitions(y,s,g,f) for k,s in [('fixed',X[:,0]),('apparent',app),('oof',pred),('intercept',intercept)]}
    wpos=w[w>0]
    ap=part['apparent'];oo=part['oof']
    gap=dict(apparent_to_apparent_wf=ap['pooled']-ap['within_fold'],apparent_wf_to_oof_wf=ap['within_fold']-oo['within_fold'],oof_wf_to_oof_pooled=oo['within_fold']-oo['pooled'])
    real_wp,real_we=within_fast(y,pred,g)
    glob=[];cond=[];boot=[];unique=[];train_sensitivity=[]
    for t in range(fitperms):
        yp=rng.permutation(y);op,ip,fp=cv_predictions(X,yp,g,spl);z=partitions(yp,op,g,fp)
        glob.append([z['pooled'],z['within_fold'],auc(yp,ip)])
        yp=y.copy()
        for ix in gg:
            if w[g[ix[0]]]>0:yp[ix]=rng.permutation(y[ix])
        op,_,_=cv_predictions(X,yp,g,spl);cond.append(within_fast(yp,op,g))
    for t in range(boots):
        js=rng.choice(R,R,replace=True);j=np.concatenate([gg[k] for k in js]);unique.append(len(set(js)))
        splb=list(GroupKFold(10).split(X[j],y[j],g[j]))
        op,_,_=cv_predictions(X[j],y[j],g[j],splb)
        copy_id=np.repeat(np.arange(R),m[js])
        boot.append([auc(y[j],op),*within_fast(y[j],op,copy_id)])
    for t in range(50):
        o=np.empty(N)
        for tr,te in spl:
            u=np.unique(g[tr]);s=rng.choice(u,max(2,round(.632*len(u))),replace=False)
            tr2=tr[np.isin(g[tr],s)]
            o[te]=model().fit(X[tr2],y[tr2]).predict_proba(X[te])[:,1]
        train_sensitivity.append(partitions(y,o,g,f)['within_fold'])
    gz=np.array(glob);cz=np.array(cond);bz=np.array(boot)
    return dict(N=N,K=K,R=R,profile=[{'size':int(k[0]),'positives':int(k[1]),'count':int(v)} for k,v in sorted(Counter(zip(m,a)).items())],
      mean_size=N/R,moments=mom,standardized_excess=(obs-mom['mean'])/mom['sd'],bounds=clip_bounds(a,m-a),
      size_stratum_counts=[{'size':int(size_item[ix[0]]),'items':len(ix),'positives':int(y[ix].sum())} for ix in strata],
      size_association=summary(size_null,size_stat(y)),stratified_max=summary(null_sz,obs),nonsingleton={**summary(null_ns,obs_ns),'exact_mean':exact_null(m[ns].tolist(),int(a[ns].sum())),'N':int(m[ns].sum()),'K':int(a[ns].sum()),'R':int(ns.sum())},
      pair_distribution={str(k):v for k,v in sorted(Counter(map(int,wpos)).items())},mixed=int(len(wpos)),W=int(w.sum()),kish=float(w.sum()**2/np.sum(w**2)),
      exact_fixed_within=exact_within_pair(y,X[:,0],g),partitions=part,gap=gap,
      oof_global={'pooled':summary(gz[:,0],oo['pooled']),'within_fold':summary(gz[:,1],oo['within_fold']),'intercept_pooled':summary(gz[:,2],part['intercept']['pooled'])},
      oof_conditional={'within_pair':summary(cz[:,0],real_wp),'within_equal':summary(cz[:,1],real_we)},
      oof_bootstrap={'B':boots,'pooled_mean':float(bz[:,0].mean()),'pooled_interval':np.quantile(bz[:,0],[.025,.975]).tolist(),'within_pair_interval':np.quantile(bz[:,1],[.025,.975]).tolist(),'within_equal_interval':np.quantile(bz[:,2],[.025,.975]).tolist(),'unique_mean':float(np.mean(unique)),'unique_expected':R*(1-(1-1/R)**R)},
      reduced_training={'B':len(train_sensitivity),'fraction':.632,'mean_within_fold':float(np.mean(train_sensitivity)),'full_within_fold':oo['within_fold'],'sd':float(np.std(train_sensitivity,ddof=1))})

def main():
    ap=argparse.ArgumentParser();ap.add_argument('mapped_csv',type=Path);ap.add_argument('output',type=Path);ap.add_argument('--perms',type=int,default=19999);ap.add_argument('--fitperms',type=int,default=399);ap.add_argument('--boots',type=int,default=299);args=ap.parse_args()
    d=read_archive(args.mapped_csv);out={'source_sha256':SOURCE_SHA256,'cohorts':{}}
    for gene in ('F8','F9'):
        print('extensions',gene,flush=True)
        out['cohorts'][gene]=actual(d[d.gene==gene],gene,args.perms,args.fitperms,args.boots)
    prev=json.loads((Path(__file__).parent/'results'/'actual_cohort_audit.json').read_text())
    p={f'{g}_global_max':prev[g]['ceiling']['p'] for g in ('F8','F9')}
    p.update({f'{g}_fixed_within_pair':out['cohorts'][g]['exact_fixed_within']['p'] for g in ('F8','F9')})
    p.update({f'{g}_fixed_within_equal':prev[g]['score_within_equal']['p'] for g in ('F8','F9')})
    out['holm_family']=dict(raw=p,adjusted=holm(p))
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
