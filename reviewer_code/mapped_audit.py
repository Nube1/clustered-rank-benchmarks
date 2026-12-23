"""Aggregate-only actual-cohort audit of original matched_benchmark_variants.csv.
No row-level data or residue identities are written. Run only with authorised file.
"""
import argparse,json,hashlib
from pathlib import Path
from collections import Counter
import numpy as np,pandas as pd
from scipy.stats import rankdata
from analysis import ceiling,auc,exact_null,mc_interval,draw_power,SEED
def summarize(x,obs):
    x=np.asarray(x);b=int(np.count_nonzero(x>=obs-1e-12)); B=len(x)
    return dict(observed=float(obs),mean=float(x.mean()),sd=float(x.std(ddof=1)),interval=np.quantile(x,[.025,.975]).tolist(),B=B,hits=b,p=(1+b)/(1+B),mc_ci=mc_interval(b,B))
def run(d,gene,B,bootB):
    rng=np.random.default_rng(SEED+int(gene[1:]))
    y=d.label.to_numpy(int); x=d.AlphaMissense.to_numpy(float)
    assert len(set(d.mutation))==len(d) and np.isfinite(x).all() and set(y)=={0,1}
    pos=d.mutation.str.extract(r'(\d+)')[0].astype(int).to_numpy()
    assert np.array_equal(pos,d.pos.to_numpy(int))
    _,g=np.unique(pos,return_inverse=True);sizes=np.bincount(g);N=len(y);K=int(y.sum());T=K*(N-K);R=len(sizes)
    groups=[np.flatnonzero(g==r) for r in range(R)]
    a=np.bincount(g,weights=y,minlength=R).astype(int);w=a*(sizes-a);W=int(w.sum())
    # Fixed-score global null: rank-sum statistic; joint maximum computed from identical permuted labels.
    ranks=rankdata(x); offset=K*(K+1)/2; c_null=np.empty(B); s_null=np.empty(B)
    obs=ceiling(a,sizes-a); f=auc(y,x); within=np.zeros(R)
    for r,ix in enumerate(groups):
        if w[r]:within[r]=auc(y[ix],x[ix])
    mixed=w>0;wm=float(within[mixed].mean());wp=float(np.dot(w,within)/W)
    for i in range(B):
        yp=rng.permutation(y);ap=np.bincount(g,weights=yp,minlength=R).astype(int)
        c_null[i]=ceiling(ap,sizes-ap);s_null[i]=(np.dot(ranks,yp)-offset)/T
    # Conditional within-cluster exchangeability; preserve each observed label count.
    # Assign positive labels to the a_r lowest ranks of iid continuous random keys.
    cw=np.zeros(B);pw=np.zeros(B)
    for r,ix in enumerate(groups):
        if not w[r]:continue
        k=int(a[r]);n=len(ix);rr=rankdata(x[ix]); z=rng.random((B,n))
        pick=np.argpartition(z,k-1,axis=1)[:,:k]
        val=(rr[pick].sum(1)-k*(k+1)/2)/w[r]
        cw+=val/int(mixed.sum());pw+=val*w[r]/W
    # Cluster bootstrap: multiplicity-weighted AUROC with exact tie credit.
    # Each selected cluster copy is a distinct bootstrap cluster.
    unique,ixscore=np.unique(x,return_inverse=True);S=len(unique)
    # Precompute per cluster, per score-bin positive/negative counts.
    P=np.zeros((R,S),dtype=np.int64);Q=P.copy()
    np.add.at(P,(g[y==1],ixscore[y==1]),1);np.add.at(Q,(g[y==0],ixscore[y==0]),1)
    vals=[]
    for lo in range(0,bootB,100):
        batch=min(100,bootB-lo);b=rng.multinomial(R,np.full(R,1/R),size=batch)
        pp=b@P;nn=b@Q;tt=pp.sum(1)*nn.sum(1);ww=b@w
        pool=((pp*(np.cumsum(nn,axis=1)-.5*nn)).sum(1)/tt)
        pair=(b@(w*within))/ww
        equal=(b@within)/(b@mixed.astype(int))
        between=(tt*pool-ww*pair)/(tt-ww)
        vals.extend(np.c_[pool,equal,pair,between].tolist())
    vals=np.array(vals);assert np.isfinite(vals).all()
    boot={q:np.quantile(vals[:,j],[.025,.975]).tolist() for j,q in enumerate(['pooled','within_equal','within_pair','between'])}
    boot['B']=bootB
    hist=dict(sorted(Counter(map(int,sizes)).items()))
    return dict(N=N,K=K,R=R,W=W,mixed=int(mixed.sum()),sizes=hist,ceiling=summarize(c_null,obs),
                exact_null_mean=exact_null(sizes.tolist(),K),score_global=summarize(s_null,f),
                score_within_equal=summarize(cw,wm),score_within_pair=summarize(pw,wp),
                point=dict(pooled=f,within_equal=wm,within_pair=wp,between=(T*f-W*wp)/(T-W)),
                bootstrap=boot,power=draw_power(sizes,K,SEED+800+int(gene[1:])))
def main():
    a=argparse.ArgumentParser();a.add_argument('mapped_csv');a.add_argument('output');a.add_argument('--permutations',type=int,default=19999);a.add_argument('--bootstrap',type=int,default=4999);args=a.parse_args()
    path=Path(args.mapped_csv);d=pd.read_csv(path)
    d=d[(d.dataset=='CDC')&~d.mild_flag.eq(True)].dropna(subset=['AlphaMissense','REVEL','pLDDT','BLOSUM_damage']).copy()
    out=dict(source_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),source='archived v1.0.0 matched substitution table')
    archived=json.loads((Path(__file__).parent/'inputs/maths_numbers.json').read_text())
    for gene in ['F8','F9']:
        print('Running',gene,flush=True)
        r=run(d[d.gene==gene],gene,args.permutations,args.bootstrap);c=archived['cohort'][gene]
        assert (r['N'],r['K'],r['W'],r['R'])==(c['Np']+c['Nm'],c['Np'],c['W'],archived['thetamax_null'][gene]['R'])
        assert abs(r['point']['pooled']-c['pooled'])<1e-12
        assert abs(r['point']['between']-c['between'])<1e-12
        assert abs(r['ceiling']['observed']-c['exactmax'])<1e-12
        out[gene]=r
    Path(args.output).write_text(json.dumps(out,indent=2))
if __name__=='__main__':main()
