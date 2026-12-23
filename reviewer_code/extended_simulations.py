"""Design-conditional power, model-grid inversion and covariance sensitivity.
Only aggregate histograms or aggregate (m,a) counts are used."""
import argparse,json
from pathlib import Path
import numpy as np
from scipy.stats import norm
from scipy.special import expit
from numpy.polynomial.hermite import hermgauss
from analysis import ceiling, auc, lda_exact, mc_interval, SEED
from extensions import holm

ROOT=Path(__file__).resolve().parent
def generate(sizes,K,rho,beta,B,rng):
    """Top-K thresholded latent Gaussian; size effect standardized by item count."""
    sizes=np.asarray(sizes,int);g=np.repeat(np.arange(len(sizes)),sizes)
    zz=np.log(sizes[g]);zz=(zz-zz.mean())/zz.std() if zz.std() else zz*0
    vals=np.empty(B)
    for i in range(B):
        L=np.sqrt(rho)*rng.normal(size=len(sizes))[g]+np.sqrt(1-rho)*rng.normal(size=len(g))+beta*zz
        ix=np.argpartition(L,-K)[-K:];a=np.bincount(g[ix],minlength=len(sizes))
        vals[i]=ceiling(a,sizes-a)
    return vals

def design(a,gene):
    rng=np.random.default_rng(SEED+741+int(gene[1:]))
    h=np.repeat([int(k) for k in a['sizes']],list(a['sizes'].values()));N=len(np.repeat(np.arange(len(h)),h));K=a['K']
    obs=a['ceiling']['observed'];rows=[];inversion=[]
    for f in (1,2,4):
        h2=np.tile(h,f);k2=K*f
        null=np.sort(generate(h2,k2,0,0,9999,rng));threshold_index=None
        # Exact Monte Carlo rank criterion relative to independently generated reference.
        for rho,beta in ((0,0),(.10,0),(.25,0),(0,.25),(0,.5),(.10,.25)):
            v=generate(h2,k2,rho,beta,1200,rng)
            p=(1+len(null)-np.searchsorted(null,v-1e-12,side='left'))/(len(null)+1)
            b=int(np.sum(p<=.05))
            rows.append(dict(multiplier=f,N=N*f,R=len(h2),rho=rho,beta=beta,reject=b/len(v),ci=mc_interval(b,len(v)),B=len(v),reference=len(null)))
    # Model-specific two-sided point-null inversion on a prespecified discrete grid.
    for rho in np.arange(0,1,.05):
        v=generate(h,K,float(rho),0,1999,rng)
        low=int(np.sum(v<=obs+1e-12));high=int(np.sum(v>=obs-1e-12))
        p=min(1.,2*min((1+low)/(len(v)+1),(1+high)/(len(v)+1)))
        inversion.append(dict(rho=round(float(rho),2),p=p,accept=p>.05,B=len(v),low_hits=low,high_hits=high))
    return dict(power=rows,inversion=inversion)

def coverage(profile,R,seed,B=400,boot=399):
    """Draw independent clusters from aggregate empirical (m,a) histogram.
    Given them, independent N(delta_m*y,1) errors plus arbitrary cluster offset.
    Exact equal-cluster and pair targets are analytically integrable."""
    rng=np.random.default_rng(seed);ms=np.array([z['size'] for z in profile]);aa=np.array([z['positives'] for z in profile])
    prob=np.array([z['count'] for z in profile],float);prob/=prob.sum()
    ww=aa*(ms-aa);mixed=ww>0
    out=[]
    for scenario in ('null','heterogeneous'):
        delta=np.zeros(len(ms)) if scenario=='null' else .2+.25*(ms-2)
        target=norm.cdf(delta/np.sqrt(2));true=np.array([np.sum(prob[mixed]*target[mixed])/prob[mixed].sum(),np.sum(prob*ww*target)/np.dot(prob,ww)])
        covers=np.zeros(2,int);valid=np.zeros(2,int);estimate=[];mean_mixed=[]
        for rep in range(B):
            z=rng.choice(len(ms),R,p=prob);ws=ww[z];take=ws>0;z=z[take];ws=ws[take];A=[]
            for typ in z:
                a=aa[typ];b=ms[typ]-a
                A.append(np.mean(rng.normal(delta[typ],1,(a,1))>rng.normal(0,1,(1,b))))
            if not len(A):continue
            A=np.asarray(A);n=len(A);mean_mixed.append(n)
            est=np.array([np.mean(A),np.dot(ws,A)/ws.sum()]);estimate.append(est)
            # IID resampling all R clusters, retain mixed clusters when present;
            # conditional on mixed count, each mixed cluster is equally likely.
            cnt=rng.multinomial(R,np.r_[np.full(n,1/R),1-n/R],size=boot)[:,:n]
            den=cnt.sum(1);denw=cnt@ws
            ok=(den>0)&(denw>0)
            if not ok.any():continue
            draws=np.c_[(cnt[ok]@A)/den[ok],(cnt[ok]@(A*ws))/denw[ok]]
            lo,hi=np.quantile(draws,[.025,.975],axis=0);covers+=(lo<=true)&(true<=hi);valid+=1
        out.append(dict(scenario=scenario,truth=true.tolist(),mean=np.mean(estimate,axis=0).tolist(),coverage=(covers/valid).tolist(),ci=[mc_interval(int(c),int(v)) for c,v in zip(covers,valid)],valid=valid.tolist(),B=B,boot=boot,mean_mixed=float(np.mean(mean_mixed))))
    return out

def binary_label_icc():
    x,w=hermgauss(50);p=w/np.sqrt(np.pi);out={}
    for tau in (0.,.6,.9):
        q=expit(np.sqrt(2*tau)*x[:,None]+np.sqrt(2*(1-tau))*x[None,:])@p
        out[str(tau)]=float(4*np.dot(p,(q-.5)**2))
    return out

def covariance_sensitivity(seed):
    rng=np.random.default_rng(seed);out=[]
    for n1,n0,q in ((200,200,5),(200,200,17),(200,200,40),(200,200,80),(250,136,17),(125,68,17)):
        y=np.r_[np.ones(n1,int),np.zeros(n0,int)];vals=[]
        for rep in range(100):
            X=rng.normal(size=(n1+n0,q));pos=X[:n1];neg=X[n1:];d=pos.mean(0)-neg.mean(0)
            E=np.r_[pos-pos.mean(0),neg-neg.mean(0)];S=E.T@E/(n1+n0-2)
            v=np.linalg.solve(S,d);v2=np.linalg.solve(.9*S+.1*np.eye(q),d)
            vals.append([auc(y,X@d),auc(y,X@v),auc(y,X@v2)])
        z=np.array(vals);out.append(dict(n1=n1,n0=n0,q=q,exact=lda_exact(q,n1,n0),mean=z.mean(0).tolist(),se=(z.std(0,ddof=1)/np.sqrt(len(z))).tolist(),B=len(z)))
    return out

def main():
    p=argparse.ArgumentParser();p.add_argument('output',type=Path);p.add_argument('--extended',type=Path,default=None);p.add_argument('--design-only',action='store_true');args=p.parse_args()
    a=json.loads((ROOT/'results/actual_cohort_audit.json').read_text())
    if args.design_only:
        out={}
        for gene in ('F8','F9'):
            print('power',gene,flush=True);out[gene]=design(a[gene],gene)
        print('covariance',flush=True);out['covariance']=covariance_sensitivity(SEED+511);out['binary_label_icc']=binary_label_icc()
    else:
        x=json.loads(args.extended.read_text());out={}
        for gene in ('F8','F9'):
            z=x['cohorts'][gene];print('coverage',gene,flush=True);out[gene]=coverage(z['profile'],z['R'],SEED+612+int(gene[1:]))
    args.output.parent.mkdir(parents=True,exist_ok=True);args.output.write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
