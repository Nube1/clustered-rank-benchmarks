"""Independent finite enumeration and regression tests; not a substitute for proof."""
import itertools, unittest, json
import numpy as np
from scipy.stats import norm
from analysis import *
class Checks(unittest.TestCase):
    def test_ceiling_all_orders_and_ties(self):
        rng=np.random.default_rng(72)
        for _ in range(160):
            R=5; sizes=rng.integers(1,5,R); a=np.array([rng.integers(m+1) for m in sizes]); b=sizes-a
            if not a.sum()*b.sum():continue
            y=np.concatenate([np.r_[np.ones(x),np.zeros(z)] for x,z in zip(a,b)])
            g=np.repeat(np.arange(R),sizes)
            # all strict orders; random weak orders
            vals=[auc(y,np.array(s)[g]) for s in itertools.permutations(range(R))]
            vmax=ceiling(a,b); self.assertAlmostEqual(vmax,max(vals),places=12)
            self.assertLessEqual(vmax,1-np.dot(a,b)/(2*a.sum()*b.sum())+1e-12)
            for j in range(10):self.assertLessEqual(auc(y,rng.integers(0,3,R)[g]),vmax+1e-12)
            direct=.5+sum(abs(int(a[r]*sizes[s]-a[s]*sizes[r])) for r,s in itertools.combinations(range(R),2))/(2*a.sum()*b.sum())
            self.assertAlmostEqual(vmax,direct,places=12)
    def test_exact_null_enumeration(self):
        for sizes in [[1,1,1,1],[1,2,3],[1,1,2,4],[3,3,3]]:
            N=sum(sizes); g=np.repeat(np.arange(len(sizes)),sizes)
            for K in range(1,N):
                vals=[]; single=[]
                for inds in itertools.combinations(range(N),K):
                    a=np.bincount(g[list(inds)],minlength=len(sizes)); vals.append(ceiling(a,np.array(sizes)-a))
                    single.append(sum(abs(a[r]*sizes[s]-a[s]*sizes[r]) for r,s in itertools.combinations(range(len(sizes)),2) if min(sizes[r],sizes[s])==1)/(2*K*(N-K)))
                self.assertAlmostEqual(exact_null(sizes,K),np.mean(vals),places=12)
                self.assertAlmostEqual(singleton_excess(N,sizes.count(1)),np.mean(single),places=12)
    def test_equal_limit(self):
        self.assertAlmostEqual(equal_limit(1,.5),1)
        for p in [.3,.5,.7]:
            self.assertLess(abs((equal_limit(200,p)-.5)*np.sqrt(200)-1/(2*np.sqrt(np.pi*p*(1-p)))),.004)
    def test_lda(self):
        # Independent quadrature over chi-square norm vs Student-t expression.
        from scipy.integrate import quad
        from scipy.stats import chi2
        for q,n1,n0 in [(1,5,7),(4,8,9),(17,250,136),(80,200,200)]:
            c=1/n1+1/n0
            v=quad(lambda z:norm.cdf(np.sqrt(c*z/(2-c)))*chi2.pdf(z,q),0,np.inf)[0]
            self.assertAlmostEqual(v,lda_exact(q,n1,n0),places=8)
    def test_decomposition(self):
        y=np.array([1,0,1,0,0,1,0,1]); g=np.array([0,0,1,1,1,2,2,2])
        s=np.array([1,2,4,3,4,4,1,4]); h=lambda i,j:(s[i]>s[j])+.5*(s[i]==s[j])
        w=[]; b=[]
        for i in np.flatnonzero(y):
            for j in np.flatnonzero(1-y): (w if g[i]==g[j] else b).append(h(i,j))
        self.assertAlmostEqual(auc(y,s),(sum(w)+sum(b))/(len(w)+len(b)))
        for k in range(3):
            ix=g==k; self.assertAlmostEqual(auc(y[ix],g[ix]),.5)
            self.assertAlmostEqual(auc(y[ix],s[ix]),auc(y[ix],s[ix]+100*g[ix]))
    def test_aggregate_consistency(self):
        d=json.loads((P/'results/cohorts.json').read_text())
        for r in d.values():
            self.assertAlmostEqual(r['pooled'],(r['W']*r['within_pair']+(r['T']-r['W'])*r['between'])/r['T'])
            self.assertAlmostEqual(r['observed']-r['null_mean'],r['excess'])
            self.assertAlmostEqual((1+r['p_hits'])/2001,r['pval'])
            self.assertAlmostEqual(r['fit_app']-r['fit_cv'],r['fit_gap'])
    def test_new_simulation(self):
        d=json.loads((P/'results/lda.json').read_text())
        self.assertTrue(all(abs(r['lda']-r['exact'])<4*r['lda_se']+.002 for r in d))
        d=json.loads((P/'results/coverage.json').read_text())
        self.assertTrue(all(r['valid']==[r['reps'],r['reps']] for r in d))
        d=json.loads((P/'results/cv.json').read_text())
        for r in d:
            self.assertAlmostEqual(r['optimism'],r['apparent']-r['grouped'])
            self.assertAlmostEqual(r['leakage'],r['ungrouped']-r['grouped'])
        d=json.loads((P/'results/leakage.json').read_text())
        self.assertGreater(d['ungrouped'],.95); self.assertEqual(d['grouped'],.5)
if __name__=='__main__':unittest.main(verbosity=2)
