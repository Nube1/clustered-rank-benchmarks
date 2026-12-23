"""Independent finite enumeration and aggregate identities."""
import unittest,json
from itertools import combinations,product
from pathlib import Path
import numpy as np
from extensions import moment_hist, exact_within_pair, holm, clip_bounds, partitions
from analysis import ceiling,auc
R=Path(__file__).parent/'results'
class ExtensionTests(unittest.TestCase):
    def test_exact_moments(self):
        for sizes in ([1,1,1,1],[1,2,3],[2,2,2],[1,2,2,3],[1,1,2,4]):
            g=np.repeat(np.arange(len(sizes)),sizes);m=np.array(sizes)
            for K in range(1,len(g)):
                vals=[]
                for ii in combinations(range(len(g)),K):
                    a=np.bincount(g[list(ii)],minlength=len(m))
                    vals.append(ceiling(a,m-a))
                z=moment_hist(sizes,K)
                self.assertAlmostEqual(z['mean'],np.mean(vals),places=11)
                self.assertAlmostEqual(z['variance'],np.var(vals),places=11)
                self.assertAlmostEqual(sum(z['size_pair_contribution'].values()),z['mean']-.5,places=11)
    def test_mixed_bound(self):
        for m in ([2,3,4],[1,1,2,4],[3,3,3]):
            m=np.array(m)
            for aa in product(*[range(int(k)+1) for k in m]):
                a=np.array(aa);b=m-a
                if a.sum()*b.sum()==0:continue
                u=clip_bounds(a,b)
                self.assertLessEqual(ceiling(a,b),u['mixed_bound']+1e-12)
                self.assertLessEqual(u['mixed_bound'],u['simple']+1e-12)
    def test_exact_conditional_ties(self):
        g=np.array([0,0,0,1,1,1,1]);s=np.array([1,1,2,4,3,3,6]);y=np.array([1,0,0,1,0,0,1])
        values=[]
        for p,q in product(combinations(range(3),1),combinations(range(3,7),2)):
            yy=np.zeros(len(g),int);yy[list(p+q)]=1
            values.append((2*auc(yy[:3],s[:3])+4*auc(yy[3:],s[3:]))/6)
        z=exact_within_pair(y,s,g)
        self.assertAlmostEqual(z['p'],np.mean(np.array(values)>=z['observed']-1e-12))
        self.assertAlmostEqual(z['variance'],np.var(values))
    def test_weight_tv(self):
        rng=np.random.default_rng(9)
        for _ in range(200):
            a=rng.random(10);w=rng.integers(1,20,10);p=w/w.sum();u=np.ones(10)/10
            self.assertLessEqual(abs(p@a-u@a),.5*np.abs(p-u).sum()+1e-12)
    def test_holm(self):
        self.assertEqual(holm({'x':.01,'y':.04,'z':.03}),{'x':.03,'z':.06,'y':.06})
    def test_fold_partitions(self):
        y=np.array([1,0,1,0,0,1,1,0]);g=np.repeat(np.arange(4),2);f=g//2;s=np.arange(8)
        r=partitions(y,s,g,f)
        self.assertEqual(sum(r['count']),16)
        self.assertAlmostEqual(r['pooled'],sum(n*a for n,a in zip(r['count'],r['auc']))/16)
    def test_intercept_counterexample(self):
        y=np.array([1,1,1,0,1,0,0,0]);f=np.repeat([0,1],4);g=np.arange(8)
        s=np.where(f==0,.25,.75)
        r=partitions(y,s,g,f)
        self.assertAlmostEqual(r['within_fold'],.5)
        self.assertLess(r['pooled'],.5)
    def test_provenance(self):
        z=json.loads((R/'provenance.json').read_text())
        for key,N in [('F8',855),('F9',386)]:
            x=z['cohorts'][key]
            self.assertEqual(x['mapped_rows'],N)
            self.assertEqual(x['direct_AM_matches'],N)
            self.assertEqual(x['direct_pLDDT_matches'],N)
            self.assertEqual(set(x['score_join_matches'].values()),{N})
    def test_new_results(self):
        ext=json.loads((R/'extensions.json').read_text());old=json.loads((R/'actual_cohort_audit.json').read_text())
        for g,z in ext['cohorts'].items():
            self.assertAlmostEqual(z['moments']['mean'],old[g]['exact_null_mean'],places=10)
            self.assertEqual(sum(map(int,z['pair_distribution'].values())),z['mixed'])
            self.assertEqual(sum(int(k)*v for k,v in z['pair_distribution'].items()),z['W'])
            self.assertAlmostEqual(z['exact_fixed_within']['observed'],old[g]['point']['within_pair'],places=12)
            self.assertAlmostEqual(sum(z['gap'].values()),z['partitions']['apparent']['pooled']-z['partitions']['oof']['pooled'])
            for v in z['partitions'].values():
                self.assertAlmostEqual(sum(n*a for n,a in zip(v['count'],v['auc']))/sum(v['count']),v['pooled'])
        self.assertGreater(min(ext['holm_family']['adjusted'].values()),.05)
if __name__=='__main__':unittest.main(verbosity=2)
