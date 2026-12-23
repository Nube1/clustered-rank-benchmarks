"""Check published mapped-data aggregate identities without redistributing rows."""
from pathlib import Path
import json,math
from analysis import exact_null
p=Path(__file__).resolve().parent/'results'
a=json.loads((p/'actual_cohort_audit.json').read_text())
m=json.loads((p/'actual_model_audit.json').read_text())
for name in ['F8','F9']:
    r=a[name]; h={int(k):n for k,n in r['sizes'].items()}; sizes=[k for k,n in h.items() for _ in range(n)]
    assert len(sizes)==r['R'] and sum(sizes)==r['N']
    T=r['K']*(r['N']-r['K'])
    assert math.isclose(exact_null(sizes,r['K']),r['exact_null_mean'],abs_tol=1e-12)
    assert r['ceiling']['observed']<=1-r['W']/(2*T)
    assert math.isclose(r['point']['pooled'], r['W']/T*r['point']['within_pair']+(1-r['W']/T)*r['point']['between'],abs_tol=1e-12)
    for k in ['ceiling','score_global','score_within_equal','score_within_pair']:
        z=r[k];assert z['p']==(z['hits']+1)/(z['B']+1)
    v=m[name]['observed']
    assert math.isclose(v['fixed'],r['point']['pooled'],abs_tol=1e-12)
    assert math.isclose(v['paired_difference'],v['grouped_cv']-v['fixed'],abs_tol=1e-12)
    assert math.isclose(v['within_fold_difference'],v['grouped_within_fold']-v['fixed_within_fold'],abs_tol=1e-12)
    assert math.isclose(v['apparent_minus_cv'],v['apparent']-v['grouped_cv'],abs_tol=1e-12)
    z=m[name]['null'];assert z['p']==(z['hits']+1)/(z['B']+1)
    print(name,'aggregate checks passed')
