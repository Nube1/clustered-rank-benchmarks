"""Render additional audited aggregate results into LaTeX tables."""
def emit(table,load,fmt,ci):
    ext=load('extensions'); design=load('extended_designs'); cover=load('extended_coverage'); lda=load('lda')
    ident=load('identification')
    z=[ext['cohorts'][g] for g in ('F8','F9')];genes=('F8','F9')
    def row(label,fn):return [label,*[fn(x) for x in z]]
    rows=[row('Exact null SD',lambda x:fmt(x['moments']['sd'],5)),row('Standardised excess (null SD)',lambda x:fmt(x['standardized_excess'],3)),row('Mixed-cluster upper bound',lambda x:fmt(x['bounds']['mixed_bound'],5)),
          row('Size--label association: MC $p$',lambda x:fmt(x['size_association']['p'],5)),row('Size-conditioned max: null mean',lambda x:fmt(x['stratified_max']['mean'],5)),row('Size-conditioned max: MC $p$',lambda x:fmt(x['stratified_max']['p'],5)),
          row('Nonsingleton max: observed',lambda x:fmt(x['nonsingleton']['observed'],5)),row('Nonsingleton max: exact mean',lambda x:fmt(x['nonsingleton']['exact_mean'],5)),row('Nonsingleton max: MC $p$',lambda x:fmt(x['nonsingleton']['p'],5)),
          row('Mixed residues; single-pair residues',lambda x:f"{x['mixed']}; {x['pair_distribution']['1']}"),row('Kish weight concentration index',lambda x:fmt(x['kish'],1)),row('Fixed score: exact within-pair $p$',lambda x:fmt(x['exact_fixed_within']['p'],5))]
    table('diagnostic_table',r'Additional finite-sample diagnostics. Permutation sensitivity analyses use 19,999 draws; the fixed-score conditional within-pair tail is exact. The standardised excess uses the exact null SD, not a fitted effect SE.','tab:diagnostic','lrr',['Quantity','F8','F9'],rows)
    rows=[]
    for label,key in [('Global maximum','global_max'),('Fixed within, pair weighted','fixed_within_pair'),('Fixed within, equal residue','fixed_within_equal')]:
        rows.append([label,*[fmt(ext['holm_family']['raw'][f'{g}_{key}'],5)+' / '+fmt(ext['holm_family']['adjusted'][f'{g}_{key}'],5) for g in genes]])
    table('holm_table',r'Six-test sensitivity family, chosen after the first analysis: unadjusted / Holm-adjusted one-sided $p$ values. Global fixed-score tests are excluded because their exchangeability premise is not supported for F8; this does not make the remaining tests confirmatory.','tab:holm','lrr',['Test','F8','F9'],rows)
    rows=[]
    for i,l in enumerate(['Within residue','Different residues, same fold','Across folds']):
        rows.append([l,*[f"{x['partitions']['oof']['count'][i]:,} / {fmt(x['partitions']['oof']['auc'][i],4)}" for x in z]])
    rows+= [row('Pooled global-null mean',lambda x:fmt(x['oof_global']['pooled']['mean'],4)),row('Within-fold global-null mean',lambda x:fmt(x['oof_global']['within_fold']['mean'],4)),row('Intercept-only pooled null mean',lambda x:fmt(x['oof_global']['intercept_pooled']['mean'],4)),row('Conditional refit within-pair $p$',lambda x:fmt(x['oof_conditional']['within_pair']['p'],4)),row(r'Within-pair refit 95\% sensitivity',lambda x:ci(x['oof_bootstrap']['within_pair_interval'])),row('Mean distinct bootstrap residues',lambda x:fmt(x['oof_bootstrap']['unique_mean'],1)),row('Pooled refit bootstrap mean',lambda x:fmt(x['oof_bootstrap']['pooled_mean'],4)),row('Reduced-training within-fold mean',lambda x:fmt(x['reduced_training']['mean_within_fold'],4))]
    table('oof_diagnostic_table',r'Grouped four-feature refit: pair counts / AUROC for three exhaustive pair classes; 399 global and 399 within-residue refitting permutations, 299 resampling refits and 50 reduced-training repetitions. Intervals are sensitivity estimates, not calibrated CV intervals.','tab:oof_diagnostic','lrr',['Quantity','F8','F9'],rows)
    rows=[[f'{u}, {v}',*[fmt(x['moments']['size_pair_contribution'].get(f'{u},{v}',0),5) for x in z]] for u in range(1,7) for v in range(u,7)]
    table('sizepair_table','Exact contributions to null excess by unordered size pair. Columns sum to the exact mean minus one half (rounding aside).','tab:sizepair','lrr',['Sizes','F8','F9'],rows)
    rows=[[str(k),*[str(x['pair_distribution'].get(str(k),0)) for x in z]] for k in sorted(set(int(k) for x in z for k in x['pair_distribution']))]
    table('mixedpair_table','Distribution of within-residue positive-negative pair counts among mixed residues. Pair count zero is not part of the conditional estimand.','tab:mixedpair','rrr',['Pairs in residue','F8','F9'],rows)
    rows=[]
    for x in design['F8']['power']:
        key=(x['multiplier'],x['rho'],x['beta'])
        y=next(v for v in design['F9']['power'] if (v['multiplier'],v['rho'],v['beta'])==key)
        rows.append([*map(str,key),fmt(x['reject'],3)+' '+ci(x['ci'],3),fmt(y['reject'],3)+' '+ci(y['ci'],3)])
    table('extended_power_table',r'Synthetic rejection rates and conditional 95\% Monte Carlo intervals: 9,999 independent null-reference simulations, 1,200 test simulations per alternative cell. Multiplier replicates the full size histogram and prevalence; row is a design calculation, not a biological power claim.','tab:extpower','rrrll',['Multiplier',r'$\rho$',r'$\beta$','F8','F9'],rows)
    rows=[[fmt(x['rho'],2),fmt(x['p'],3),fmt(design['F9']['inversion'][i]['p'],3)] for i,x in enumerate(design['F8']['inversion'])]
    table('inversion_table',r'Two-sided Monte Carlo tests for each point of the latent-correlation grid given the original histogram and observed maximum, with 1,999 independent draws at each point. Values above .05 form a model-specific confidence set on this grid; not evidence of equivalence or a continuous interval.','tab:inversion','rrr',[r'$\rho$','F8 $p$','F9 $p$'],rows)
    rows=[]
    for g in genes:
        for v in cover[g]:
            rows.append([g,v['scenario'],*[fmt(q,3) for q in v['truth']],*[fmt(q,3)+' '+ci(c,3) for q,c in zip(v['coverage'],v['ci'])]])
    table('within_coverage_table',r'Within-residue bootstrap simulation, 400 datasets and 399 cluster resamples each. Coverage of nominal 95\% intervals with binomial Monte Carlo intervals. Truths differ when signal depends on size.','tab:withincoverage','llrrll',['Gene profile','Design','Equal truth','Pair truth','Equal coverage','Pair coverage'],rows)
    rows=[[r['q'],r['n1'],r['n0'],fmt(r['exact'],4),fmt(r['lda'],4),fmt(r['logistic'],4)] for r in lda]
    table('gaussian_design_table','Thirteen Gaussian null designs, 100 independent replicates per design; exact and Monte Carlo apparent AUROC. Full Monte Carlo SEs in lda.json.','tab:gaussiangrid','rrrrrr',['$q$','$n_1$','$n_0$','Exact','Mean diff.','Logistic'],rows)
    sizes=sorted({int(k) for g in ('F8','F9') for k in ident[g]['per_size']})
    rows=[[str(m),*[(lambda d: f"{d['R']} / {fmt(d['Ep'],4)} / {fmt(d['var'],4)}" if d else '--')(ident[g]['per_size'].get(str(m))) for g in genes]] for m in sizes]
    rows.append([r'Within-size component',*[fmt(ident[g]['within'],4)+' '+ci(ident[g]['within_ci'],4) for g in genes]])
    rows.append([r'Between-size component',*[fmt(ident[g]['between'],4)+' '+ci(ident[g]['between_ci'],4) for g in genes]])
    rows.append([r'Identified total',*[fmt(ident[g]['total'],4) for g in genes]])
    rows.append([r'Resample share with within-size $\le 0$',*[fmt(ident[g]['p_within_nonpositive'],3) for g in genes]])
    table('identification_table',r'Identified prevalence dispersion from size strata $m\ge2$, by the binomial factorial moment. Cells give clusters / $\widehat{\mathbb E}[p]$ / $\widehat{\mathrm{Var}}(p\mid m)$; a negative entry means counts under-dispersed relative to binomial and is not truncated. Components follow the law of total variance with 4,000 within-stratum cluster resamples. Singletons identify $\mathbb E[p]$ only and are excluded.','tab:identification','lll',['Size $m$','F8','F9'],rows)
    rows=[[r['q'],r['n1'],r['n0'],fmt(r['exact'],4),*[fmt(v,4)+' ('+fmt(se,4)+')' for v,se in zip(r['mean'],r['se'])]] for r in design['covariance']]
    table('covariance_table','Covariance estimation sensitivity, 100 independent Gaussian-null replicates per design. Monte Carlo mean apparent AUROC (SE); known covariance, estimated pooled covariance, and 10 percent identity shrinkage.','tab:covariance','rrrrlll',['$q$','$n_1$','$n_0$','Exact','Known','Estimated','Shrinkage'],rows)
    rows=[[l,*[fmt(x['gap'][k],5) for x in z]] for l,k in [('App. pooled minus app. WF','apparent_to_apparent_wf'),('App. WF minus OOF WF','apparent_wf_to_oof_wf'),('OOF WF minus OOF pooled','oof_wf_to_oof_pooled')]]
    table('gap_table','Exact additive arithmetic decomposition of the apparent-to-pooled-OOF gap; WF = within fold. This is not an identified causal decomposition of optimism.','tab:gap','lrr',['Term','F8','F9'],rows)
