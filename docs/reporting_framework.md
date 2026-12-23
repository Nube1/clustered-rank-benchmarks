# Operational reporting framework

Report each estimand separately instead of interpreting a single AUROC as evidence of all five claims.

| Question | Statistical object | Required evidence / interpretation |
|---|---|---|
| How much pooled ranking is attainable if scores are constant within clusters? | Exact residue-constant maximum and gap from unrestricted ranking | Actual cluster-by-class counts; finite-sample mathematical upper bound under a restricted score class, not an ANN performance predictor or clinically achievable target. |
| Is a fixed score associated with labels globally or within the same residue? | Global and fixed-margin conditional permutation nulls, each with its own centring | Exchangeability under the chosen null; within-residue permutations preserve counts and test a conditional question. Null quantiles are not confidence intervals. |
| Does a fixed score distinguish substitutions at the same residue? | Pair-weighted and residue-equal within AUROC, pooled and between-residue AUROC | Mixed-residue counts, exact pair weights, ties and varying-score counts; state weighting. Singleton and pure-label clusters contribute no within-residue comparisons. |
| Does a fitted model discriminate when residue identities are held out? | Pooled out-of-fold, mean within-fold, within and between-residue AUROC; apparent score as an optimism comparator | Group all variants of a residue in one fold, fit preprocessing inside training folds, prespecify penalty; report pairing and dependence rather than treating fold predictions as independent. Refit in permutations. Point estimates are descriptive; bootstrap sensitivity is not a theorem of CV interval calibration. |
| What is the statistical generalisation target? | Expected test-ranking performance under a specified sampling distribution, training rule and split design | Explicit independence and exchangeability assumptions, group-respecting evaluation, comparison with independent synthetic test sets, and Monte Carlo precision. Clinical generalisation is not a target of this methodology study. |

The paper uses ADEMP to structure simulation reporting, and discusses relevant TRIPOD+AI/PROBAST+AI principles as contextual literature delineating the scope of the worked example. Clinical-model reporting and validation are outside this study's objectives.
