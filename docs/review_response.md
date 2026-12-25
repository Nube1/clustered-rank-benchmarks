# Revision response and evidence register — v1.9.7

**Article:** Clustered rank benchmarks: exact attainable AUROC, permutation calibration and validation optimism  
**Study type:** Mathematical and statistical methodology with an illustrative historical substitution benchmark. Clinical/causal inference, clinical validation, decision-curve analysis and net benefit are not unfinished objectives.

This record responds to both the supplied gap list and the longer critique of v1.5.1. A revision item being addressed does not imply that an assumption has been empirically established, a clinical claim validated or the paper independently peer reviewed.

## 1. Scope and inferential interpretation

| Concern | Action and conclusion |
|---|---|
| Global maximum and exchangeability | Introduced exact null SD, size-pair contributions, size-label permutation diagnostic, conditional size-stratum shuffling and a nonsingleton analysis. The sample maximum depends on labels **and** sizes; the null expectation depends on sizes and prevalence. Global rejection does not identify biology or causality. |
| F8 global rejection | Nominal p=0.00975, exact null SD 0.006069, excess 2.28 null SDs. Size-label diagnostic p=0.00035; after conditioning on size-specific counts p=0.12355, nonsingletons p=0.07620. The finding is not robust to these different conditioning schemes. |
| F9 non-rejection | Nominal p=0.25275, excess 0.69 exact null SD; size-conditioned p=0.41790, nonsingleton p=0.34430. Under a specified Gaussian latent model, the 95% point-null inversion retains rho = 0, .05, .10, .15, .20, .25. No generic effect CI or equivalence claim is warranted without defining a model and equivalence margin. |
| Pooled score inference | Treat pooled AUROC and global permutation as descriptive/model-dependent because global exchangeability is especially questionable for F8. Conditional fixed-score tests preserve residue counts. Whole-residue bootstrap preserves complete empirical cluster configurations but assumes representative independent clusters; unknown ascertainment cannot be repaired by resampling. |
| Multiplicity | Defined a transparent **post-review sensitivity family**: two global maximum tests plus two weighting-specific conditional fixed-score tests in each gene; Holm adjustment across all six. Smallest adjusted p=0.05850. No discovery at 5% in this family. Other diagnostics are exploratory; no preregistration claim. |
| Fixed predictor overlap | Source archive and frozen joins audited below. Original development-data overlap is not established. Clinical or predictive independence from training data is not inferred. |
| No clinical or causal validation/calibration/utility | Out of scope. The data illustrate rank estimands; no clinical model or causal effect is claimed. |

## 2. Mathematical extensions

| Concern | Revision |
|---|---|
| Exact variance | Main formula (sum of edge-pair joint moments) plus supplement's two-, three-, four-vertex motif reduction. Exact null SDs 0.006069 (F8), 0.011961 (F9). Exhaustive enumeration independently checks small histograms. |
| Loose simple bound | Exact deficit from simple bound and sharper mixed-cluster correction, giving F8 0.95702 and F9 0.92726, compared with actual maxima 0.95193 and 0.91362. Bound is label-adaptive. |
| Conditional fixed-score null | New exact integer polynomial convolution of doubled tie-aware within-residue Mann–Whitney numerators. Pair-weighted exact tails 0.18744095 (F8) and 0.01070554 (F9). |
| No equal-cluster relation | Covariance identity and total-variation bounds for equal versus pair weights, and pooled versus equal-cluster rank. Explicit target choice: typical mixed residue versus typical comparable within-residue pair. Zero denominators are undefined by definition, not missing research. |
| Singleton interpretation | Full size-pair table and restricted nonsingleton statistic. Singleton contribution is purely structural; it is not a fraction of biological signal. Average sizes 1.66/2.01 do not justify large-m asymptotics. |
| Bayes/feature-class distinction | Explicitly distinguish label-adaptive sample oracle from optimal performance of a specified feature-based rule on new observations. No prediction headroom claim. |
| Gaussian null scope | Exact theorem extends by whitening to common known positive-definite covariance. New estimated covariance/shrinkage experiments and complete 13-design table; q=80, n1=n0=200 apparent estimated-covariance mean 0.7594 versus exact known-covariance 0.7361. No false universal null formula. |
| Same-fold vs pooled | New exact same-fold null mean theorem under label-independent fixed folds, conditional on fold counts and outside labels; pooled cross-fold comparisons need not be centred at 0.5. Explicit two-fold intercept-only counterexample. |
| Unified framework | Named reporting vector, pair decomposition, assumptions and a decision workflow. Does not invent a common omnibus effect or collapse distinct estimands into a misleading score. |

## 3. Empirical and computational extensions

| Concern | Revision |
|---|---|
| Sparse within pairs | Full pair-count distributions, 46/110 (F8) and 18/61 (F9) mixed residues have just one pair; pair-weight concentration indices 79.4 and 43.0 (not effective independent-pair sample sizes). |
| Power and sample size | Two alternatives: Gaussian latent random effect rho and standardized log-size trend beta (including combination); 9,999 reference draws, 1,200 independent tests per cell; original, 2x and 4x profiles. At rho=.10 and beta=0, power 0.339/0.263 originally and 0.818/0.595 at 4x. F9 does not reach 80% at 4x under this design. Confidence sets via explicit model-point tests, not estimates of biological correlation. Binomial uncertainty conditional on the reference and discreteness remain explicit. |
| Bootstrap coverage transfer | New simulation with iid cluster joint size/label-count profiles, analytically known within targets, homogeneous null and heterogeneous shift. 400 datasets x399 resamples. Coverage 0.918–0.955 across profiles and weighting schemes. No universal validity or empirical coverage claim. Original score ICC distinguished from induced binary-label ICC. |
| Pooled OOF null | New 399 full global refits: pooled mean .4829/.4748, same-fold .5008/.5016; feature-free intercept-only pooled means .4440/.4135. This diagnoses an actual mechanism without suggesting pipeline leakage from noncentring alone. |
| Within/within-fold interpretation | Exhaustive three-way pair counts and rank decomposition. Conditional full refits preserving residue counts (399) yield within-pair nominal p=.350/.0675. Refitting bootstrap sensitivity intervals [.446,.610]/[.452,.688]. Not evidence of incremental superiority. |
| Distinct bootstrap clusters | 299 new refits, distinct-residue means 325.7/121.5 match expectation. Duplicate copies share training fold but are counted as distinct resampled clusters for within evaluation. Actual same-fold reduced-training experiment (50 repeats): full .5711/.6217, reduced .5680/.6110. Neither a calibrated CI nor causal attribution of the shift. |
| Apparent–OOF gap | Exact arithmetic decomposition comparing the same pair populations (apparent pooled → apparent within-fold → OOF within-fold → pooled OOF). F9 cross-fold term is 0.03241. Does not identify all sources of bias, which requires a target-specific generalisation design. |
| Archived 17-feature result | Kept separate, not required for the four-feature illustrative learner. Full matrix and exact nested fitting unavailable; no claim of reproducing the original learner or comparison. |

## 4. Data and reporting

The attached v1.5.1 PDF was verified to have 16 pages and end after the references, not midway through Section 7. The earlier truncation was not present in the actual PDF. The full separate supplement is included in the revised submission package.

The authorised prior source archive was hash-verified. The normalized historical labels and all four frozen score fields match every retained record: 855 F8 and 386 F9. Independent checks match every canonical AM and pLDDT score and reference residue. The historical source manifest and REVEL Version 1 (5 February 2020) are documented. Raw CDC workbook extraction was not independently repeated; the archive does not contain the original XLSX workbooks, and original development-data overlap is unknown. These are illustrative-benchmark provenance limitations, not unresolved mathematical theorems.

Three relevant references (Holm, Parker et al., Bengio and Grandvalet) added to the former 52, total 55. All new proof, design and result tables are in the mathematical supplement or the main text and generated from committed aggregate JSON. All public extended simulation JSONs were independently regenerated and matched. Original synthetic files remain unchanged and were independently reproduced for v1.5.0.

Git native version 1.9.1 includes test and provenance commands. Source files and versioned aggregate records are sufficient to verify mathematical and public synthetic analyses; authorised source archive is needed for exact frozen-cohort reanalysis. No public GitHub upload and no remote CI run. No clinical validation requested or performed.

## 5. Version 1.7.0: the full exact null law and what the excess identifies

| Concern | Action and conclusion |
|---|---|
| Only moments of the maximum were available | The whole law is now exact. `C_max` depends on the labels only through the occupancy table `n[m,a]`, so summing the integer labelling weight `w(n)` over tables with a common contrast gives `P(z) = sum w(n) z^D(n) / sum w(n)`. Implemented with integer weights and integer contrasts under a global margin and under exact-size margins, with exact upper tails and the tie convention of the manuscript. |
| Exact tails at the reported histograms | **Not computed, and not approximated silently.** Enumeration would visit more than 1e18 tables at either histogram; the implementation refuses and directs the caller to the sampled shuffle. What the manuscript reports at those histograms remains the exact mean, the exact variance and a Monte Carlo tail, now stated as an estimate of the exact tail with its own simulation error. |
| Verification | The law was checked against exhaustive item-level enumeration on **760** global designs and **4,166** size-conditioned designs, agreeing on the entire polynomial rather than on moments. The worked polynomials for sizes (1,2,2) at K=2 reproduce exactly: `(4z^2+4z^5+2z^6)/10` global and `(4z^2+2z^6)/6` with the singleton fixed negative. The published exact null means reproduce to ten decimals, 0.9380862199 (F8) and 0.9053867300 (F9), recomputed from the pairwise hypergeometric by a routine independent of `moment_hist`. All-singleton designs give a constant statistic and an upper tail of one. |
| Singleton cancellation | Proved: under exact-size margins the entire singleton contribution to the contrast is a constant determined by the margins. The full-data and nonsingleton tests therefore return the same p-value provided the nonsingleton size-specific margins are retained. The two enumerations return the same **probability law**, not the same integer polynomial: the weights differ by the singleton multiplicity. Under the global margin the contribution is not constant and the nonsingleton shuffle is a different test. |
| No estimand for the alternative | Addressed in two parts. The restricted maximum converges almost surely to a functional of the observable joint law of size and count (plug-in identity). Latent prevalence dispersion is **not** identified at bounded sizes — singletons fix only E[p], and size m constrains only the first m moments — but for m >= 2 under binomial sampling `E[a(a-1)]/(m(m-1)) = E[p^2]` identifies `Var(p | m)`. |
| What the worked histograms show | Reported by the law of total variance with 4,000 within-stratum cluster resamples (Table S14). Within-size: 0.0191 [-0.0080, 0.0430] (F8), 0.0092 [-0.0267, 0.0396] (F9). Between-size, the size-prevalence trend: 0.0019 [0.0006, 0.0069] and 0.0049 [0.0009, 0.0187]. The trend is the smaller point estimate in both genes and the only component whose interval excludes zero; the larger within-size component is non-positive in 9% and 35% of resamples. Residue-level heterogeneity beyond the size trend is the bigger estimate and the one these data cannot establish. Negative stratum estimates are not truncated. |
| Cross-gene comparison | The manuscript now states that each excess is measured against its own design-specific reference and that 0.013840 and 0.008231 are not on a common scale, and distinguishes the exact-size-conditioned test from the nonsingleton global shuffle rather than presenting them as two strengths of one analysis. |
| Within-cluster statistics reported as a pair | The bivariate conditional polynomial gives their exact joint law. Both marginals are centred at one half and the two are **dependent** — exact covariance 1/20 on a worked configuration — so they are not two independent tests, which bears on the Holm family. The sharp range of the equal-cluster average at a fixed pair-weighted value is given by a continuous-knapsack argument and is wide when pair weights are uneven: with weights (1,1,1,4) at 0.5 it is [0.219, 0.781]. |
| Gap distribution, not only its mean | The apparent-AUROC variance is decomposed over identical, one-shared and disjoint training pairs with their exact counts; the bivariate orthant probabilities are stated as required inputs and no closed form is claimed for them. The apparent-test covariance is exactly zero under the null, because the null test expectation does not depend on the fitted rule, so the gap variance is the sum of the two. Verified by simulation at three designs, the estimated covariance within two Monte Carlo standard errors of zero. Stated explicitly as a null-case identity. |
| Power under a specified alternative | The same table machinery gives exact power once the alternative is a law on count tables: replace the null weights, condition on the chosen margins, and sum the alternative mass over the rejection region. Exact on the same designs on which the null law is exact. |

No v1.6.0 numerical result was changed by this revision. The new material is additive: five
proofs, one new results file, one new supplementary table, and a fifth test script registered with
`python -m reviewer_code verify`.

Replacement prose for the manuscript and supplement was drafted for this revision rather than
transcribed from the external proof document, which was not reachable. The mathematics and the
code are verified as recorded above; the wording should be reconciled against that document before
submission.

## 6. Version 1.8.0: response to the supplement critique

Three critique passes were supplied. They were triaged by checking each load-bearing claim
numerically rather than by accepting or rejecting it on reading. The outcome was four genuine
defects, two gaps that are now closed with new results, one claim in the critique that is itself
wrong, and a large block of findings that are artefacts of a truncated copy of the document.

### Genuine defects, corrected

| Defect | Correction |
|---|---|
| **The bivariate exponent was not an integer.** The joint within-cluster polynomial used `y^(lambda U_r / w_r)` with `lambda = lcm{w_r}`, but only `2U_r` is an integer, so a tied 1-versus-1 cluster gives the exponent 1/2 and the object is not a polynomial. The critique found this; it was a real error in a central construction. | The numerator is now written as the integer `V_r = 2U_r` throughout and `lambda = lcm{2 w_r}`, with exponent `(lambda / 2 w_r) V_r`. The coefficient statement is corrected to `|M| theta_W = 2u/lambda`. The failing case is given in the text so the choice cannot be undone by a later editor. |
| **Theorem on the plug-in identity had an unstated hypothesis.** The proof called the U-statistic kernel bounded while the theorem allowed an unbounded size law. | `E[m^2] < infinity` is now a hypothesis, the kernel bound `0 <= kappa <= m m'` is given, and the almost sure eventual positivity of `K(N-K)` is argued from the strong law rather than assumed. |
| **"Clusters of size m identify only the first m moments" was asserted.** | Proved: the binomial mixture expands to a linear functional of the first m moments, and the map to `P(a=k)` is triangular with nonzero diagonal, hence invertible. Sharpness is stated separately. |
| **The uniform-integrability step was too terse** to reconstruct. | Rewritten with `E Z_m = 0`, `sup_m E Z_m^2 = 1`, Markov, and the explicit "convergence in distribution plus uniform integrability gives convergence of means". |

### Gaps closed with new results

| Gap | New result |
|---|---|
| The apparent-AUROC variance was left with its orthant probabilities unspecified, so a reader could not compute it. | **Now closed form.** Conditional on the fitted direction, two score differences are bivariate normal with correlation `(1-c)/(2-c)` when their training pairs share one observation and `-c/(2-c)` when disjoint. Proved through the residual `Z - d`, which is independent of `d` with covariance `(2-c)I`, `(1-c)I` and `-cI` in the three cases. The variance is then a one-dimensional chi-square integral of bivariate normal orthant probabilities, and quadrature reproduces the simulated variance to within 1.4% at `(q,n1,n0) = (17,250,136)`, `(40,200,200)` and `(5,200,200)`. |
| The randomisation null and the model-based null were presented without being reconciled, which a critique called the most fundamental gap. | **They coincide.** Labels drawn independently with a common prevalence `p` and conditioned on the total are uniform over the `C(N,K)` assignments, for every `p`. So the exact law is also the exact law under "no residue-level heterogeneity", and the null is not the claim that the maximum is one half: binomial sampling alone disperses the observed proportions, and `mu_C` is exactly that floor. |
| The excess was never connected to the factorial-moment estimand. | `Var(a | m) = m pbar (1-pbar) + m(m-1) Var(p | m)`: the entire excess dispersion of the counts over binomial is the identified quantity. The excess responds to it through a mean absolute difference rather than a variance, so it is monotone in it only within a parametric family. Stated as the link, with that qualification. |

### A critique claim that is wrong

The second pass offered a counterexample to "the simple bound is attained if and only if at most
one cluster is mixed": two mixed clusters with equal proportions, where `D_rs = 0`. **The
counterexample fails.** The deficit from the bound is `sum min(a_r b_s, a_s b_r) / T`, and for two
mixed clusters both cross-products are strictly positive whatever the proportions. Equal
proportions make the pair's *orientation* immaterial, not its forfeited credit zero. Two clusters
with counts `(1,1)` each give `C_max = 1/2` against a bound of `3/4`. Verified on five
configurations, each matching the deficit formula exactly; the reasoning is now spelled out in the
text so the point is not re-raised.

### Findings that do not apply

A large block of the critique — the supplement truncated mid-Section 10, Sections 11 and 12
missing, Tables S2, S5 and S14 absent, "the exhaustive enumeration checks are claimed but not
shown" — describes a truncated copy. The delivered supplement is complete: 23 pages in this
version, with Tables S1 to S14 and the verification protocol present. Those findings are recorded
here rather than acted on.

### Presentation, now addressed

A new opening section gives the notation in full: the tie-aware kernel and the four theta
statistics written out, the restricted maximum, the simple bound, the null excess and the
singleton share defined as quantities, both nulls and the test with its rejection rule and add-one
convention, the requirement that the permutation scheme match the conditioning scheme, an explicit
statement that the Gaussian sections concern unclustered observations and carry no claim for the
clustered case, a map of what is proved against what is computed or simulated, and the dimensions
and provenance of the worked data. Added in the body: the O(R log R) sweep written out with its
tie handling, a real bound on the contrast (`D < N^2/2`, so the recurrence state space is
`O(N^3 K)`, about 1.6e11 at the F8 histogram), the exact-size normalising constant
`prod_m C(H_m m, K_m)`, hand derivations of both worked polynomials, of the covariance 1/20 and of
the range [0.219, 0.781], a full exchange-argument proof of the sharp range, and a corrected power
statement that conditions on realised margins and averages over them, with the admission that
exactness is confined to designs smaller than those the test is applied to.

Six new tests cover these claims, bringing `test_exact_distribution.py` to 15.

## 7. Version 1.8.1: a second pass of the same critique

A further list of seven unresolved gaps was supplied. It was checked against the delivered files
before any change was made.

**Four of the seven describe a different document.** The list reports the file as truncated
"mid-sentence at the end of Section 6 (...the bigger estimate and the one)". That sentence is on
**page 8 of 19 of the methodology PDF**, not in the supplement at all; the phrase does not occur
in the supplement. The sections reported missing — validation optimism, the grouped refit,
bootstrap coverage — are Sections 7 to 10 of that same methodology PDF, on pages 9 onward. The
supplement is 23 pages and contains "Distinct validation nulls", "Verification protocol", "Fold
partitions" and "Additional simulation and reporting tables", together with **Tables S1 to S14**,
all fourteen. Items 1, 2, 5 and 7 therefore do not apply: the bivariate exponent was corrected in
v1.8.0 and "validation optimism" is connected to the gap variance in the supplement, in text the
truncated copy did not reach.

**Item 3 is incorrect and the proposition stands.** The claim is that Proposition 2's equality
condition fails for two mixed clusters with equal proportions, because `D_rs = 0` there. The
inference does not follow. Writing the pair contrast as `|m_s a_r - m_r a_s| = |a_r b_s - a_s b_r|`
while the same pair supplies `a_r b_s + a_s b_r` between-cluster comparisons, the deficit from the
bound is exactly `sum_{r<s} min(a_r b_s, a_s b_r) / T`. Equality requires that minimum to vanish
for every pair, and both cross-products are positive precisely when both clusters are mixed.
Equal proportions make the pair's *orientation* immaterial, not its forfeited credit zero: such a
pair forfeits its entire contribution rather than none of it. Two clusters with counts `(1,1)`
each give `C_max = 1/2` against a bound of `3/4`. An exhaustive sweep of **53,991** configurations
with two to four clusters found **no** case attaining the bound with more than one mixed cluster
and no disagreement with the stated condition. The manuscript now carries the deficit formula and
the equal-proportion case explicitly, so the point need not be raised a third time.

**Item 6 is a scope statement, not a gap.** The exact expectation is for the known-covariance
mean-difference rule, deliberately. v1.8.0 added the matching variance, in closed form, for the
same rule. The manuscript now says plainly that expectation and variance are both exact for that
stylised rule and for no other, and that each is a reference point rather than a law obeyed by a
real learner.

**Item 4 was partly fair and is addressed.** The manuscript now states what "recovered" means —
read back from the authors' frozen archive and hash-verified, not re-extracted from the CDC
workbooks, which the archive does not contain — points to Table 1 for the full dimensions, and
says that the committed aggregates suffice to reproduce every reported quantity while the
variant-level table is withheld because each record carries a severity label.

No mathematical result changed in v1.8.1.

## 8. Version 1.8.2: a third pass, and the reading problem behind it

The third pass withdrew the Proposition 2 objection, confirming the condition is correct as
stated. It raised one new defect and one conceptual point.

**The reported singleton typo is not in the document.** The claim is that
`[(S) + S(N-S)]` should read `[binom(S,2) + S(N-S)]`. The LaTeX source carries `\binom S2` at
both places where the expression occurs, in the manuscript at equation (11) and in the supplement
in the singleton paragraph, and the typeset PDF shows the binomial correctly. Text extraction
splits a binomial coefficient across two lines, and the reader dropped the lower index. No change
was made, because there is nothing to change.

**The conceptual point was fair and is addressed.** Proposition 5 now states that `p` is the
common latent prevalence of the model, a parameter and not an observable, and in particular not
`K/N`; and that because the conditional law does not depend on `p`, nothing has to be estimated,
the common-prevalence assumption being a modelling statement about the clusters rather than a
consequence of exchangeability.

**Everything else in the pass is the same reading failure, now three times over.** The pass
reports the supplement truncated at page 7 and the methodology truncated after page 1, and marks
the Gaussian variance, validation optimism, the power analysis, the Holm family and the bivariate
exponent as "unknown status" for that reason. The delivered files are 19 and 23 pages and contain
all of it. Across the three passes the reported stopping point moved from page 8 to page 7 to
page 1 while the documents grew, which is the signature of a reader limit rather than of a
defect.

Rather than answer a fourth round of the same, v1.8.2 ships a reviewer pack: both documents split
into parts of at most six pages, with pages unaltered so formulas stay typeset, and complete
plain-text renderings of both, each headed by a warning that extraction flattens mathematics and
that the PDF is authoritative for formulas. The pack also maps each "unknown status" item to the
section that contains it, and records that the aggregate profiles and the code are in the
repository rather than in either PDF.

No mathematical result changed in v1.8.2.

## 9. Version 1.8.3: a corrected worked covariance

With the full supplement in hand, the reviewer verified every outstanding item and found one
numerical discrepancy: the worked covariance of the two within-cluster statistics was reported as
`1/20`, while their independent calculation for the configuration as described gave `11/180`.

**They were right that something was wrong, and the fault was in the description rather than in
the number.** The configuration the supplement described — sizes (2,3,3), counts (1,1,2),
"distinct scores" — does give `11/180`, exactly as they computed: the per-cluster laws are
`A_1 in {0,1}` with variance `1/4` and `A_2, A_3 in {0,1/2,1}` with variance `1/6`, independent,
so the covariance is `(1/15)(1/4 + 1/3 + 1/3) = 11/180`. The value `1/20` came from the cell that
produced it, which used score vectors containing a tied pair in each of the two size-three
clusters. Writing the example up, the tie pattern was dropped and the configuration was described
as having distinct scores. The number was carried over from a configuration the text no longer
described.

The supplement now states the distinct-score configuration, gives the two per-cluster laws and
their variances, derives `11/180` in one line, and adds the point the error exposed: the value
depends on the tie pattern as well as on the class counts. Replacing the distinct scores in the
two size-three clusters by one tied pair each leaves both marginals at one half, leaves `W`,
`|M|` and the allocation count unchanged, and moves the covariance to `1/20` — so the
configuration has to be stated exactly. What does not depend on the configuration, and what the
example exists to establish, is that the covariance is nonzero and the two statistics are
therefore not two independent tests.

Three tests now pin this: the distinct-score configuration at `11/180`, the tied configuration at
`1/20`, and a check across three configurations that both marginals are exactly one half and the
covariance is never zero. `test_exact_distribution.py` runs 18 tests.

This was the only discrepancy found across 23 supplement pages and 19 manuscript pages.

## 10. Version 1.9.0: the supplement's proofs expanded

Every proof in the supplement has been written out in full, at the author's request. The
mathematics is unchanged; what changed is that each step is now on the page. The supplement grows
from 23 to 30 pages.

**Section 2, the restricted maximum**, is rebuilt from running prose into stated results with
proofs. Two identities that the rest of the section leans on are isolated first: the pair count
`T - W = sum_{r<s}(a_r b_s + a_s b_r)`, proved by partitioning the opposite-class pairs, and the
cross-product form `m_s a_r - m_r a_s = a_r b_s - a_s b_r = m_r m_s (p_r - p_s)`, proved by
expanding and cancelling, which is why the same quantity appears as a contrast of counts, a
difference of cross-products and a size-weighted difference of proportions. The exact maximum is
then proved in four labelled steps: what the score controls, one pair at a time, existence of a
single strict order attaining every pairwise maximum, and the value, with
`max(u,v) = [(u+v) + |u-v|]/2` carrying the final algebra. A corollary states exactly which
scores attain it. The simple bound and its deficit are a proposition with both directions of the
equality case argued. The decomposition is proved by splitting the double sum and the bound
`|theta - theta_B| <= W/T` is derived rather than asserted, with a note that the coefficients are
pair-count fractions and not variance fractions. The O(R log R) sweep is a proposition with a
correctness proof, including why ties in p may be broken arbitrarily.

**Section 3, the null moments.** The multivariate hypergeometric marginal is proved by counting.
The exact variance now carries a two-step proof: bilinearity reducing the variance of the sum to
a double sum of covariances, then the observation that each summand depends only on the two,
three or four clusters in the union of its edges, so the earlier lemma applies. Two cautions are
added that the one-line proof had left implicit: disjoint edges are not independent when K is
fixed, and the double sum has about 3.5e10 terms at the F8 histogram, which is why the motif
regrouping is needed. The singleton contribution is derived in two steps with the conditional
expectations computed explicitly, rather than quoted.

**Section 9, the equal-size asymptotic.** The histogram identity is now a lemma proved by
counting ordered pairs and noting the diagonal contributes nothing. The passage from the identity
to the limit is written out, including why the denominator is eventually positive, and the final
constant `1/(2 sqrt(pi p (1-p)))` is obtained by substitution rather than stated, with the
observation that the familiar `1/sqrt(pi m)` is the p = 1/2 case only.

**Section 10, the Gaussian law.** Each of the four covariance computations is done separately and
labelled. The conditional law of the score difference is obtained by writing `Z = d + (Z - d)`
with the second term independent of the first. The Student-t step, previously a single sentence,
is now the full chain: `||d||^2 = cV` with `V ~ chi^2_q`, the conditional probability as a normal
CDF, linearity over the T pairs with no independence needed, and the division by `sqrt(V/q)` that
turns the expectation into `F_{t_q}`. The fixed-q expansion is derived term by term, with the
point that the coefficient carries `E sqrt(V)`, strictly below `sqrt(q)` by Jensen.

**Section 11, the validation nulls.** The fixed-score null expectation is now a proposition with
a proof that conditions on a pair being opposite-labelled, uses `h(u,v) + h(v,u) = 1` including
the tied case, and notes that no independence between pairs is required. The within-cluster
version is given explicitly, with a warning that it is an expectation under a null while
Lemma 3 was a deterministic identity: the two coincide in value and differ entirely in content.

**Section 13, the inequalities.** The sharper mixed-cluster bound is a proposition with proof.
The total-variation inequality is a lemma with proof, and is then applied twice, to the two
within-cluster weightings and to the pooled statistic. The covariance form of the gap is derived.
The exact conditional tail is a proposition with a three-part proof covering integrality of the
doubled midrank numerator, the factorisation of the generating function, and why the result is a
ratio of integers rather than an approximation. The duplicated variance-reduction paragraph was
removed, that material now living with the variance theorem it belongs to.

All 42 tests pass and both documents rebuild from a clean clone. No numerical result changed.

## 11. Version 1.9.1: AI-writing audit, and Word deliverables

Both documents were scanned against the Wikipedia WikiProject AI Cleanup field guide to
AI-generated prose, by pattern, with mathematics and comments stripped so that only prose was
judged. The substantive categories are clean:

| Indicator | Manuscript | Supplement |
|---|---|---|
| Undue emphasis on significance, legacy, broader trends | 0 | 0 |
| Vague attribution ("experts argue", "observers have") | 0 | 0 |
| "Despite its ... faces several challenges" formula | 0 | 0 |
| Promotional AI vocabulary (delve, pivotal, testament, showcase, robust, ...) | 0 | 1 |

Two changes were made and one flag was deliberately left alone.

**Changed.** The single vocabulary hit, "are additionally checked" in the verification protocol,
became "are also checked". And the roadmap in Section 1 still listed "the covariance 1/20" among
the exact numerical claims: a leftover from the v1.8.3 correction, which had reached the
derivation but not the roadmap. It now reads 11/180, matching the worked configuration. The audit
found this, not the review.

**Left alone.** "Fold-specific training prevalence can be negatively associated with held-out
prevalence" uses "associated with" in its statistical sense, with the relationship stated and
signed. The guide's concern is vague allusion standing in for a stated relationship; rewording
here would make the claim less precise, not more.

The 33 present-participle clauses the scan flagged were inspected individually. All carry
mathematical content: "giving [equation]", "costing 3/7", "breaking ties arbitrarily",
"contributing W/2 to the numerator". None is the flagged pattern, which is an evaluative tack-on
such as "highlighting its importance". They stay. The guide itself warns against treating its
signs as the problem to be fixed, since cosmetic edits only make detection harder while leaving
the substance untouched; the substance here is proofs, and the participles are load-bearing.

**Word deliverables.** Both documents are now also supplied as .docx, converted from the LaTeX
with pandoc. Equations are native Word (OMML): 285 in the manuscript and 1,212 in the supplement,
with 4 tables and 4 figures, and 14 tables respectively. Cross-references were resolved from the
compiled .aux files before conversion, so 104 references that would otherwise have appeared as
literal placeholders such as [eq:crossform] now carry their numbers; both files have zero
unresolved references. The conversion copies had \Bigl, \rm and similar macros normalised so
that every math block converts; the LaTeX sources were not altered for this.

One caveat for the Word files. LibreOffice's PDF export does not render inline OMML and shows
those equations as blanks; Microsoft Word renders them natively. A pandoc round-trip of the .docx
back to markdown returns every equation intact, which is how the content was verified. The LaTeX
remains the typesetting source of record.

## 12. Version 1.9.2: a gap review made from extracted text

Two lists of gaps were supplied, written from text extracted from the v1.9.1
PDFs. The lists are answered here in three groups.

### 12.1 Items that are not gaps in the documents

The reviewer's copy of the manuscript held the abstract and one paragraph, and
the copy of the supplement held no tables. The following are all present in
v1.9.1 and needed no change: manuscript Sections 5 to 12 and its propositions and
theorems; Table S1 and the other thirteen supplementary tables; the Gaussian
sections; the simulation, power, coverage and validation results; the six-test
Holm family (manuscript Table 2); the observed statistics at F8 and F9
(manuscript Tables 1 and 3); `reviewer_code/`. Equation numbers, absolute-value
bars and section numbers are correct in the PDF and were lost in extraction. The
theorem numbers are consecutive: lemmas, propositions, theorems and corollaries
share one counter.

Three mathematical points were raised and are correct as they stood:
- Proposition 6, equality case. Both directions are proved.
- Proposition 12, the mixing step. The arithmetic is right. The display is
  rewritten so that both terms show the same form.
- The worked polynomials for sizes (1,2,2). Rechecked by hand and by the tests.

### 12.2 Items that were real

| Item | What was wrong | Change |
|---|---|---|
| Cross-reference | "Proposition 1 of the manuscript" for the exact maximum | Now Proposition 3; Proposition 1 is matched to Lemma 3 |
| "Theorem 1" in the supplement | The supplement has no Theorem 1 of its own | Stated as the manuscript's Theorem 1, equation for the mean, with its one-line proof |
| K_m, K_1, N_m | Used before or without definition | Defined in Section 1 |
| D | Read as a number and as a random variable without saying which | Section 1 says which reading applies where; the split into singleton and nonsingleton parts is an identity with its own equation |
| D(n) | Used ten pages before the table n is defined | Pointer added |
| Null named for the mean | "under the null named" | The global null is the default; the exact-size mean has its own symbol |
| Corollary 5 | "A sum is maximal exactly when each term is" is not valid in general | The proof now uses the bound of each term by its own maximum |
| Theorem 4, Step 3 | Attainment argued by absence of cycles | Direct construction: each pair is shown to contribute its maximum |
| Proposition 9 | "The increment formula returns zero for that pair" | The tied pair's term is zero; the increment as a whole need not be |
| Lemma 13 | No normalising constant for exact-size margins | Both constants stated and proved |
| Recurrence | State does not enforce the margins | See 12.3 |
| Exact-size moments | Not derived | New Proposition 16 |
| Exact-size null as a model | Only the global null was matched to a model | Proposition 17, second statement |
| Off-diagonal covariance | Asserted, not quantified | Diagonal share given: 3.0% and 4.8% |
| Size patterns | "at most 126" | 203 |
| Notation | M, A, T, p and S each used twice | Sweep totals renamed; symbol list added |
| Section references | "Sections 10 and 8"; "Sections 2 to 8 contain proofs" | Corrected |
| Power paragraph | Sat in the Gaussian variance section | Moved to the exact-law section |

### 12.3 Errors found while checking, not in the lists

- Pairs of edges at F8: 132,355 squared is 1.75e10. The text said 3.5e10.
  Section 10 of this register repeats the old figure and is superseded here.
- Occupancy tables: 2.85e19 at F8 and 5.74e15 at F9. The supplement and the
  manuscript said both exceed 1e18.
- The recurrence. Section 6 of this register records a state space of order
  N^3 K, about 1.6e11 at F8. That count is for the state (size total, positive
  total, contrast), which is not a sufficient state: after two all-negative
  singletons and after one all-negative cluster of size two it is (2,0,0) in
  both cases, and the clusters still to be placed differ. A correct recurrence
  carries the number of clusters of each size already placed. Its state count
  is at most 2.3e17 at F8 and 5.4e14 at F9. The claim is withdrawn and the text
  says so. No result depended on it: the implementation enumerates tables
  directly.
- Four lines ran past the right margin in the supplement, including the
  variance formula for the apparent AUROC. They are reset.

### 12.4 What was not done

- No simulation was rerun. No committed result file changed.
- The mapped analyses were not rerun; they need the restricted table.
- The exact-size tail at the reported histograms is still a Monte Carlo
  estimate. Only its mean and variance are now exact.

## 13. Version 1.9.3: the complete second list

The second list was first received cut off in its section on the worked
example. The complete list adds sections 5.3 to 13. They are answered here.

Not gaps in the documents, because the material is present in v1.9.1:
- "Latent prevalence dispersion is never defined" and "non-identifiability is
  not proved". Supplement Section 6 defines the model with a prevalence law for
  each size, proves the plug-in identity, proves that sizes up to m identify m
  moments and no more, and gives the factorial-moment estimand. The reviewer's
  copy ended at the two-nulls proposition.
- The Gaussian results, the same-fold and pooled out-of-fold result, the
  simulations, the Holm family, the sharper mixed-cluster bound and the exact
  within-cluster test. All are stated and proved in the manuscript and in
  supplement Sections 7 to 14.
- "Proposition 8 gives the range as half-open". The source and the PDF say
  the closed interval. Extraction turned the closing bracket into a
  parenthesis, as it did for the range 0.219 to 0.781.
- "No Theorems 1 to 3". One counter numbers lemmas, propositions, theorems and
  corollaries, so the first three results are Lemmas 1 to 3.
- The worked polynomials, which the list itself confirms.

Real, and changed in 1.9.3:

| Item | Change |
|---|---|
| Worked data give sizes and K but not the counts | Size-by-count tables for F8 and F9 printed in Section 1, with the observed contrast and maximum |
| The maximum is a bound for cluster-level scores only | Stated in Section 1 |
| Edge cases not mentioned (one cluster, absent size, no singletons, all singletons) | One paragraph in Section 1; Corollary 15 covers the last case |
| Theorem 4, Step 2: "in all three cases" | The three cases written out |
| Theorem 4, Step 4: lemmas cited by equation number only | Cited by name with the substitution shown |
| Table count after the margin constraint not given | The text says it has not been counted and why the cap uses the count before it |

Already changed in 1.9.2 and listed again here: the stratum totals, the
multiplicity in Corollary 15, the pattern count, the sweep's tie argument, the
recurrence and the exact-size moments.

Not changed: the abstract. The list reads the abstract's Gaussian sentence as
a claim about clustered data. The manuscript and Section 1 of the supplement
both say that the Gaussian results concern a fitted rule on unclustered data.

## 14. Version 1.9.4: a review of the 1.9.3 supplement

| Point | Finding | Action |
|---|---|---|
| 9, 17: F9 row for size six "inconsistent" | Not an error. Source and PDF read 0, 0, 0, 1, 0, 0, 0 with one residue and three positives. The reviewer's text had eight numbers where the row has nine | Dots added in cells that cannot occur; the test parses the LaTeX table and checks every row |
| 3, 16: Proposition 6 equality | Correct, ambiguous wording | Restated |
| 1: stratified permutation | Correct, not spelled out | Spelled out with the uniformity argument |
| 5: no bound for the equal-cluster average | Asserted | Counterexample given |
| 9, 10: "from these tables alone" | A calculation is needed | Wording changed |
| 6, 19: capital and lower-case count | Easy to miss | Symbol list says which is which |
| 4: "forfeits its whole contribution" | Imprecise | Reworded in supplement and manuscript |
| 2: tie convention for the two statistics | Implicit | Stated |
| 7, 8, 12 to 15, 18, 20 | The review confirms these as correct | None |
| 11 | Forward reference to a section the reviewer did not have | None |

## 15. Version 1.9.5: tone and references

This version answers a request from the authors, not a review. It changes
wording and references. No number, proof, test or figure file changed.

| Item | Finding | Action |
|---|---|---|
| References | All 55 entries were already cited, in order of first citation | None |
| Manuscript floats | Figures 3 and 4 and two tables were never referred to in the text | Each is now referred to, with a sentence on what it shows |
| Table order | The fixed-score table was cited before the Holm table but numbered after it | The two changed places: fixed score is Table 2, Holm family is Table 3 |
| Supplementary tables in the manuscript | S1 to S4, S7, S8, S12 and S13 were cited only as "the supplement" | Cited by number |
| Supplementary tables in the supplement | Nine of fourteen were never referred to | Section 15 of the supplement now describes each table |
| Abstract and introduction | "We derive", "full finite-sample distribution", "the contribution here is to unite" | Restated as what is given and for which designs; the limit on enumeration is in the abstract |
| Reporting section | Written as instructions | Retitled "Suggestions for reporting" and written as suggestions from one worked example |
| Discussion | Limitations listed in one sentence | Each limitation stated, including that the apparent-score result covers one Gaussian rule |
| Corrective phrasing | Many sentences of the form "X, not Y" | Rewritten as plain statements where the contrast added nothing |
| Supplement wording | "The objection is half right", "not decorative", "the honest statement", "refutes", "resolves", "by contrast, is clean" | Reworded |
| Captions | "New", "original" and "post-review" described the revision, not the content | Removed in five generated tables and three figure captions |

Sections 12.1 and earlier name manuscript tables by their numbers at the
version they describe. From 1.9.5 the Holm family is manuscript Table 3 and the
fixed-score estimates are Table 2.
