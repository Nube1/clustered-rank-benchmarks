# Revision response and evidence register — v1.6.0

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

Git native version 1.6.0 includes test and provenance commands. Source files and versioned aggregate records are sufficient to verify mathematical and public synthetic analyses; authorised source archive is needed for exact frozen-cohort reanalysis. No public GitHub upload and no remote CI run. No clinical validation requested or performed.
