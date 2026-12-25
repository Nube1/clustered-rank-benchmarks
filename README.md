# Clustered rank benchmarks
**Exact attainable AUROC, permutation calibration and validation optimism**

An anonymised, versioned reproducibility companion for the Statistical Methods in Medical Research submission. The paper studies discrimination when multiple observations share a residue or another cluster, distinguishing attainable ranking, conditional association, fitted-model discrimination and generalisation.

## Quick start from the Git bundle

The release bundle is a self-contained Git repository (history, branches and tags), not a folder masquerading as a repository. Install Git and Python 3.12. From a directory containing the downloaded bundle:

```sh
git clone Clustered_Rank_Benchmarks_v1.9.7.bundle clustered-rank-benchmarks
cd clustered-rank-benchmarks
git checkout main
git log --oneline --decorate
git tag -n
python -m venv .venv
```

Activate with `source .venv/bin/activate` on Linux/macOS, or `.\.venv\Scripts\Activate.ps1` in Windows PowerShell (if activation is disabled, use `.\.venv\Scripts\python.exe` in place of python). Then:

```sh
python -m pip install -r requirements-lock.txt
python -m reviewer_code doctor
python -m reviewer_code verify
python -m reviewer_code render --check-tables
python -m reviewer_code render --check-tables --pdf
```

The final command needs pdfLaTeX and standard LaTeX packages. Outputs go to `build/paper/`, never the tracked paper directory. The manuscript is `maths_methods.pdf`; the proof supplement is `Mathematical_Supplement.pdf`. The plain source ZIP is an alternative if you do not have Git. On Unix-like systems optional Makefile targets mirror these commands.

## Run the complete analyses

```sh
python -m reviewer_code simulate --compare
python -m reviewer_code mapped "/path/to/matched_benchmark_variants.csv" --compare
```

The first re-runs public synthetic experiments (fixed seeds; may take several minutes). The second is optional and requires the authorised original matched substitution CSV; it includes expensive permutations and refits. It checks the exact source hash, schema, labels and cohort counts before proceeding. The table is deliberately absent from the release. Fresh outputs go into separate ignored build directories. To render an alternative run, place copies of all committed JSON results and the new results in a separate directory, then use `render --results-dir <directory> --output-dir <build-directory>` (omit `--check-tables` when intentionally varying settings).

## Repository structure

| Path | Purpose |
|---|---|
| `paper/` | LaTeX article, 55 references, proof supplement, four vector figures and generated tables |
| `reviewer_code/` | Statistical estimators, simulations, audited mapped-cohort routines, test suite and CLI |
| `reviewer_code/results/` | Fixed aggregate results, including fitted-score decomposition |
| `reviewer_code/inputs/` | Historical aggregate inputs, not the restricted source table |
| `docs/new_reference_audit.csv` | 28 added works, bibliographic details, source links and relevance |
| `docs/reporting_framework.md` | Operational reporting map and estimand distinctions |
| `docs/revision_notes.md` | Changes, completed checks and outstanding validation |
| `.github/workflows/reproducibility.yml` | Automated verification, generated-table checks and PDF build on GitHub Actions when deployed |

## Interpretation and release status

Version 1.5.1 preserves the expansion from 27 to 52 references, explicitly differentiates within-residue, between-residue, pooled and within-fold AUROC, and records a new descriptive decomposition of grouped held-out four-feature scores. All published synthetic result JSON files were independently regenerated in the release environment and matched the tracked outputs. The previous archive's 17-feature model cannot be independently refitted from the available inputs. The matched data's full upstream extraction, score versioning and development-cohort overlap remain unresolved for the illustrative benchmark. Clinical model development and clinical validation are not objectives or completion criteria of this mathematical study. Mathematical proofs, computational checks and Monte Carlo experiments provide the core evidence.

The source package is anonymous. Author names, title page, cover letter, credentials and row-level data are not in Git. The repository has a public remote at https://github.com/Nube1/clustered-rank-benchmarks, and the included CI definition runs there on each push. The authors made it public so that editors and reviewers can open the link given on the title page of the submission. No licence has been added yet. No new license is asserted for third-party data or score sources.

## Version 1.9.2: gap review

A review of the v1.9.1 supplement, made from extracted text, was checked item by
item against the full documents and the code. Six statements were corrected: one
cross-reference to the manuscript, three counts (pairs of edges, size patterns,
occupancy tables), the description of a recurrence that could not enumerate
tables as stated, and the relation between the two admissible sets. Two results
were added: the exact mean and variance of the restricted maximum under
exact-size margins, and the reading of the exact-size null as a model with a
prevalence for each cluster size. Several proofs and definitions were completed.
See `docs/review_response.md` section 12.

`reviewer_code/exact_distribution.py` gains `exact_moments`, which returns the
exact mean and variance under either margin scheme at any histogram, in rational
arithmetic.

Version 1.9.3 answers the remainder of the same review. The supplement now
prints the size-by-count tables for both histograms, so the worked values can be
recomputed from the supplement alone, and states the degenerate cases.
`test_exact_distribution.py` now runs 26 tests. See `docs/review_response.md`
section 13.

Version 1.9.4 answers a review of 1.9.3. No number changed. The printed tables
were confirmed against the committed profiles, and the test now reads them from
the LaTeX source. Seven passages were reworded. See section 14.

Version 1.9.5 changes wording and references only. No number, proof or test
changed. Claims in both documents are stated more modestly, every table and
figure is now referred to in the text, and manuscript Tables 2 and 3 changed
places so that tables are cited in number order. See section 15.

Version 1.9.6 adds the repository address to the manuscript's data and code
statement and replaces the AI disclosure with the authors' statement on the use
of AI tools. Nothing else changed.

Version 1.9.7 moves the repository address from the manuscript to the title
page, because the journal reviews double anonymised. The manuscript says where
the address can be found.

## Version 1.8.0: critique response

Four genuine defects corrected (the bivariate exponent, the plug-in identity's moment condition,
the moment-identification claim, the uniform-integrability step), two gaps closed with new results
(closed-form orthant correlations for the apparent-AUROC variance; the randomisation and
model-based nulls shown to coincide), one critique claim refuted (the simple bound's attainment
characterisation is correct), and a new notation section making the supplement self-contained.
See docs/review_response.md section 5. `test_exact_distribution.py` now runs 15 tests.

## Version 1.7.0: the full exact null law

Version 1.7.0 adds the whole finite-sample distribution of the restricted maximum, not only its
moments. `reviewer_code/exact_distribution.py` implements the occupancy-table law
`P(z) = sum_n w(n) z^D(n) / sum_n w(n)` with integer weights and integer contrasts, under a global
label margin and under exact-size margins, with exact upper tails, a documented enumeration limit
and a sampled-shuffle fallback above it. `reviewer_code/test_exact_distribution.py` checks it
against exhaustive item-level enumeration on 760 global and 4,166 size-conditioned designs, against
the two worked polynomials for sizes (1,2,2), and against the published exact null means
0.9380862199 (F8) and 0.9053867300 (F9), recomputed independently from the pairwise hypergeometric.

The supplement adds the counting proof and the recurrence ordered by `a/m`; singleton cancellation
under exact-size margins and the resulting equivalence of the nonsingleton test; a population
estimand with its plug-in identity, the bounded-size non-identification of latent prevalence
dispersion, and the factorial-moment target that *is* identified for sizes two and above; the joint
law of the two within-cluster statistics and the sharp range between their weightings; and the
Gaussian apparent-AUROC variance decomposition with an exactly zero apparent-test covariance under
the null. Supplementary Table S14 reports the identified dispersion, split by the law of total
variance into within-size and between-size parts.

Run `python -m reviewer_code verify` for all five test scripts, including the new one.

## Version 1.6.0: mathematical revision
The review-driven revision adds the exact finite null SD and size-pair decomposition, sharper mixed-cluster bound, exact conditional rank-test convolution, size-conditioned and nonsingleton tests, Holm sensitivity family, formal alternative-specific power and grid inversion, within-cluster coverage, covariance sensitivity, fold-null diagnosis, refitting sensitivity, and frozen-source score/label join audit. See docs/review_response.md. The mathematical supplement now includes all additional design tables and proofs. In particular, the minimum six-test Holm-adjusted p is 0.0585 and F8's size-conditioned maximum test is 0.12355; earlier nominal findings are qualified accordingly. Clinical model validation is outside scope.

Reproduce extended synthetic experiments using the committed aggregate profiles:
\`\`\`sh
python -m reviewer_code extend --compare
\`\`\`
With the authorised original matched CSV and benchmark archive (neither distributed):
\`\`\`sh
python -m reviewer_code extend --mapped-csv "/path/to/matched_benchmark_variants.csv" --compare
python -m reviewer_code provenance "/path/to/Haemophilia_Endpoint_Benchmark_v1.0.0_Source.zip" --compare
\`\`\`
The latter checks frozen normalized labels, all four scores, canonical AM and pLDDT values and reference residues for all retained rows. It does not reconstruct the upstream CDC extraction or verify score development-cohort overlap.
