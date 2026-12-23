# Clustered rank benchmarks
**Exact attainable AUROC, permutation calibration and validation optimism**

An anonymised, versioned reproducibility companion for the Statistical Methods in Medical Research submission. The paper studies discrimination when multiple observations share a residue or another cluster, distinguishing attainable ranking, conditional association, fitted-model discrimination and generalisation.

## Quick start from the Git bundle

The release bundle is a self-contained Git repository (history, branches and tags), not a folder masquerading as a repository. Install Git and Python 3.12. From a directory containing the downloaded bundle:

```sh
git clone Clustered_Rank_Benchmarks_v1.6.0.bundle clustered-rank-benchmarks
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

The source package is anonymous. Author names, title page, cover letter, credentials and row-level data are not in Git. There is no configured remote and the included CI definition has not run on a remote service. The release is intended for private author/reviewer reproducibility; before public release the authors must approve licensing, data access, authorship and journal anonymity arrangements. No new license is asserted for third-party data or score sources.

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
