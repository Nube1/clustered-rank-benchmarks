# Statistical analysis and reproducibility

Run from the repository root. See the main README for installation and PDF compilation.

```sh
python -m reviewer_code verify
python -m reviewer_code simulate --compare
python -m reviewer_code mapped "/path/to/matched_benchmark_variants.csv" --compare
python -m reviewer_code render --check-tables --pdf
```

## Analysis inventory
- `analysis.py`: simulation generation, finite-sample statistics, bootstrap coverage and cross-validation experiments.
- `mapped_audit.py`: actual matched-substitution cohort aggregates, exact null means, 19,999 global and conditional permutations, 4,999 residue bootstrap draws and fixed-histogram synthetic power analysis.
- `mapped_model.py`: four-feature fixed-penalty logistic refit, grouped CV, paired comparisons, 999 whole-pipeline global permutations, 499 cluster bootstrap refits.
- `decomposition.py`: fixed and fitted point estimates decomposed into pooled, residue-equal and pair-weighted within-residue, and between-residue AUROC. Fitted grouped scores are out-of-fold; the within-residue pairs share a held-out fold. Between-fold comparisons are descriptive.
- `source_contract.py`: exact SHA-256 source check and structural/cohort validation.
- `build_smmr.py`: generates monochrome vector figures, LaTeX tables and macros from JSON.
- `compare_results.py`: numerical regression comparison (exact integers, float tolerance 1e-7 relative / 1e-9 absolute).
- `test_*.py`: deterministic estimator, cohort aggregate and republication safeguards.
- `results/cohorts.json` and `inputs/`: archival aggregate benchmark/history and synthetic profiles used for regression checks, not the primary new cohort analysis.

## Data source restrictions
CDC CHAMP/CHBMP source: https://www.cdc.gov/hemophilia/mutation-project/

The mapped source is an archived, previously matched substitution table, not the original CDC workbooks. Its SHA-256 is `5733affd44dce789cbc365caa84bf2ddf8d217efdb88419b3960620dd8c56fc2`. Required columns: dataset, gene, mutation, pos, label, mild_flag, AlphaMissense, REVEL, BLOSUM_damage, pLDDT. Severe=1, moderate=0; restrict to CDC rows, exclude mild, require all four scores. F8: 855 substitutions, 521 severe, 515 residues; F9: 386 substitutions, 250 severe, 192 residues. No row-level source file is redistributed.

Do not substitute arbitrary data while claiming exact reproduction. The original CDC extraction, full structural feature matrix, score-version matching and predictor development-cohort overlap have not been independently reconstructed. The archived 17-feature fit is not the four-feature model. No patient-level records were used; clustering is by residue.

All new JSON outputs default to ignored `build/` subfolders. Global and within-residue permutations test different hypotheses of exchangeability. Refitting bootstrap intervals are sensitivity analyses, not a guarantee of calibrated cross-validation inference. The simulations assess statistical properties under specified designs, not clinical prediction or clinical validation. Proofs and assumptions are in the manuscript and supplement.

### Mathematical extension
- extensions.py: exact hypergeometric mean/variance by size motifs, exact integer convolution of conditional Mann–Whitney tails, size-stratified/non-singleton permutations, weight distribution, grouped full-pipeline refits and bootstrap sensitivity.
- extended_simulations.py: public aggregate-profile power, grid inversion, estimated-covariance and within-cluster coverage simulations.
- provenance.py: validates the source archive hash, frozen normalized label join, all four scores, direct canonical AlphaMissense and pLDDT and reference residue.
- extension_tables.py: generates the new LaTeX tables from aggregate results.
Run \`python -m reviewer_code extend --compare\` publicly and add \`--mapped-csv <path>\` only with permission. Use \`python -m reviewer_code provenance <archive> --compare\` for the frozen-source audit. See the root README.
