# Anonymous reproducibility companion
**Clustered rank benchmarks: exact attainable AUROC, permutation calibration and validation optimism**

## Contents and verification boundaries
- `results/actual_cohort_audit.json`: actual matched-substitution cohort aggregates; includes sizes, exact null means, 19,999 global and conditional permutations, 4,999 residue bootstrap draws, and fixed-histogram synthetic power analysis.
- `results/actual_model_audit.json`: new four-feature logistic refit, grouped CV and paired comparisons, 999 whole-pipeline global permutations, 499 cluster bootstrap refits.
- `results/{lda,coverage,cv,leakage}.json`: synthetic simulation results, not clinical data.
- `results/cohorts.json` and `inputs/`: archived aggregate benchmark results and historical synthetic profiles; included for regression checks, not the primary new cohort analysis. The archival 17-feature fit is not the independently refitted four-feature model.
- `analysis.py` and `test_analysis.py`: simulation generation, exact statistical calculations and independent checks.
- `mapped_audit.py` and `mapped_model.py`: executable cohort analyses requiring an authorised copy of the previously matched substitution table. No substitution-level data are included.
- `build_smmr.py`: reconstructs the paper's monochrome vector figures, tables and numerical macros from aggregate JSON.

## Run
Requires Python 3 and the pinned packages in requirements.txt. From this directory:
```sh
python -m pip install -r requirements.txt
python test_analysis.py
python test_mapped_outputs.py
# Re-run synthetic experiments (can take considerable time)
python analysis.py
# With authorised source table only:
python mapped_audit.py /path/to/matched_benchmark_variants.csv results/actual_cohort_audit.json
python mapped_model.py /path/to/matched_benchmark_variants.csv results/actual_model_audit.json
# Regenerate paper tables, macros and figures; sibling paper/ folder required:
python build_smmr.py
```
The output includes only aggregate results. Never put the matched source table in the review archive. The original CDC workbook extraction, full structural feature matrix, score-version matching and original development-cohort overlap have not been independently reconstructed. The archived 17-feature nested model cannot be independently refitted with the available input.

## Data source
CDC CHAMP/CHBMP public-use source: https://www.cdc.gov/hemophilia/mutation-project/
The actual source is a previously matched substitution table in the archived benchmark package, not the raw CDC source files. It has SHA-256:
`5733affd44dce789cbc365caa84bf2ddf8d217efdb88419b3960620dd8c56fc2`.
Required input columns: `dataset`, `gene`, `mutation`, `pos`, `label`, `mild_flag`, `AlphaMissense`, `REVEL`, `BLOSUM_damage`, `pLDDT`. Severe=1; moderate=0. Restrict to CDC rows, exclude mild rows, require four complete mapped scores. Unique substitutions, class counts, residue mapping, restricted maximum and fixed AUROC are cross-checked against archived aggregates. Use only in accordance with source data restrictions. No patient-level data or identifiable records were used. Resampling is at the residue level, not patient level.

## Compile
Use a standard LaTeX distribution (pdfLaTeX with amsmath, amssymb, amsthm, graphicx, booktabs, microtype, natbib, hyperref and geometry). In sibling paper/:
```sh
pdflatex maths_methods.tex
pdflatex maths_methods.tex
pdflatex Mathematical_Supplement.tex
pdflatex Mathematical_Supplement.tex
```

## Interpretation
Global and within-residue permutation tests target different exchangeability hypotheses. The refitting bootstrap is a sensitivity analysis, not proof of calibrated confidence intervals for cross-validation. Synthetic simulations do not validate clinical performance. Mathematical proofs and assumptions are in the supplement.
