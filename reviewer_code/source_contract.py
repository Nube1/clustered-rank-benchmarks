"""Verify that the supplied mapped CSV is precisely the archived source.
Do not distribute rows, or silently substitute a different cohort.
"""
from pathlib import Path
import hashlib
import pandas as pd
import numpy as np

SOURCE_SHA256 = "5733affd44dce789cbc365caa84bf2ddf8d217efdb88419b3960620dd8c56fc2"
PREDICTORS = ["AlphaMissense", "REVEL", "BLOSUM_damage", "pLDDT"]
REQUIRED = {"dataset", "gene", "mutation", "pos", "label", "mild_flag", *PREDICTORS}
EXPECTED = {"F8": (855, 521, 515), "F9": (386, 250, 192)}

def digest(path):
    with Path(path).open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()

def read_archive(path):
    """Return complete-case CDC severe/moderate cohorts; only aggregate metadata to callers."""
    if digest(path) != SOURCE_SHA256:
        raise ValueError("Source SHA-256 mismatch: the published cohort is not reproduced.")
    d = pd.read_csv(path)
    missing = REQUIRED - set(d.columns)
    if missing:
        raise ValueError(f"Required columns absent: {sorted(missing)}")
    d = d[(d.dataset == "CDC") & ~d.mild_flag.eq(True) & d.gene.isin(EXPECTED)].dropna(subset=PREDICTORS).copy()
    for gene, expected in EXPECTED.items():
        z = d[d.gene == gene]
        if not z.mutation.is_unique or z.pos.isna().any() or not z.label.isin([0, 1]).all():
            raise ValueError(f"{gene}: non-unique substitutions, missing residue or nonbinary class")
        if not np.isfinite(z[PREDICTORS].to_numpy(float)).all():
            raise ValueError(f"{gene}: nonfinite predictors")
        parsed = z.mutation.str.extract(r"(\d+)")[0]
        if parsed.isna().any() or not np.array_equal(parsed.astype(int).to_numpy(), z.pos.to_numpy(int)):
            raise ValueError(f"{gene}: residue mapping mismatch")
        actual = (len(z), int(z.label.sum()), int(z.pos.nunique()))
        if actual != expected:
            raise ValueError(f"{gene}: cohort contract mismatch: {actual} != {expected}")
    return d
