
# CELL 10 — GSE135251 FULL VS DISEASE-ONLY SIZE FACTORS

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

with np.load(
    PROJECT / "data/processed/GSE135251"
    / "GSE135251_counts_matrix.npz",
    allow_pickle=False
) as z:
    counts135 = z["counts"]
    genes135 = z["gene_ids"].astype(str)
    samples135 = z["sample_ids"].astype(str)

meta135 = pd.read_csv(
    PROJECT / "data/processed/GSE135251"
    / "GSE135251_metadata_clean.csv"
)

meta135 = meta135.set_index("geo_accession").loc[
    samples135
]

assert meta135.index.is_unique
assert len(meta135) == 216

gene_pos = np.flatnonzero(
    genes135 == "ENSG00000181577"
)
assert len(gene_pos) == 1

def median_ratio_target(count_matrix, target_row):
    """Return target normalized counts and number of eligible genes."""
    eligible = np.all(count_matrix > 0, axis=1)
    positive = count_matrix[eligible].astype(np.float64)

    if positive.shape[0] == 0:
        raise ValueError("No eligible genes for ratio normalization")

    log_geo_mean = np.log(positive).mean(axis=1)

    log_ratios = np.log(positive) - log_geo_mean[:, None]
    size_factors = np.median(np.exp(log_ratios), axis=0)

    target = count_matrix[target_row].astype(np.float64)
    return target / size_factors, size_factors, int(eligible.sum())

disease_mask = (
    meta135["disease"].astype(str).str.lower() != "control"
).to_numpy()

assert disease_mask.sum() == 206

# Estimate size factors on all 216
norm_full, sf_full, eligible_full = median_ratio_target(
    counts135, int(gene_pos[0])
)

# Use the 216-sample size factors on 206 disease samples
rho_reused = spearmanr(
    meta135.loc[disease_mask, "fibrosis_stage"],
    norm_full[disease_mask]
).statistic

# Re-estimate size factors using only the 206 disease samples
norm_disease, sf_disease, eligible_disease = median_ratio_target(
    counts135[:, disease_mask], int(gene_pos[0])
)

rho_refitted = spearmanr(
    meta135.loc[disease_mask, "fibrosis_stage"],
    norm_disease
).statistic

print("===== GSE135251 SIZE-FACTOR PROVENANCE =====")
print("Eligible genes, full:", eligible_full)
print("Eligible genes, disease-only:", eligible_disease)
print("Disease-only n:", int(disease_mask.sum()))

print("\nReuse full-cohort factors:", round(rho_reused, 9))
print("Refit disease-only factors:", round(rho_refitted, 9))
print("Previous disease-only rho:", 0.435994)

audit135 = pd.DataFrame([
    {
        "method": "Reuse full-cohort factors",
        "n": 206,
        "rho": rho_reused
    },
    {
        "method": "Refit disease-only factors",
        "n": 206,
        "rho": rho_refitted
    }
])

display(audit135)

pd.DataFrame({
    "geo_accession": samples135[disease_mask],
    "fibrosis_stage": pd.to_numeric(
        meta135.loc[disease_mask, "fibrosis_stage"]
    ).to_numpy(),
    "normalized_expression": norm_disease
}).to_csv(
    RESULTS / "GSE135251_disease_only_normalized_vector.csv",
    index=False
)