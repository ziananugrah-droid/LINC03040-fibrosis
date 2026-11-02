
# CELL 11 — GSE162694 SIZE-FACTOR PROVENANCE

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

matrix162 = pd.read_csv(
    PROJECT / "data/raw/GSE162694_raw_counts.csv.gz",
    index_col=0
)

meta162 = pd.read_csv(
    PROJECT / "data/processed/GSE162694_metadata_aligned.csv"
)

assert matrix162.index.is_unique
assert matrix162.columns.is_unique
assert meta162["sample_id"].is_unique

sample_order = meta162["sample_id"].astype(str).tolist()

assert set(sample_order) == set(matrix162.columns)

matrix162 = matrix162.loc[:, sample_order]

target_id = "ENSG00000181577"
assert target_id in matrix162.index

stage = pd.to_numeric(
    meta162["fibrosis_stage"], errors="coerce"
)

staged_mask = stage.notna().to_numpy()
assert staged_mask.sum() == 112

count_values = matrix162.to_numpy(dtype=np.int64)

target_idx = matrix162.index.get_loc(target_id)

# The helper was defined in Cell 10.
norm143, sf143, eligible143 = median_ratio_target(
    count_values, target_idx
)

norm112, sf112, eligible112 = median_ratio_target(
    count_values[:, staged_mask], target_idx
)

rho143_factors = spearmanr(
    stage[staged_mask],
    norm143[staged_mask]
).statistic

rho112_factors = spearmanr(
    stage[staged_mask],
    norm112
).statistic

print("===== GSE162694 NORMALIZATION AUDIT =====")
print("All samples:", len(meta162))
print("Staged samples:", staged_mask.sum())
print("Eligible genes (143):", eligible143)
print("Eligible genes (112):", eligible112)

print("\n===== COMPARISON WITH PREVIOUS RESULT =====")
print("Size factors from 143:", round(rho143_factors, 9))
print("Size factors from 112:", round(rho112_factors, 9))
print("Previously saved rho:", 0.2642269452091405)

audit162 = pd.DataFrame([
    {
        "method": "Size factors from all 143",
        "n": 112,
        "rho": rho143_factors
    },
    {
        "method": "Size factors refitted on 112",
        "n": 112,
        "rho": rho112_factors
    }
])

display(audit162)

# Preserve both vectors for later comparison.
pd.DataFrame({
    "sample_id": np.array(sample_order)[staged_mask],
    "fibrosis_stage": stage[staged_mask].to_numpy(),
    "normalized_using_143": norm143[staged_mask],
    "normalized_using_112": norm112
}).to_csv(
    RESULTS / "GSE162694_normalization_provenance.csv",
    index=False
)