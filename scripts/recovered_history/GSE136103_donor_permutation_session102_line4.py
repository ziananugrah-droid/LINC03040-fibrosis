
# CELL 4 — DONOR-LEVEL CONDITION COMPARISON

import itertools
import numpy as np
import pandas as pd

def compare_conditions(data, label):

    sub = data.loc[
        data["total_cells"] > 0
    ].copy()

    healthy = sub.loc[
        sub["condition"] == "Uninjured",
        "detection_pct"
    ].to_numpy(dtype=float)

    cirrhotic = sub.loc[
        sub["condition"] == "Cirrhotic",
        "detection_pct"
    ].to_numpy(dtype=float)

    print(f"\n===== {label} =====")
    print("Uninjured donors:", len(healthy))
    print("Cirrhotic donors:", len(cirrhotic))

    if min(len(healthy), len(cirrhotic)) < 2:
        print("Insufficient donors for comparison")
        return

    observed = cirrhotic.mean() - healthy.mean()

    pooled = np.concatenate([healthy, cirrhotic])
    n_healthy = len(healthy)

    permutations = []

    for idx in itertools.combinations(
        range(len(pooled)), n_healthy
    ):
        mask = np.zeros(len(pooled), dtype=bool)
        mask[list(idx)] = True

        difference = (
            pooled[~mask].mean()
            - pooled[mask].mean()
        )
        permutations.append(difference)

    permutations = np.array(permutations)

    p_value = np.mean(
        np.abs(permutations) >= abs(observed) - 1e-12
    )

    print(f"Mean Uninjured detection: {healthy.mean():.4f}%")
    print(f"Mean Cirrhotic detection: {cirrhotic.mean():.4f}%")
    print(f"Difference (Cirrhotic - Uninjured): {observed:.4f} pp")
    print(f"Exact permutation p-value: {p_value:.6f}")
    print("Permutations:", len(permutations))

    return {
        "analysis": label,
        "n_uninjured": len(healthy),
        "n_cirrhotic": len(cirrhotic),
        "mean_uninjured_pct": healthy.mean(),
        "mean_cirrhotic_pct": cirrhotic.mean(),
        "difference_pp": observed,
        "permutation_p": p_value
    }

results = []

r1 = compare_conditions(
    donor_table,
    "ALL EVALUABLE DONORS"
)
if r1 is not None:
    results.append(r1)

r2 = compare_conditions(
    donor_table.loc[
        donor_table["total_cells"] >= 20
    ],
    "SENSITIVITY: >=20 CHOLANGIOCYTES"
)
if r2 is not None:
    results.append(r2)

comparison_results = pd.DataFrame(results)

comparison_results.to_csv(
    RESULTS / "GSE136103_donor_condition_comparison.csv",
    index=False
)