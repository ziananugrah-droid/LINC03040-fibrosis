
# CELL 12 — F4 EXCLUSION SENSITIVITY

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

rows = []

for cfg in configs:

    data = pd.read_csv(RESULTS / cfg["file"])

    x = pd.to_numeric(
        data["fibrosis_stage"], errors="coerce"
    )
    y = pd.to_numeric(
        data[cfg["col"]], errors="coerce"
    )

    valid = x.notna() & y.notna()

    x = x[valid].to_numpy(dtype=float)
    y = y[valid].to_numpy(dtype=float)

    for scenario, mask in [
        ("Full F0-F4", np.ones(len(x), dtype=bool)),
        ("Exclude F4; F0-F3", x < 4)
    ]:
        xs = x[mask]
        ys = y[mask]

        rho, p = spearmanr(xs, ys)

        rows.append({
            "cohort": cfg["cohort"],
            "scenario": scenario,
            "n": len(xs),
            "rho": rho,
            "pvalue": p,
            "stages": int(np.unique(xs).size),
            "direction_positive": bool(rho > 0)
        })

f4_sensitivity = pd.DataFrame(rows)

print("===== F4 EXCLUSION SENSITIVITY =====")
display(f4_sensitivity)

f4_sensitivity.to_csv(
    RESULTS / "LINC03040_F4_exclusion_sensitivity.csv",
    index=False
)