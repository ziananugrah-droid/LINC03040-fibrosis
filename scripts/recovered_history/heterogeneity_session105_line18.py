
# CELL 15 — EXPLORATORY CROSS-COHORT HETEROGENEITY

import numpy as np
import pandas as pd
from scipy.stats import chi2

df = pd.read_csv(
    RESULTS / "LINC03040_three_cohort_bootstrap_summary.csv"
)

assert len(df) == 3
assert df["cohort"].is_unique
assert (df["rho"].abs() < 1).all()

# Fisher-z transformation
z = np.arctanh(df["rho"].to_numpy(dtype=float))

# Approximate variance; not bootstrap-derived
n = df["n"].to_numpy(dtype=float)
variance = 1.0 / (n - 3.0)
weight = 1.0 / variance

# Inverse-variance weighted center, used only for Q
center_z = np.sum(weight * z) / np.sum(weight)

Q = float(np.sum(weight * (z - center_z)**2))
df_Q = len(z) - 1
p_Q = float(chi2.sf(Q, df_Q))

I2 = max(0.0, (Q - df_Q) / Q) * 100 if Q > 0 else 0.0

# DerSimonian-Laird tau-squared, diagnostic only
C = np.sum(weight) - (
    np.sum(weight**2) / np.sum(weight)
)

tau2_DL = max(0.0, (Q - df_Q) / C)

diagnostics = pd.DataFrame([{
    "k_cohorts": len(df),
    "total_observations": int(n.sum()),
    "cochran_Q": Q,
    "Q_df": df_Q,
    "Q_pvalue": p_Q,
    "I2_percent": I2,
    "tau2_DL_fisher_z": tau2_DL,
    "method": "Approximate Fisher-z heterogeneity diagnostic",
    "status": "EXPLORATORY_NOT_FINAL_INFERENCE"
}])

print("===== HETEROGENEITY DIAGNOSTICS =====")
display(diagnostics)

print("\n===== COHORT INPUTS =====")
display(
    df[[
        "cohort", "n", "rho",
        "bootstrap_ci_low", "bootstrap_ci_high"
    ]]
)

diagnostics.to_csv(
    RESULTS / "LINC03040_heterogeneity_diagnostics.csv",
    index=False
)

print(
    "\nCAUTION: Only three cohorts; "
    "I2 and tau2 are unstable. "
    "Do not interpret a non-significant Q "
    "as proof of homogeneity."
)