
# CELL 3 — PAIRED BOOTSTRAP SPEARMAN, GSE130970

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

rng = np.random.default_rng(20261102)
N_BOOT = 5000

df = pd.read_csv(
    RESULTS / "GSE130970_LINC03040_TPM_audit.csv"
)

stage = pd.to_numeric(
    df["fibrosis_stage"], errors="coerce"
).to_numpy()

expression = pd.to_numeric(
    df["log2_TPM_plus1"], errors="coerce"
).to_numpy()

valid = np.isfinite(stage) & np.isfinite(expression)

stage = stage[valid]
expression = expression[valid]

observed = spearmanr(stage, expression).statistic

bootstrap_rhos = []

for _ in range(N_BOOT):
    idx = rng.integers(
        low=0,
        high=len(stage),
        size=len(stage)
    )

    x = stage[idx]
    y = expression[idx]

    if len(np.unique(x)) < 2 or len(np.unique(y)) < 2:
        continue

    rho = spearmanr(x, y).statistic

    if np.isfinite(rho):
        bootstrap_rhos.append(rho)

bootstrap_rhos = np.asarray(bootstrap_rhos)

ci_low, ci_high = np.quantile(
    bootstrap_rhos, [0.025, 0.975]
)

print("===== GSE130970 BOOTSTRAP =====")
print("n:", len(stage))
print("Observed Spearman rho:", round(observed, 6))
print("Valid bootstrap draws:", len(bootstrap_rhos))
print("Percentile 95% CI:", (round(ci_low, 6),
                             round(ci_high, 6)))

print("\n===== FISHER-Z COMPARISON =====")

previous = effects.loc[
    effects["cohort"] == "GSE130970"
].iloc[0]

print(
    "Fisher-z approximate CI:",
    round(previous["rho_ci_low_approx"], 6),
    round(previous["rho_ci_high_approx"], 6)
)

bootstrap_result = pd.DataFrame([{
    "cohort": "GSE130970",
    "population": "All biopsies",
    "n": len(stage),
    "rho": observed,
    "bootstrap_ci_low": ci_low,
    "bootstrap_ci_high": ci_high,
    "n_bootstrap": N_BOOT,
    "valid_draws": len(bootstrap_rhos),
    "method": "Paired percentile bootstrap",
    "seed": 20261102
}])

display(bootstrap_result)

bootstrap_result.to_csv(
    RESULTS / "GSE130970_spearman_bootstrap.csv",
    index=False
)