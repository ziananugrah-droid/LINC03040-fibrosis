
# CELL 12 — PAIRED BOOTSTRAP FOR TWO VERIFIED COHORTS

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

RESULTS = (
    PROJECT / "results"
)

N_BOOT = 5000
BASE_SEED = 20261102

cohort_configs = [
    {
        "cohort": "GSE135251",
        "file": "GSE135251_disease_only_normalized_vector.csv",
        "expression": "normalized_expression",
        "expected_n": 206,
        "expected_rho": 0.435993776,
        "seed": BASE_SEED + 1
    },
    {
        "cohort": "GSE162694",
        "file": "GSE162694_normalization_provenance.csv",
        "expression": "normalized_using_112",
        "expected_n": 112,
        "expected_rho": 0.264226945,
        "seed": BASE_SEED + 2
    }
]

bootstrap_rows = []

for config in cohort_configs:

    df = pd.read_csv(
        RESULTS / config["file"]
    )

    x = pd.to_numeric(
        df["fibrosis_stage"], errors="coerce"
    ).to_numpy(dtype=float)

    y = pd.to_numeric(
        df[config["expression"]], errors="coerce"
    ).to_numpy(dtype=float)

    valid = np.isfinite(x) & np.isfinite(y)
    x, y = x[valid], y[valid]

    assert len(x) == config["expected_n"]

    observed = float(spearmanr(x, y).statistic)

    assert np.isclose(
        observed,
        config["expected_rho"],
        atol=1e-6
    ), f"Reference mismatch in {config['cohort']}"

    rng = np.random.default_rng(config["seed"])

    boot_rhos = []

    for _ in range(N_BOOT):

        idx = rng.integers(
            0, len(x), size=len(x)
        )

        xb, yb = x[idx], y[idx]

        if (
            np.unique(xb).size < 2
            or np.unique(yb).size < 2
        ):
            continue

        rho = spearmanr(xb, yb).statistic

        if np.isfinite(rho):
            boot_rhos.append(float(rho))

    boot_rhos = np.asarray(boot_rhos)

    if len(boot_rhos) < N_BOOT * 0.95:
        raise RuntimeError(
            f"Too many invalid bootstrap draws "
            f"in {config['cohort']}"
        )

    ci_low, ci_high = np.quantile(
        boot_rhos, [0.025, 0.975]
    )

    bootstrap_rows.append({
        "cohort": config["cohort"],
        "n": len(x),
        "rho": observed,
        "bootstrap_ci_low": ci_low,
        "bootstrap_ci_high": ci_high,
        "valid_draws": len(boot_rhos),
        "requested_draws": N_BOOT,
        "seed": config["seed"],
        "method": "Fixed-normalization paired percentile bootstrap"
    })

    print("\n====", config["cohort"], "====")
    print("n:", len(x))
    print("Observed rho:", round(observed, 6))
    print(
        "Bootstrap 95% CI:",
        round(ci_low, 6),
        round(ci_high, 6)
    )
    print("Valid draws:", len(boot_rhos))

bootstrap_two = pd.DataFrame(bootstrap_rows)

print("\n===== BOOTSTRAP SUMMARY =====")
display(bootstrap_two)

bootstrap_two.to_csv(
    RESULTS / "LINC03040_two_cohort_bootstrap.csv",
    index=False
)