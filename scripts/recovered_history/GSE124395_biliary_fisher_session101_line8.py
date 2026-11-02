
# CELL 7 — BILIARY EPITHELIAL DETECTION ENRICHMENT

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact
from statsmodels.stats.contingency_tables import Table2x2

BILIARY_CLUSTERS = {"4", "7", "24", "39"}

df = merged.dropna(subset=["cluster"]).copy()
df["is_biliary"] = df["cluster"].astype(str).isin(
    BILIARY_CLUSTERS
)

a = int((df["is_biliary"] & df["positive"]).sum())
b = int((df["is_biliary"] & ~df["positive"]).sum())
c = int((~df["is_biliary"] & df["positive"]).sum())
d = int((~df["is_biliary"] & ~df["positive"]).sum())

table = np.array([[a, b], [c, d]])

odds_ratio, p_value = fisher_exact(
    table, alternative="two-sided"
)

ci_low, ci_high = Table2x2(
    table
).oddsratio_confint()

biliary_rate = a / (a + b)
other_rate = c / (c + d)
rate_ratio = biliary_rate / other_rate

print("===== GSE124395 BILIARY ENRICHMENT =====")
print("Contingency table:")
print(table)

print(f"Biliary detection: {a}/{a+b} ({100*biliary_rate:.4f}%)")
print(f"Other detection: {c}/{c+d} ({100*other_rate:.4f}%)")
print(f"Detection rate ratio: {rate_ratio:.2f}")
print(f"Odds ratio: {odds_ratio:.2f}")
print(f"95% CI odds ratio: [{ci_low:.2f}, {ci_high:.2f}]")
print(f"Fisher exact p-value: {p_value:.4e}")

assert table.sum() == 10372
assert a + c == 29

summary = pd.DataFrame([{
    "dataset": "GSE124395",
    "target": "C6orf223",
    "annotated_cells": len(df),
    "biliary_positive": a,
    "biliary_total": a+b,
    "other_positive": c,
    "other_total": c+d,
    "detection_rate_ratio": rate_ratio,
    "odds_ratio": odds_ratio,
    "odds_ratio_CI_low": ci_low,
    "odds_ratio_CI_high": ci_high,
    "fisher_p_value": p_value
}])

summary.to_csv(
    RESULTS / "GSE124395_biliary_enrichment.csv",
    index=False
)