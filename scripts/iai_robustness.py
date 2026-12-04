"""Robustness checks for real MHC-II IAI values.

Adds:
  1. stratified permutation within HLA family (DQ/DR/DP);
  2. percentile-rank permutation;
  3. bootstrap CI for the mean observed IAI distribution.

Outputs:
  IAI_stratified_calibrated.csv
  IAI_robustness_summary.json
"""
from __future__ import annotations
import json
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(r"E:\2026all\2026paper\mypaper\output\BRCC3_repro")
B = 20000


def bh_fdr(p):
    p = np.asarray(p, float)
    n = len(p)
    order = np.argsort(p)
    q = np.empty(n)
    prev = 1.0
    for rank, idx in enumerate(order[::-1]):
        prev = min(prev, p[idx] * n / (n - rank))
        q[idx] = min(prev, 1.0)
    return q


def family(allele: str) -> str:
    if "DQ" in allele:
        return "DQ"
    if "DR" in allele:
        return "DR"
    if "DP" in allele:
        return "DP"
    return "OTHER"


def main():
    df = pd.read_csv(ROOT / "HLA_II_real_recomputed.csv").reset_index(drop=True)
    rs = df["Self_Rank_Best"].to_numpy(float)
    rv = df["Viral_Rank_Best"].to_numpy(float)
    phi = float(df["Phi"].iloc[0])
    eps = float(df["Epsilon"].iloc[0])
    obs = df["IAI_Real"].to_numpy(float)
    fam = df["Allele"].map(family).to_numpy()

    rng = np.random.default_rng(42)

    # global permutation (reproduce primary)
    null_global = np.empty((B, len(df)))
    for b in range(B):
        null_global[b] = phi * np.log((rs + eps) / (rng.permutation(rv) + eps))
    p_global = (1 + np.sum(null_global >= obs[None, :], axis=0)) / (B + 1)

    # family-stratified permutation
    null_strat = np.empty((B, len(df)))
    indices_by_fam = {f: np.where(fam == f)[0] for f in np.unique(fam)}
    for b in range(B):
        perm = rv.copy()
        for f, idx in indices_by_fam.items():
            perm[idx] = rng.permutation(rv[idx])
        null_strat[b] = phi * np.log((rs + eps) / (perm + eps))
    p_strat = (1 + np.sum(null_strat >= obs[None, :], axis=0)) / (B + 1)

    # percentile-rank permutation
    rs_pct = pd.Series(rs).rank(pct=True).to_numpy() * 100
    rv_pct = pd.Series(rv).rank(pct=True).to_numpy() * 100
    obs_pct = phi * np.log((rs_pct + eps) / (rv_pct + eps))
    null_pct = np.empty((B, len(df)))
    for b in range(B):
        null_pct[b] = phi * np.log((rs_pct + eps) / (rng.permutation(rv_pct) + eps))
    p_pct = (1 + np.sum(null_pct >= obs_pct[None, :], axis=0)) / (B + 1)

    for name, p, o in [("Global", p_global, obs), ("Stratified", p_strat, obs), ("Percentile", p_pct, obs_pct)]:
        df[f"P_{name}"] = p
        df[f"Q_{name}"] = bh_fdr(p)
        df[f"Observed_{name}"] = o
    df["HLA_Family"] = fam
    df.to_csv(ROOT / "IAI_stratified_calibrated.csv", index=False)

    boot_means = []
    for _ in range(10000):
        boot_means.append(rng.choice(obs, size=len(obs), replace=True).mean())
    summary = {
        "n_alleles": len(df),
        "permutations": B,
        "families": {f: int(np.sum(fam == f)) for f in np.unique(fam)},
        "significant_global_q005": int((df["Q_Global"] < 0.05).sum()),
        "significant_stratified_q005": int((df["Q_Stratified"] < 0.05).sum()),
        "significant_percentile_q005": int((df["Q_Percentile"] < 0.05).sum()),
        "mean_IAI": float(obs.mean()),
        "mean_IAI_boot_CI95": [float(np.percentile(boot_means, 2.5)), float(np.percentile(boot_means, 97.5))],
        "top_allele": df.loc[df["Observed_Global"].idxmax(), "Allele"],
        "top_IAI": float(obs.max()),
    }
    json.dump(summary, open(ROOT / "IAI_robustness_summary.json", "w"), indent=2)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
