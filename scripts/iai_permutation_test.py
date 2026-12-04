"""Permutation calibration of real MHC-II IAI values.

Null model: self and viral %Rank values are independent across alleles.
Viral ranks are permuted across alleles B times; observed IAI is compared with
its own permutation null. BH-FDR is applied across alleles.
"""
from __future__ import annotations
import json
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(r"E:\2026all\2026paper\mypaper\output\BRCC3_repro")
B = 20000


def bh_fdr(p: np.ndarray) -> np.ndarray:
    p = np.asarray(p, float)
    n = len(p)
    order = np.argsort(p)
    q = np.empty(n)
    prev = 1.0
    for rank, idx in enumerate(order[::-1]):
        prev = min(prev, p[idx] * n / (n - rank))
        q[idx] = min(prev, 1.0)
    return q


def main():
    df = pd.read_csv(ROOT / "HLA_II_real_recomputed.csv").reset_index(drop=True)
    rs = df["Self_Rank_Best"].to_numpy(float)
    rv = df["Viral_Rank_Best"].to_numpy(float)
    phi = float(df["Phi"].iloc[0])
    eps = float(df["Epsilon"].iloc[0])

    rng = np.random.default_rng(42)
    null = np.empty((B, len(df)))
    for b in range(B):
        perm = rng.permutation(rv)
        null[b] = phi * np.log((rs + eps) / (perm + eps))

    p = (1 + np.sum(null >= df["IAI_Real"].to_numpy()[None, :], axis=0)) / (B + 1)
    q = bh_fdr(p)
    df["IAI_Permutation_P"] = p
    df["IAI_Permutation_Q"] = q
    df["IAI_Significant"] = q < 0.05
    df.to_csv(ROOT / "HLA_II_calibrated.csv", index=False)

    summary = {
        "n_alleles": len(df),
        "permutations": B,
        "significant_alleles_q005": int(df["IAI_Significant"].sum()),
        "null_mean": float(null.mean()),
        "null_95pct": float(np.percentile(null, 95)),
        "top_alleles": df.nlargest(5, "IAI_Real")[["Allele", "IAI_Real", "IAI_Permutation_Q"]].to_dict("records"),
    }
    json.dump(summary, open(ROOT / "iai_calibration_summary.json", "w"), indent=2)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
