"""Verify the original D:/project/TCR_Antigen_AI raw files against manuscript claims."""
from __future__ import annotations
import math
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

BASE = Path(r"D:\project\TCR_Antigen_AI")
OUT = BASE / "results/highdim_outlier/highdim_outliers.csv"
SEQ = BASE / "features/human_9mers.csv"
S3 = BASE / "islandMS/投稿/supplementaryfile/S3_Boundary_Profiles.csv"
S4 = BASE / "islandMS/投稿/supplementaryfile/S4_High_Value_Cryptic_Candidates.csv"

KD = {
    "A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5,
    "Q": -3.5, "E": -3.5, "G": -0.4, "H": -3.2, "I": 4.5,
    "L": 3.8, "K": -3.9, "M": 1.9, "F": 2.8, "P": -1.6,
    "S": -0.8, "T": -0.7, "W": -0.9, "Y": -1.3, "V": 4.2,
}


def descriptors(seq: str):
    cnt = Counter(seq)
    n = len(seq)
    return (
        -sum((v / n) * math.log2(v / n) for v in cnt.values()),
        sum(KD[a] for a in seq) / n,
        sum(cnt.get(a, 0) for a in "FWY") / n,
        cnt.get("C", 0) / n,
        (cnt.get("P", 0) + cnt.get("G", 0)) / n,
    )


def main():
    out = pd.read_csv(OUT)
    bidx = out[out["Outlier"] == True]["Index"].to_numpy()
    cidx = out[out["Outlier"] == False].sample(n=len(bidx), random_state=42)["Index"].to_numpy()
    need = set(bidx) | set(cidx)

    seqs = {}
    with open(SEQ, encoding="utf-8") as f:
        next(f)
        for i, line in enumerate(f):
            if i in need:
                seqs[i] = line.strip().split(",")[0]

    s3 = pd.read_csv(S3)
    boundary_from_s2 = [seqs[int(i)] for i in bidx]
    exact = sum(a == b for a, b in zip(s3["Sequence"].tolist(), boundary_from_s2))
    print(f"S2 outlier index -> S3 sequence exact match: {exact}/{len(s3)}")

    b = np.array([descriptors(seqs[int(i)]) for i in bidx])
    c = np.array([descriptors(seqs[int(i)]) for i in cidx])
    names = ["Entropy", "GRAVY", "Aromatic", "Cys_Ratio", "PG_Ratio"]
    for j, name in enumerate(names):
        p = mannwhitneyu(b[:, j], c[:, j], alternative="two-sided").pvalue
        print(f"{name:10s} B={b[:,j].mean():.6f} C={c[:,j].mean():.6f} p={p:.6g}")

    s4 = pd.read_csv(S4)
    p2 = set("LMVI")
    p9 = set("VLIA")
    passed = s3[s3["Sequence"].apply(lambda s: len(s) == 9 and s[1] in p2 and s[8] in p9)]
    print(f"Actual S4 code motif: {len(passed)}/1000; S4 rows={len(s4)}; overlap={len(set(passed.Sequence)&set(s4.Sequence))}")
    print(f"S4 GRAVY mean with Biopython/Kyte-Doolittle scale: {np.mean([descriptors(s)[1] for s in s4.Sequence]):.5f}")


if __name__ == "__main__":
    main()
