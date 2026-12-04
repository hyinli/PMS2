"""Composition-aware calibration of ESM-2 mimicry scores.

For each of the 35 candidate self-peptides:
  1. select 2,000 composition/physicochemistry-matched viral peptides;
  2. compute true ESM-2 cosine similarities to that background;
  3. convert the observed top-match similarity into z-score, empirical p-value,
     max-statistic p-value and BH q-value.

Outputs:
  calibrated_mimicry.csv
  calibration_background_similarities.npz
  calibration_summary.json
"""
from __future__ import annotations
import json
import math
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(r"E:\2026all\2026paper\mypaper\output\BRCC3_repro")
BASE = Path(r"E:\2026all\2026paper\mypaper\0BRCC3")
CHUNK = ROOT / "viral_emb_chunks"

KD = {
    "A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5,
    "Q": -3.5, "E": -3.5, "G": -0.4, "H": -3.2, "I": 4.5,
    "L": 3.8, "K": -3.9, "M": 1.9, "F": 2.8, "P": -1.6,
    "S": -0.8, "T": -0.7, "W": -0.9, "Y": -1.3, "V": 4.2,
}
AA = list("ACDEFGHIKLMNPQRSTVWY")


def descriptors(seq: str) -> np.ndarray:
    cnt = Counter(seq)
    n = len(seq)
    entropy = -sum((v / n) * math.log2(v / n) for v in cnt.values())
    gravy = sum(KD.get(a, 0.0) for a in seq) / n
    arom = sum(cnt.get(a, 0) for a in "FWY") / n
    cys = cnt.get("C", 0) / n
    pg = (cnt.get("P", 0) + cnt.get("G", 0)) / n
    comp = np.array([cnt.get(a, 0) / n for a in AA])
    return np.concatenate([[entropy, gravy, arom, cys, pg], comp])


def bh_fdr(p: np.ndarray) -> np.ndarray:
    p = np.asarray(p, dtype=float)
    n = len(p)
    order = np.argsort(p)
    q = np.empty(n, dtype=float)
    prev = 1.0
    for rank, idx in enumerate(order[::-1]):
        i = n - rank
        val = p[idx] * n / i
        prev = min(prev, val)
        q[idx] = min(prev, 1.0)
    return q


def main():
    s5 = pd.read_csv(BASE / "S5_Identified_Candidates_Local.csv")
    top = pd.read_csv(ROOT / "mimicry_recomputed.csv")
    pair = pd.read_csv(ROOT / "pairwise_similarity_recomputed.csv")
    meta = np.load(CHUNK / "viral_meta.npy", allow_pickle=True)
    viral_seqs = [str(x[2]) for x in meta]
    self_emb = np.load(CHUNK / "self_emb.npy").astype(np.float64)
    self_emb /= np.linalg.norm(self_emb, axis=1, keepdims=True)

    # candidate order in S5 must match self_emb order
    assert list(s5["Sequence"]) == list(top["Self_Peptide"])
    pair_by_self = pair.set_index("Self_Peptide")["True_ESM2_Similarity"]

    viral_desc = np.vstack([descriptors(s) for s in viral_seqs])
    feat_mean = viral_desc.mean(axis=0)
    feat_sd = viral_desc.std(axis=0) + 1e-9
    viral_z = (viral_desc - feat_mean) / feat_sd

    self_desc = np.vstack([descriptors(s) for s in s5["Sequence"]])
    self_z = (self_desc - feat_mean) / feat_sd

    N_BG = 2000
    need: dict[int, list[int]] = {}
    bg_indices: dict[int, np.ndarray] = {}
    for i in range(len(s5)):
        # descriptor-space nearest neighbours; composition vector receives weight 1,
        # global descriptors receive weight 2 to avoid over-dominance by rare residues.
        weights = np.array([2.0] * 5 + [1.0] * 20)
        dist = np.sqrt(((viral_z - self_z[i]) ** 2) * weights).sum(axis=1)
        idx = np.argpartition(dist, N_BG - 1)[:N_BG]
        idx = idx[np.argsort(dist[idx])]
        bg_indices[i] = idx
        for g in idx:
            need.setdefault(int(g), []).append(i)

    bg_sim = np.full((len(s5), N_BG), np.nan)
    for f in sorted(CHUNK.glob("viral_emb_*.npy")):
        e = np.load(f).astype(np.float64)
        e /= np.linalg.norm(e, axis=1, keepdims=True)
        start = int(f.stem.split("_")[-1]) * 2000
        local = {}
        for g, owners in need.items():
            if start <= g < start + e.shape[0]:
                local[g] = e[g - start]
        if not local:
            continue
        # batch dot products for all requested rows
        rows = np.array(sorted(local))
        mat = e[rows - start] @ self_emb.T
        for j, g in enumerate(rows):
            for i in need[int(g)]:
                pos = int(np.where(bg_indices[i] == g)[0][0])
                bg_sim[i, pos] = mat[j, i]

    rng = np.random.default_rng(42)
    B = 2000
    rows = []
    for i, r in s5.iterrows():
        bg = bg_sim[i, np.isfinite(bg_sim[i])]
        obs = float(top.loc[i, "Semantic_Similarity"])
        obs_pair = float(pair_by_self.loc[r["Sequence"]])
        mean, sd = bg.mean(), bg.std(ddof=1) + 1e-12
        z = (obs - mean) / sd
        z_pair = (obs_pair - mean) / sd
        p_pair = (1 + np.sum(bg >= obs_pair)) / (len(bg) + 1)
        p_top = (1 + np.sum(bg >= obs)) / (len(bg) + 1)
        boot_max = np.array([rng.choice(bg, size=len(bg), replace=True).max() for _ in range(B)])
        p_max = (1 + np.sum(boot_max >= obs)) / (B + 1)
        rows.append({
            "Self_Peptide": r["Sequence"],
            "Self_Source_Protein": r["Source_Protein"].split(" [")[0],
            "Observed_Top_Cosine": obs,
            "Observed_S7_Pair_Cosine": obs_pair,
            "BG_n": len(bg),
            "BG_mean": mean,
            "BG_sd": sd,
            "BG_p99": np.percentile(bg, 99),
            "BG_max": bg.max(),
            "Z_top_vs_BG": z,
            "Z_S7pair_vs_BG": z_pair,
            "P_pair": p_pair,
            "P_top": p_top,
            "P_maxstat": p_max,
            "Delta_top_minus_BG_p99": obs - np.percentile(bg, 99),
        })
    df = pd.DataFrame(rows)
    df["Q_maxstat"] = bh_fdr(df["P_maxstat"].to_numpy())
    df["Q_pair"] = bh_fdr(df["P_pair"].to_numpy())
    df["Calibrated_Hit"] = df["Q_maxstat"] < 0.05
    df.to_csv(ROOT / "calibrated_mimicry.csv", index=False)
    bg_index_matrix = np.vstack([bg_indices[i] for i in range(len(s5))])
    np.savez_compressed(ROOT / "calibration_background_similarities.npz", bg_sim=bg_sim, bg_indices=bg_index_matrix)

    summary = {
        "n_candidates": len(df),
        "raw_threshold_0.9_hits": int((df["Observed_Top_Cosine"] >= 0.9).sum()),
        "calibrated_q005_hits": int(df["Calibrated_Hit"].sum()),
        "mean_z_top": float(df["Z_top_vs_BG"].mean()),
        "median_z_top": float(df["Z_top_vs_BG"].median()),
        "mean_bg_p99": float(df["BG_p99"].mean()),
        "mean_obs_top": float(df["Observed_Top_Cosine"].mean()),
        "background_size_per_peptide": N_BG,
        "bootstrap_replicates": B,
    }
    json.dump(summary, open(ROOT / "calibration_summary.json", "w"), indent=2)
    print(json.dumps(summary, indent=2))
    print(df[["Self_Peptide", "Observed_Top_Cosine", "BG_p99", "Z_top_vs_BG", "P_maxstat", "Q_maxstat"]].head(10).to_string(index=False))


if __name__ == "__main__":
    main()
