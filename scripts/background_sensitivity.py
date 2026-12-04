"""Sensitivity analysis of composition-aware mimicry calibration.

Compare five background definitions:
  combined, comp_only, physchem_only, random, exact_composition

Outputs:
  sensitivity_backgrounds.csv
  sensitivity_summary.json
  layer33_300bg_calibration.csv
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
N_BG = 2000
B = 1000

KD = {
    "A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5,
    "Q": -3.5, "E": -3.5, "G": -0.4, "H": -3.2, "I": 4.5,
    "L": 3.8, "K": -3.9, "M": 1.9, "F": 2.8, "P": -1.6,
    "S": -0.8, "T": -0.7, "W": -0.9, "Y": -1.3, "V": 4.2,
}
AA = list("ACDEFGHIKLMNPQRSTVWY")


def feat(seq: str):
    cnt = Counter(seq)
    n = len(seq)
    entropy = -sum((v / n) * math.log2(v / n) for v in cnt.values())
    gravy = sum(KD.get(a, 0.0) for a in seq) / n
    arom = sum(cnt.get(a, 0) for a in "FWY") / n
    cys = cnt.get("C", 0) / n
    pg = (cnt.get("P", 0) + cnt.get("G", 0)) / n
    comp = np.array([cnt.get(a, 0) / n for a in AA])
    return np.concatenate([[entropy, gravy, arom, cys, pg], comp]), tuple(cnt.get(a, 0) for a in AA)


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


def p_max_from_bg(bg, obs, rng):
    bg = bg[np.isfinite(bg)]
    boots = np.array([rng.choice(bg, size=len(bg), replace=True).max() for _ in range(B)])
    return (1 + np.sum(boots >= obs)) / (B + 1)


def main():
    s5 = pd.read_csv(BASE / "S5_Identified_Candidates_Local.csv")
    top = pd.read_csv(ROOT / "mimicry_recomputed.csv")
    meta = np.load(CHUNK / "viral_meta.npy", allow_pickle=True)
    viral_seqs = [str(x[2]) for x in meta]
    self_seqs = list(s5["Sequence"])
    obs = top["Semantic_Similarity"].to_numpy(float)

    viral_feat, viral_counts = zip(*[feat(s) for s in viral_seqs])
    viral_feat = np.vstack(viral_feat)
    self_feat, self_counts = zip(*[feat(s) for s in self_seqs])
    self_feat = np.vstack(self_feat)

    mean = viral_feat.mean(axis=0)
    sd = viral_feat.std(axis=0) + 1e-9
    z_viral = (viral_feat - mean) / sd
    z_self = (self_feat - mean) / sd

    strategies = ["combined", "comp_only", "physchem_only", "random", "exact_composition"]
    bg_idx = {s: np.full((len(s5), N_BG), -1, dtype=int) for s in strategies}
    exact_n = np.zeros(len(s5), dtype=int)
    rng = np.random.default_rng(42)

    for i, self_seq in enumerate(self_seqs):
        forbidden = np.array([j for j, s in enumerate(viral_seqs) if s == self_seq], dtype=int)
        # combined
        w = np.array([2.0] * 5 + [1.0] * 20)
        d = np.sqrt(((z_viral - z_self[i]) ** 2) * w).sum(axis=1)
        d[forbidden] = np.inf
        idx = np.argpartition(d, N_BG - 1)[:N_BG]
        bg_idx["combined"][i] = idx[np.argsort(d[idx])]
        # comp only
        d = np.sqrt(((z_viral[:, 5:] - z_self[i, 5:]) ** 2).sum(axis=1))
        d[forbidden] = np.inf
        idx = np.argpartition(d, N_BG - 1)[:N_BG]
        bg_idx["comp_only"][i] = idx[np.argsort(d[idx])]
        # physchem only
        d = np.sqrt(((z_viral[:, :5] - z_self[i, :5]) ** 2).sum(axis=1))
        d[forbidden] = np.inf
        idx = np.argpartition(d, N_BG - 1)[:N_BG]
        bg_idx["physchem_only"][i] = idx[np.argsort(d[idx])]
        # random
        pool = np.setdiff1d(np.arange(len(viral_seqs)), forbidden, assume_unique=True)
        bg_idx["random"][i] = rng.choice(pool, size=N_BG, replace=False)
        # exact composition
        target = self_counts[i]
        hits = np.array([j for j, c in enumerate(viral_counts) if c == target and viral_seqs[j] != self_seq])
        exact_n[i] = len(hits)
        if len(hits) > 0:
            take = hits if len(hits) <= N_BG else rng.choice(hits, size=N_BG, replace=False)
            bg_idx["exact_composition"][i, :len(take)] = take

    need = {}
    for s in strategies:
        for i in range(len(s5)):
            for pos, g in enumerate(bg_idx[s][i]):
                if g >= 0:
                    need.setdefault(int(g), []).append((s, i, pos))

    self_emb = np.load(CHUNK / "self_emb.npy").astype(np.float64)
    self_emb /= np.linalg.norm(self_emb, axis=1, keepdims=True)
    bg_sim = {s: np.full((len(s5), N_BG), np.nan) for s in strategies}
    for f in sorted(CHUNK.glob("viral_emb_*.npy")):
        e = np.load(f).astype(np.float64)
        e /= np.linalg.norm(e, axis=1, keepdims=True)
        start = int(f.stem.split("_")[-1]) * 2000
        rows = [g for g in need if start <= g < start + e.shape[0]]
        if not rows:
            continue
        mat = e[np.array(rows) - start] @ self_emb.T
        for j, g in enumerate(rows):
            for s, i, pos in need[g]:
                bg_sim[s][i, pos] = mat[j, i]

    rng2 = np.random.default_rng(7)
    long_rows = []
    summary = {}
    for s in strategies:
        ps, zs, p99, hits = [], [], [], []
        for i in range(len(s5)):
            bg = bg_sim[s][i, np.isfinite(bg_sim[s][i])]
            if len(bg) < 10:
                p = 1.0
                z = (obs[i] - bg.mean()) / (bg.std(ddof=1) + 1e-12) if len(bg) > 1 else np.nan
            else:
                p = p_max_from_bg(bg, obs[i], rng2)
                z = (obs[i] - bg.mean()) / (bg.std(ddof=1) + 1e-12)
            ps.append(p); zs.append(z); p99.append(np.percentile(bg, 99) if len(bg) else np.nan)
            long_rows.append({"Strategy": s, "Self_Peptide": self_seqs[i], "Observed_Top": obs[i], "BG_n": len(bg), "BG_p99": np.percentile(bg, 99) if len(bg) else np.nan, "Z": z, "P_maxstat": p})
        q = bh_fdr(np.array(ps))
        for i in range(len(s5)):
            long_rows[-len(s5) + i]["Q_maxstat"] = q[i]
            long_rows[-len(s5) + i]["Significant"] = bool(q[i] < 0.05)
        summary[s] = {
            "significant_q005": int((q < 0.05).sum()),
            "median_z": float(np.nanmedian(zs)) if np.isfinite(zs).any() else None,
            "mean_bg_p99": float(np.nanmean(p99)),
            "median_exact_bg_n": int(np.median(exact_n)) if s == "exact_composition" else None,
        }
    pd.DataFrame(long_rows).to_csv(ROOT / "sensitivity_backgrounds.csv", index=False)
    json.dump(summary, open(ROOT / "sensitivity_summary.json", "w"), indent=2)
    print(json.dumps(summary, indent=2))

    # layer33 300-background comparison, same口径 as layer24
    cal = np.load(ROOT / "calibration_background_similarities.npz")["bg_sim"][:, :300]
    rng3 = np.random.default_rng(11)
    rows = []
    for i, seq in enumerate(self_seqs):
        bg = cal[i, np.isfinite(cal[i])]
        p = p_max_from_bg(bg, obs[i], rng3)
        rows.append({"Self_Peptide": seq, "Observed_Top": obs[i], "BG_n": len(bg), "BG_p99": np.percentile(bg, 99), "Z": (obs[i]-bg.mean())/(bg.std(ddof=1)+1e-12), "P_maxstat": p})
    df300 = pd.DataFrame(rows)
    df300["Q_maxstat"] = bh_fdr(df300["P_maxstat"].to_numpy())
    df300["Significant"] = df300["Q_maxstat"] < 0.05
    df300.to_csv(ROOT / "layer33_300bg_calibration.csv", index=False)
    print(f"layer33 300-bg significant: {int(df300['Significant'].sum())}/35")


if __name__ == "__main__":
    main()
