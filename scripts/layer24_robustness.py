"""Robustness check using ESM-2 layer 24 instead of layer 33.

For each candidate, the layer-33 top viral match is rescored in layer 24 and
compared with the same composition-matched background (first 1,000 peptides).
"""
from __future__ import annotations
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import pearsonr, spearmanr

import esm2_loader as L

ROOT = Path(r"E:\2026all\2026paper\mypaper\output\BRCC3_repro")
BASE = Path(r"E:\2026all\2026paper\mypaper\0BRCC3")
CHUNK = ROOT / "viral_emb_chunks"
N_BG = 300
B = 500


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
    s5 = pd.read_csv(BASE / "S5_Identified_Candidates_Local.csv")
    top = pd.read_csv(ROOT / "mimicry_recomputed.csv")
    meta = np.load(CHUNK / "viral_meta.npy", allow_pickle=True)
    viral_seqs = [str(x[2]) for x in meta]
    cal = np.load(ROOT / "calibration_background_similarities.npz")
    bg_sim33 = cal["bg_sim"][:, :N_BG]
    bg_idx = cal["bg_indices"][:, :N_BG]

    self_seqs = list(s5["Sequence"])
    top_viral = list(top["Viral_Match_Sequence"])

    sequences = []
    for i in range(len(s5)):
        sequences.append(self_seqs[i])
        sequences.append(top_viral[i])
        sequences.extend(viral_seqs[int(g)] for g in bg_idx[i])
    # index maps
    seen = {}
    uniq = []
    for s in sequences:
        if s not in seen:
            seen[s] = len(uniq)
            uniq.append(s)

    print(f"Embedding {len(uniq)} unique sequences at layer 24 ...", flush=True)
    model = L.load_model("cpu")
    tok = L.load_tokenizer()
    emb = L.embed_peptides(uniq, model, tok, batch_size=32, layer=24).astype(np.float64)
    emb /= np.linalg.norm(emb, axis=1, keepdims=True)

    rng = np.random.default_rng(42)
    rows = []
    for i, r in s5.iterrows():
        si = seen[self_seqs[i]]
        ti = seen[top_viral[i]]
        obs24 = float(emb[si] @ emb[ti])
        bg24 = np.array([emb[seen[viral_seqs[int(g)]]] @ emb[si] for g in bg_idx[i]])
        z24 = (obs24 - bg24.mean()) / (bg24.std(ddof=1) + 1e-12)
        z33 = (float(top.loc[i, "Semantic_Similarity"]) - bg_sim33[i].mean()) / (bg_sim33[i].std(ddof=1) + 1e-12)
        boot = np.array([rng.choice(bg24, size=len(bg24), replace=True).max() for _ in range(B)])
        p24 = (1 + np.sum(boot >= obs24)) / (B + 1)
        boot33 = np.array([rng.choice(bg_sim33[i], size=N_BG, replace=True).max() for _ in range(B)])
        p33 = (1 + np.sum(boot33 >= top.loc[i, "Semantic_Similarity"])) / (B + 1)
        rows.append({
            "Self_Peptide": r["Sequence"],
            "Layer33_Top_Cosine": float(top.loc[i, "Semantic_Similarity"]),
            "Layer24_Top_Cosine": obs24,
            "Layer33_Z": z33,
            "Layer24_Z": z24,
            "P_maxstat_33_1000bg": p33,
            "P_maxstat_24_1000bg": p24,
        })
    df = pd.DataFrame(rows)
    df["Q_33_1000bg"] = bh_fdr(df["P_maxstat_33_1000bg"].to_numpy())
    df["Q_24_1000bg"] = bh_fdr(df["P_maxstat_24_1000bg"].to_numpy())
    df["Layer24_Hit"] = df["Q_24_1000bg"] < 0.05
    df.to_csv(ROOT / "layer24_robustness.csv", index=False)

    summary = {
        "n_candidates": len(df),
        "background_size": N_BG,
        "bootstrap_replicates": B,
        "pearson_cos": float(pearsonr(df["Layer33_Top_Cosine"], df["Layer24_Top_Cosine"])[0]),
        "spearman_cos": float(spearmanr(df["Layer33_Top_Cosine"], df["Layer24_Top_Cosine"])[0]),
        "pearson_z": float(pearsonr(df["Layer33_Z"], df["Layer24_Z"])[0]),
        "spearman_z": float(spearmanr(df["Layer33_Z"], df["Layer24_Z"])[0]),
        "layer33_hits_1000bg": int((df["Q_33_1000bg"] < 0.05).sum()),
        "layer24_hits_1000bg": int(df["Layer24_Hit"].sum()),
        "concordant_hits": int(((df["Q_33_1000bg"] < 0.05) & df["Layer24_Hit"]).sum()),
    }
    json.dump(summary, open(ROOT / "robustness_summary.json", "w"), indent=2)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
