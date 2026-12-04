"""P1 cross-dataset direction-flip audit (pre-registered in PREREG_cross_dataset.md).

Analysis only; no manuscript text. No cell-type-level equivalence claim.
"""
from __future__ import annotations

import json
import os
import time

import h5py
import numpy as np
import pandas as pd
from scipy import stats

from p1_h5ad import decode_obs_col, gene_index, module_scores
from p1_multimodule_audit import MODULES

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
A_PATH = os.path.join(BASE, "data", "raw", "TAURUS_Zenodo_14007626", "ilc_final.h5ad")
B_PATH = os.path.join(BASE, "data", "raw", "CELLxGENE_IBD_HC", "ibd_hc_10x.h5ad")
OUT = os.path.join(BASE, "results")
os.makedirs(OUT, exist_ok=True)


def donor_effects(scores, donors, labels, disease, control):
    df = pd.DataFrame({"donor": np.asarray(donors), "label": np.asarray(labels), "score": scores})
    donor_med = df.groupby(["donor", "label"], as_index=False)["score"].median()
    d = donor_med[donor_med["label"] == disease]["score"].values
    c = donor_med[donor_med["label"] == control]["score"].values
    if len(d) < 3 or len(c) < 3:
        return {"n_disease_donors": len(d), "n_control_donors": len(c),
                "p": float("nan"), "effect": float("nan")}
    p = float(stats.mannwhitneyu(d, c, alternative="two-sided").pvalue)
    return {"n_disease_donors": len(d), "n_control_donors": len(c),
            "p": p, "effect": float(np.median(d) - np.median(c))}


def load_a():
    with h5py.File(A_PATH, "r") as f:
        donors = decode_obs_col(f["obs"], "Patient")
        labels = decode_obs_col(f["obs"], "Disease")
        idx = gene_index(f)
        scores = {k: module_scores(f, g, idx)[0] for k, g in MODULES.items()}
    return donors, labels, scores


def load_b():
    with h5py.File(B_PATH, "r") as f:
        donors = decode_obs_col(f["obs"], "donor_id")
        labels = decode_obs_col(f["obs"], "disease")
        ctypes = decode_obs_col(f["obs"], "cell_type")
        idx = gene_index(f)
        X = f["X"]
        indptr, indices = X["indptr"][:], X["indices"][:]
        data = np.asarray(X["data"][:], dtype=float)
        n_cells = int(X.attrs["shape"][0])
        rows = np.searchsorted(indptr, np.arange(len(data)), side="right") - 1
        totals = np.bincount(rows, weights=data, minlength=n_cells)
        totals[totals <= 0] = 1.0
        data_norm = np.log1p(data / totals[rows] * 1e4)  # pre-registered CPM10k + log1p
        scores = {k: module_scores(f, g, idx, data_override=data_norm)[0]
                  for k, g in MODULES.items()}
    return donors, labels, scores, sorted(set(ctypes))


def main():
    a_donors, a_labels, a_scores = load_a()
    b_donors, b_labels, b_scores, b_ctypes = load_b()
    rows = []
    for name in MODULES:
        ea = donor_effects(a_scores[name], a_donors, a_labels, "CD", "Healthy")
        eb = donor_effects(b_scores[name], b_donors, b_labels, "Crohn disease", "normal")
        flip = bool(np.sign(ea["effect"]) != np.sign(eb["effect"])) \
            if np.isfinite(ea["effect"]) and np.isfinite(eb["effect"]) else None
        rows.append({
            "module": name,
            "A_effect_disease_minus_healthy": ea["effect"],
            "A_p": ea["p"], "A_n_donors": [ea["n_disease_donors"], ea["n_control_donors"]],
            "B_effect_disease_minus_normal": eb["effect"],
            "B_p": eb["p"], "B_n_donors": [eb["n_disease_donors"], eb["n_control_donors"]],
            "direction_flip": flip,
            "both_significant": bool(ea["p"] < 0.05 and eb["p"] < 0.05),
            "both_significant_same_direction": bool(
                ea["p"] < 0.05 and eb["p"] < 0.05 and flip is False),
        })
    # JSON-standard output only: NaN -> null (values unchanged)
    for r in rows:
        for k, v in list(r.items()):
            if isinstance(v, float) and not np.isfinite(v):
                r[k] = None

    valid = [r for r in rows if r["direction_flip"] is not None]
    summary = {
        "n_modules": len(rows),
        "n_modules_evaluable": len(valid),
        "n_direction_flips": sum(1 for r in valid if r["direction_flip"]),
        "direction_flip_rate": float(sum(r["direction_flip"] for r in valid) / len(valid)) if valid else None,
        "n_both_significant": sum(r["both_significant"] for r in rows),
        "n_both_significant_same_direction": sum(r["both_significant_same_direction"] for r in rows),
        "label_mapping_audit": {
            "A_celltype_labels": ["ILC (bucket/major/minor all single-valued)"],
            "B_celltype_labels": b_ctypes,
            "strictly_mappable_pairs": 0,
            "note": "A has no subtype-level labels; cross-dataset cell-type mapping not estimable",
        },
    }
    result = {
        "DATA_STATUS": "REAL_DATA_CROSS_DATASET",
        "pre_registered": "PREREG_cross_dataset.md",
        "run_at": time.strftime("%Y-%m-%d %H:%M:%S"),
        "dataset_A": "Zenodo 14007626 ilc_final.h5ad (MD5 df390b48e8630129d233fa94d6c57ce7)",
        "dataset_B": "CELLxGENE 9bfecd44-e6b5-4072-9b64-cb7f0a117f88 (183688176 bytes)",
        "summary": summary,
        "modules": rows,
        "limitations": [
            "A is purified ILC; B is mixed cell types: coarse cross-composition comparison only",
            "healthy donor counts are small (A=3, B=6)",
            "platform, tissue mix and processing differ; direction differences cannot be attributed to biology",
        ],
    }
    with open(os.path.join(OUT, "P1_cross_dataset_result.json"), "w", encoding="utf-8") as fh:
        json.dump(result, fh, ensure_ascii=False, indent=2)
    pd.DataFrame(rows).to_csv(os.path.join(OUT, "P1_cross_dataset_modules.csv"), index=False)
    print(json.dumps(result, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
