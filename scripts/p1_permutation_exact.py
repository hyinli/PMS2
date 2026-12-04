"""P1 exact donor-label permutation test (PREREG_permutation.md)."""
from __future__ import annotations

import itertools
import json
import os
import time

import h5py
import numpy as np
import pandas as pd
from scipy import stats

from p1_h5ad import decode_obs_col, gene_index, module_scores
from p1_cross_dataset_flip import load_b
from p1_multimodule_audit import MODULES

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(BASE, "results")
os.makedirs(OUT, exist_ok=True)
A_PATH = os.path.join(BASE, "data", "raw", "TAURUS_Zenodo_14007626", "ilc_final.h5ad")


def donor_scores(scores, donors, labels, disease, control):
    keep = np.isin(labels, [disease, control])
    df = pd.DataFrame({"donor": np.asarray(donors)[keep],
                       "label": np.asarray(labels)[keep],
                       "score": scores[keep]})
    d = df.groupby(["donor", "label"], as_index=False)["score"].mean()
    return d.loc[d["label"] == disease, "score"].values, d.loc[d["label"] == control, "score"].values


def exact_perm(x, y):
    vals = np.concatenate([x, y])
    n1, n2 = len(x), len(y)
    obs = float(np.median(x) - np.median(y))
    total = 0
    extreme = 0
    for idx in itertools.combinations(range(len(vals)), n1):
        mask = np.zeros(len(vals), dtype=bool)
        mask[list(idx)] = True
        a, b = vals[mask], vals[~mask]
        eff = abs(float(np.median(a) - np.median(b)))
        total += 1
        if eff >= abs(obs) - 1e-12:
            extreme += 1
    p = extreme / total
    cliff = float(np.mean(np.sign(x[:, None] - y[None, :])))
    mw = float(stats.mannwhitneyu(x, y, alternative="two-sided").pvalue)
    return {"n_disease": n1, "n_control": n2, "n_permutations": total,
            "observed_effect": obs, "perm_p": p, "mw_p": mw,
            "cliffs_delta": cliff,
            "perm_sig": bool(p < 0.05), "mw_sig": bool(mw < 0.05)}


def main():
    with h5py.File(A_PATH, "r") as f:
        a_donors = decode_obs_col(f["obs"], "Patient")
        a_labels = decode_obs_col(f["obs"], "Disease")
        idx = gene_index(f)
        a_scores = {m: module_scores(f, g, idx)[0] for m, g in MODULES.items()}
    b_donors, b_labels, b_scores, _ = load_b()

    sets = {
        "TAURUS_CD_vs_Healthy": (a_donors, a_labels, a_scores, "CD", "Healthy"),
        "CELLxGENE_CD_vs_HC": (b_donors, b_labels, b_scores, "Crohn disease", "normal"),
        "CELLxGENE_UC_vs_HC": (b_donors, b_labels, b_scores, "ulcerative colitis", "normal"),
    }
    rows = []
    for name, (don, lab, sc, dis, ctl) in sets.items():
        for module in MODULES:
            x, y = donor_scores(sc[module], don, lab, dis, ctl)
            if len(x) < 3 or len(y) < 3:
                rows.append({"dataset": name, "module": module, "status": "SKIPPED_FEW_DONORS"})
                continue
            r = exact_perm(x, y)
            r.update({"dataset": name, "module": module, "status": "OK"})
            rows.append(r)
    res = pd.DataFrame(rows)
    summ = {}
    for name, g in res.groupby("dataset"):
        ok = g[g["status"] == "OK"]
        summ[name] = {
            "n_modules": len(ok),
            "n_perm_sig": int(ok["perm_sig"].sum()),
            "n_mw_sig": int(ok["mw_sig"].sum()),
            "decision_agreement": float((ok["perm_sig"] == ok["mw_sig"]).mean()),
            "min_perm_p": float(ok["perm_p"].min()),
            "max_abs_cliffs_delta": float(ok["cliffs_delta"].abs().max()),
            "n_permutations": int(ok["n_permutations"].iloc[0]),
        }
    result = {
        "DATA_STATUS": "REAL_DATA_EXACT_PERMUTATION",
        "pre_registered": "PREREG_permutation.md",
        "run_at": time.strftime("%Y-%m-%d %H:%M:%S"),
        "summary": summ,
        "limitations": [
            "minimum attainable two-sided p is 2/n_permutations; A cohort n_control=3",
            "exact permutation tests donor labels only, not cell-level labels",
        ],
    }
    with open(os.path.join(OUT, "P1_permutation_result.json"), "w", encoding="utf-8") as fh:
        json.dump(result, fh, ensure_ascii=False, indent=2)
    res.to_csv(os.path.join(OUT, "P1_permutation_modules.csv"), index=False)
    print(json.dumps(result, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
