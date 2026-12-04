"""P1 second-cohort donor-level audit, pre-registered in PREREG_second_cohort.md.

Independent public cohort; analysis output only, no manuscript text.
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
from p1_multimodule_audit import MODULES, bh_q
from p1_cross_dataset_flip import load_b

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(BASE, "results")
os.makedirs(OUT, exist_ok=True)
STRATA = {
    "all_cells": None,
    "T_cell": "T cell of anorectum",
    "myeloid": "myeloid cell",
}


def audit_subset(scores, donors, labels, cell_type_labels=None, disease=None, control=None,
                 stat="mean", cell_type_label=None):
    keep_dis = np.isin(labels, [disease, control])
    if cell_type_label is not None:
        keep_dis = keep_dis & (np.asarray(cell_type_labels) == cell_type_label)
    s = scores[keep_dis]
    d = np.asarray(donors)[keep_dis]
    l = np.asarray(labels)[keep_dis]
    if len(set(l)) < 2:
        return {"status": "SKIPPED_MISSING_CLASS"}
    cell_p = float(stats.mannwhitneyu(s[l == disease], s[l == control], alternative="two-sided").pvalue)
    df = pd.DataFrame({"donor": d, "label": l, "score": s})
    # Donors are bound to one disease in this cohort: group comparison, not paired.
    donor_agg = df.groupby(["donor", "label"], as_index=False)["score"].agg(["mean", "median"])
    disease_vals = donor_agg.loc[donor_agg["label"] == disease, stat].values
    control_vals = donor_agg.loc[donor_agg["label"] == control, stat].values
    if len(disease_vals) < 3 or len(control_vals) < 3:
        return {"status": "SKIPPED_FEW_DONORS", "n_disease": len(disease_vals), "n_control": len(control_vals)}
    donor_p = float(stats.mannwhitneyu(disease_vals, control_vals, alternative="two-sided").pvalue)
    other = "median" if stat == "mean" else "mean"
    other_p = float(stats.mannwhitneyu(
        donor_agg.loc[donor_agg["label"] == disease, other].values,
        donor_agg.loc[donor_agg["label"] == control, other].values,
        alternative="two-sided").pvalue)
    return {
        "status": "OK",
        "n_cells_disease": int((l == disease).sum()), "n_cells_control": int((l == control).sum()),
        "n_donors_disease": len(disease_vals), "n_donors_control": len(control_vals),
        "cell_p": cell_p,
        "donor_p": donor_p,
        "donor_p_sensitivity": other_p,
        "donor_effect": float(np.median(disease_vals) - np.median(control_vals)),
        "cell_sig": bool(cell_p < 0.05), "donor_sig": bool(donor_p < 0.05),
    }


def main():
    donors, labels, scores, _ = load_b()  # CPM10k+log1p already applied
    with h5py.File(os.path.join(BASE, "data", "raw", "CELLxGENE_IBD_HC", "ibd_hc_10x.h5ad"), "r") as f:
        all_cell_types = np.array(decode_obs_col(f["obs"], "cell_type"))
    rows = []
    for stratum, ctype in STRATA.items():
        for contrast, disease in (("CD_vs_HC", "Crohn disease"), ("UC_vs_HC", "ulcerative colitis")):
            for module, genes in MODULES.items():
                r = audit_subset(scores[module], donors, labels, all_cell_types, disease, "normal",
                                 cell_type_label=ctype)
                r.update({"stratum": stratum, "contrast": contrast, "module": module})
                rows.append(r)
    res = pd.DataFrame(rows)
    summaries = {}
    for (stratum, contrast), g in res.groupby(["stratum", "contrast"]):
        ok = g[g["status"] == "OK"].copy()
        if len(ok) == 0:
            summaries[f"{stratum}|{contrast}"] = {"status": "NOT_EVALUABLE"}
            continue
        ok["cell_q"] = bh_q(ok["cell_p"].tolist())
        ok["donor_q"] = bh_q(ok["donor_p"].tolist())
        cs = ok[ok["cell_sig"]]
        both = cs[cs["donor_sig"]]
        bh_cs = ok[ok["cell_q"] < 0.05]
        bh_both = bh_cs[bh_cs["donor_q"] < 0.05]
        summaries[f"{stratum}|{contrast}"] = {
            "status": "OK", "n_modules": len(ok),
            "n_cell_significant": len(cs), "n_retained": len(both),
            "significance_retention_rate": float(len(both) / len(cs)) if len(cs) else None,
            "all_module_retention_rate": float(len(both) / len(ok)),
            "n_bh_cell_significant": len(bh_cs), "n_bh_retained": len(bh_both),
            "bh_retention_rate": float(len(bh_both) / len(bh_cs)) if len(bh_cs) else None,
        }
        idx = res[(res["stratum"] == stratum) & (res["contrast"] == contrast)].index
        res.loc[idx, "cell_q"] = ok["cell_q"].values
        res.loc[idx, "donor_q"] = ok["donor_q"].values

    result = {
        "DATA_STATUS": "REAL_DATA_SECOND_COHORT",
        "pre_registered": "PREREG_second_cohort.md",
        "run_at": time.strftime("%Y-%m-%d %H:%M:%S"),
        "dataset": "CELLxGENE 9bfecd44-e6b5-4072-9b64-cb7f0a117f88",
        "n_cells": 46700, "n_donors": 18,
        "primary_contrast": "CD_vs_HC|all_cells",
        "summaries": summaries,
        "limitations": [
            "independent cohort but different tissue mix, platform and cell composition",
            "do not compare effect sizes across strata; donor n=6 per disease group",
            "no cell-subtype labels available in TAURUS A; cross-dataset mapping still not estimable",
        ],
    }
    with open(os.path.join(OUT, "P1_second_cohort_result.json"), "w", encoding="utf-8") as fh:
        json.dump(result, fh, ensure_ascii=False, indent=2)
    res.to_csv(os.path.join(OUT, "P1_second_cohort_modules.csv"), index=False)
    print(json.dumps(result, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
