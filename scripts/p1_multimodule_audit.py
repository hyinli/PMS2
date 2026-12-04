"""P1 stage 2: 10 pre-registered functional modules, cell-level vs donor-level audit.

Pre-registered in PREREG_multimodule.md (2026-12-04 10:48), before running this script.
Analysis only; no manuscript text is produced.
"""
from __future__ import annotations

import hashlib
import json
import os
import time

import h5py
import numpy as np
import pandas as pd
from scipy import stats

from p1_h5ad import decode_obs_col, gene_index, module_scores

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RAW = os.path.join(BASE, "data", "raw", "TAURUS_Zenodo_14007626", "ilc_final.h5ad")
OUT = os.path.join(BASE, "results")
os.makedirs(OUT, exist_ok=True)

MODULES = {
    "IFN_I": ["ISG15", "IFIT1", "IFIT2", "IFIT3", "MX1", "OAS1", "OAS2", "STAT1", "IRF7", "ISG20"],
    "AntigenPresentation": ["HLA-DRA", "HLA-DRB1", "CD74", "CIITA", "TAP1", "TAP2", "HLA-A", "HLA-B", "HLA-C", "B2M"],
    "Cytotoxicity": ["GZMB", "PRF1", "GNLY", "NKG7", "KLRD1", "KLRF1", "FGFBP2", "GZMA", "CTSW", "CCL5"],
    "ILC1_Th1": ["IFNG", "TBX21", "IL12RB1", "IL12RB2", "STAT4", "TNF", "LTA", "IRF1"],
    "ILC2": ["GATA3", "IL5", "IL13", "IL4R", "AREG", "IL17RB", "PTGDR2", "IL9R"],
    "ILC3_Th17": ["RORC", "IL22", "IL17A", "IL17F", "IL23R", "CCR6", "AHR", "IL1R1", "IL7R"],
    "Treg_suppression": ["FOXP3", "IL2RA", "CTLA4", "TIGIT", "TNFRSF18", "IKZF2", "LRRC32"],
    "NK_receptors": ["NCAM1", "KLRD1", "KLRC1", "NCR1", "NCR3", "FCGR3A", "IL2RB", "TYROBP"],
    "Tissue_residency": ["CD69", "ITGAE", "ITGA1", "CCR7", "SELL", "CXCR6", "ZNF683", "RUNX3"],
    "Proliferation": ["MKI67", "TOP2A", "PCNA", "CCNB1", "CDK1", "MCM2", "TYMS", "RRM2"],
}
ALPHA = 0.05


def bh_q(pvalues: list[float]) -> list[float]:
    p = np.asarray(pvalues, dtype=float)
    ok = np.isfinite(p)
    q = np.full(p.shape, np.nan)
    idx = np.where(ok)[0]
    if len(idx) == 0:
        return q.tolist()
    order = idx[np.argsort(p[idx])]
    m = len(order)
    adj = p[order] * m / np.arange(1, m + 1)
    adj = np.minimum.accumulate(adj[::-1])[::-1]
    q[order] = np.clip(adj, 0, 1)
    return q.tolist()


def main():
    with h5py.File(RAW, "r") as f:
        obs = f["obs"]
        patient = decode_obs_col(obs, "Patient")
        disease = decode_obs_col(obs, "Disease")
        treatment = decode_obs_col(obs, "Treatment")
        idx = gene_index(f)
        scores = {}
        detection = {}
        used = {}
        for name, genes in MODULES.items():
            s, u, cnt = module_scores(f, genes, idx)
            scores[name] = s
            used[name] = u
            detection[name] = cnt

    n_cells = len(patient)
    cd_mask = np.array([d == "CD" for d in disease])
    pre_mask = cd_mask & np.array([t == "Pre" for t in treatment])
    post_mask = cd_mask & np.array([t == "Post" for t in treatment])

    rows = []
    for name, genes in MODULES.items():
        s = scores[name]
        pre = s[pre_mask]
        post = s[post_mask]
        cell_p = float(stats.mannwhitneyu(pre, post, alternative="two-sided").pvalue)
        cell_delta = float(np.median(post) - np.median(pre))

        per_patient = (
            pd.DataFrame({"Patient": np.asarray(patient)[cd_mask],
                          "Treatment": np.asarray(treatment)[cd_mask],
                          "score": s[cd_mask]})
            .groupby(["Patient", "Treatment"])["score"].mean()
            .unstack()
        )
        paired = per_patient.dropna(subset=["Pre", "Post"]).copy()
        paired["delta"] = paired["Post"] - paired["Pre"]
        n_paired = int(len(paired))
        if n_paired >= 3:
            donor_p = float(stats.wilcoxon(paired["delta"], alternative="two-sided").pvalue)
            donor_delta = float(paired["delta"].median())
            gate = "PASS"
        else:
            donor_p = float("nan")
            donor_delta = float("nan")
            gate = f"insufficient paired donors (n={n_paired}), descriptive only"

        det_rate = float(np.mean(detection[name][cd_mask] > 0))
        rows.append({
            "module": name,
            "n_genes_requested": len(genes),
            "n_genes_used": len(used[name]),
            "genes_used": used[name],
            "detection_rate_CD": det_rate,
            "low_detection": bool(det_rate < 0.5),
            "n_cells_pre": int(len(pre)),
            "n_cells_post": int(len(post)),
            "cell_median_delta_post_minus_pre": cell_delta,
            "cell_p": cell_p,
            "n_paired_patients": n_paired,
            "donor_median_delta_post_minus_pre": donor_delta,
            "donor_p": donor_p,
            "donor_gate": gate,
            "cell_sig": bool(cell_p < ALPHA),
            "donor_sig": bool(donor_p < ALPHA) if np.isfinite(donor_p) else None,
            "direction_consistent": bool(np.sign(cell_delta) == np.sign(donor_delta))
            if np.isfinite(donor_delta) else None,
        })

    res = pd.DataFrame(rows)
    res["cell_q_bh"] = bh_q(res["cell_p"].tolist())
    res["donor_q_bh"] = bh_q(res["donor_p"].tolist())

    eligible = res[res["donor_p"].notna()]
    cell_sig = eligible[eligible["cell_sig"]]
    retained = cell_sig[cell_sig["donor_sig"] == True]
    bh_cell = eligible[eligible["cell_q_bh"] < ALPHA]
    bh_both = bh_cell[(bh_cell["donor_q_bh"] < ALPHA)]
    direction_valid = eligible[eligible["direction_consistent"].notna()]

    summary = {
        "n_modules": int(len(res)),
        "n_modules_eligible": int(len(eligible)),
        "n_cell_significant": int(len(cell_sig)),
        "n_cell_sig_retained_at_donor": int(len(retained)),
        "significance_retention_rate": float(len(retained) / len(cell_sig)) if len(cell_sig) else None,
        "all_module_donor_retention_rate": float(len(retained) / len(eligible)) if len(eligible) else None,
        "n_bh_cell_significant": int(len(bh_cell)),
        "n_bh_both_significant": int(len(bh_both)),
        "bh_significance_retention_rate": float(len(bh_both) / len(bh_cell)) if len(bh_cell) else None,
        "direction_consistency_rate": float(direction_valid["direction_consistent"].mean())
        if len(direction_valid) else None,
        "n_low_detection_modules": int(res["low_detection"].sum()),
    }

    result = {
        "DATA_STATUS": "REAL_DATA_MULTIMODULE",
        "dataset": "Zenodo 14007626 ilc_final.h5ad",
        "md5": "df390b48e8630129d233fa94d6c57ce7",
        "pre_registered": "PREREG_multimodule.md",
        "run_at": time.strftime("%Y-%m-%d %H:%M:%S"),
        "n_cells_total": int(n_cells),
        "n_cells_CD_pre": int(pre_mask.sum()),
        "n_cells_CD_post": int(post_mask.sum()),
        "alpha": ALPHA,
        "summary": summary,
        "modules": rows_to_records(res),
        "limitations": [
            "single compartment (ILC) and single disease comparison (CD Pre vs Post)",
            "direction_flip_rate and label mapping require a second reference; not computed here",
            "BH adjustment across 10 pre-registered modules is secondary endpoint",
        ],
    }
    with open(os.path.join(OUT, "P1_multimodule_result.json"), "w", encoding="utf-8") as fh:
        json.dump(result, fh, ensure_ascii=False, indent=2)
    res.to_csv(os.path.join(OUT, "P1_multimodule_modules.csv"), index=False)
    print(json.dumps({"summary": summary, "modules": rows_to_records(res)}, ensure_ascii=False, indent=2))


def rows_to_records(res: pd.DataFrame) -> list[dict]:
    recs = res.to_dict(orient="records")
    for r in recs:
        for k, v in list(r.items()):
            if isinstance(v, (np.bool_,)):
                r[k] = bool(v)
            elif isinstance(v, (np.integer,)):
                r[k] = int(v)
            elif isinstance(v, (np.floating,)):
                r[k] = None if not np.isfinite(v) else float(v)
    return recs


if __name__ == "__main__":
    main()
