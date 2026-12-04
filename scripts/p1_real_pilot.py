"""P1 real-data pilot: donor-level audit on TAURUS ILC object.

Pre-registered in PREREG_real_pilot.md (written before any real result).
No hypotheses beyond significance retention are tested.
"""
from __future__ import annotations

import json
import os

import h5py
import numpy as np
import pandas as pd
from scipy import stats

from p1_h5ad import decode_obs_col, module_scores

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RAW = os.path.join(BASE, "data", "raw", "TAURUS_Zenodo_14007626", "ilc_final.h5ad")
OUT = os.path.join(BASE, "results")
os.makedirs(OUT, exist_ok=True)

GENES = ["ISG15", "IFIT1", "IFIT2", "IFIT3", "MX1", "OAS1", "OAS2", "STAT1", "IRF7", "ISG20"]


def main():
    with h5py.File(RAW, "r") as f:
        obs = f["obs"]
        patient = decode_obs_col(obs, "Patient")
        disease = decode_obs_col(obs, "Disease")
        treatment = decode_obs_col(obs, "Treatment")
        scores, used, _ = module_scores(f, GENES)
        n_cells = len(scores)

    df = pd.DataFrame({
        "Patient": patient,
        "Disease": disease,
        "Treatment": treatment,
        "ISG_score": scores,
    })
    cd = df[df["Disease"] == "CD"].dropna(subset=["Treatment", "ISG_score"])
    pre = cd.loc[cd["Treatment"] == "Pre", "ISG_score"].values
    post = cd.loc[cd["Treatment"] == "Post", "ISG_score"].values
    cell_p = float(stats.mannwhitneyu(pre, post, alternative="two-sided").pvalue)

    per_patient = cd.groupby(["Patient", "Treatment"])["ISG_score"].mean().unstack()
    paired = per_patient.dropna(subset=["Pre", "Post"]).copy()
    paired["delta"] = paired["Post"] - paired["Pre"]
    if len(paired) >= 3:
        donor_p = float(stats.wilcoxon(paired["delta"], alternative="two-sided").pvalue)
        donor_note = "PASS"
    else:
        donor_p = float("nan")
        donor_note = "insufficient paired donors; descriptive only"

    result = {
        "DATA_STATUS": "REAL_DATA_PILOT",
        "dataset": "Zenodo 14007626 ilc_final.h5ad",
        "md5": "df390b48e8630129d233fa94d6c57ce7",
        "pre_registered": "PREREG_real_pilot.md",
        "implementation_note": "scoring corrected to per-cell mean of detected module genes; previous outputs kept as *_pre_fix",
        "n_cells_total": int(n_cells),
        "genes_used": used,
        "n_cells_CD_pre": int(len(pre)),
        "n_cells_CD_post": int(len(post)),
        "n_patients_paired": int(len(paired)),
        "cell_level_p": cell_p,
        "donor_level_p": donor_p,
        "cell_significant": bool(cell_p < 0.05),
        "donor_significant": bool(donor_p < 0.05) if not np.isnan(donor_p) else None,
        "significance_retained": bool(cell_p < 0.05 and donor_p < 0.05) if not np.isnan(donor_p) else None,
        "donor_gate": donor_note,
        "patient_delta_summary": {
            "mean": float(paired["delta"].mean()) if len(paired) else None,
            "median": float(paired["delta"].median()) if len(paired) else None,
        },
    }
    paired.to_csv(os.path.join(OUT, "P1_real_pilot_patient_deltas.csv"))
    with open(os.path.join(OUT, "P1_real_pilot_result.json"), "w", encoding="utf-8") as fh:
        json.dump(result, fh, ensure_ascii=False, indent=2)
    print(json.dumps(result, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
