"""P1 annotation-granularity sensitivity audit (PREREG_annotation_granularity.md)."""
from __future__ import annotations

import json
import os
import time

import h5py
import numpy as np
import pandas as pd

from p1_h5ad import decode_obs_col
from p1_cross_dataset_flip import load_b
from p1_multimodule_audit import MODULES
from p1_second_cohort_audit import audit_subset

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(BASE, "results")
os.makedirs(OUT, exist_ok=True)
IMMUNE = {"T cell of anorectum", "myeloid cell", "plasma cell"}
NON_IMMUNE = {"colon epithelial cell", "stromal cell of lamina propria of colon"}


def strata_for(cell_types):
    s0 = np.ones(len(cell_types), dtype=bool)
    s2 = np.array(["immune" if c in IMMUNE else "non_immune" for c in cell_types], dtype=object)
    return {"G0_unsplit": {"all": s0},
            "G2_immune_binary": {g: np.array([c == g for c in s2]) for g in ("immune", "non_immune")},
            "G5_original": {g: np.array([c == g for c in cell_types]) for g in sorted(set(cell_types))}}


def main():
    donors, labels, scores, _ = load_b()
    with h5py.File(os.path.join(BASE, "data", "raw", "CELLxGENE_IBD_HC", "ibd_hc_10x.h5ad"), "r") as f:
        cell_types = np.array(decode_obs_col(f["obs"], "cell_type"))
    gran = strata_for(cell_types)
    rows = []
    for contrast, disease in (("CD_vs_HC", "Crohn disease"), ("UC_vs_HC", "ulcerative colitis")):
        for gname, groups in gran.items():
            for glabel, mask in groups.items():
                for module in MODULES:
                    r = audit_subset(scores[module][mask], np.asarray(donors)[mask],
                                     np.asarray(labels)[mask], None, disease, "normal")
                    r.update({"contrast": contrast, "granularity": gname, "group": glabel, "module": module})
                    rows.append(r)
    res = pd.DataFrame(rows)

    endpoints = {}
    for contrast in ("CD_vs_HC", "UC_vs_HC"):
        ref = res[(res["contrast"] == contrast) & (res["granularity"] == "G0_unsplit") & (res["status"] == "OK")]
        ref_map = ref.set_index("module")
        for gname in ("G2_immune_binary", "G5_original"):
            g = res[(res["contrast"] == contrast) & (res["granularity"] == gname) & (res["status"] == "OK")]
            per_group = {}
            for glabel, gg in g.groupby("group"):
                m = gg.set_index("module").reindex(ref_map.index)
                shared = m[m["donor_sig"].notna()]
                sig_agree = float((shared["donor_sig"].astype(bool) == ref_map.loc[shared.index, "donor_sig"].astype(bool)).mean()) if len(shared) else None
                dir_agree = float((np.sign(shared["donor_effect"]) == np.sign(ref_map.loc[shared.index, "donor_effect"])).mean()) if len(shared) else None
                per_group[glabel] = {"n_modules": int(len(shared)),
                                     "conclusion_agreement_rate": sig_agree,
                                     "direction_agreement_rate": dir_agree,
                                     "n_donor_sig_stratum": int(shared["donor_sig"].sum()),
                                     "n_donor_sig_reference": int(ref_map.loc[shared.index, "donor_sig"].sum())}
            endpoints[f"{contrast}|{gname}"] = per_group

    result = {
        "DATA_STATUS": "REAL_DATA_ANNOTATION_GRANULARITY",
        "pre_registered": "PREREG_annotation_granularity.md",
        "run_at": time.strftime("%Y-%m-%d %H:%M:%S"),
        "dataset": "CELLxGENE 9bfecd44-e6b5-4072-9b64-cb7f0a117f88",
        "reference_granularity": "G0_unsplit",
        "endpoints": endpoints,
        "limitations": [
            "all granularity levels derive from one annotation system; not cross-study label mapping",
            "groups with <3 donors per disease were excluded by pre-registered stopping rule",
        ],
    }
    with open(os.path.join(OUT, "P1_annotation_granularity_result.json"), "w", encoding="utf-8") as fh:
        json.dump(result, fh, ensure_ascii=False, indent=2)
    res.to_csv(os.path.join(OUT, "P1_annotation_granularity_modules.csv"), index=False)
    print(json.dumps(result, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
