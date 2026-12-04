"""Run P1 pipeline on SIMULATED data only. Output must not be used as evidence."""
from __future__ import annotations

import json
import os
import sys

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from p1_core import (
    direction_flip_rate,
    jaccard,
    naive_cell_level_test,
    donor_level_test,
    significance_retention,
    simulate_donor_data,
    simulate_label_maps,
)

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(BASE, "results")
os.makedirs(OUT, exist_ok=True)


def main():
    df = simulate_donor_data()
    cell = naive_cell_level_test(df, "score", "group")
    donor = donor_level_test(df, "score", "group", "donor")
    retention = significance_retention(cell["p"], donor["p"])
    a, b = simulate_label_maps()
    mapping = {"jaccard": jaccard(a, b), "n_a": len(a), "n_b": len(b),
               "n_intersection": len(a & b)}
    flip = direction_flip_rate({"gene1": 1.2, "gene2": -0.8, "gene3": 0.3},
                               {"gene1": -0.9, "gene2": -0.5, "gene3": 0.7})

    summary = {
        "DATA_STATUS": "SIMULATED_NOT_REAL",
        "purpose": "pipeline smoke test only",
        "cell_level": cell,
        "donor_level": donor,
        "significance_retention": retention,
        "label_mapping": mapping,
        "direction_flip": flip,
        "n_cells": int(len(df)),
        "n_donors": int(df["donor"].nunique()),
    }
    path = os.path.join(OUT, "SIMULATED_p1_smoke.json")
    with open(path, "w", encoding="utf-8") as f:
        json.dump(summary, f, ensure_ascii=False, indent=2)
    pd.DataFrame([{
        "status": "SIMULATED_NOT_REAL",
        "cell_p": cell["p"],
        "donor_p": donor["p"],
        "retained": retention["retained"],
        "lost": retention["lost"],
        "jaccard": mapping["jaccard"],
        "flip_rate": flip["flip_rate"],
    }]).to_csv(os.path.join(OUT, "SIMULATED_p1_smoke.csv"), index=False)
    print(json.dumps(summary, ensure_ascii=False, indent=2))
    print(f"Written: {path}")


if __name__ == "__main__":
    main()
