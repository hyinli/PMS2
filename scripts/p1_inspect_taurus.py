"""Inspect downloaded TAURUS h5ad metadata (no expression matrix loaded)."""
from __future__ import annotations

import json
import os
import sys

import h5py
import pandas as pd

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RAW = os.path.join(BASE, "data", "raw", "TAURUS_Zenodo_14007626")
OUT = os.path.join(BASE, "results")
os.makedirs(OUT, exist_ok=True)


def read_h5ad_string_array(ds):
    vals = ds[:]
    out = []
    for v in vals:
        if isinstance(v, bytes):
            out.append(v.decode("utf-8", errors="replace"))
        else:
            out.append(str(v))
    return out


def main():
    csv_path = os.path.join(RAW, "paired_sample_list.csv")
    paired = pd.read_csv(csv_path)
    h5ad_path = os.path.join(RAW, "ilc_final.h5ad")
    info = {}
    with h5py.File(h5ad_path, "r") as f:
        info["h5ad_root_keys"] = list(f.keys())
        obs = f["obs"]
        info["obs_columns"] = list(obs.keys())
        info["n_cells"] = int(obs["_index"].shape[0]) if "_index" in obs else None
        info["var_n_genes"] = int(f["var"]["_index"].shape[0]) if "var" in f and "_index" in f["var"] else None
        info["obsm_keys"] = list(f["obsm"].keys()) if "obsm" in f else []
        info["uns_keys"] = list(f["uns"].keys()) if "uns" in f else []
        # candidate sample/donor/cell-type columns
        def decode_column(k):
            d = obs[k]
            if isinstance(d, h5py.Group):
                codes = d["codes"][:]
                cats = read_h5ad_string_array(d["categories"])
                return [cats[int(c)] if 0 <= int(c) < len(cats) else "NA" for c in codes]
            if isinstance(d, h5py.Dataset) and d.ndim == 1:
                return read_h5ad_string_array(d)
            return []

        candidates = {}
        for k in obs.keys():
            low = k.lower()
            if any(t in low for t in ("sample", "donor", "patient", "individual", "cell_type", "celltype", "annotation", "disease", "remission", "major", "minor", "final_analysis", "match", "treatment")):
                vals = decode_column(k)
                if vals:
                    candidates[k] = {
                        "n_unique": len(set(vals)),
                        "examples": list(dict.fromkeys(vals))[:12],
                    }
        info["candidate_metadata"] = candidates

    result = {
        "status": "REAL_DATA_INSPECTION",
        "paired_sample_csv": {
            "shape": list(paired.shape),
            "columns": list(paired.columns),
            "head": paired.head(8).to_dict(orient="records"),
        },
        "h5ad": info,
    }
    path = os.path.join(OUT, "P1_TAURUS_metadata_inspection.json")
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(result, fh, ensure_ascii=False, indent=2)
    print(json.dumps(result, ensure_ascii=False, indent=2))
    print(f"Written: {path}")


if __name__ == "__main__":
    main()
