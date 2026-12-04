"""P1 second-source discovery: query CELLxGENE public dataset metadata only.

No dataset files are downloaded here. Output = ranked candidate list.
"""
from __future__ import annotations

import csv
import hashlib
import json
import os
import time
import urllib.request

API = "https://api.cellxgene.cziscience.com/curation/v1/datasets"
BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(BASE, "results")
os.makedirs(OUT, exist_ok=True)

MAX_MB = 500
MAX_CELLS = 100_000
MIN_DONORS = 3
MIN_CELLTYPES = 5
KEYWORDS = ["colon", "ileum", "intestin", "gut", "liver", "ibd", "crohn",
            "colitis", "immune", "pbmc", "blood", "spleen", "lymph"]


def labels(xs):
    return ";".join(sorted({str(x.get("label", "")) for x in (xs or []) if x.get("label")}))


def main():
    req = urllib.request.Request(API, headers={"User-Agent": "P1-audit/1.0"})
    raw = urllib.request.urlopen(req, timeout=120).read()
    api_sha = hashlib.sha256(raw).hexdigest()
    datasets = json.loads(raw)

    candidates = []
    for d in datasets:
        if d.get("tombstone") or d.get("visibility") != "PUBLIC":
            continue
        assets = [a for a in (d.get("assets") or []) if a.get("filetype") == "H5AD"]
        if not assets:
            continue
        size_mb = min(float(a.get("filesize") or 0) for a in assets) / 1e6
        n_cells = int(d.get("cell_count") or 0)
        n_donors = len(d.get("donor_id") or [])
        n_types = len(d.get("cell_type") or [])
        if size_mb > MAX_MB or n_cells > MAX_CELLS:
            continue
        if n_donors < MIN_DONORS or n_types < MIN_CELLTYPES:
            continue
        tissue = labels(d.get("tissue"))
        disease = labels(d.get("disease"))
        title = str(d.get("title") or "")
        hay = f"{tissue} {disease} {title} {d.get('collection_name') or ''}".lower()
        hits = [k for k in KEYWORDS if k in hay]
        url = next((a.get("url") for a in assets if a.get("filesize") == min(
            float(x.get("filesize") or 0) for x in assets)), assets[0].get("url"))
        candidates.append({
            "dataset_id": d.get("dataset_id"),
            "title": title[:180],
            "collection_name": str(d.get("collection_name") or "")[:120],
            "cell_count": n_cells,
            "h5ad_mb": round(size_mb, 1),
            "n_donors": n_donors,
            "n_cell_types": n_types,
            "batch_condition": ";".join(d.get("batch_condition") or []),
            "tissue": tissue[:180],
            "disease": disease[:180],
            "keyword_hits": ";".join(hits),
            "priority": len(hits),
            "url": url,
            "explorer_url": d.get("explorer_url"),
            "doi": d.get("collection_doi"),
        })

    candidates.sort(key=lambda r: (-r["priority"], r["h5ad_mb"], -r["n_donors"]))
    meta = {
        "DATA_STATUS": "METADATA_ONLY_NO_FILES_DOWNLOADED",
        "api": API,
        "queried_at": time.strftime("%Y-%m-%d %H:%M:%S"),
        "api_response_sha256": api_sha,
        "n_datasets_total": len(datasets),
        "filters": {"max_h5ad_mb": MAX_MB, "max_cells": MAX_CELLS,
                    "min_donors": MIN_DONORS, "min_cell_types": MIN_CELLTYPES},
        "n_candidates": len(candidates),
    }
    with open(os.path.join(OUT, "P1_second_source_candidates.json"), "w", encoding="utf-8") as fh:
        json.dump({"metadata": meta, "candidates": candidates[:100]}, fh, ensure_ascii=False, indent=2)
    with open(os.path.join(OUT, "P1_second_source_candidates.csv"), "w", newline="", encoding="utf-8-sig") as fh:
        w = csv.DictWriter(fh, fieldnames=list(candidates[0].keys()) if candidates else ["dataset_id"])
        w.writeheader()
        w.writerows(candidates[:100])
    print(json.dumps(meta, ensure_ascii=False, indent=2))
    for r in candidates[:15]:
        print(f"{r['priority']}\t{r['h5ad_mb']}MB\t{r['cell_count']} cells\t{r['n_donors']} donors\t"
              f"{r['n_cell_types']} types\t{r['title'][:70]}\t{r['keyword_hits']}")


if __name__ == "__main__":
    main()
