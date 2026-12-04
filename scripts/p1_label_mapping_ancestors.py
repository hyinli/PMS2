"""P1 ancestor-level label mapping via EBI OLS4 (PREREG_label_mapping_clarification.md).

Updates the previously produced exact-match result with ancestor-layer endpoints only.
No exact-match endpoint is recomputed.
"""
from __future__ import annotations

import csv
import json
import os
import time
import urllib.parse
import urllib.request

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(BASE, "results")
RESULT = os.path.join(OUT, "P1_label_mapping_result.json")
PAIRS = os.path.join(OUT, "P1_label_mapping_pairs.csv")
OLS = "https://www.ebi.ac.uk/ols4/api/ontologies/cl"


def cl_to_iri(cl_id: str) -> str:
    return "http://purl.obolibrary.org/obo/" + cl_id.strip().replace(":", "_")


def ancestors(cl_id: str):
    iri = cl_to_iri(cl_id)
    enc = urllib.parse.quote(urllib.parse.quote(iri, safe=""), safe="")
    url = f"{OLS}/terms/{enc}/ancestors?size=500"
    req = urllib.request.Request(url, headers={"User-Agent": "P1-label-audit/1.0"})
    with urllib.request.urlopen(req, timeout=60) as r:
        data = json.loads(r.read().decode("utf-8"))
    return {t["iri"] for t in data.get("_embedded", {}).get("terms", [])}


def main():
    pairs = {"A": set(), "B": set()}
    with open(PAIRS, newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            pairs[row["study"]].add(row["cl_id"])
    ids = sorted(pairs["A"] | pairs["B"])
    anc, failures = {}, []
    for cid in ids:
        try:
            anc[cid] = ancestors(cid)
        except Exception:
            failures.append(cid)
            anc[cid] = set()
    iri_a = {cl_to_iri(x) for x in pairs["A"]}
    iri_b = {cl_to_iri(x) for x in pairs["B"]}
    cov_a = sum(1 for x in pairs["A"] if anc.get(x, set()) & iri_b)
    cov_b = sum(1 for x in pairs["B"] if anc.get(x, set()) & iri_a)
    shared = set().union(*anc.values()) & (iri_a | iri_b) if anc else set()

    result = json.load(open(RESULT, encoding="utf-8"))
    result["ancestor_level"] = {
        "status": "OK" if not failures else "PARTIAL",
        "source": "EBI OLS4 Cell Ontology API",
        "ontology_loaded": "2026-12-03",
        "api": OLS,
        "pre_registered_clarification": "PREREG_label_mapping_clarification.md",
        "run_at": time.strftime("%Y-%m-%d %H:%M:%S"),
        "n_cl_ids_queried": len(ids),
        "n_query_failures": len(failures),
        "failed_ids": failures,
        "n_A_labels_with_ancestor_in_B": cov_a,
        "n_B_labels_with_ancestor_in_A": cov_b,
        "A_ancestor_coverage": cov_a / len(pairs["A"]) if pairs["A"] else None,
        "B_ancestor_coverage": cov_b / len(pairs["B"]) if pairs["B"] else None,
        "n_shared_ancestors_within_union": len(shared),
        "shared_ancestor_iris": sorted(shared)[:50],
    }
    with open(RESULT, "w", encoding="utf-8") as fh:
        json.dump(result, fh, ensure_ascii=False, indent=2)
    print(json.dumps(result["ancestor_level"], ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
