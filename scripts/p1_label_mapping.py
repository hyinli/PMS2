"""P1 cross-study cell-type label mapping audit (PREREG_label_mapping.md).

Reads obs metadata only; no expression data used. Analysis only.
"""
from __future__ import annotations

import json
import os
import time
import urllib.request

import h5py

from p1_h5ad import decode_obs_col

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
A = os.path.join(BASE, "data", "raw", "CELLxGENE_IBD_HC", "ibd_hc_10x.h5ad")
B = os.path.join(BASE, "data", "raw", "CELLxGENE_colon_stromal", "colon_stromal.h5ad")
OUT = os.path.join(BASE, "results")
os.makedirs(OUT, exist_ok=True)
OBO = "http://purl.obolibrary.org/obo/cl.obo"
LOCAL_OBO = os.path.join(BASE, "data", "raw", "CellOntology", "cl.obo")


def read_local_obo():
    if not os.path.exists(LOCAL_OBO):
        return None
    try:
        text = open(LOCAL_OBO, encoding="utf-8", errors="replace").read()
        return text if "[Term]" in text and "id: CL:" in text else None
    except OSError:
        return None


def load_pairs(path):
    with h5py.File(path, "r") as f:
        names = decode_obs_col(f["obs"], "cell_type")
        ids = decode_obs_col(f["obs"], "cell_type_ontology_term_id")
    return sorted(set(zip(names, ids)))


def fetch_obo():
    try:
        req = urllib.request.Request(OBO, headers={"User-Agent": "P1-label-audit/1.0"})
        return urllib.request.urlopen(req, timeout=20).read().decode("utf-8", errors="replace")
    except Exception as e:
        return None


def parse_parents(obo_text):
    """CL ID -> set of direct parent IDs from is_a lines."""
    parents, current = {}, None
    for line in obo_text.splitlines():
        if line == "[Term]":
            current = None
        elif line.startswith("id: "):
            current = line[4:].strip()
            parents.setdefault(current, set())
        elif line.startswith("is_a: ") and current:
            parents[current].add(line.split()[1])
    return parents


def ancestors(clid, parents, max_depth=50):
    seen, stack, depth = set(), [clid], 0
    while stack and depth < max_depth:
        x = stack.pop()
        if x in seen:
            continue
        seen.add(x)
        stack.extend(parents.get(x, set()))
        depth += 1
    return seen


def main():
    pa, pb = load_pairs(A), load_pairs(B)
    ia = {x[1] for x in pa}
    ib = {x[1] for x in pb}
    na = {x[0] for x in pa}
    nb = {x[0] for x in pb}
    exact = ia & ib
    jaccard = len(exact) / len(ia | ib) if (ia | ib) else None
    by_name_a, by_name_b = {}, {}
    for n, i in pa:
        by_name_a.setdefault(n, set()).add(i)
    for n, i in pb:
        by_name_b.setdefault(n, set()).add(i)
    ambiguous = sorted(n for n in na & nb if by_name_a[n] != by_name_b[n])
    id_to_names = {}
    for n, i in pa + pb:
        id_to_names.setdefault(i, set()).add(n)
    synonyms = {i: sorted(v) for i, v in id_to_names.items() if len(v) > 1}

    obo_text = read_local_obo()
    obo_source = "local_cache"
    if obo_text is None:
        obo_text = fetch_obo()
        obo_source = "online_purl"
    ancestor_result = {"status": "NOT_EVALUABLE_ONTOLOGY_UNAVAILABLE"}
    if obo_text:
        parents = parse_parents(obo_text)
        anc_a = {i: ancestors(i, parents) for i in ia}
        anc_b = {i: ancestors(i, parents) for i in ib}
        matched = sum(1 for i in ia if anc_a[i] & ib)
        matched_rev = sum(1 for i in ib if anc_b[i] & ia)
        ancestor_result = {
            "status": "OK", "obo_url": OBO, "obo_source": obo_source,
            "n_A_labels_with_ancestor_in_B": matched,
            "n_B_labels_with_ancestor_in_A": matched_rev,
            "A_ancestor_coverage": matched / len(ia) if ia else None,
            "B_ancestor_coverage": matched_rev / len(ib) if ib else None,
            "n_shared_ancestors": len(set().union(*anc_a.values()) & set().union(*anc_b.values())) if anc_a and anc_b else 0,
        }

    result = {
        "DATA_STATUS": "REAL_DATA_LABEL_MAPPING",
        "pre_registered": "PREREG_label_mapping.md",
        "run_at": time.strftime("%Y-%m-%d %H:%M:%S"),
        "study_A": "CELLxGENE 9bfecd44-e6b5-4072-9b64-cb7f0a117f88 (IBD and HC 10x)",
        "study_B": "CELLxGENE 6cf3634d-e911-44ad-bf52-c747a9af3c01 (colon stromal)",
        "n_labels_A": len(pa), "n_labels_B": len(pb),
        "n_cl_ids_A": len(ia), "n_cl_ids_B": len(ib),
        "n_exact_id_matches": len(exact),
        "exact_id_jaccard": jaccard,
        "coverage_A_to_B": len(exact) / len(ia) if ia else None,
        "coverage_B_to_A": len(exact) / len(ib) if ib else None,
        "n_ambiguous_names": len(ambiguous), "ambiguous_names": ambiguous,
        "n_synonymous_ids": len(synonyms), "synonymous_ids": synonyms,
        "ancestor_level": ancestor_result,
        "limitations": [
            "different cell-type composition (immune-dominant vs stromal-dominant); low overlap mixes composition and annotation effects",
            "metadata-level audit only; no claim that same CL ID means the same cell state across studies",
        ],
    }
    with open(os.path.join(OUT, "P1_label_mapping_result.json"), "w", encoding="utf-8") as fh:
        json.dump(result, fh, ensure_ascii=False, indent=2)
    with open(os.path.join(OUT, "P1_label_mapping_pairs.csv"), "w", encoding="utf-8") as fh:
        import csv
        w = csv.writer(fh)
        w.writerow(["study", "cell_type_label", "cl_id"])
        for n, i in pa:
            w.writerow(["A", n, i])
        for n, i in pb:
            w.writerow(["B", n, i])
    print(json.dumps(result, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
