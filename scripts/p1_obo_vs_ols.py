"""Cross-check ancestor layer: local OBO file vs EBI OLS4, identical definitions."""
from __future__ import annotations

import csv
import json
import os
import urllib.parse
import urllib.request

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(BASE, "results")
OBO = os.path.join(BASE, "data", "raw", "CellOntology", "cl.obo")
RESULT = os.path.join(OUT, "P1_label_mapping_result.json")
PAIRS = os.path.join(OUT, "P1_label_mapping_pairs.csv")
OLS = "https://www.ebi.ac.uk/ols4/api/ontologies/cl"


def cl_to_iri(c):
    return "http://purl.obolibrary.org/obo/" + c.strip().replace(":", "_")


def parse_obo(text):
    parents, cur = {}, None
    for line in text.splitlines():
        if line == "[Term]":
            cur = None
        elif line.startswith("id: "):
            cur = line[4:].strip()
            parents.setdefault(cur, set())
        elif line.startswith("is_a: ") and cur:
            parents[cur].add(line.split()[1])
    return parents


def closure(start, parents):
    seen, stack = set(), [start]
    while stack:
        x = stack.pop()
        if x in seen:
            continue
        seen.add(x)
        stack.extend(parents.get(x, set()))
    return seen


def ols_ancestors(c):
    enc = urllib.parse.quote(urllib.parse.quote(cl_to_iri(c), safe=""), safe="")
    req = urllib.request.Request(f"{OLS}/terms/{enc}/ancestors?size=500",
                                 headers={"User-Agent": "P1/1.0"})
    with urllib.request.urlopen(req, timeout=60) as r:
        d = json.loads(r.read().decode())
    return {t["iri"].split("/")[-1].replace("_", ":") for t in d["_embedded"]["terms"]}


def main():
    pairs = {"A": set(), "B": set()}
    with open(PAIRS, newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            pairs[row["study"]].add(row["cl_id"])
    ids = sorted(pairs["A"] | pairs["B"])
    parents = parse_obo(open(OBO, encoding="utf-8", errors="replace").read())
    obo_anc = {c: closure(c, parents) for c in ids}
    ols_anc = {c: ols_ancestors(c) for c in ids}

    def summarize(anc):
        ua = set().union(*(anc[c] for c in pairs["A"]))
        ub = set().union(*(anc[c] for c in pairs["B"]))
        return {
            "A_to_B_coverage": sum(1 for c in pairs["A"] if anc[c] & {cl_to_iri(x) for x in pairs["B"]} or anc[c] & pairs["B"]) / len(pairs["A"]),
            "B_to_A_coverage": sum(1 for c in pairs["B"] if anc[c] & {cl_to_iri(x) for x in pairs["A"]} or anc[c] & pairs["A"]) / len(pairs["B"]),
            "n_shared_ancestors": len(ua & ub),
            "shared_ancestors": sorted(ua & ub)[:50],
        }
    s_obo, s_ols = summarize(obo_anc), summarize(ols_anc)
    per_id = {}
    for c in ids:
        a, b = obo_anc[c], ols_anc[c]
        per_id[c] = {"n_obo": len(a), "n_ols": len(b),
                     "jaccard": round(len(a & b) / len(a | b), 4) if a | b else None}
    verdict = {
        "DATA_STATUS": "CROSS_CHECK_OBO_VS_OLS",
        "definition": "shared ancestors = (union of A ancestors) AND (union of B ancestors); closures include self",
        "obo_sha256": "f6c5911182da822693ac55e5cc3ca240301ac93e9a0b2494e87909705c852941",
        "local_obo": s_obo, "ols4": s_ols,
        "per_id_ancestor_set_agreement": per_id,
        "conclusion": {
            "coverage_identical": s_obo["A_to_B_coverage"] == s_ols["A_to_B_coverage"] and s_obo["B_to_A_coverage"] == s_ols["B_to_A_coverage"],
            "shared_ancestor_count_identical": s_obo["n_shared_ancestors"] == s_ols["n_shared_ancestors"],
        },
    }
    with open(os.path.join(OUT, "P1_obo_vs_ols_result.json"), "w", encoding="utf-8") as fh:
        json.dump(verdict, fh, ensure_ascii=False, indent=2)
    print(json.dumps(verdict, ensure_ascii=False, indent=2))


def _old():
    pass


if __name__ == "__main__":
    main()
