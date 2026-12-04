"""Step 3: Recompute all deterministic checks from the manuscript methods.

  - MHC-A*02:01 motif filter on 1,000 S3 boundary peptides (P2/P9 anchors)
  - Descriptor recomputation on S4/S5 35 candidates and S3 boundary
  - IAI formula under the manuscript's own epsilon=0.1 definition
  - Enrichment-table consistency (S6)
"""
from __future__ import annotations
import csv, json, math, sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, r"E:\2026all\2026paper\mypaper\output\BRCC3_repro\stack")
from rebuild_step1_physchem import descriptors, KD

BASE = Path(r"E:\2026all\2026paper\mypaper\0BRCC3")
ROOT = Path(r"E:\2026all\2026paper\mypaper\output\BRCC3_repro")

P2 = set("LIVMAT")
P9 = set("VL IAMT".replace(" ", ""))


def motif_pass(seq):
    return len(seq) == 9 and seq[1] in P2 and seq[8] in P9


def main():
    out = {}

    # 1. motif filter
    s3 = list(csv.DictReader(open(BASE / "S3_Boundary_Profiles.csv")))
    passed = [r for r in s3 if motif_pass(r["Sequence"])]
    s4 = list(csv.DictReader(open(BASE / "S4_High_Value_Cryptic_Candidates.csv")))
    s4set = set(r["Sequence"] for r in s4)
    passset = set(r["Sequence"] for r in passed)
    out["motif_filter"] = dict(
        boundary_n=len(s3), pass_n=len(passed),
        manuscript_pass_n=35,
        overlap_with_S4=len(passset & s4set),
        S4_all_pass_motif=sum(motif_pass(r["Sequence"]) for r in s4),
        pass_rate=len(passed)/len(s3),
    )
    print(f"Motif filter: {len(passed)}/{len(s3)} pass ({len(passed)/len(s3)*100:.1f}%), "
          f"overlap with S4={len(passset & s4set)}, S4 motif-passing={out['motif_filter']['S4_all_pass_motif']}/35")

    # 2. descriptors on S4 and S3
    for name, rows in [("S4", s4), ("S3", s3)]:
        ds = [descriptors(r["Sequence"]) for r in rows]
        stats = {}
        for k in ["Entropy", "GRAVY", "Aromatic", "Cys_Ratio", "PG_Ratio"]:
            vals = [d[k] for d in ds]
            stats[k] = dict(mean=sum(vals)/len(vals),
                            recomputed_from_stored_column=None)
        out[f"{name}_descriptors"] = stats
    print("S4 descriptor means:", {k: round(v["mean"], 5) for k, v in out["S4_descriptors"].items()})

    # compare recomputed vs stored columns
    mismatches = []
    for r in s4:
        d = descriptors(r["Sequence"])
        for k in ["Entropy", "GRAVY", "Aromatic", "Cys_Ratio", "PG_Ratio"]:
            if abs(d[k] - float(r[k])) > 1e-6:
                mismatches.append((r["Sequence"], k, d[k], float(r[k])))
    out["S4_descriptor_mismatches"] = mismatches[:20]
    out["S4_descriptor_mismatch_count"] = len(mismatches)
    print(f"S4 descriptor mismatches (recomputed vs stored): {len(mismatches)}")

    # 3. IAI formula
    phi = 0.98
    eps = 0.1
    pairs = {
        "DQB1*06:02": (35.0, 3.10),
        "DRB4*01:01": (28.0, 0.26),
    }
    iai = {}
    for allele, (rs, rv) in pairs.items():
        with_eps = phi * math.log((rs + eps) / (rv + eps))
        no_eps = phi * math.log(rs / rv)
        iai[allele] = dict(with_eps=with_eps, no_eps=no_eps)
        print(f"IAI {allele}: eps=0.1 -> {with_eps:.4f}; eps=0 -> {no_eps:.4f}")
    out["IAI"] = iai

    # 4. S6 enrichment consistency
    s6 = list(csv.DictReader(open(BASE / "S6_Objective_Enrichment_Table.csv")))
    adj = [float(r["Adjusted P-value"]) for r in s6]
    out["S6"] = dict(
        n=len(s6), min_adj_p=min(adj), max_adj_p=max(adj),
        n_below_005=sum(x < 0.05 for x in adj),
        n_above_036=sum(x > 0.36 for x in adj),
        n_duplicate_rows=len(s6) - len(set(tuple(r.items()) for r in s6)),
        old_p_all_zero=all(float(r["Old P-value"]) == 0 for r in s6),
    )
    print("S6:", out["S6"])

    json.dump(out, open(ROOT / "deterministic_checks.json", "w"), indent=2)


if __name__ == "__main__":
    main()
