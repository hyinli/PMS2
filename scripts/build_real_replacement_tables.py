"""Build real-data replacement tables for the BRCC3 manuscript.

Inputs:
  E:/.../0BRCC3/S7_Full_Mimicry_Collision_Matrix.csv
  E:/.../BRCC3_repro/mimicry_recomputed.csv
  E:/.../BRCC3_repro/pairwise_similarity_recomputed.csv
  D:/project/TCR_Antigen_AI/results/hla_scan/MSHII结果result.csv

Outputs:
  S7_real_replacement.csv
  HLA_II_real_recomputed.csv
"""
from __future__ import annotations
import math
from pathlib import Path

import pandas as pd

ROOT = Path(r"E:\2026all\2026paper\mypaper\output\BRCC3_repro")
BASE = Path(r"E:\2026all\2026paper\mypaper\0BRCC3")
HLA_RAW = Path(r"D:\project\TCR_Antigen_AI\results\hla_scan\MSHII结果result.csv")
PHI = 0.9586554169654846  # verified ESM-2 cosine: QVVQAVQAV vs QEAMLDQAA
EPS = 0.1


def build_s7() -> pd.DataFrame:
    s7 = pd.read_csv(BASE / "S7_Full_Mimicry_Collision_Matrix.csv")
    top = pd.read_csv(ROOT / "mimicry_recomputed.csv")
    pair = pd.read_csv(ROOT / "pairwise_similarity_recomputed.csv")

    pair = pair[["Self_Peptide", "True_ESM2_Similarity"]].rename(
        columns={"True_ESM2_Similarity": "Real_Cosine_For_S7_Recorded_Pair"}
    )
    top = top.rename(columns={
        "Viral_Match_Sequence": "Real_Top_Viral_Match",
        "Virus_Name": "Real_Top_Virus",
        "Viral_Protein_ID": "Real_Top_Protein_ID",
        "Semantic_Similarity": "Real_Top_Cosine",
        "Original_S7_Similarity": "Stored_S7_Similarity",
    })

    df = top.merge(pair, on="Self_Peptide", how="left")
    recorded = s7[["Self_Peptide", "Viral_Match_Sequence", "Virus_Name", "Semantic_Similarity"]].rename(
        columns={
            "Viral_Match_Sequence": "S7_Recorded_Viral_Match",
            "Virus_Name": "S7_Recorded_Virus",
            "Semantic_Similarity": "S7_Recorded_Similarity",
        }
    )
    df = df.merge(recorded, on="Self_Peptide", how="left")
    df["Top_Match_Changed"] = df["Real_Top_Viral_Match"] != df["S7_Recorded_Viral_Match"]
    return df


def build_hla_ii() -> pd.DataFrame:
    raw = pd.read_csv(HLA_RAW)
    # Verify dataset identity: seq_num 1 = BRCC3 self, seq_num 2 = EBV viral.
    self_seqs = set(raw[raw["seq_num"] == 1]["peptide"])
    viral_seqs = set(raw[raw["seq_num"] == 2]["peptide"])
    assert any("QVVQAVQAV" in s for s in self_seqs), "BRCC3 core not found in seq_num=1"
    assert any("QEAMLDQAA" in s for s in viral_seqs), "EBV core not found in seq_num=2"

    rows = []
    for allele, g in raw.groupby("allele"):
        gs = g[g["seq_num"] == 1]
        gv = g[g["seq_num"] == 2]
        if gs.empty or gv.empty:
            continue
        bs = gs.loc[gs["rank"].idxmin()]
        bv = gv.loc[gv["rank"].idxmin()]
        rs, rv = float(bs["rank"]), float(bv["rank"])
        iai = PHI * math.log((rs + EPS) / (rv + EPS))
        rows.append({
            "Allele": allele,
            "Self_15mer_Best": bs["peptide"],
            "Self_Core": bs["core_peptide"],
            "Self_Rank_Best": rs,
            "Viral_15mer_Best": bv["peptide"],
            "Viral_Core": bv["core_peptide"],
            "Viral_Rank_Best": rv,
            "Phi": PHI,
            "Epsilon": EPS,
            "IAI_Real": iai,
        })
    return pd.DataFrame(rows).sort_values("IAI_Real", ascending=False)


def main():
    s7 = build_s7()
    s7.to_csv(ROOT / "S7_real_replacement.csv", index=False)
    print(f"Saved S7_real_replacement.csv: {len(s7)} rows")
    print(f"Top-match changed: {int(s7['Top_Match_Changed'].sum())}/{len(s7)}")
    print(f"Real top cosine range: {s7['Real_Top_Cosine'].min():.4f}-{s7['Real_Top_Cosine'].max():.4f}")

    hla = build_hla_ii()
    hla.to_csv(ROOT / "HLA_II_real_recomputed.csv", index=False)
    print(f"Saved HLA_II_real_recomputed.csv: {len(hla)} rows")
    key = hla[hla["Allele"].str.contains(r"DQB1\*06:02|DRB4\*01:01|DRB1\*04:05|DQA1\*05:01", regex=True, na=False)]
    print(key[["Allele", "Self_Rank_Best", "Viral_Rank_Best", "IAI_Real"]].to_string(index=False))


if __name__ == "__main__":
    main()
