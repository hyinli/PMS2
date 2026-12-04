"""Fast pairwise verification: compute true ESM-2 cosine similarity for the
35 self/viral pairs recorded in S7. This directly tests the six similarity
values claimed in the manuscript without a full 108k-viral-library scan.
"""
from __future__ import annotations
import csv, sys
from pathlib import Path

sys.path.insert(0, r"E:\2026all\2026paper\mypaper\output\BRCC3_repro\torch311")
import numpy as np
import esm2_loader as L

ROOT = Path(r"E:\2026all\2026paper\mypaper\output\BRCC3_repro")
S7 = Path(r"E:\2026all\2026paper\mypaper\0BRCC3\S7_Full_Mimicry_Collision_Matrix.csv")


def main():
    rows = list(csv.DictReader(open(S7)))
    selfs = [r["Self_Peptide"] for r in rows]
    virals = [r["Viral_Match_Sequence"] for r in rows]
    model = L.load_model("cpu")
    tok = L.load_tokenizer()
    A = L.embed_peptides(selfs, model, tok, batch_size=32)
    B = L.embed_peptides(virals, model, tok, batch_size=32)
    A /= np.linalg.norm(A, axis=1, keepdims=True)
    B /= np.linalg.norm(B, axis=1, keepdims=True)
    sims = np.sum(A * B, axis=1)

    out = []
    for r, s in zip(rows, sims):
        out.append(dict(
            Self_Peptide=r["Self_Peptide"],
            Self_Source=r["Self_Source_Protein"].split(" [")[0],
            Viral_Match=r["Viral_Match_Sequence"],
            Virus=r["Virus_Name"],
            Stored_S7_Similarity=float(r["Semantic_Similarity"]),
            True_ESM2_Similarity=float(s),
            Difference=float(s) - float(r["Semantic_Similarity"]),
        ))
    with open(ROOT / "pairwise_similarity_recomputed.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(out[0].keys())); w.writeheader(); w.writerows(out)

    print("=== Key peptides claimed in manuscript")
    for r in out:
        if r["Self_Peptide"] in {"QVVQAVQAV", "LIIILAIIA", "IICFIIIII", "VVVTVMVVV", "VLLLLLLLL", "LIVVVVVVL"}:
            print(f"{r['Self_Peptide']:12s} {r['Viral_Match']:10s} {r['Virus']:18s} "
                  f"stored={r['Stored_S7_Similarity']:.4f} true={r['True_ESM2_Similarity']:.4f} "
                  f"delta={r['Difference']:+.4f}")
    print(f"\nAll {len(out)} pairs; mean |delta| = {np.mean(np.abs([r['Difference'] for r in out])):.4f}; "
          f"max = {np.max(np.abs([r['Difference'] for r in out])):.4f}")
    # also compute the specific claimed EBV pair
    a = L.embed_peptides(["QVVQAVQAV"], model, tok)[0]
    b = L.embed_peptides(["QEAMLDQAA"], model, tok)[0]
    cos = float(a @ b / (np.linalg.norm(a) * np.linalg.norm(b)))
    print(f"Manuscript's claimed pair QVVQAVQAV vs EBV QEAMLDQAA = {cos:.4f}")


if __name__ == "__main__":
    main()
