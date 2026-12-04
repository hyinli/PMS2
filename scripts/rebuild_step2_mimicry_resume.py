"""Step 2 (resumable): ESM-2 viral mimicry recomputation with checkpointing.

Runs 35 candidate self-peptides against 108,502 viral 9-mers.
Embeds viral library in chunks; saves each chunk's embedding to disk so an
interruption never loses completed work. Final step computes cosine top-match.

Usage:
  PYTHONPATH=<torch311> python rebuild_step2_mimicry_resume.py embed
  PYTHONPATH=<torch311> python rebuild_step2_mimicry_resume.py score
"""
from __future__ import annotations
import csv, sys, time
from pathlib import Path

sys.path.insert(0, r"E:\2026all\2026paper\mypaper\output\BRCC3_repro\torch311")
import numpy as np
import esm2_loader as L

ROOT = Path(r"E:\2026all\2026paper\mypaper\output\BRCC3_repro")
CHUNK = Path(ROOT / "viral_emb_chunks")
CHUNK.mkdir(exist_ok=True)
S1 = Path(r"E:\2026all\2026paper\mypaper\0BRCC3\S1_human_virus_9mers.csv")
S5 = Path(r"E:\2026all\2026paper\mypaper\0BRCC3\S5_Identified_Candidates_Local.csv")
S7 = Path(r"E:\2026all\2026paper\mypaper\0BRCC3\S7_Full_Mimicry_Collision_Matrix.csv")
BLOCK = 2000  # sequences per chunk file


def embed():
    rows = list(csv.DictReader(open(S1)))
    seqs = [r["nine_mer"] for r in rows]
    model = L.load_model("cpu")
    tok = L.load_tokenizer()
    t0 = time.time()
    total_blocks = (len(seqs) + BLOCK - 1) // BLOCK
    for bi in range(total_blocks):
        dst = CHUNK / f"viral_emb_{bi:04d}.npy"
        if dst.exists():
            continue
        batch = seqs[bi*BLOCK:(bi+1)*BLOCK]
        e = L.embed_peptides(batch, model, tok, batch_size=32)
        np.save(dst, e.astype(np.float32))
        done = bi + 1
        print(f"chunk {done}/{total_blocks} ({done*BLOCK} seqs) elapsed {time.time()-t0:.0f}s", flush=True)
    # self peptides
    s5 = list(csv.DictReader(open(S5)))
    es = L.embed_peptides([r["Sequence"] for r in s5], model, tok, batch_size=32)
    np.save(CHUNK / "self_emb.npy", es.astype(np.float32))
    np.save(CHUNK / "viral_meta.npy", np.array([(r["virus"], r["protein"], r["nine_mer"]) for r in rows], dtype=object), allow_pickle=True)
    print(f"embedding done in {time.time()-t0:.0f}s", flush=True)


def score():
    meta = np.load(CHUNK / "viral_meta.npy", allow_pickle=True)
    self_emb = np.load(CHUNK / "self_emb.npy").astype(np.float64)
    self_emb /= np.linalg.norm(self_emb, axis=1, keepdims=True)
    s5 = list(csv.DictReader(open(S5)))
    s7 = list(csv.DictReader(open(S7)))
    orig = {r["Self_Peptide"]: float(r["Semantic_Similarity"]) for r in s7}
    # exact streaming argmax per self peptide
    best = np.full(len(s5), -1.0)
    besti = np.zeros(len(s5), dtype=np.int64)
    global_i = 0
    for f in sorted(CHUNK.glob("viral_emb_*.npy")):
        e = np.load(f).astype(np.float64)
        e /= np.linalg.norm(e, axis=1, keepdims=True)
        for s in range(0, e.shape[0], 5000):
            sims = e[s:s+5000] @ self_emb.T
            mi = np.argmax(sims, axis=0)
            mv = sims[mi, np.arange(len(s5))]
            upd = mv > best
            best[upd] = mv[upd]
            besti[upd] = global_i + s + mi[upd]
        global_i += e.shape[0]

    out = []
    for i, r in enumerate(s5):
        v, p, vs = meta[besti[i]]
        out.append(dict(Self_Peptide=r["Sequence"], Self_Source_Protein=r["Source_Protein"],
                        Viral_Match_Sequence=vs, Virus_Name=v, Viral_Protein_ID=p,
                        Semantic_Similarity=float(best[i]),
                        Original_S7_Similarity=orig.get(r["Sequence"], ""),
                        Mimicry_Status="High_Risk" if best[i] >= 0.9 else "Potential"))
    with open(ROOT / "mimicry_recomputed.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(out[0].keys())); w.writeheader(); w.writerows(out)
    for r in out:
        if r["Self_Peptide"] in {"QVVQAVQAV", "LIIILAIIA", "IICFIIIII", "VVVTVMVVV", "VLLLLLLLL", "LIVVVVVVL"}:
            print(f"{r['Self_Peptide']:12s} -> {r['Viral_Match_Sequence']:10s} {r['Virus_Name']:18s} "
                  f"sim={r['Semantic_Similarity']:.4f} orig={r['Original_S7_Similarity']}", flush=True)
    print("saved mimicry_recomputed.csv", flush=True)


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else "embed"
    if cmd == "embed":
        embed()
    elif cmd == "score":
        score()
    else:
        print("usage: ... embed|score")
