"""Load local fair-esm ESM-2 weights into a HF transformers EsmForMaskedLM.

Why: huggingface.co is unreachable in this environment; the 650M weights already
exist in the torch hub cache. This module performs the known key mapping between
fair-esm (`encoder.sentence_encoder.*`) and HF (`esm.encoder.*`) layouts.
"""
from __future__ import annotations

import os
import sys
from pathlib import Path

# Independent dependency directory (conda python 3.11 + torch 2.5.1 + transformers 4.44.2)
_DEPS = Path(r"E:\2026all\2026paper\mypaper\output\BRCC3_repro\torch311")
if str(_DEPS) not in sys.path:
    sys.path.insert(0, str(_DEPS))

import torch  # noqa: E402
from transformers import EsmConfig, EsmForMaskedLM, EsmTokenizer  # noqa: E402

LOCAL_CFG = Path(r"E:\2026all\2026paper\mypaper\output\BRCC3_repro\esm2_local")
WEIGHTS = Path(r"C:\Users\hyinl\.cache\torch\hub\checkpoints\esm2_t33_650M_UR50D.pt")

# fair-esm -> HF key mapping (same architecture, different prefix / layer names)
_MAP = {
    "embed_tokens": "embed_tokens",
    "contact_head": None,  # dropped by HF EsmForMaskedLM
    "final_layer_norm": "emb_layer_norm_after",
    "self_attn": "attention",
    "self_attn_layer_norm": "attention_layer_norm",
    "fc1": "intermediate",
    "fc2": "output",
    "final_layer_norm": "final_layer_norm",
}


def _convert_key(k: str) -> str | None:
    """Map fair-esm state_dict keys to HF transformers EsmForMaskedLM layout.

    fair: encoder.sentence_encoder.layers.N.self_attn.k_proj.weight
    HF:   esm.encoder.layer.N.attention.self.key.weight
    """
    if k.startswith("encoder.sentence_encoder."):
        rest = k[len("encoder.sentence_encoder.") :]
        parts = rest.split(".")
        if parts[0] == "embed_tokens":
            return "esm.embeddings.word_embeddings." + ".".join(parts[1:])
        if parts[0] == "emb_layer_norm_before":
            return "esm.encoder.emb_layer_norm_before." + ".".join(parts[1:])
        if parts[0] == "emb_layer_norm_after":
            return "esm.encoder.emb_layer_norm_after." + ".".join(parts[1:])
        if parts[0] == "final_layer_norm":
            return "esm.encoder.emb_layer_norm_after." + ".".join(parts[1:])
        if parts[0] == "layers":
            # parts: layers, N, self_attn|self_attn_layer_norm|fc1|fc2|final_layer_norm, ...
            idx = parts[1]
            sub = parts[2]
            tail = parts[3:]
            prefix = f"esm.encoder.layer.{idx}."
            if sub == "self_attn":
                proj = {"k_proj": "key", "v_proj": "value", "q_proj": "query", "out_proj": "dense"}
                if tail[0] == "out_proj":
                    return prefix + "attention.output.dense." + ".".join(tail[1:])
                if tail[0] in proj:
                    return prefix + "attention.self." + proj[tail[0]] + "." + ".".join(tail[1:])
                if tail[0] == "rot_emb":
                    return prefix + "attention.self.rotary_embeddings." + ".".join(tail[1:])
            if sub == "self_attn_layer_norm":
                return prefix + "attention.LayerNorm." + ".".join(tail)
            if sub == "fc1":
                return prefix + "intermediate.dense." + ".".join(tail)
            if sub == "fc2":
                return prefix + "output.dense." + ".".join(tail)
            if sub == "final_layer_norm":
                return prefix + "LayerNorm." + ".".join(tail)
        return None
    if k.startswith("encoder.contact_head."):
        return None
    if k.startswith("encoder.lm_head."):
        rest = k[len("encoder.lm_head.") :]
        # fair-esm lm_head: decoder.weight / dense.* / layer_norm.*
        if rest == "weight":
            return "lm_head.decoder.weight"
        return "lm_head." + rest
    return None


def load_model(device: str = "cpu", eval_mode: bool = True):
    cfg = EsmConfig.from_pretrained(str(LOCAL_CFG))
    model = EsmForMaskedLM(cfg)
    raw = torch.load(str(WEIGHTS), map_location="cpu", weights_only=False)["model"]
    converted = {}
    for k, v in raw.items():
        nk = _convert_key(k)
        if nk:
            converted[nk] = v
    missing, unexpected = model.load_state_dict(converted, strict=False)
    # Expected missing: position embeddings & contact head (architecture extras).
    expected_missing = ("position_embeddings", "contact_head")
    missing = [m for m in missing if not any(e in m for e in expected_missing)]
    if missing or unexpected:
        raise RuntimeError(
            f"Key mismatch. missing={missing[:10]} unexpected={unexpected[:10]}"
        )
    model.to(device)
    if eval_mode:
        model.eval()
    return model


def load_tokenizer():
    return EsmTokenizer.from_pretrained(str(LOCAL_CFG))


@torch.no_grad()
def embed_peptides(sequences, model=None, tokenizer=None, batch_size=32, device="cpu", layer=33):
    """Return mean-pooled residue embeddings of shape (n_seqs, 1280).

    Pooling over positions 1..L (excluding BOS/EOS) matches the manuscript's
    use of a single vector per peptide. `layer` is the ESM-2 transformer block
    index (33 for esm2_t33_650M_UR50D).
    """
    if model is None:
        model = load_model(device)
    if tokenizer is None:
        tokenizer = load_tokenizer()
    out = []
    for i in range(0, len(sequences), batch_size):
        batch = list(sequences[i : i + batch_size])
        enc = tokenizer(batch, padding=True, truncation=True, return_tensors="pt")
        enc = {k: v.to(device) for k, v in enc.items()}
        res = model.esm(**enc, output_hidden_states=True, return_dict=True)
        # hidden_states[0] = embeddings; [layer] = transformer block `layer`
        hidden = res.hidden_states[layer]
        mask = enc["attention_mask"].unsqueeze(-1).expand_as(hidden).float()
        pooled = (hidden * mask).sum(1) / mask.sum(1).clamp(min=1)
        out.append(pooled.cpu())
    return torch.cat(out, dim=0).numpy()


if __name__ == "__main__":
    m = load_model("cpu")
    t = load_tokenizer()
    e = embed_peptides(["QVVQAVQAV", "QEAMLDQAA", "VLLLLLLLL"], m, t, batch_size=3)
    print("shape", e.shape)
    import numpy as np
    a, b = e[0], e[1]
    print("cos(QVVQAVQAV,QEAMLDQAA) =", float(a @ b / (np.linalg.norm(a) * np.linalg.norm(b))))
