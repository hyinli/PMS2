"""P1 shared h5ad readers: categorical obs decoding and per-cell module scores.

Reads AnnData h5ad directly with h5py; no anndata/scanpy dependency.
"""
from __future__ import annotations

import h5py
import numpy as np


def _as_str(v):
    return v.decode("utf-8", errors="replace") if isinstance(v, bytes) else str(v)


def decode_obs_col(obs, key: str):
    """Decode a string obs column, including categorical groups (codes/categories)."""
    d = obs[key]
    if isinstance(d, np.ndarray):
        return [v.decode("utf-8", errors="replace") if isinstance(v, bytes) else str(v) for v in d]
    if hasattr(d, "astype") and not hasattr(d, "keys"):
        return [v.decode("utf-8", errors="replace") if isinstance(v, bytes) else str(v) for v in d[:]]
    codes = d["codes"][:]
    cats = [v.decode("utf-8", errors="replace") if isinstance(v, bytes) else str(v)
            for v in d["categories"][:]]
    return [cats[int(c)] if 0 <= int(c) < len(cats) else "NA" for c in codes]


def gene_index(f):
    """Map gene symbol -> column index in X; supports Seurat and CELLxGENE var layouts."""
    var = f["var"]
    for key in ("feature_name", "gene_symbols", "_index", "index", "gene_name"):
        if key not in var:
            continue
        d = var[key]
        if isinstance(d, h5py.Group) and "categories" in d:
            cats = [_as_str(v) for v in d["categories"][:]]
            codes = d["codes"][:]
            sym = [cats[int(c)] if 0 <= int(c) < len(cats) else "NA" for c in codes]
        else:
            sym = [_as_str(v) for v in d[:]]
        if sym and any(s.strip() for s in sym):
            return {g: i for i, g in enumerate(sym)}
    raise KeyError("no gene-symbol column found in var")


def module_scores(f, genes, index=None, data_override=None) -> tuple[np.ndarray, list[str], np.ndarray]:
    """Per-cell mean of the available genes in `genes` (nonzero entries only).

    Returns (scores, genes_used, n_detected_genes_per_cell).
    Cells with no detected gene in the module get score 0 and count 0.
    """
    X = f["X"]
    n_cells = int(X.attrs["shape"][0])
    if index is None:
        index = gene_index(f)
    indptr = X["indptr"][:]
    indices = X["indices"][:]
    data = (np.asarray(data_override, dtype=float) if data_override is not None
            else np.asarray(X["data"][:], dtype=float))

    sums = np.zeros(n_cells, dtype=float)
    counts = np.zeros(n_cells, dtype=int)
    used = []
    for g in genes:
        gi = index.get(g)
        if gi is None:
            continue
        pos = np.where(indices == gi)[0]
        if len(pos) == 0:
            continue
        rows = np.searchsorted(indptr, pos, side="right") - 1
        np.add.at(sums, rows, data[pos])
        np.add.at(counts, rows, 1)
        used.append(g)

    scores = np.divide(sums, counts, out=np.zeros(n_cells, dtype=float), where=counts > 0)
    return scores, used, counts
