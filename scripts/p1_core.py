"""P1 core utilities: donor-level audit and label mapping.

Only uses public-data style dataframes. No wet-lab data.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import stats


def jaccard(set_a, set_b) -> float:
    a, b = set(set_a), set(set_b)
    if not a and not b:
        return 1.0
    return len(a & b) / len(a | b)


def naive_cell_level_test(df: pd.DataFrame, score_col: str, group_col: str):
    """Naive test treating every cell as independent. For comparison only."""
    g = df[group_col].astype(str).unique()
    if len(g) != 2:
        return {"n": len(df), "p": np.nan, "note": "need exactly 2 groups"}
    x = df.loc[df[group_col] == g[0], score_col].astype(float).values
    y = df.loc[df[group_col] == g[1], score_col].astype(float).values
    u, p = stats.mannwhitneyu(x, y, alternative="two-sided")
    return {
        "n": len(df),
        "group1": g[0],
        "group2": g[1],
        "median1": float(np.median(x)),
        "median2": float(np.median(y)),
        "U": float(u),
        "p": float(p),
        "method": "cell_level_mannwhitney",
    }


def donor_level_test(df: pd.DataFrame, score_col: str, group_col: str, donor_col: str,
                     min_donors: int = 3):
    """Donor-level summary then Mann-Whitney U. Independent unit = donor."""
    grouped = (
        df.groupby([donor_col, group_col], as_index=False)[score_col]
        .median()
        .rename(columns={score_col: "donor_score"})
    )
    counts = grouped.groupby(group_col)[donor_col].nunique()
    if len(counts) != 2 or counts.min() < min_donors:
        return {
            "n_donors": int(counts.sum()) if len(counts) else 0,
            "p": np.nan,
            "note": f"need >= {min_donors} donors per group; got {counts.to_dict()}",
        }
    g = sorted(grouped[group_col].astype(str).unique())
    x = grouped.loc[grouped[group_col] == g[0], "donor_score"].values
    y = grouped.loc[grouped[group_col] == g[1], "donor_score"].values
    u, p = stats.mannwhitneyu(x, y, alternative="two-sided")
    return {
        "n_donors": int(counts.sum()),
        "group1": g[0],
        "group2": g[1],
        "median1": float(np.median(x)),
        "median2": float(np.median(y)),
        "U": float(u),
        "p": float(p),
        "method": "donor_level_mannwhitney",
    }


def significance_retention(cell_p: float, donor_p: float, alpha: float = 0.05) -> dict:
    return {
        "cell_significant": bool(cell_p < alpha),
        "donor_significant": bool(donor_p < alpha),
        "retained": bool(cell_p < alpha and donor_p < alpha),
        "lost": bool(cell_p < alpha and donor_p >= alpha),
    }


def direction_flip_rate(effects_ref_a: dict, effects_ref_b: dict) -> dict:
    """Fraction of shared features whose effect direction flips between two references."""
    shared = sorted(set(effects_ref_a) & set(effects_ref_b))
    if not shared:
        return {"n_shared": 0, "flip_rate": np.nan}
    flips = sum(
        1 for k in shared
        if np.sign(float(effects_ref_a[k])) != np.sign(float(effects_ref_b[k]))
    )
    return {"n_shared": len(shared), "n_flip": flips, "flip_rate": flips / len(shared)}


def simulate_donor_data(seed: int = 42, n_donors_per_group: int = 5,
                        cells_per_donor: int = 200) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    rows = []
    for group in ("control", "disease"):
        for d in range(n_donors_per_group):
            donor_effect = rng.normal(0, 0.8)
            group_effect = 0.0 if group == "control" else 0.6
            for c in range(cells_per_donor):
                score = donor_effect + group_effect + rng.normal(0, 1.0)
                rows.append({
                    "donor": f"{group}_D{d:02d}",
                    "group": group,
                    "cell_id": f"{group}_D{d:02d}_C{c:04d}",
                    "score": score,
                    "cell_type": "hepatocyte" if c % 3 else "immune",
                })
    return pd.DataFrame(rows)


def simulate_label_maps(seed: int = 42) -> tuple[set, set]:
    rng = np.random.default_rng(seed)
    universe = [f"T{i:02d}" for i in range(12)]
    a = set(universe[:8])
    b = set(universe[3:10])
    return a, b
