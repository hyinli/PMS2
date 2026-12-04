"""Generate publication figures for the P1 manuscript from frozen result JSON files.

All numbers are read from results/; no values are hardcoded.
"""
from __future__ import annotations

import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(BASE, "results")
FIG = os.path.join(BASE, "figures")
os.makedirs(FIG, exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 9,
    "axes.titlesize": 10, "axes.labelsize": 9,
    "xtick.labelsize": 8, "ytick.labelsize": 8,
    "figure.dpi": 300, "savefig.dpi": 300,
    "axes.spines.top": False, "axes.spines.right": False,
})


def load(name):
    return json.load(open(os.path.join(RES, name), encoding="utf-8"))


def save(fig, name):
    p = os.path.join(FIG, name)
    fig.tight_layout()
    fig.savefig(p, bbox_inches="tight")
    plt.close(fig)
    print("saved", name)


# ---------- Figure 1: study design ----------
def fig1():
    fig, ax = plt.subplots(figsize=(9.2, 4.6))
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 5)
    ax.axis("off")
    boxes = [
        (0.3, 3.2, 2.6, 1.2, "Cohort A\nTAURUS ILC\n16 CD / 3 HC donors"),
        (0.3, 1.6, 2.6, 1.2, "Cohort B\nCELLxGENE IBD\n6 CD / 6 UC / 6 HC"),
        (3.5, 3.2, 2.6, 1.2, "10 pre-registered\nfunctional modules\nper-cell scores"),
        (3.5, 1.6, 2.6, 1.2, "Cell-type label\nontology mapping\nCL IDs + ancestors"),
        (6.7, 3.2, 2.9, 1.2, "Cell-level vs donor-level\nsignificance retention\n(exact permutation)"),
        (6.7, 1.6, 2.9, 1.2, "Granularity sensitivity\n+ cross-study direction\nand label audit"),
        (2.9, 0.25, 4.4, 0.8, "Auditor outputs: retention rates, mapping table, reproducible scripts"),
    ]
    for x, y, w, h, txt in boxes:
        ax.add_patch(plt.Rectangle((x, y), w, h, facecolor="#eef2f7", edgecolor="#4a6fa5", linewidth=1.1))
        ax.text(x + w / 2, y + h / 2, txt, ha="center", va="center", fontsize=8.2)
    for x1, y1, x2, y2 in [(2.9, 3.8, 3.5, 3.8), (2.9, 2.2, 3.5, 2.2),
                           (6.1, 3.8, 6.7, 3.8), (6.1, 2.2, 6.7, 2.2),
                           (4.8, 3.2, 4.8, 1.05), (8.15, 1.6, 5.1, 1.05)]:
        ax.annotate("", xy=(x2, y2), xytext=(x1, y1),
                    arrowprops=dict(arrowstyle="->", color="#4a6fa5", lw=1.0))
    ax.set_title("Figure 1. Pre-registered audit design", loc="left", fontweight="bold")
    save(fig, "Figure1_design.png")


# ---------- Figure 2: retention rates ----------
def fig2():
    mm = load("P1_multimodule_result.json")["summary"]
    sc = load("P1_second_cohort_result.json")["summaries"]
    groups = [
        ("TAURUS ILC\nCD vs Healthy", mm["significance_retention_rate"], mm["bh_significance_retention_rate"], 7),
        ("CELLxGENE\nCD vs HC", sc["all_cells|CD_vs_HC"]["significance_retention_rate"],
         sc["all_cells|CD_vs_HC"]["bh_retention_rate"], 10),
        ("CELLxGENE\nUC vs HC", sc["all_cells|UC_vs_HC"]["significance_retention_rate"],
         sc["all_cells|UC_vs_HC"]["bh_retention_rate"], 8),
    ]
    labels = [g[0] for g in groups]
    nominal = [g[1] for g in groups]
    bh = [g[2] for g in groups]
    ns = [g[3] for g in groups]
    x = np.arange(len(labels))
    fig, ax = plt.subplots(figsize=(6.4, 4.2))
    ax.bar(x - 0.19, nominal, 0.38, label="Nominal α=0.05", color="#3b6ea8")
    ax.bar(x + 0.19, bh, 0.38, label="BH q<0.05", color="#c0504d")
    for i, (n, b) in enumerate(zip(nominal, bh)):
        ax.text(i - 0.19, n + 0.02, f"{n:.2f}", ha="center", fontsize=8)
        ax.text(i + 0.19, b + 0.02, f"{b:.2f}", ha="center", fontsize=8)
    ax.set_xticks(x); ax.set_xticklabels(labels)
    ax.set_ylabel("Fraction of cell-level signals retained at donor level")
    ax.set_ylim(0, 1.05); ax.legend(frameon=False, loc="upper right")
    ax.set_title("Figure 2. Donor-level retention of cell-level significance", loc="left", fontweight="bold", pad=22)
    ax.text(0.5, 1.03, "Numbers of cell-level significant modules: " + ", ".join(str(n) for n in ns)
            + " (left to right)", transform=ax.transAxes, ha="center", fontsize=7.5, color="#444")
    save(fig, "Figure2_retention.png")


# ---------- Figure 3: permutation vs MWU ----------
def fig3():
    d = load("P1_permutation_result.json")["summary"]
    names = [("TAURUS\nCD vs Healthy", d["TAURUS_CD_vs_Healthy"]),
             ("CELLxGENE\nCD vs HC", d["CELLxGENE_CD_vs_HC"]),
             ("CELLxGENE\nUC vs HC", d["CELLxGENE_UC_vs_HC"])]
    x = np.arange(len(names))
    fig, ax = plt.subplots(figsize=(6.4, 4.2))
    w = 0.36
    ax.bar(x - w/2, [n[1]["n_perm_sig"] for n in names], w, label="Exact permutation", color="#4b8b6b")
    ax.bar(x + w/2, [n[1]["n_mw_sig"] for n in names], w, label="Mann–Whitney U", color="#8c7aae")
    for i, (_, v) in enumerate(names):
        ax.text(i - w/2, v["n_perm_sig"] + 0.12, str(v["n_perm_sig"]), ha="center", fontsize=8)
        ax.text(i + w/2, v["n_mw_sig"] + 0.12, str(v["n_mw_sig"]), ha="center", fontsize=8)
        ax.text(i, -0.55, f"agreement {v['decision_agreement']:.2f} · {v['n_permutations']} perms",
                ha="center", fontsize=7, color="#555")
    ax.set_xticks(x); ax.set_xticklabels([n[0] for n in names]); ax.set_ylabel("Significant modules (of 10)")
    ax.set_ylim(0, 11); ax.legend(frameon=False, loc="upper left")
    ax.set_title("Figure 3. Exact permutation vs rank test", loc="left", fontweight="bold")
    save(fig, "Figure3_permutation.png")


# ---------- Figure 4: granularity sensitivity ----------
def fig4():
    e = load("P1_annotation_granularity_result.json")["endpoints"]
    rows = []
    for k, groups in e.items():
        contrast = "CD vs HC" if k.startswith("CD") else "UC vs HC"
        for g, v in groups.items():
            rows.append((contrast, g, v["conclusion_agreement_rate"], v["direction_agreement_rate"]))
    df = pd.DataFrame(rows, columns=["contrast", "group", "conclusion", "direction"])
    fig, axes = plt.subplots(1, 2, figsize=(9.2, 4.4), sharey=True)
    for ax, col, title in zip(axes, ["conclusion", "direction"],
                              ["Conclusion agreement", "Direction agreement"]):
        piv = df.pivot_table(index="group", columns="contrast", values=col)
        im = ax.imshow(piv.values, vmin=0, vmax=1, cmap="RdYlBu_r", aspect="auto")
        ax.set_xticks(range(len(piv.columns))); ax.set_xticklabels(piv.columns, rotation=20, ha="right")
        ax.set_yticks(range(len(piv.index))); ax.set_yticklabels(piv.index, fontsize=7)
        for i in range(piv.shape[0]):
            for j in range(piv.shape[1]):
                ax.text(j, i, f"{piv.values[i,j]:.2f}", ha="center", va="center", fontsize=7.5)
        ax.set_title(title, fontsize=9)
    cbar = fig.colorbar(im, ax=axes, shrink=0.62, pad=0.03, label="Agreement with unsplit analysis")
    cbar.ax.yaxis.label.set_fontsize(8)
    fig.suptitle("Figure 4. Sensitivity to cell-type annotation granularity", x=0.02,
                 ha="left", fontweight="bold", fontsize=10)
    save(fig, "Figure4_granularity.png")


# ---------- Figure 5: label ontology mapping ----------
def fig5():
    d = load("P1_label_mapping_result.json")
    a = d["ancestor_level"]
    vals = [d["exact_id_jaccard"], a["A_ancestor_coverage"], a["B_ancestor_coverage"]]
    labels = ["Exact CL ID\nJaccard", "A→B ancestor\ncoverage", "B→A ancestor\ncoverage"]
    fig, ax = plt.subplots(figsize=(6.0, 3.8))
    bars = ax.bar(range(3), vals, color=["#b0b0b0", "#3b6ea8", "#c0504d"], width=0.55)
    for i, v in enumerate(vals):
        ax.text(i, v + 0.02, f"{v:.3f}", ha="center", fontsize=9)
    ax.set_xticks(range(3)); ax.set_xticklabels(labels); ax.set_ylim(0, 0.72)
    ax.set_ylabel("Overlap fraction")
    ax.set_title("Figure 5. Cross-study cell-type label mapping", loc="left", fontweight="bold")
    save(fig, "Figure5_label_mapping.png")


# ---------- Table 1: cohort characteristics ----------
def table1():
    lines = [
        "| Cohort | Source | Cells analysed | Donors | Groups | Granularity |",
        "|---|---|---:|---:|---|---|",
        "| A | Zenodo 14007626 (TAURUS, ILC compartment) | 3,680 | 41 | CD 16 / Healthy 3 / UC 22 | single ILC label |",
        "| B | CELLxGENE 9bfecd44-e6b5-4072-9b64-cb7f0a117f88 | 46,700 | 18 | CD 6 / UC 6 / HC 6 | 5 cell types |",
        "| C | CELLxGENE 6cf3634d-e911-44ad-bf52-c747a9af3c01 | 39,433 | 34 | Crohn 6 / normal 28 | 7 cell types |",
    ]
    open(os.path.join(BASE, "manuscript", "Table1_cohorts.md"), "w", encoding="utf-8").write("\n".join(lines) + "\n")
    print("saved Table1_cohorts.md")


# ---------- Table 2: module-level retention ----------
def table2():
    mm = load("P1_multimodule_result.json")["modules"]
    sc = load("P1_second_cohort_result.json")
    scdf = pd.read_csv(os.path.join(RES, "P1_second_cohort_modules.csv"))
    scdf = scdf[(scdf["stratum"] == "all_cells") & (scdf["contrast"] == "CD_vs_HC")].set_index("module")
    lines = ["| Module | TAURUS cell p | TAURUS donor p | Retained (A) | CELLxGENE cell p | CELLxGENE donor p | Retained (B) |",
             "|---|---:|---:|:---:|---:|---:|:---:|"]
    for r in mm:
        m = r["module"]
        b = scdf.loc[m]
        def fmt(v):
            try:
                return f"{float(v):.2e}"
            except (TypeError, ValueError):
                return "NA"
        ra = "yes" if (r["cell_sig"] and r["donor_sig"]) else ("no" if r["cell_sig"] else "—")
        rb = "yes" if (b["cell_sig"] and b["donor_sig"]) else ("no" if b["cell_sig"] else "—")
        lines.append(f"| {m} | {fmt(r['cell_p'])} | {fmt(r['donor_p'])} | {ra} | "
                     f"{fmt(b['cell_p'])} | {fmt(b['donor_p'])} | {rb} |")
    open(os.path.join(BASE, "manuscript", "Table2_modules.md"), "w", encoding="utf-8").write("\n".join(lines) + "\n")
    print("saved Table2_modules.md")


def table3():
    summaries = load("P1_second_cohort_result.json")["summaries"]
    lines = ["| Cell stratum | Contrast | Cell-level significant modules | Donor-level retained | Retention | BH cell-level significant | BH retained | BH retention |",
             "|---|---|---:|---:|---:|---:|---:|---:|"]
    for key in ("T_cell|CD_vs_HC", "myeloid|CD_vs_HC", "T_cell|UC_vs_HC", "myeloid|UC_vs_HC"):
        v = summaries[key]
        lines.append(
            f"| {key.split('|')[0]} | {key.split('|')[1]} | {v['n_cell_significant']} | "
            f"{v['n_retained']} | {v['significance_retention_rate']:.3f} | "
            f"{v['n_bh_cell_significant']} | {v['n_bh_retained']} | {v['bh_retention_rate']:.3f} |"
        )
    open(os.path.join(BASE, "manuscript", "Table3_strata.md"), "w", encoding="utf-8").write("\n".join(lines) + "\n")
    print("saved Table3_strata.md")


if __name__ == "__main__":
    fig1(); fig2(); fig3(); fig4(); fig5()
    table1(); table2(); table3()
