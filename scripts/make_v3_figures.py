"""Generate publication-quality figures for the V3 theoretical paper."""
from __future__ import annotations
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(r"E:\2026all\2026paper\mypaper\output\BRCC3_repro")
FIG = ROOT / "figures_v3"
FIG.mkdir(exist_ok=True)

cal = pd.read_csv(ROOT / "calibrated_mimicry.csv")
rob = pd.read_csv(ROOT / "layer24_robustness.csv")
hla = pd.read_csv(ROOT / "HLA_II_calibrated.csv")
bg = np.load(ROOT / "calibration_background_similarities.npz")["bg_sim"]


def fig1():
    plt.figure(figsize=(7.2, 4.6))
    plt.hist(cal["Observed_Top_Cosine"], bins=14, alpha=0.75, label="Observed top cosine")
    plt.axvline(0.9, color="black", linestyle="--", label="Original threshold 0.9")
    plt.xlabel("ESM-2 cosine similarity")
    plt.ylabel("Number of candidates")
    plt.title("Raw similarity threshold is non-discriminatory")
    plt.legend()
    plt.tight_layout()
    plt.savefig(FIG / "Fig1_raw_similarity.png", dpi=300)
    plt.close()


def fig2():
    plt.figure(figsize=(7.2, 5.2))
    colors = np.where(cal["Calibrated_Hit"], "#d62728", "#7f7f7f")
    plt.scatter(cal["BG_p99"], cal["Observed_Top_Cosine"], c=colors, alpha=0.8)
    lim = [0.88, 1.0]
    plt.plot(lim, lim, "k--", linewidth=1)
    plt.xlim(*lim); plt.ylim(*lim)
    plt.xlabel("99th percentile of composition-matched background")
    plt.ylabel("Observed top ESM-2 cosine")
    plt.title(f"Composition-aware calibration: {int(cal['Calibrated_Hit'].sum())}/35 significant at q<0.05")
    plt.tight_layout()
    plt.savefig(FIG / "Fig2_composition_calibration.png", dpi=300)
    plt.close()


def fig3():
    plt.figure(figsize=(7.2, 5.2))
    plt.scatter(rob["Layer33_Z"], rob["Layer24_Z"], alpha=0.8)
    plt.axhline(0, color="gray", linewidth=0.8)
    plt.axvline(0, color="gray", linewidth=0.8)
    plt.xlabel("Layer 33 calibrated z-score")
    plt.ylabel("Layer 24 calibrated z-score")
    plt.title(f"Cross-layer robustness (Pearson r={rob['Layer33_Z'].corr(rob['Layer24_Z']):.2f})")
    plt.tight_layout()
    plt.savefig(FIG / "Fig3_cross_layer.png", dpi=300)
    plt.close()


def fig4():
    plt.figure(figsize=(7.2, 5.2))
    plt.hist(hla["IAI_Real"], bins=12, alpha=0.75, label="Observed IAI")
    plt.axvline(hla["IAI_Real"].max(), color="#d62728", linestyle="--", label="Top observed allele")
    plt.xlabel("IAI")
    plt.ylabel("Number of alleles")
    plt.title("Real MHC-II IAI values under permutation calibration")
    plt.legend()
    plt.tight_layout()
    plt.savefig(FIG / "Fig4_IAI_permutation.png", dpi=300)
    plt.close()


def main():
    fig1(); fig2(); fig3(); fig4()
    print("Saved figures to", FIG)


if __name__ == "__main__":
    main()
