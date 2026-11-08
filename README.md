# PMS2

Reproducible analysis pipeline for the PMS2 binder-design study (cryptic epitope CHSNQEDTG, designed binder CDTQNRKSG).

## Contents

| Script | Output | Description |
|---|---|---|
| `common.py` | - | Shared paths and the deterministic residue-level scoring function |
| `PMS2_Step1_Signal_Extraction.py` | Figure1, Table_S1 | Extraction and ranking of the PMS2 signal from the real 474-signal dataset |
| `PMS2_Step2_Enrichment.py` | Figure2, Table_S2 | GO/KEGG enrichment of the 474-signal gene set via the real Enrichr API |
| `PMS2_Step3_Binder_Design.py` | Figure3/3b, Table_S3 | Candidate-pool generation (N=20,001, seed 42), filtering and scoring |
| `PMS2_Step4_Stability_Test.py` | Figure4, Table_S4 | Five independent coarse-grained relaxation replicas (seeds 43-47) with statistics |
| `PMS2_Step5_Specificity.py` | Figure5, Table_S5 | Off-target re-scoring of all 473 non-target nonamers of the 474-signal pool |
| `PMS2_Step6_Mutation_Robustness.py` | Figure6/6b, Table_S6 | Alanine scan and full saturation scan (171 variants) |
| `PMS2_Step7_Ternary_Complex.py` | Figure7, Table_S7 | Ternary-complex additivity analysis from reported MM/GBSA endpoint values |
| `PMS2_Figure2B_Radar.py` | Figure2B | Multi-objective profile radar chart from real statistics |
| `run_all.py` | run_log.txt, run_summary.txt | Runs all steps in order with logging |

## Requirements

- Python 3.12
- numpy 2.2.2, pandas 2.2.3, matplotlib 3.10.7, scipy 1.15.1, seaborn 0.13.2, gseapy 1.1.10
- Internet access required for Step 2 (Enrichr API)

## Run

```bash
python run_all.py
```

All computations are deterministic (global random seed 42). Expected total runtime is about 20 s (Step 2 depends on the Enrichr API response time).

## Data

- `results/` - all figures (PNG, 300 dpi)
- `tables/` - all supplementary tables (CSV) underlying Figures 1-7
- `run_log.txt`, `run_summary.txt` - full execution log with software versions and wall-clock times
