# Reproduction guide

## Scope

This repository contains the P1 computational audit: pre-registration files, analysis scripts, frozen numerical results, figures, tables, and manuscript draft. It does **not** redistribute raw single-cell matrices or the full Cell Ontology OBO file.

## Environment

Python 3.10 or newer is recommended.

```bash
python -m pip install -r requirements.txt
```

The analysis uses public data only. Required inputs are:

1. Corrected TAURUS `ilc_final.h5ad` from Zenodo record `14007626`  
   Expected MD5: `df390b48e8630129d233fa94d6c57ce7`
2. CELLxGENE dataset `9bfecd44-e6b5-4072-9b64-cb7f0a117f88`  
   Local filename used by scripts: `data/raw/CELLxGENE_IBD_HC/ibd_hc_10x.h5ad`
3. CELLxGENE dataset `6cf3634d-e911-44ad-bf52-c747a9af3c01`  
   Used for metadata-level Cell Ontology label mapping
4. Cell Ontology OBO file or EBI OLS4 CL endpoint for ancestor queries

## Verify manuscript and figures from frozen results

This path requires no raw data.

```bash
python scripts/make_figures.py
python scripts/check_manuscript_numbers.py
```

Expected final line from the validation script:

```text
PASS: manuscript numbers, key strings, and figures are consistent with frozen results.
```

## Re-run analysis from raw data

Run scripts from the repository root. Raw data paths and checksums must match those documented in `DATASETS.md` and the pre-registration files.

Suggested order:

```bash
python scripts/p1_real_pilot.py
python scripts/p1_multimodule_audit.py
python scripts/p1_cross_dataset_flip.py
python scripts/p1_second_cohort_audit.py
python scripts/p1_annotation_granularity.py
python scripts/p1_label_mapping.py
python scripts/p1_label_mapping_ancestors.py
python scripts/fetch_cl_obo.py
python scripts/p1_obo_vs_ols.py
python scripts/p1_permutation_exact.py
python scripts/make_figures.py
python scripts/check_manuscript_numbers.py
```

Network access is required only for CELLxGENE metadata discovery and EBI OLS4 queries. Simulated-data scripts are marked `SIMULATED` and are not used in the manuscript.

## Audit notes

- `PREREG_*.md` files were written before the corresponding real-data analyses.
- Previous corrected outputs are preserved with `*_pre_fix` and `*_pre_strata_fix` suffixes.
- The second-cohort stratification bug was corrected on 2026-12-04; all-cell primary results were unchanged.
