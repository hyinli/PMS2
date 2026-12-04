# BRCC3 mimicry calibration

Reproducible analysis for the manuscript "Background calibration and cross-layer validation change interpretation of ESM-2 peptide mimicry and MHC-II presentation asymmetry".

Repository URL: https://github.com/hyinli/PMS2/tree/brcc3-mimicry-code

## Environment

- Python 3.11 with numpy, pandas, scipy, scikit-learn, matplotlib, biopython, torch, fair-esm, and transformers-compatible ESM-2 loading.
- ESM-2 650M weights are not redistributed. `scripts/esm2_loader.py` documents the local model configuration and key mapping.
- Dependencies are listed in `requirements.txt`.

## Directory

- `scripts/`: numbered analysis and verification scripts.
- `README.md`, `LICENSE`, `requirements.txt`, `.gitignore`: code-release metadata. This branch contains code only; figures, tables, and manuscript files are excluded.

## Run order

1. `python scripts/verify_D_raw_data.py`
2. `python scripts/rebuild_step2_pairwise.py`
3. `python scripts/rebuild_step2_mimicry_resume.py`
4. `python scripts/build_real_replacement_tables.py`
5. `python scripts/calibrate_mimicry.py`
6. `python scripts/background_sensitivity.py`
7. `python scripts/layer24_robustness.py`
8. `python scripts/iai_permutation_test.py`
9. `python scripts/iai_robustness.py`
10. `python scripts/make_v3_figures.py`

Scripts expect the input tables in the project data directory documented in the original reproducibility README. Paths must be adjusted for a clean local checkout.

## Key results

- Raw cosine > 0.9: 35/35 candidates.
- Combined-matched calibration: 16/35 primary, 17/35 sensitivity.
- Composition-only: 17/35; physicochemical-only: 24/35; random: 35/35.
- Exact composition matching: not evaluable because no matched viral background exists.
- Layer-24 concordant candidates: 8/35.
- IAI significant alleles: 0/27 under global, stratified, and percentile permutations.

## Citation

Please cite the corresponding manuscript once published. A Zenodo DOI will be linked before final submission.
