# P1 — Cell-state ontology mapping and donor-level statistical audit

Computational-only audit of public single-cell IBD atlases. The project asks whether cell-level significance and cell-type labels remain reliable when the inferential unit is changed from cell to donor and when labels are mapped across studies using Cell Ontology identifiers.

## Core questions

1. Are nominally significant cell-level findings retained at the independent donor level?
2. Do exact donor-label permutation tests alter conclusions under small donor numbers?
3. Do annotation granularity and cross-study Cell Ontology labels change biological interpretation?

## Scope and data

- Disease focus: IBD, using three public cohorts.
- Data: public Zenodo and CELLxGENE datasets only; no wet-lab work and no new human data.
- Inferential unit: donor/sample, not cell.

## Contents

- `manuscript/P1_manuscript_draft_v1.md`: English manuscript draft.
- `PREREG*.md`: pre-registration files written before corresponding analyses.
- `scripts/`: analysis, figure-generation, and validation scripts.
- `results/`: frozen numerical outputs.
- `figures/`: publication figures.
- `reports/`: stage reports.
- `DATASETS.md`: source data list.
- `REPRODUCE.md`: reproduction instructions.
- `REPO_UPLOAD_MANIFEST.md`: upload/exclusion checklist.

## Main outputs

1. Donor-level retention of cell-level significance across ten pre-registered modules.
2. Exact donor-label permutation tests under small donor numbers.
3. Annotation-granularity sensitivity analysis.
4. Cross-study Cell Ontology label mapping cross-checked with local OBO and EBI OLS4.
5. A manuscript whose reported numbers are validated by `scripts/check_manuscript_numbers.py`.

## License

This repository is distributed under the Creative Commons Attribution 4.0 International License. See `LICENSE`.

## Quick validation

```bash
python -m pip install -r requirements.txt
python scripts/make_figures.py
python scripts/check_manuscript_numbers.py
```

Raw expression matrices are not redistributed; retrieval information is provided in `DATASETS.md` and `REPRODUCE.md`.

## Boundaries

This project does not claim new biological mechanisms and does not use simulated data as evidence. P1 is independent from P2: P1 audits published conclusions, whereas P2 is a prospective cross-context generalization benchmark.
