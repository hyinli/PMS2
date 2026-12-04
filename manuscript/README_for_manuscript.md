# P1 manuscript delivery note

## Main deliverable

- `manuscript/P1_manuscript_draft_v1.md` — complete first English draft generated from frozen P1 results.

## Figures and tables

- `figures/Figure1_design.png`
- `figures/Figure2_retention.png`
- `figures/Figure3_permutation.png`
- `figures/Figure4_granularity.png`
- `figures/Figure5_label_mapping.png`
- `manuscript/Table1_cohorts.md`
- `manuscript/Table2_modules.md`
- `manuscript/Table3_strata.md`

All figures and tables are generated from frozen `results/*.json` and `results/*.csv` files by `scripts/make_figures.py`.

## Validation

- `scripts/check_manuscript_numbers.py` checks key manuscript strings, frozen JSON values, all module-level p values shown in Table 2, and presence of all five figures.
- Final check result: PASS.

## Result files used

- `results/P1_multimodule_result.json`
- `results/P1_second_cohort_result.json`
- `results/P1_cross_dataset_result.json`
- `results/P1_annotation_granularity_result.json`
- `results/P1_label_mapping_result.json`
- `results/P1_permutation_result.json`
- `results/P1_obo_vs_ols_result.json`

## Reproducibility

```bash
python scripts/make_figures.py
python scripts/check_manuscript_numbers.py
```

## Audit note

During manuscript preparation, a stratification bug in `scripts/p1_second_cohort_audit.py` was found and corrected. The previous second-cohort result and module table were preserved as:

- `results/P1_second_cohort_result_pre_strata_fix.json`
- `results/P1_second_cohort_modules_pre_strata_fix.csv`

The primary `all_cells` results were unchanged. Corrected secondary stratum results are reported in Table 3.

## Remaining editorial items

Before journal submission, complete:

1. Author names, affiliations, and corresponding author information.
2. Acknowledgements, funding, author contributions, and competing interests.
3. Journal-specific formatting and reference style.
4. Final English language edit.
