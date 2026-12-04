# Cell-level significance is not donor-level evidence: a pre-registered audit of single-cell IBD atlases using functional modules and Cell Ontology labels

**Draft version:** v1  
**Project:** P1 — Cell-state ontology mapping and donor-level statistical audit  
**Status:** Complete first draft generated from frozen result files; author identity, funding, and contribution statements require completion before submission.

---

## Abstract

Single-cell RNA sequencing studies often report differential signals using cells as if they were independent observations, although cells from the same donor are correlated. Cell-type labels are also assigned by study-specific conventions, which may not be interchangeable across atlases. We conducted a pre-registered, computationally only audit of three public inflammatory bowel disease (IBD) single-cell datasets. Ten functional gene modules were fixed in advance. For each module, we compared cell-level Mann–Whitney tests with donor-level paired or unpaired tests and quantified the proportion of cell-level significant findings retained at the donor level. We further performed exhaustive donor-label permutation tests, cross-dataset direction checks, annotation-granularity sensitivity analyses, and Cell Ontology (CL) label mapping against both local OBO and EBI OLS4 ancestors. In the TAURUS ILC cohort, 7 of 10 modules were significant at cell level; 5 of these were retained at donor level (71.4%), and 3 remained after Benjamini–Hochberg correction (42.9%). In an independent CELLxGENE IBD cohort, donor-level retention was 4/10 for Crohn disease versus healthy controls (40.0%) and 2/8 for ulcerative colitis versus healthy controls (25.0%); no ulcerative colitis signal remained after correction. Exhaustive donor-level permutation tests agreed with Mann–Whitney decisions in 90% of comparisons. Cross-dataset direction comparison showed 4/10 directional disagreements, all involving a zero effect in the second cohort, and no module was significant in both datasets. Annotation-stratified analyses changed donor-level conclusions substantially, with conclusion agreement ranging from 0.40 to 0.80. Exact CL identifier overlap between two CELLxGENE studies was zero; ancestor coverage was asymmetric (A→B 0.60, B→A 0.00), and this result was identical using OBO and OLS4. These findings show that cell-level significance and cross-study cell-type names can overstate the reproducibility of single-cell conclusions. The audit does not claim new disease biology; it provides a reusable framework for donor-level inference and ontology-aware label auditing.

**Keywords:** single-cell RNA sequencing; pseudoreplication; donor-level analysis; Cell Ontology; inflammatory bowel disease; reproducibility; permutation test

---

## Introduction

Single-cell RNA sequencing (scRNA-seq) has become a standard approach for resolving tissue heterogeneity. A recurring inferential problem is that thousands of cells may originate from a small number of donors. Treating cells as independent replicates narrows confidence intervals and inflates significance when the scientific claim concerns donors, patients, or treatment groups. This problem has been described as pseudoreplication or false replication in single-cell differential expression analysis [1,3].

A second reproducibility problem is semantic. Cell states are commonly reported using study-specific labels such as “myeloid cell,” “macrophage,” or “stromal cell.” These labels may correspond to different Cell Ontology (CL) identifiers, different ancestor paths, or different underlying biological states. Without explicit ontology mapping, a comparison between studies may compare names rather than equivalent cell states.

Inflammatory bowel disease (IBD) is a useful testbed for both problems. Public atlases include longitudinal treatment data, cross-sectional disease cohorts, and multiple annotation systems. The corrected TAURUS atlas provides paired Crohn’s disease samples before and after anti-TNF treatment [1,2]. CELLxGENE provides independent IBD and healthy-control datasets with standardized metadata and CL identifiers [4]. We used these datasets solely as public computational resources.

We pre-registered a modular audit with five objectives: (i) quantify loss of significance when the inferential unit changes from cell to donor; (ii) test whether exact donor-level permutation changes conclusions under small donor numbers; (iii) evaluate whether conclusions depend on annotation granularity; (iv) assess directional consistency across independent cohorts; and (v) audit cross-study cell-type label equivalence at exact CL identifier and ancestor levels. No wet-lab work, new sample collection, or ethical approval was involved.

---

## Methods

### Study design and pre-registration

All analyses used public datasets and were computationally only. Each analysis stage was specified in a dedicated pre-registration file before any corresponding real-data result was generated:

- `PREREG.md`: overall hypotheses and stopping rules.
- `PREREG_real_pilot.md`: single-module real-data pilot.
- `PREREG_multimodule.md`: ten fixed functional modules and donor-level retention endpoints.
- `PREREG_cross_dataset.md`: cross-cohort direction comparison.
- `PREREG_second_cohort.md`: independent CELLxGENE cohort audit and pre-specified cell-type strata.
- `PREREG_annotation_granularity.md`: annotation granularity sensitivity.
- `PREREG_label_mapping.md` and `PREREG_label_mapping_clarification.md`: CL identifier and ancestor mapping.
- `PREREG_permutation.md`: exhaustive donor-label permutation.

Simulated-data outputs were marked `SIMULATED` and excluded from all manuscript results. Corrected outputs from implementation fixes were retained with previous versions named `*_pre_fix` or `*_pre_strata_fix` for auditability.

### Data sources

Three cohorts were used (Table 1).

**Cohort A.** Corrected TAURUS ILC compartment from Zenodo record 14007626 (`ilc_final.h5ad`; MD5 `df390b48e8630129d233fa94d6c57ce7`) [1,2]. The file contained 3,680 ILCs from 41 donors: 16 Crohn’s disease, 3 healthy controls, and 22 ulcerative colitis donors. The primary within-cohort contrast was paired Crohn’s disease Pre versus Post treatment; 15 paired patients had both time points.

**Cohort B.** CELLxGENE dataset `9bfecd44-e6b5-4072-9b64-cb7f0a117f88`, “IBD and HC 10x Single-cell transcriptomics data,” containing 46,700 cells from 18 donors: 6 Crohn disease, 6 ulcerative colitis, and 6 healthy controls [3,4]. Raw counts were normalized to counts per 10,000 (CPM10k) and log1p transformed.

**Cohort C.** CELLxGENE dataset `6cf3634d-e911-44ad-bf52-c747a9af3c01`, “colon stromal,” containing 39,433 cells from 34 donors (6 Crohn disease, 28 normal) [5]. This cohort was used only for metadata-level cell-type label mapping.

### Fixed functional modules

Ten modules were fixed before analysis: IFN_I, AntigenPresentation, Cytotoxicity, ILC1_Th1, ILC2, ILC3_Th17, Treg_suppression, NK_receptors, Tissue_residency, and Proliferation. Each module contained a pre-specified gene list that was used without post hoc addition or removal. Module genes are listed in the frozen results and in `PREREG_multimodule.md`.

For each cell, a module score was defined as the arithmetic mean expression of detected genes in that module; cells with no detected gene in the module received score zero. Cytotoxicity and Proliferation were flagged as low-detection modules in Cohort A and were retained in the primary analysis as pre-registered.

### Cell-level and donor-level tests

Cell-level tests used two-sided Mann–Whitney U tests and treated cells as independent. These were used only as a comparator, not as the inferential endpoint.

For Cohort A, donor-level testing was performed in paired Crohn’s disease patients with both Pre and Post samples. For each patient, the mean cell-level module score was calculated separately at each time point, and the Post−Pre difference was tested using a two-sided Wilcoxon signed-rank test. Modules with fewer than three paired patients would have been downgraded to descriptive status; all modules passed this gate.

For Cohort B, donors were bound to disease group; therefore, each donor’s mean module score was compared between groups using a two-sided Mann–Whitney U test. The pre-specified median-based donor summary was used as a sensitivity analysis. The main donor-level analysis used donor means because sparse per-cell scores generated many zeros at the donor-median level.

The primary endpoint was nominal significance retention:

> retention rate = number of cell-level significant modules also significant at donor level / number of cell-level significant modules.

The secondary endpoint was Benjamini–Hochberg (BH) retention across the ten pre-specified modules. Direction consistency was defined as agreement between cell-level median difference direction and donor-level effect direction.

### Exact donor-level permutation

Permutation tests permuted donor group labels, not cell labels. The test statistic was the difference in donor-score medians between groups. Two-sided p values were calculated as:

> p = number of permutations with |effect| ≥ |observed effect| / total permutations,

including the observed assignment. Combination counts were C(19,3)=969 for Cohort A and C(12,6)=924 for Cohort B. Cliff’s delta was reported as a donor-level effect size. Donor-level Mann–Whitney results were used as the comparator for decision agreement at α=0.05.

### Cross-cohort direction audit

For each module, donor-level median scores were computed in each cohort. The effect direction was defined as the sign of median(disease donors) − median(healthy/control donors). Direction flip rate was the proportion of modules with opposite signs between Cohorts A and B. This comparison was explicitly treated as coarse because Cohort A was purified ILC and Cohort B was mixed cell types from different platforms and tissue compositions.

### Annotation granularity

Cohort B cell-type labels were evaluated at three pre-specified levels: G0 (all cells), G2 (immune versus non-immune), and G5 (original five cell types). Immune cells were defined as T cell of anorectum, myeloid cell, and plasma cell; non-immune cells were colon epithelial cell and stromal cell of lamina propria of colon. For each stratum, cell-level and donor-level tests were repeated using the fixed module definitions. Conclusion agreement was the fraction of modules whose donor-level significance matched G0. Direction agreement was the fraction of modules whose donor-level effect sign matched G0. Strata with fewer than three donors per group were excluded by the stopping rule.

### Cell Ontology label mapping

For Cohorts B and C, each unique `(cell_type, cell_type_ontology_term_id)` pair was extracted from metadata. Exact CL identifier Jaccard, ambiguous names, synonymous identifiers, and asymmetric coverage were computed. Ancestor relationships were obtained from the Cell Ontology OBO file and independently from EBI OLS4 using the CL endpoint. Shared ancestors were defined using ancestor closures that include the query term itself. The local OBO file contained 21,069 terms (19,846,560 bytes; SHA-256 `f6c5911182da822693ac55e5cc3ca240301ac93e9a0b2494e87909705c852941`).

### Reproducibility

All numerical values in this manuscript were read from frozen `results/*.json` and `results/*.csv` files. Figures and tables were regenerated by `scripts/make_figures.py`. Expression matrices were read directly from H5AD objects using `h5py`; statistical tests used SciPy and pandas in Python.

---

## Results

### Study flow and cohort structure

The audit design is shown in Figure 1 and cohort characteristics in Table 1. The two main statistical cohorts differed in design: Cohort A was longitudinal within CD patients after treatment, whereas Cohort B was cross-sectional with disease and control donors. Therefore, retention rates were compared within cohort, not pooled.

### Donor-level retention of cell-level significance

In Cohort A, 7 of 10 modules were significant at cell level. Five of these remained significant at donor level, giving a nominal retention rate of 5/7 = 0.714 (Figure 2; Table 2). After BH correction, 3 of 7 cell-level significant modules remained donor-level significant (3/7 = 0.429). Two modules lacked cell-level evidence and were not counted in the retention denominator. Overall direction consistency across all ten modules was 0.50.

In Cohort B, all 10 modules were cell-level significant for Crohn disease versus healthy controls. Only 4 remained donor-level significant, giving a retention rate of 0.400; the BH retention rate was also 4/10 = 0.400. For ulcerative colitis versus healthy controls, 8 modules were cell-level significant and 2 were retained at donor level (2/8 = 0.250); none remained after BH correction (0/8 = 0.000).

The pre-specified immune-cell strata showed the same general pattern (Table 3). For Crohn disease, retention was 1/8 = 0.125 in T cells and 2/7 = 0.286 in myeloid cells. For ulcerative colitis, nominal retention was 4/9 = 0.444 in T cells and 5/9 = 0.556 in myeloid cells, but BH retention fell to 0/9 in T cells and 4/9 in myeloid cells. These strata are secondary and are not directly comparable in effect size because of different cellular composition.

### Exact permutation confirms small-donor inferential limits

Exact donor-label permutation produced decisions broadly consistent with donor-level Mann–Whitney tests (Figure 3). Decision agreement was 0.90 in each of the three tested contrasts. In Cohort B, permutation identified 5/10 significant modules for Crohn disease and 1/10 for ulcerative colitis; Mann–Whitney identified 4/10 and 2/10, respectively. In Cohort A, permutation identified 0/10 modules, whereas Mann–Whitney identified 1/10 (Tissue_residency). The minimum attainable two-sided p value was 2/969 for Cohort A and 2/924 for Cohort B because each assignment has a complementary label swap with the same absolute effect; values near 0.05 should therefore be interpreted as discrete and unstable. The smallest observed permutation p values were 0.0702 in Cohort A and 0.0130 in Cohort B.

### Annotation granularity changes donor-level conclusions

Changing cell-type granularity altered conclusions without changing the underlying cells or genes (Figure 4). Across the pre-specified G2 and G5 strata, conclusion agreement with the unsplit G0 analysis ranged from 0.40 to 0.80. Direction agreement ranged from 0.40 to 0.90. The lowest conclusion agreement was 0.40 for plasma cells in Crohn disease. The lowest direction agreement was 0.40 for stromal cells in Crohn disease and for both immune binary and stromal cells in ulcerative colitis. These results show that the choice of annotation unit can change the donor-level significance decision even within a single annotation system.

### Cross-cohort direction comparison shows weak transferability

Cross-cohort direction comparison identified 4/10 directional disagreements (0.400). All four disagreements involved a zero median effect in Cohort B, and no module was significant in both cohorts with the same direction. The number of modules significant in both cohorts was zero. Strictly mappable cell-type pairs between the cohorts were also zero: Cohort A had a single ILC label, whereas Cohort B contained five cell types. This result is therefore a coarse composition-aware audit and not a same-cell-type replication test.

### Cell Ontology labels show exact-code mismatch and asymmetric ancestor overlap

Exact CL identifier overlap between Cohorts B and C was zero (Jaccard = 0.0; Figure 5). No ambiguous label names and no synonymous identifier mergers were detected. At ancestor level, 3 of 5 labels in Cohort B had an ancestor present in Cohort C (A→B coverage = 0.60), whereas no Cohort C label had an ancestor present in Cohort B (B→A coverage = 0.00). The local OBO and EBI OLS4 implementations produced identical coverage values. The shared-ancestor count was 15 using local OBO and 14 using OLS4; the difference was attributable to the OBO closure including the query term itself. Per-CL-identifier ancestor-set Jaccard values were 0.857–0.938 across the twelve identifiers.

---

## Discussion

### Principal findings

This pre-registered audit shows three distinct failure modes in single-cell comparative analysis. First, nominal cell-level significance frequently did not survive donor-level testing. Retention ranged from 25% to 71% across the main contrasts. Second, inferential decisions depended on statistical implementation details: exact donor permutation and Mann–Whitney tests agreed on 90% of module decisions, but the disagreeing modules were concentrated in comparisons with very small donor numbers. Third, biological interpretation depended on annotation policy: both cell-type granularity and cross-study CL labels changed which conclusions appeared stable.

These results are consistent with prior methodological work showing inflated significance when cells are treated as independent replicates [1,3] and with practical demonstrations that donor-level aggregation changes single-cell differential expression conclusions [2]. The present study extends that work by combining module-level retention, exact permutation, annotation-granularity sensitivity, and ontology-label auditing in a single pre-registered workflow using public IBD atlases.

### Interpretation

The retention analysis should not be read as proof that a module is biologically absent when donor-level evidence is weak. Rather, it quantifies whether the cell-level evidence supports a donor-level claim. Cells within a donor share genetic background, microenvironment, batch, and treatment history; their expression values are not independent draws from the population of donors. When the research question concerns disease groups or treatment response, the donor is the inferential unit.

The ontology results should similarly be interpreted narrowly. A zero exact CL identifier overlap between two studies does not prove annotation error. The studies differed in cell composition, and low overlap can mix composition effects with annotation effects. The result does show that the labels cannot be used as interchangeable keys without an explicit crosswalk. Asymmetric ancestor coverage further indicates that one study’s labels may be semantically nested under broader terms in the other study, but not vice versa.

### Practical recommendations

Based on this audit, we recommend the following reporting standard for cell-level comparative studies:

1. Report both cell number and independent donor number for each contrast.
2. Use donor-level aggregation or mixed-effects models as the primary inferential analysis when the claim concerns groups of donors.
3. Pre-register gene modules, contrasts, normalization, and primary tests before inspecting results.
4. Use exact donor-label permutation when donor numbers are small, and report the minimum attainable p value.
5. Report BH-adjusted results as a secondary endpoint when multiple modules are tested.
6. Provide exact CL identifiers and ancestor-level crosswalks when comparing labels across studies.
7. Treat changes caused by annotation granularity as sensitivity findings, not as independent biological confirmation.

### Methodological contribution and generality

This study contributes a reusable audit layer rather than a new clustering, integration, or differential-expression algorithm. The workflow formalizes four checks that are usually reported separately: donor-metadata verification, pre-registered module scoring, donor-level significance retention with exact permutation under small donor numbers, and annotation-granularity plus Cell Ontology cross-checks. Its methodological value is the explicit separation of three questions that are often conflated: whether a cell-level statistic is significant, whether the result survives at the independent donor level, and whether the cell-type label refers to a comparable entity across studies. The outputs are therefore not a replacement for differential-expression tools; they provide a transferable decision audit that can be applied before interpreting published or new single-cell comparisons.

The framework is dataset-agnostic. It requires a cell-by-gene matrix, donor identifiers, group labels, and cell-type ontology metadata. It can be applied to other diseases, tissues, platforms, and species provided that donors are the independent biological units and the biological claim concerns donor-level differences. The ten gene modules used here are demonstration modules, not fixed components of the method; alternative modules can be substituted if they are pre-registered before inspecting results. The audit is not applicable when donor identifiers are absent, when each group contains only one donor, when the research question concerns within-donor cell-state composition rather than donor-level differences, or when cell-type labels cannot be mapped to stable ontology identifiers. These conditions define the transferable scope of the workflow and prevent the IBD results from being read as a disease-specific method.

### Limitations

This study has several limitations. Donor numbers were small in all contrasts, particularly the three healthy donors in Cohort A; permutation p values were consequently discrete, and negative results are not evidence of equivalence. Cohort A was purified ILC, whereas Cohort B was mixed cell types from a different platform and tissue composition; cross-cohort direction differences cannot be attributed to biology alone. The cross-sectional design of Cohort B prevents within-patient inference. Module scores summarize pre-specified functional programs and do not replace full differential expression or pathway analysis. Annotation-granularity analyses used alternative stratifications of a single annotation system and therefore do not measure cross-study label conflict. Finally, CL mapping was metadata-level; identical CL identifiers do not necessarily imply equivalent cell states across datasets.

### Conclusion

Cell-level significance and cell-type names are not sufficient evidence for donor-level or cross-study biological conclusions. A pre-registered donor-level workflow with exact permutation, granularity sensitivity, and CL-aware label mapping provides a concrete reproducibility audit for public single-cell atlases. The framework is computationally inexpensive, applies to already published datasets, and produces negative or positive findings without requiring new experiments.

---

## Data and code availability

All source datasets are public. Corrected TAURUS data are available from Zenodo record 14007626 [2]. CELLxGENE datasets are available through the CELLxGENE Discover portal under dataset IDs `9bfecd44-e6b5-4072-9b64-cb7f0a117f88` and `6cf3634d-e911-44ad-bf52-c747a9af3c01` [4]. Cell Ontology was accessed through the OBO file and EBI OLS4 CL endpoint.

All frozen numerical results are stored in `results/*.json` and `results/*.csv`. Analysis scripts are stored in `scripts/`. Figures and tables were generated from frozen results using `scripts/make_figures.py`. This draft does not include any unpublished individual-level information or contact details.

## Acknowledgements

[To be completed.]

## Author contributions

[To be completed.]

## Funding

[To be completed.]

## Competing interests

[To be completed.]

---

## References

1. Thomas T, Friedrich M, Rich-Griffin C, et al. A longitudinal single-cell atlas of anti-tumour necrosis factor treatment in inflammatory bowel disease. *Nature Immunology*. 2024;25(11). doi:10.1038/s41590-024-01994-8.

2. Thomas T, Dendrou CA. A longitudinal single-cell atlas of anti-tumour necrosis factor treatment in inflammatory bowel disease — corrected data release. Zenodo. 2024. doi:10.5281/zenodo.14007626.

3. Garrido-Trigo A, Corraliza AM, Veny M, et al. Macrophage and neutrophil heterogeneity at single-cell spatial resolution in human inflammatory bowel disease. *Nature Communications*. 2023;14:4506. doi:10.1038/s41467-023-40156-6.

4. CZI Single-Cell Biology Program, CZI Science Technology Team, Lattice Curation Team. CZ CELLxGENE Discover: a single-cell data platform for scalable exploration, analysis and modeling of aggregated data. *bioRxiv*. 2023. doi:10.1101/2023.10.30.563174.

5. Kong L, et al. The landscape of immune dysregulation in Crohn’s disease revealed through single-cell transcriptomic profiling in the ileum and colon. *Immunity*. 2023;56(2):444–458.e5. doi:10.1016/j.immuni.2023.01.002.

6. Diehl AD, Meehan TF, Bradford YM, et al. The Cell Ontology 2016: enhanced content, modularization, and ontology interoperability. *Journal of Biomedical Semantics*. 2016;7:44. doi:10.1186/s13326-016-0088-7.

7. Squair JW, Gautier M, Kathe C, et al. Confronting false discoveries in single-cell differential expression. *Nature Communications*. 2021;12:5692. doi:10.1038/s41467-021-25960-2.

8. Zimmerman EI, Mendoza EJ, Gillen AE, et al. A practical solution to pseudoreplication bias in single-cell studies. *Nature Communications*. 2021;12:738. doi:10.1038/s41467-021-21038-1.

---

## Figure legends

**Figure 1. Pre-registered audit design.** The workflow links two public IBD sources to ten fixed functional modules, donor-level inference, exact permutation, annotation granularity, and Cell Ontology label mapping. Outputs are retention rates, mapping tables, and reproducible scripts.

**Figure 2. Donor-level retention of cell-level significance.** Bars show the fraction of cell-level significant modules that remained significant at donor level under nominal α=0.05 and BH q<0.05. Numbers of cell-level significant modules were 7, 10, and 8 from left to right.

**Figure 3. Exact permutation versus donor-level Mann–Whitney tests.** Bars show the number of significant modules of 10 under each test. Decision agreement was 0.90 in all three contrasts.

**Figure 4. Sensitivity to cell-type annotation granularity.** Heat maps show agreement of donor-level significance decisions and effect directions with the unsplit G0 analysis.

**Figure 5. Cross-study cell-type label mapping.** Bars show exact CL identifier Jaccard and asymmetric ancestor coverage between two CELLxGENE studies.

---

## Figures

![Figure 1](../figures/Figure1_design.png)

![Figure 2](../figures/Figure2_retention.png)

![Figure 3](../figures/Figure3_permutation.png)

![Figure 4](../figures/Figure4_granularity.png)

![Figure 5](../figures/Figure5_label_mapping.png)

---

## Tables

**Table 1. Cohort characteristics.**

| Cohort | Source | Cells analysed | Donors | Groups | Granularity |
|---|---|---:|---:|---|---|
| A | Zenodo 14007626 (TAURUS, ILC compartment) | 3,680 | 41 | CD 16 / Healthy 3 / UC 22 | single ILC label |
| B | CELLxGENE 9bfecd44-e6b5-4072-9b64-cb7f0a117f88 | 46,700 | 18 | CD 6 / UC 6 / HC 6 | 5 cell types |
| C | CELLxGENE 6cf3634d-e911-44ad-bf52-c747a9af3c01 | 39,433 | 34 | Crohn 6 / normal 28 | 7 cell types |

**Table 2. Module-level retention in Cohorts A and B.**

| Module | TAURUS cell p | TAURUS donor p | Retained (A) | CELLxGENE cell p | CELLxGENE donor p | Retained (B) |
|---|---:|---:|:---:|---:|---:|:---:|
| IFN_I | 3.05e-05 | 1.21e-01 | no | 4.31e-86 | 8.66e-03 | yes |
| AntigenPresentation | 8.47e-15 | 1.25e-02 | yes | 9.26e-82 | 6.49e-02 | no |
| Cytotoxicity | 4.60e-01 | 1.51e-01 | — | 1.09e-04 | 4.85e-01 | no |
| ILC1_Th1 | 1.22e-07 | 4.13e-02 | yes | 7.91e-79 | 1.52e-02 | yes |
| ILC2 | 8.59e-12 | 3.36e-03 | yes | 1.22e-07 | 6.99e-01 | no |
| ILC3_Th17 | 2.21e-16 | 1.16e-03 | yes | 1.48e-87 | 8.66e-03 | yes |
| Treg_suppression | 7.13e-01 | 8.04e-01 | — | 2.50e-08 | 4.85e-01 | no |
| NK_receptors | 2.83e-02 | 6.39e-01 | no | 6.90e-54 | 1.52e-02 | yes |
| Tissue_residency | 1.35e-06 | 3.02e-02 | yes | 2.48e-27 | 3.10e-01 | no |
| Proliferation | 5.55e-01 | 7.62e-01 | — | 3.92e-06 | 1.32e-01 | no |

Retained indicates that a module was significant at both cell and donor level under nominal α=0.05; “—” indicates no cell-level significance.

**Table 3. Pre-specified immune-cell strata in Cohort B.**

| Cell stratum | Contrast | Cell-level significant modules | Donor-level retained | Retention | BH cell-level significant | BH retained | BH retention |
|---|---|---:|---:|---:|---:|---:|---:|
| T_cell | CD_vs_HC | 8 | 1 | 0.125 | 8 | 1 | 0.125 |
| myeloid | CD_vs_HC | 7 | 2 | 0.286 | 7 | 2 | 0.286 |
| T_cell | UC_vs_HC | 9 | 4 | 0.444 | 9 | 0 | 0.000 |
| myeloid | UC_vs_HC | 9 | 5 | 0.556 | 9 | 4 | 0.444 |
