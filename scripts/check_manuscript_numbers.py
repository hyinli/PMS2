"""Check that manuscript v1 contains the frozen P1 result values."""
from __future__ import annotations

import json
import os

import pandas as pd

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(BASE, "results")
MAN = os.path.join(BASE, "manuscript", "P1_manuscript_draft_v1.md")
FIG = os.path.join(BASE, "figures")


def load(name):
    with open(os.path.join(RES, name), encoding="utf-8") as fh:
        return json.load(fh)


def main():
    txt = open(MAN, encoding="utf-8").read()
    mm = load("P1_multimodule_result.json")
    sc = load("P1_second_cohort_result.json")
    pm = load("P1_permutation_result.json")
    lm = load("P1_label_mapping_result.json")
    ob = load("P1_obo_vs_ols_result.json")

    required_strings = [
        "7 of 10 modules were significant at cell level",
        "5/7 = 0.714",
        "3/7 = 0.429",
        "4/10 = 0.400",
        "2/8 = 0.250",
        "0/8 = 0.000",
        "Decision agreement was 0.90",
        "2/969",
        "2/924",
        "4/10 directional disagreements",
        "0.40 to 0.80",
        "0.40 to 0.90",
        "Jaccard = 0.0",
        "A→B coverage = 0.60",
        "B→A coverage = 0.00",
        "15 using local OBO",
        "14 using OLS4",
    ]
    missing = [s for s in required_strings if s not in txt]
    assert not missing, f"Missing manuscript strings: {missing}"

    assert mm["summary"]["n_cell_significant"] == 7
    assert mm["summary"]["n_cell_sig_retained_at_donor"] == 5
    assert abs(mm["summary"]["significance_retention_rate"] - 0.7142857142857143) < 1e-12
    assert abs(mm["summary"]["bh_significance_retention_rate"] - 0.42857142857142855) < 1e-12

    assert sc["summaries"]["all_cells|CD_vs_HC"]["significance_retention_rate"] == 0.4
    assert sc["summaries"]["all_cells|UC_vs_HC"]["significance_retention_rate"] == 0.25
    assert sc["summaries"]["all_cells|UC_vs_HC"]["bh_retention_rate"] == 0.0

    for key in ("CELLxGENE_CD_vs_HC", "CELLxGENE_UC_vs_HC", "TAURUS_CD_vs_Healthy"):
        assert pm["summary"][key]["decision_agreement"] == 0.9

    assert lm["exact_id_jaccard"] == 0.0
    assert lm["ancestor_level"]["A_ancestor_coverage"] == 0.6
    assert lm["ancestor_level"]["B_ancestor_coverage"] == 0.0
    assert ob["local_obo"]["n_shared_ancestors"] == 15
    assert ob["ols4"]["n_shared_ancestors"] == 14

    for row in mm["modules"]:
        assert f"{float(row['cell_p']):.2e}" in txt
        assert f"{float(row['donor_p']):.2e}" in txt

    scdf = pd.read_csv(os.path.join(RES, "P1_second_cohort_modules.csv"))
    scdf = scdf[(scdf["stratum"] == "all_cells") & (scdf["contrast"] == "CD_vs_HC")]
    for _, row in scdf.iterrows():
        assert f"{float(row['cell_p']):.2e}" in txt
        assert f"{float(row['donor_p']):.2e}" in txt

    for name in ("Figure1_design.png", "Figure2_retention.png", "Figure3_permutation.png",
                 "Figure4_granularity.png", "Figure5_label_mapping.png"):
        assert os.path.exists(os.path.join(FIG, name)), name

    print("PASS: manuscript numbers, key strings, and figures are consistent with frozen results.")


if __name__ == "__main__":
    main()
