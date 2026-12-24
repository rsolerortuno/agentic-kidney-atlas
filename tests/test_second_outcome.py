"""B15: the second outcome of the plasma layer changes only the outcome file, never the original config, and its verdict never reads as an independent pass."""
import numpy as np
import pandas as pd

from ccrcc import second_outcome as S


def test_the_second_config_swaps_the_outcome_and_leaves_the_original_alone():
    c = {"outcome": {"file": "gwas/a.tsv.gz", "md5": "1"}, "layers": {"plasma": {}}}
    c2 = S.second_config(c)
    assert c2["outcome"] == S.SECOND_OUTCOME and c2["outcome"]["file"] == "gwas_all_rcc/GCST90320057.tsv.gz" and c2["layers"] == c["layers"]
    assert c["outcome"] == {"file": "gwas/a.tsv.gz", "md5": "1"}                    # the original is not touched
    assert S.SECOND_OUTCOME is not c2["outcome"]                                    # and the constant is copied, not shared


def test_the_verdict_uses_the_words_of_the_pre_registration():
    assert S.verdict(1, 2) == "not met"
    assert S.verdict(2, 2) == "met with a second outcome chosen after the first failed, not independent of it"
    assert S.verdict(3, 2).startswith("met with a second outcome chosen after")


def test_agreement_counts_the_proteins_tested_in_both_outcomes_and_their_signs():
    a = pd.DataFrame({"gene": list("ABCDE"), "beta": [0.5, -0.4, 0.3, 0.2, -0.1], "se": [0.1] * 5, "q": [0.01, 0.02, 0.6, 0.7, 0.8]})
    b = pd.DataFrame({"gene": list("ABCDF"), "beta": [0.6, -0.3, -0.1, 0.25, 0.9], "se": [0.075] * 5, "q": [0.01, 0.03, 0.5, 0.6, 0.1]})
    r = S.agreement(a, b)
    assert r["genes_tested_in_both"] == 4 and r["same_sign"] == 3 and r["same_sign_among_the_genes_significant_in_the_first"] == [2, 2]
    assert r["median_standard_error_ratio_second_over_first"] == 0.75 and r["expected_ratio_from_the_cases"] == 0.752
    assert S.agreement(a.head(2), b.head(2)) == {"genes_tested_in_both": 2}
