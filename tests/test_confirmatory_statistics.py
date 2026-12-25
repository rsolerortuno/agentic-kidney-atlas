"""B16 review: the replication statistics of the confirmatory CPTAC cohort (ccrcc.confirmatory: the split of tumour and normal columns and the summary of replication), on worked answers.
They are the source of the paper's 4,667 of 5,875 proteins and 4,461 of 6,114 phosphosites; confirmatory.py is not changed."""
import numpy as np
import pandas as pd
from scipy import stats

from ccrcc import confirmatory as cf


def test_the_split_pairs_tumour_and_normal_columns_by_case_drops_other_columns_and_excluded_cases_and_takes_log2_of_positive_values():
    df = pd.DataFrame({"C3L-001_T": [4.0, 0.0, 1.0], "C3L-001_N": [2.0, 8.0, 1.0], "C3N-002_T": [16.0, 2.0, 1.0], "C3N-002_N": [1.0, 0.0, 1.0], "C3L-003_T": [8.0, 8.0, 8.0], "Other": [9.0, 9.0, 9.0], "C3L-004_X": [1.0, 1.0, 1.0]}, index=["G1", "G2", "G3"])
    t, n = cf._split(df, {"C3L-003"})
    assert list(t.columns) == ["C3L-001", "C3N-002"] and list(n.columns) == ["C3L-001", "C3N-002"]            # the excluded case, the unmatched names and the third letter are left out
    assert t.loc["G1", "C3L-001"] == 2.0 and t.loc["G1", "C3N-002"] == 4.0 and n.loc["G1", "C3L-001"] == 1.0 and n.loc["G1", "C3N-002"] == 0.0
    assert np.isnan(t.loc["G2", "C3L-001"]) and np.isnan(n.loc["G2", "C3N-002"]) and t.loc["G2", "C3N-002"] == 1.0 and n.loc["G2", "C3L-001"] == 3.0   # zero intensities are missing
    assert (t.loc["G3"] == 0.0).all() and (n.loc["G3"] == 0.0).all()                                                  # an intensity of exactly 1 is positive: log2(1) = 0, not missing
    neg = cf._split(pd.DataFrame({"C3L-001_T": [-3.0], "C3L-001_N": [2.0]}, index=["G"]), set())
    assert np.isnan(neg[0].loc["G", "C3L-001"]) and neg[1].loc["G", "C3L-001"] == 1.0                                    # a negative intensity is missing too


def _table():
    return pd.DataFrame({
        "disc_sig":     [True,  True,  True,  True,  False, True],
        "disc_log2fc":  [1.0,  -0.5,   0.4,  -2.0,   0.3,   0.5],
        "conf_log2fc":  [0.8,  -0.2,  -0.1,  -1.5,   0.2,   0.6],
        "replicates":   [True, False, False, True,  False,  True],
        "conf_n_pairs": [100,    90,   110,  120,    95,    105]})


def test_the_summary_counts_replication_effect_size_strata_direction_and_the_rank_correlation():
    d = _table()
    s = cf._stats(d, "protein")
    sig = d[d["disc_sig"]]
    assert s["measured_in_both"] == 6 and s["discovery_significant"] == 5 and s["replicated"] == 3 and s["replication_rate"] == 0.6
    assert s["n_large_effect"] == 4 and s["replication_rate_large_effect"] == 0.75                                  # |log2FC| >= 0.5: 1.0, -0.5, -2.0 and 0.5; three of them replicate
    assert s["direction_agreement_significant"] == 0.8                                                               # signs agree for four of the five significant proteins
    assert s["spearman_log2fc"] == round(float(stats.spearmanr(d["disc_log2fc"], d["conf_log2fc"])[0]), 3) and s["pairs_median"] == 102
    assert sig["replicates"].sum() == s["replicated"]


def test_the_large_effect_stratum_is_empty_when_no_significant_change_reaches_half_a_log2_unit():
    d = _table().assign(disc_log2fc=[0.1, -0.2, 0.4, -0.3, 0.3, 0.2])
    s = cf._stats(d, "protein")
    assert s["n_large_effect"] == 0 and s["replication_rate_large_effect"] is None


def test_the_rates_are_rounded_to_three_decimals():
    d = pd.DataFrame({"disc_sig": [True, True, True], "disc_log2fc": [1.0, 0.9, -0.8], "conf_log2fc": [0.9, 0.8, 0.3], "replicates": [True, True, False], "conf_n_pairs": [10, 10, 10]})
    s = cf._stats(d, "protein")
    assert s["replication_rate"] == 0.667 and s["replication_rate_large_effect"] == 0.667 and s["direction_agreement_significant"] == 0.667       # two thirds, not 0.6667
