"""B16 review: the MR-Egger, weighted-median, Steiger and summary quantities of ccrcc.qtl_sensitivity, on instruments whose answers are worked out independently of the module.

A mutation probe (evals/history.md, 2026-12-25) caught only 40 of 99 changes in this module with the tests of B15; these tests are the ones that it asked for."""
import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy import stats

from ccrcc import qtl_sensitivity as Q


def _ins(bx, by, sx=0.01, sy=0.05):
    n = len(bx)
    return pd.DataFrame({"gene": "G", "studyId": "S", "beta_exposure": np.asarray(bx, float), "se_exposure": np.broadcast_to(sx, n).astype(float),
                         "beta_outcome": np.asarray(by, float), "se_outcome": np.broadcast_to(sy, n).astype(float)})


def test_the_weighted_median_interpolates_the_cumulative_weights_at_one_half():
    assert Q._wmedian(np.array([1.0, 2.0, 3.0]), np.array([1.0, 1.0, 1.0])) == 2.0
    assert Q._wmedian(np.array([4.0, 1.0, 3.0, 2.0]), np.ones(4)) == 2.5                          # unsorted input: cumulative weights 0.125, 0.375, 0.625, 0.875
    assert abs(Q._wmedian(np.array([1.0, 2.0, 3.0]), np.array([0.7, 0.2, 0.1])) - (1 + (0.5 - 0.35) / (0.8 - 0.35))) < 1e-12
    assert abs(Q._wmedian(np.array([1.0, 2.0, 3.0]), np.array([7.0, 2.0, 1.0])) - Q._wmedian(np.array([1.0, 2.0, 3.0]), np.array([0.7, 0.2, 0.1]))) < 1e-12      # the weights are normalised
    assert Q._wmedian(np.array([5.0]), np.array([2.0])) == 5.0


def test_mr_egger_recovers_an_exact_intercept_and_slope_after_orienting_the_instruments_to_a_positive_exposure():
    bx = np.array([-0.10, 0.20, -0.30, 0.40, 0.25])
    sy = np.array([0.01, 0.02, 0.01, 0.03, 0.02])
    by = np.sign(bx) * (0.02 + 0.5 * np.abs(bx))                                                  # a pleiotropic intercept of 0.02 and a causal slope of 0.5, no noise
    r = Q.per_estimate(_ins(bx, by, sy=sy), 1000, np.random.default_rng(7), 10000)
    assert abs(r["egger_intercept"] - 0.02) < 1e-9 and abs(r["egger_slope"] - 0.5) < 1e-9
    X, W = np.column_stack([np.ones(5), np.abs(bx)]), np.diag(1 / sy ** 2)
    se = np.sqrt(np.diag(np.linalg.inv(X.T @ W @ X)))                                             # the residual variance is 0, so the floor of 1 applies
    assert abs(r["egger_intercept_p"] - 2 * stats.t.sf(abs(0.02 / se[0]), 3)) < 1e-9
    assert abs(r["egger_slope_p"] - 2 * stats.t.sf(abs(0.5 / se[1]), 3)) < 1e-9


def test_mr_egger_with_noise_agrees_with_a_weighted_regression_of_statsmodels():
    bx = np.array([0.10, 0.20, 0.30, 0.40, 0.15, 0.35])
    by = np.array([0.05, 0.02, 0.09, 0.06, 0.14, 0.01])                                           # far from a line given sy = 0.01, so the residual variance is above 1
    r = Q.per_estimate(_ins(bx, by, sy=0.01), 1000, np.random.default_rng(7), 10000)
    fit = sm.WLS(by, sm.add_constant(bx), weights=1 / np.full(6, 0.01) ** 2).fit()
    assert fit.scale > 1                                                                           # statsmodels scales by the residual variance; the module floors that factor at 1
    assert abs(r["egger_intercept"] - fit.params[0]) < 1e-9 and abs(r["egger_slope"] - fit.params[1]) < 1e-9
    assert abs(r["egger_intercept_p"] - fit.pvalues[0]) < 1e-9 and abs(r["egger_slope_p"] - fit.pvalues[1]) < 1e-9


def test_the_weighted_median_and_its_bootstrap_standard_error_come_from_the_ratio_estimates():
    bx, by, sx, sy = np.array([0.1, 0.2, 0.3, 0.4]), np.array([0.03, 0.05, 0.10, 0.12]), 0.01, 0.02
    r = Q.per_estimate(_ins(bx, by, sx=sx, sy=sy), 1000, np.random.default_rng(5), 10000)
    ratio, w = by / bx, 1 / (sy / np.abs(bx)) ** 2
    assert r["wmedian"] == Q._wmedian(ratio, w)
    rng = np.random.default_rng(5)                                                                 # the same draws, in the same order: outcome effect first, then exposure effect
    boots = [Q._wmedian(rng.normal(by, sy) / rng.normal(bx, sx), w) for _ in range(Q.N_BOOT)]
    assert abs(r["wmedian_se"] - float(np.std(boots))) < 1e-12 and r["wmedian_se"] > 0
    assert abs(r["wmedian_p"] - 2 * stats.norm.sf(abs(r["wmedian"] / r["wmedian_se"]))) < 1e-12


def test_the_steiger_variances_follow_the_z_scores_and_the_sample_sizes():
    d = _ins([0.10, 0.20], [0.01, 0.02], sx=0.01, sy=0.05)                                         # z of the exposure 10 and 20, of the outcome 0.2 and 0.4
    r = Q.per_estimate(d, n_exp=400, rng=np.random.default_rng(7), n_outcome=2500)
    zx, zy = np.array([10.0, 20.0]), np.array([0.2, 0.4])
    assert abs(r["r2_exposure"] - (zx ** 2 / (zx ** 2 + 400)).sum()) < 1e-12 and abs(r["r2_outcome"] - (zy ** 2 / (zy ** 2 + 2500)).sum()) < 1e-12
    assert r["steiger_correct_direction"] is True
    swapped = Q.per_estimate(_ins([0.01, 0.02], [0.10, 0.20], sx=0.05, sy=0.01), n_exp=400, rng=np.random.default_rng(7), n_outcome=2500)
    assert swapped["steiger_correct_direction"] is False
    tie = Q.per_estimate(_ins([0.5], [0.5], sx=0.1, sy=0.1), n_exp=1000, rng=np.random.default_rng(7), n_outcome=1000)       # equal variances: not a correct direction (strictly greater)
    assert tie["steiger_correct_direction"] is False


def _summary_table():
    return pd.DataFrame({
        "gene":        ["A", "B", "C", "D", "E"],
        "q":           [0.04, 0.05, 0.01, 0.01, 0.001],                                          # B sits on the limit: not significant
        "n":           [3, 3, 2, 3, 1],
        "het_p":       [0.01, 0.01, 0.05, np.nan, np.nan],                                       # C sits on the limit: not heterogeneous
        "q_random":    [0.20, 0.01, 0.049, 0.05, 0.001],                                         # D sits on the limit: not significant with random effects
        "fragile_to_heterogeneity": [True, False, False, False, False],
        "egger_intercept_p": [0.05, 0.9, np.nan, 0.049, np.nan],
        "wmedian":     [1.0, 1.0, np.nan, -1.0, np.nan],
        "beta":        [1.0, 1.0, 1.0, 1.0, 1.0],
        "wmedian_p":   [0.049, 0.001, np.nan, 0.001, np.nan],
        "steiger_correct_direction": [True, True, False, False, True]})


def test_the_summary_counts_with_strict_limits():
    s = Q.summarise(_summary_table())
    assert s["genes_tested"] == 5 and s["significant_q05"] == 4                                  # A, C, D, E
    assert s["with_2plus_instruments"] == 3 and s["with_3plus_instruments"] == 2                  # A, C, D and A, D
    assert s["heterogeneity_p05"] == 1                                                            # only A has het_p below 0.05
    assert s["still_significant_with_random_effects"] == 2                                        # A (0.20) and D (0.05) do not stay; C (0.049) and E do
    assert s["fragile_to_heterogeneity"] == ["A"] and s["stay_significant_with_random_effects"] == ["C", "E"]
    assert s["egger_intercept_p_at_least_05"] == 1                                                # A (0.05) counts, D (0.049) does not
    assert s["weighted_median_same_sign_p05"] == 1                                                # A: same sign and p < 0.05; D has the opposite sign
    assert s["steiger_correct_direction"] == 2                                                    # A and E among the four significant ones


def test_the_summary_lists_the_genes_that_stay_only_up_to_thirty():
    def table(n):
        return pd.DataFrame({"gene": [f"G{i:02d}" for i in range(n)], "q": 0.01, "n": 1, "q_random": 0.01, "fragile_to_heterogeneity": False, "steiger_correct_direction": True})
    assert Q.summarise(table(30))["stay_significant_with_random_effects"] == sorted(f"G{i:02d}" for i in range(30))
    assert Q.summarise(table(31))["stay_significant_with_random_effects"] == "more than 30 genes"
    assert Q.summarise(table(31))["egger_intercept_p_at_least_05"] == 0 and Q.summarise(table(31))["weighted_median_same_sign_p05"] == 0        # nobody has three instruments


def test_the_weighted_median_count_needs_the_sign_of_the_estimate_and_p_below_the_limit():
    t = pd.DataFrame({"gene": list("ABCDE"), "q": 0.01, "n": 3, "q_random": 0.01, "fragile_to_heterogeneity": False, "steiger_correct_direction": True,
                      "egger_intercept_p": 0.5, "beta": [1.0, 2.0, 1.0, -1.0, 1.0],
                      "wmedian": [0.5, 3.0, -0.5, -0.2, 0.1], "wmedian_p": [0.01, 0.04, 0.01, 0.02, 0.05]})
    assert Q.summarise(t)["weighted_median_same_sign_p05"] == 3                                    # A and B (same sign), D (both negative); C has the opposite sign, E has p = 0.05


def test_the_fixed_effect_p_value_is_the_two_sided_normal_p_of_the_ivw_estimate():
    d = _ins([0.04, 0.05, 0.06], [0.01, 0.02, 0.03], sx=0.01, sy=0.02)
    r = Q.per_estimate(d, 1000, np.random.default_rng(7), 10000)
    assert abs(r["p_fixed"] - 2 * stats.norm.sf(abs(r["ivw"] / r["se_fixed"]))) < 1e-12 and 0 < r["p_fixed"] < 1
