"""B16 review: the statistics of the renal layers module (Benjamini-Hochberg, the paired t-test of tumour against normal behind the 4,667 of 5,875 proteins, the Cox regression, the call of a selective dependency and the row-wise Spearman correlation) against worked answers, scipy and statsmodels.

A mutation probe (evals/history.md, 2026-12-25) caught 51 of 110 single changes in these functions with the tests of the earlier blocks; layers.py is not changed."""
import numpy as np
import pandas as pd
import pytest
from scipy import stats
from statsmodels.duration.hazard_regression import PHReg
from statsmodels.stats.multitest import multipletests

from ccrcc.config import load as load_cfg
from ccrcc.layers import _rowwise_spearman, bh, cox_univariate, paired_de, selective_dependency


# ----------------------------------------------------------------------------- Benjamini-Hochberg
def test_bh_has_a_worked_answer_and_counts_only_the_finite_p_values():
    assert np.allclose(bh([0.01, 0.04, 0.03, 0.005]), [0.02, 0.04, 0.04, 0.02])                    # q = p * m / rank, made monotone from the largest p
    q = bh([0.01, np.nan, 0.04, 0.03, 0.005])
    assert np.isnan(q[1]) and np.allclose(q[[0, 2, 3, 4]], [0.02, 0.04, 0.04, 0.02])               # m is 4, not 5: the missing p-value is left out
    assert np.isnan(bh([np.nan, np.nan])).all() and len(bh([])) == 0
    p = np.random.default_rng(0).uniform(size=50)
    assert np.allclose(bh(p), multipletests(p, method="fdr_bh")[1])


# ----------------------------------------------------------------------------- paired t-test
def _paired_frames():
    rng = np.random.default_rng(11)
    cases = [f"c{i}" for i in range(12)]
    normal = pd.DataFrame(rng.normal(0, 1, (6, 12)), index=list("ABCDEF"), columns=cases)
    tumor = normal + rng.normal(0.8, 0.5, (6, 12))
    normal.loc["D"] = np.arange(12.0)
    tumor.loc["D"] = np.arange(12.0) + 2.0                                  # a constant difference: no variance, the t statistic is infinite
    tumor.loc["E"] = normal.loc["E"]                                        # no difference at all: 0 / 0
    tumor.loc["B", cases[:3]] = np.nan                                      # 9 complete pairs
    tumor.loc["C", cases[:2]] = np.nan                                      # 10 complete pairs
    tumor.loc["F", cases[2:]] = np.nan                                      # 2 complete pairs
    tumor.loc["ONLYT"] = 5.0
    normal.loc["ONLYN"] = -5.0
    tumor["x2"] = 100.0                                                     # a case of one frame only
    normal["x1"] = -100.0
    return tumor, normal


def test_the_paired_test_matches_scipy_on_the_complete_pairs_and_adjusts_the_kept_features_together():
    tumor, normal = _paired_frames()
    de = paired_de(tumor, normal)
    assert sorted(de["feature"]) == ["A", "C"]                              # B has 9 pairs, F 2, D and E have no usable t statistic, ONLYT and ONLYN are in one frame only
    de = de.set_index("feature")
    for g, n_pairs in (("A", 12), ("C", 10)):
        ok = tumor.loc[g, normal.columns.intersection(tumor.columns)].notna()
        cases = [c for c in tumor.columns if c in normal.columns and ok.get(c, False)]
        res = stats.ttest_rel(tumor.loc[g, cases], normal.loc[g, cases])
        assert de.loc[g, "n_pairs"] == n_pairs and abs(de.loc[g, "log2fc"] - (tumor.loc[g, cases] - normal.loc[g, cases]).mean()) < 1e-12
        assert abs(de.loc[g, "t"] - res.statistic) < 1e-9 and abs(de.loc[g, "pvalue"] - res.pvalue) < 1e-12
    assert np.allclose(de["padj"], multipletests(de["pvalue"], method="fdr_bh")[1])
    assert (de["log2fc"] > 0).all() and (de["t"] > 0).all()                 # the difference is tumour minus normal


def test_the_minimum_number_of_pairs_is_inclusive_and_can_be_changed():
    tumor, normal = _paired_frames()
    assert sorted(paired_de(tumor, normal, min_pairs=9)["feature"]) == ["A", "B", "C"]                # nine pairs are enough when nine are asked
    assert sorted(paired_de(tumor, normal, min_pairs=2)["feature"]) == ["A", "B", "C", "F"]
    assert sorted(paired_de(tumor, normal, min_pairs=3)["feature"]) == ["A", "B", "C"]
    f = paired_de(tumor, normal, min_pairs=2).set_index("feature").loc["F"]
    cases = ["c0", "c1"]
    assert f["n_pairs"] == 2 and abs(f["pvalue"] - stats.ttest_rel(tumor.loc["F", cases], normal.loc["F", cases]).pvalue) < 1e-12
    assert paired_de(tumor, normal, min_pairs=13).empty                                               # only 12 cases are shared


# ----------------------------------------------------------------------------- Cox regression
def test_the_cox_regression_returns_the_standard_error_of_the_observed_information_and_a_wald_p_value():
    rng = np.random.default_rng(1)
    n = 300
    z = rng.normal(size=(n, 2))
    T = np.round(rng.exponential(np.exp(-0.5 * z[:, 0])) * 50) + 1                                       # ties on purpose
    E = (rng.random(n) < 0.7).astype(int)
    Zs = (z - z.mean(0)) / z.std(0)
    beta, p, se = cox_univariate(Zs, T, E, return_se=True)
    assert len(cox_univariate(Zs, T, E)) == 2 and len(cox_univariate(Zs, T, E, return_se=True)) == 3
    for j in range(2):
        ref = PHReg(T, Zs[:, [j]], status=E, ties="breslow").fit()
        assert abs(beta[j] - ref.params[0]) < 1e-4 and abs(se[j] - ref.bse[0]) < 1e-4 and abs(p[j] - ref.pvalues[0]) < 1e-3 * max(ref.pvalues[0], 1e-12) + 1e-12
    assert np.allclose(p, 2 * stats.norm.sf(np.abs(beta / se)))


# ----------------------------------------------------------------------------- selective dependency
def _dep(**cols):
    base = {"n_ccrcc_lines": 24, "padj": 0.01, "selectivity": 0.3, "n_ccrcc_dependent": 5, "common_essential": False}
    rows = [dict(base, **{k: v}) for k, v in cols.items() for v in v]
    return pd.DataFrame(rows)


def test_each_condition_of_a_selective_dependency_has_its_boundary():
    cfg = {"min_lines": 10, "padj": 0.05, "min_dependent_lines": 3}
    dep = pd.concat([_dep(n_ccrcc_lines=[10, 9]), _dep(padj=[0.049, 0.05, np.nan]), _dep(selectivity=[1e-9, 0.0, -0.2]), _dep(n_ccrcc_dependent=[3, 2.6, 2.4, 1]),
                     _dep(common_essential=[True, False, pd.NA])], ignore_index=True)
    got = dict(zip(["lines10", "lines9", "p.049", "p.05", "pnan", "sel+", "sel0", "sel-", "dep3", "dep2.6", "dep2.4", "dep1", "ess", "noness", "essna"], selective_dependency(dep, cfg).tolist()))
    assert got == {"lines10": True, "lines9": False, "p.049": True, "p.05": False, "pnan": False, "sel+": True, "sel0": False, "sel-": False,
                   "dep3": True, "dep2.6": True, "dep2.4": False, "dep1": False, "ess": False, "noness": True, "essna": True}


def test_without_min_dependent_lines_one_dependent_line_is_enough_and_the_default_comes_from_the_configuration():
    cfg = {"min_lines": 10, "padj": 0.05}
    assert selective_dependency(_dep(n_ccrcc_dependent=[1, 0]), cfg).tolist() == [True, False]
    dep = _dep(n_ccrcc_dependent=[0, 1, 2, 3, 4, 5, 8], padj=[0.2])
    assert selective_dependency(dep).tolist() == selective_dependency(dep, load_cfg()["convergence"]["dependency"]).tolist()


# ----------------------------------------------------------------------------- row-wise Spearman correlation
def test_the_rowwise_spearman_matches_scipy_on_the_jointly_observed_values_and_keeps_only_rows_with_enough_cases():
    rng = np.random.default_rng(3)
    cases = [f"c{i}" for i in range(40)]
    a = pd.DataFrame(rng.normal(size=(7, 40)), index=list("abcdefg"), columns=cases)
    b = pd.DataFrame(0.6 * a.to_numpy() + rng.normal(size=(7, 40)), index=a.index, columns=cases)
    b.loc["b"] = np.round(b.loc["b"])                                                                  # ties
    a.loc["c", cases[:5]] = np.nan                                                                     # 35 shared values
    b.loc["d", cases[3:12]] = np.nan                                                                   # 31 shared values
    a.loc["e", cases[:11]] = np.nan                                                                    # 29 shared values: below the default of 30
    a.loc["f"] = 1.0                                                                                   # no variation: no correlation
    a.loc["g"] = np.arange(40.0)
    b.loc["g"] = np.arange(40.0) * 2 + 1                                                               # perfectly monotone
    a.loc["zz"] = 0.0
    out = _rowwise_spearman(a, b).set_index("gene")
    assert sorted(out.index) == list("abcdefg")                                                        # a gene of one frame only is left out
    for g in "abcdg":
        ok = a.loc[g].notna() & b.loc[g].notna()
        ref = stats.spearmanr(a.loc[g][ok], b.loc[g][ok])
        assert out.loc[g, "n"] == ok.sum() and abs(out.loc[g, "rho"] - ref.statistic) < 1e-9
        assert abs(out.loc[g, "pvalue"] - ref.pvalue) <= 1e-6 * max(ref.pvalue, 1e-300) + 1e-15
    assert abs(out.loc["g", "rho"] - 1.0) < 1e-12 and out.loc["g", "pvalue"] < 1e-12
    assert out.loc["e", ["rho", "pvalue"]].isna().all() and out.loc["e", "n"] == 29 and np.isnan(out.loc["f", "rho"])
    low = _rowwise_spearman(a, b, min_n=29).set_index("gene")
    ref_e = stats.spearmanr(a.loc["e"].dropna(), b.loc["e"][a.loc["e"].notna()])
    assert low.loc["e", "n"] == 29 and abs(low.loc["e", "rho"] - ref_e.statistic) < 1e-9 and abs(low.loc["e", "pvalue"] - ref_e.pvalue) < 1e-9 * max(ref_e.pvalue, 1e-300) + 1e-12   # 29 shared values are enough when 29 are asked
    assert np.isnan(_rowwise_spearman(a, b, min_n=36).set_index("gene").loc["c", "rho"])                # 35 shared values are not enough when 36 are asked
    assert np.isfinite(_rowwise_spearman(a, b, min_n=35).set_index("gene").loc["c", "rho"])             # and enough when 35 are asked


def test_the_rowwise_spearman_is_the_correlation_of_the_ranks_of_the_observed_values_when_the_missing_values_differ_between_the_frames():
    a = pd.DataFrame([[1.0, 2.0, 3.0, 4.0, 5.0, 6.0, np.nan, 8.0]], index=["g"], columns=list("abcdefgh"))
    b = pd.DataFrame([[5.0, 6.0, 7.0, 8.0, 1.0, 2.0, 3.0, np.nan]], index=["g"], columns=list("abcdefgh"))
    out = _rowwise_spearman(a, b, min_n=5).iloc[0]
    ref = stats.spearmanr(a.loc["g", list("abcdef")], b.loc["g", list("abcdef")])
    assert out["n"] == 6 and abs(out["rho"] - ref.statistic) < 1e-12 and abs(out["pvalue"] - ref.pvalue) < 1e-12
