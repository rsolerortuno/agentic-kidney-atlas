"""B16 review: the tumour-versus-normal statistics of the renal atlas (ccrcc.omics: differential, CNV frequencies, RNA-protein correlation, chromosome arm) against worked answers and scipy.

A mutation probe (evals/history.md, 2026-12-25) caught only 8 of 29 changes in these functions with the tests of the earlier blocks (one paired-test example and one CNV frequency). omics.py is not changed."""
import numpy as np
import pandas as pd
import pytest
from scipy import stats
from statsmodels.stats.multitest import multipletests

from ccrcc import omics


def _frames(t_rows, n_rows, t_cols, n_cols, genes):
    return (pd.DataFrame(t_rows, index=genes, columns=t_cols), pd.DataFrame(n_rows, index=genes, columns=n_cols))


def test_the_paired_branch_reports_the_mean_difference_and_the_scipy_tests_from_ten_pairs():
    cases = [f"C{i}" for i in range(10)]
    normal = pd.DataFrame([np.arange(10.0), np.arange(10.0)], index=["UP", "DOWN"], columns=cases)
    tumor = normal.copy()
    tumor.loc["UP"] = normal.loc["UP"] + np.array([1.0, 2.0, 1.5, 2.5, 1.2, 1.8, 2.2, 1.1, 2.1, 1.9])
    tumor.loc["DOWN"] = normal.loc["DOWN"] - np.array([0.5, 0.4, 0.6, 0.3, 0.7, 0.5, 0.45, 0.55, 0.35, 0.65])
    de = omics.differential(tumor, normal).set_index("gene")
    for g in ("UP", "DOWN"):
        d = (tumor.loc[g] - normal.loc[g]).to_numpy()
        r = de.loc[g]
        res = stats.ttest_rel(tumor.loc[g], normal.loc[g])
        assert r["method"] == "paired_t" and r["n_pairs"] == 10 and r["n_tumor"] == 10 and r["n_normal"] == 10
        assert abs(r["log2fc"] - d.mean()) < 1e-12 and abs(r["stat"] - res.statistic) < 1e-9 and abs(r["pvalue"] - res.pvalue) < 1e-12
        assert abs(r["wilcoxon_p"] - stats.wilcoxon(d).pvalue) < 1e-12
        assert abs(r["mean_tumor"] - tumor.loc[g].mean()) < 1e-12 and abs(r["mean_normal"] - normal.loc[g].mean()) < 1e-12
    assert de.loc["UP", "direction"] == "up" and de.loc["DOWN", "direction"] == "down"
    assert list(omics.differential(tumor, normal)["gene"]) == sorted(de.index, key=lambda g: de.loc[g, "padj"])           # sorted by the adjusted p
    q = multipletests([de.loc["UP", "pvalue"], de.loc["DOWN", "pvalue"]], method="fdr_bh")[1]
    assert abs(de.loc["UP", "padj"] - q[0]) < 1e-12 and abs(de.loc["DOWN", "padj"] - q[1]) < 1e-12


def test_fewer_than_ten_pairs_fall_back_to_welch_on_all_the_values_of_each_group():
    rng = np.random.default_rng(1)
    t_cols = [f"T{i}" for i in range(9)] + ["X1", "X2", "X3"]                            # nine cases appear in both groups, three only in the tumours
    n_cols = [f"T{i}" for i in range(9)] + ["Y1", "Y2"]
    tumor = pd.DataFrame(rng.normal(1.0, 1.0, (1, 12)), index=["G"], columns=t_cols)
    normal = pd.DataFrame(rng.normal(0.0, 1.0, (1, 11)), index=["G"], columns=n_cols)
    r = omics.differential(tumor, normal).iloc[0]
    t, n = tumor.loc["G"], normal.loc["G"]
    assert r["method"] == "welch_t" and r["n_pairs"] == 9 and r["n_tumor"] == 12 and r["n_normal"] == 11
    assert abs(r["log2fc"] - (t.mean() - n.mean())) < 1e-12 and abs(r["stat"] - stats.ttest_ind(t, n, equal_var=False).statistic) < 1e-9
    assert abs(r["pvalue"] - stats.ttest_ind(t, n, equal_var=False).pvalue) < 1e-12 and abs(r["wilcoxon_p"] - stats.mannwhitneyu(t, n).pvalue) < 1e-12


def test_exactly_ten_pairs_are_paired_and_a_group_of_four_cannot_be_tested():
    cols = [f"C{i}" for i in range(10)]
    rng = np.random.default_rng(2)
    tumor, normal = pd.DataFrame(rng.normal(1, 1, (1, 10)), index=["G"], columns=cols), pd.DataFrame(rng.normal(0, 1, (1, 10)), index=["G"], columns=cols)
    assert omics.differential(tumor, normal).iloc[0]["method"] == "paired_t"
    small_t = pd.DataFrame(rng.normal(1, 1, (2, 5)), index=["A", "B"], columns=list("abcde"))
    small_n = pd.DataFrame(rng.normal(0, 1, (2, 5)), index=["A", "B"], columns=list("vwxyz"))
    small_t.loc["B", ["a"]] = np.nan                                                      # B has four tumour values: not testable; A has five in each group
    out = omics.differential(small_t, small_n)
    assert list(out["gene"]) == ["A"] and out.iloc[0]["method"] == "welch_t" and out.iloc[0]["n_pairs"] == 0


def test_genes_with_constant_differences_have_no_p_value_and_are_dropped_and_genes_of_one_frame_are_ignored():
    cols = [f"C{i}" for i in range(12)]
    normal = pd.DataFrame([np.arange(12.0), np.arange(12.0)[::-1], np.arange(12.0)], index=["CONST", "VAR", "ONLYN"], columns=cols)
    tumor = pd.DataFrame([np.arange(12.0) + 1.0, np.arange(12.0)[::-1] + np.linspace(0.5, 1.5, 12), np.arange(12.0)], index=["CONST", "VAR", "ONLYT"], columns=cols)
    out = omics.differential(tumor, normal)
    assert list(out["gene"]) == ["VAR"]                                                    # CONST: every difference is 1; ONLYN and ONLYT are in one frame only


def test_a_gene_without_change_is_labelled_down_and_missing_values_reduce_the_counts():
    cols = [f"C{i}" for i in range(12)]
    rng = np.random.default_rng(3)
    base = rng.normal(0, 1, 12)
    noise = rng.normal(0, 0.3, 12)
    tumor = pd.DataFrame([base + noise], index=["G"], columns=cols)
    normal = pd.DataFrame([base], index=["G"], columns=cols)
    tumor.loc["G", "C0"] = np.nan
    r = omics.differential(tumor, normal).iloc[0]
    assert r["n_tumor"] == 11 and r["n_normal"] == 12 and r["n_pairs"] == 11 and r["method"] == "paired_t"
    d = (tumor.loc["G"] - normal.loc["G"]).dropna().to_numpy()
    assert abs(r["log2fc"] - d.mean()) < 1e-12
    exact = pd.DataFrame([np.arange(12.0) * 3.0], index=["F"], columns=cols)                # integers, so that the mean difference is exactly zero
    flat = exact + np.r_[np.full(6, 1.0), np.full(6, -1.0)]
    f = omics.differential(flat, exact).iloc[0]
    assert f["log2fc"] == 0.0 and f["direction"] == "down"                                  # the direction is "up" only for a positive change


def test_cnv_frequencies_count_the_calls_beyond_the_threshold_over_the_measured_samples_only():
    cnv = pd.DataFrame([[-0.2, -0.21, 0.2, 0.21, np.nan, 0.0], [0.3, 0.3, 0.3, np.nan, np.nan, np.nan]], index=["G", "H"], columns=list("abcdef"))
    f = omics.cnv_frequencies(cnv).set_index("gene")
    assert f.loc["G", "n_tumor"] == 5 and abs(f.loc["G", "loss_freq"] - 1 / 5) < 1e-12 and abs(f.loc["G", "gain_freq"] - 1 / 5) < 1e-12      # -0.2 and 0.2 are not beyond the threshold
    assert abs(f.loc["G", "mean_log2ratio"] - cnv.loc["G"].mean()) < 1e-12
    assert f.loc["H", "n_tumor"] == 3 and f.loc["H", "gain_freq"] == 1.0 and f.loc["H", "loss_freq"] == 0.0


def test_the_rna_protein_correlation_needs_enough_cases_and_enough_distinct_values():
    rng = np.random.default_rng(5)
    cases = [f"C{i}" for i in range(25)]
    rna = pd.DataFrame(rng.normal(size=(4, 25)), index=["A", "B", "C", "D"], columns=cases)
    prot = pd.DataFrame(rng.normal(size=(4, 25)), index=["A", "B", "C", "D"], columns=cases)
    prot.loc["A"] = rna.loc["A"] * 2 + rng.normal(0, 0.1, 25)
    rna.loc["C"] = np.r_[np.zeros(12), np.ones(13)]                                          # two distinct values: no correlation is computed
    prot.loc["D", cases[:6]] = np.nan                                                        # 19 cases with both values: below the default of 20
    out = omics.rna_protein_correlation(rna, prot).set_index("gene")
    assert sorted(out.index) == ["A", "B"] and (out["n"] == 25).all()
    for g in ("A", "B"):
        rho, p = stats.spearmanr(rna.loc[g], prot.loc[g])
        assert abs(out.loc[g, "spearman_rho"] - rho) < 1e-12 and abs(out.loc[g, "pvalue"] - p) < 1e-12
    assert np.allclose(out["padj"], multipletests(out["pvalue"], method="fdr_bh")[1])
    assert sorted(omics.rna_protein_correlation(rna, prot, min_n=19).set_index("gene").index) == ["A", "B", "D"]    # 19 cases are enough when the limit is 19


def test_the_chromosome_arm_is_read_from_the_cytoband():
    assert omics.chromosome_arm("3p25.3") == "3p" and omics.chromosome_arm("16q22.1") == "16q" and omics.chromosome_arm("Xq28") == "Xq" and omics.chromosome_arm("Yp11.2") == "Yp"
    assert omics.chromosome_arm("MT") is None and omics.chromosome_arm(float("nan")) is None and omics.chromosome_arm(None) is None and omics.chromosome_arm("") is None
