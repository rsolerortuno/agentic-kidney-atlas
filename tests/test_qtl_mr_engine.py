"""B16 review: the statistics of the shared Mendelian-randomisation engine (ccrcc.qtl_mr, byte-identical in the colitis repository), on synthetic data with hand-computed answers.

A mutation probe (evals/history.md, 2026-12-25) caught only 42 of 90 changes in the engine with the earlier tests; these are the tests that it asked for. The regression of the
engine against the v3 estimates stays in scripts/qtl_mr_regression.py."""
import json

import numpy as np
import pandas as pd
import pytest
from scipy import stats

from ccrcc import qtl_mr as M

MHC = ["6", 28_510_120, 33_480_577]
ST = pd.DataFrame({"studyId": ["S1", "S2"], "gene": ["G1", "G2"]})


def _ext(**kw):
    base = {"studyId": "S1", "studyLocusId": "L", "variantId": "1_100_A_G", "chromosome": "1", "position": 100, "beta": 0.2, "zScore": 4.0, "pValueMantissa": 1.0,
            "pValueExponent": -9, "isTransQtl": False, "locus": "[]"}
    return {**base, **kw}


def _instruments(rows, p=1e-8, z_from_p=False):
    return M.instruments(pd.DataFrame(rows), ST, p, MHC, z_from_p)


# ------------------------------------------------------------------------------------------------------------------------------------ instruments
def test_the_instrument_p_value_is_mantissa_times_ten_to_the_exponent_and_must_be_strictly_below_the_limit():
    out = _instruments([_ext(studyLocusId="a", pValueMantissa=5.0, pValueExponent=-9), _ext(studyLocusId="b", pValueMantissa=1.0, pValueExponent=-8),
                        _ext(studyLocusId="c", pValueMantissa=2.0, pValueExponent=-8)])
    assert list(out["studyLocusId"]) == ["a"] and abs(out["p"].iloc[0] - 5e-9) < 1e-20                 # 1e-8 is not below 1e-8


@pytest.mark.filterwarnings("ignore:Bitwise inversion")
def test_trans_variants_and_unknown_studies_are_dropped_and_a_missing_flag_counts_as_cis():
    out = _instruments([_ext(studyLocusId="cis"), _ext(studyLocusId="trans", isTransQtl=True), _ext(studyLocusId="nan", isTransQtl=None),
                        _ext(studyLocusId="other", studyId="S2"), _ext(studyLocusId="unknown", studyId="S9")])
    assert sorted(out["studyLocusId"]) == ["cis", "nan", "other"]
    assert dict(zip(out["studyLocusId"], out["gene"], strict=True)) == {"cis": "G1", "nan": "G1", "other": "G2"}


def test_the_standard_error_of_the_exposure_is_beta_over_z_and_a_zero_z_is_dropped():
    out = _instruments([_ext(studyLocusId="pos", beta=0.2, zScore=4.0), _ext(studyLocusId="neg", beta=-0.3, zScore=-6.0), _ext(studyLocusId="zero", beta=0.2, zScore=0.0),
                        _ext(studyLocusId="nanz", beta=0.2, zScore=np.nan)])
    se = dict(zip(out["studyLocusId"], out["se"], strict=True))
    assert set(se) == {"pos", "neg"} and abs(se["pos"] - 0.05) < 1e-12 and abs(se["neg"] - 0.05) < 1e-12      # a missing z-score is dropped unless it is filled from p


def test_a_missing_z_score_is_filled_from_the_p_value_only_on_request_and_a_given_one_is_kept():
    rows = [_ext(studyLocusId="filled", beta=0.2, zScore=np.nan, pValueMantissa=1.0, pValueExponent=-10), _ext(studyLocusId="given", beta=0.2, zScore=4.0, pValueMantissa=1.0, pValueExponent=-10)]
    out = _instruments(rows, z_from_p=True).set_index("studyLocusId")
    z = stats.norm.isf(1e-10 / 2)
    assert abs(out.loc["filled", "se"] - 0.2 / z) < 1e-9 and abs(out.loc["filled", "zScore"] - z) < 1e-9          # |z| from the two-sided p
    assert out.loc["given", "zScore"] == 4.0 and abs(out.loc["given", "se"] - 0.05) < 1e-12                         # not overwritten
    assert list(_instruments(rows, z_from_p=False)["studyLocusId"]) == ["given"]


def test_the_mhc_window_is_closed_and_only_on_its_chromosome():
    out = _instruments([_ext(studyLocusId="below", chromosome="6", position=28_510_119), _ext(studyLocusId="start", chromosome="6", position=28_510_120),
                        _ext(studyLocusId="end", chromosome="6", position=33_480_577), _ext(studyLocusId="above", chromosome="6", position=33_480_578),
                        _ext(studyLocusId="elsewhere", chromosome="1", position=30_000_000)])
    assert sorted(out["studyLocusId"]) == ["above", "below", "elsewhere"]


# ------------------------------------------------------------------------------------------------------------------------------------ harmonisation
def _gw(rows):
    return pd.DataFrame(rows, columns=["chrom", "pos", "effect", "other", "beta", "se", "p", "rsid"])


def _cs(**kw):
    base = {"gene": "G1", "studyId": "S1", "studyLocusId": "L1", "variantId": "1_100_A_G", "beta": 0.2, "se": 0.05, "p": 1e-9, "locus": "[]"}
    return {**base, **kw}


def test_the_outcome_effect_is_taken_for_the_alt_allele_and_flipped_when_the_alleles_are_swapped():
    cs = pd.DataFrame([_cs(studyLocusId="direct", variantId="1_100_A_G"), _cs(studyLocusId="swapped", variantId="1_200_A_G", studyId="S2", gene="G2")])
    g = _gw([["1", "100", "G", "A", 0.07, 0.02, 0.01, "rs1"], ["1", "200", "A", "G", 0.05, 0.03, 0.2, "rs2"]])
    h = M.harmonise(cs, g).set_index("studyLocusId")
    assert h.loc["direct", "beta_outcome"] == 0.07 and h.loc["swapped", "beta_outcome"] == -0.05          # effect = alt keeps the sign; effect = ref flips it
    assert (h.loc["direct", "se_outcome"], h.loc["direct", "p_outcome"], h.loc["direct", "rsid"]) == (0.02, 0.01, "rs1")
    assert (h.loc["direct", "beta_exposure"], h.loc["direct", "se_exposure"], h.loc["direct", "p_exposure"]) == (0.2, 0.05, 1e-9)
    assert h.loc["direct", "gwas_variant"] == h.loc["direct", "lead_variant"] == "1_100_A_G" and pd.isna(h.loc["direct", "substitute_pp"])


def test_palindromic_and_non_single_base_variants_are_dropped_and_other_outcome_alleles_do_not_match():
    cs = pd.DataFrame([_cs(studyLocusId="pal", variantId="1_100_A_T"), _cs(studyLocusId="pal2", variantId="1_101_C_G"), _cs(studyLocusId="indel", variantId="1_102_AT_A"),
                       _cs(studyLocusId="indel2", variantId="1_103_A_AT"), _cs(studyLocusId="strand", variantId="1_104_A_G"), _cs(studyLocusId="ok", variantId="1_105_C_T")])
    g = _gw([["1", str(p), a, b, 0.1, 0.02, 0.01, "rs"] for p, a, b in ((100, "T", "A"), (101, "G", "C"), (102, "A", "AT"), (103, "A", "AT"), (104, "T", "C"), (105, "T", "C"))])
    h = M.harmonise(cs, g)
    assert list(h["studyLocusId"]) == ["ok"]                       # the strand-flipped pair T/C is not matched to A/G; palindromes and indels are not considered


def test_a_tag_variant_of_the_credible_set_replaces_a_missing_lead_in_order_of_posterior_probability():
    locus = json.dumps([["1_110_C_T", 0.2, 0.15], ["1_120_G_A", 0.6, 0.30], ["1_130_A_T", 0.9, 0.5], ["1_140_G_A", 0.5, 0.0], ["1_100_A_G", 0.99, 0.2]])
    cs = pd.DataFrame([_cs(variantId="1_100_A_G", locus=locus)])
    g = _gw([["1", "110", "T", "C", 0.04, 0.02, 0.3, "rsC"], ["1", "120", "A", "G", 0.06, 0.02, 0.2, "rsG"], ["1", "130", "T", "A", 0.08, 0.02, 0.1, "rsP"], ["1", "140", "A", "G", 0.09, 0.02, 0.1, "rsZ"]])
    h = M.harmonise(cs, g).iloc[0]
    assert h["gwas_variant"] == "1_120_G_A" and h["beta_exposure"] == 0.30 and h["substitute_pp"] == 0.6 and h["beta_outcome"] == 0.06          # the 0.9 palindrome and the 0.5 zero-effect tag are skipped; the lead itself is not a tag
    assert h["lead_variant"] == "1_100_A_G" and h["se_exposure"] == 0.05
    no_hit = M.harmonise(pd.DataFrame([_cs(variantId="1_100_A_G", locus=json.dumps([["1_110_C_T", 0.2, 0.15]]))]), _gw([["1", "999", "A", "G", 0.1, 0.02, 0.1, "rs"]]))
    assert len(no_hit) == 0


def test_one_instrument_per_credible_set_and_per_variant_in_a_study():
    cs = pd.DataFrame([_cs(studyLocusId="L1", variantId="1_100_A_G"), _cs(studyLocusId="L1", variantId="1_100_A_G", beta=0.9), _cs(studyLocusId="L2", variantId="1_100_A_G"),
                       _cs(studyLocusId="L3", variantId="1_105_C_T")])
    g = _gw([["1", "100", "G", "A", 0.07, 0.02, 0.01, "rs1"], ["1", "105", "T", "C", 0.05, 0.02, 0.01, "rs2"]])
    h = M.harmonise(cs, g)
    assert list(h["studyLocusId"]) == ["L1", "L3"] and h.set_index("studyLocusId").loc["L1", "beta_exposure"] == 0.2     # first row of a credible set; the same variant is not counted twice


# ------------------------------------------------------------------------------------------------------------------------------------ estimates
def _h(bx, by, sy, p_exp=None, lead=None, pp=None, gene="G1", study="S1"):
    n = len(bx)
    return pd.DataFrame({"gene": gene, "studyId": study, "beta_exposure": bx, "beta_outcome": by, "se_outcome": sy, "p_exposure": p_exp or [1e-9] * n,
                         "lead_variant": lead or [f"v{i}" for i in range(n)], "substitute_pp": pp or [None] * n})


def test_ivw_is_worked_out_by_hand_and_a_single_instrument_is_a_wald_ratio():
    r = M.per_study(_h([0.1, 0.2, 0.3], [0.01, 0.03, 0.02], [0.01, 0.01, 0.01], p_exp=[1e-5, 1e-9, 1e-7], lead=["a", "b", "c"])).iloc[0]
    w = np.array([100.0, 400.0, 900.0])                                                   # se of the ratios 0.1, 0.05, 0.0333
    ratio = np.array([0.1, 0.15, 0.02 / 0.3])
    b = (w * ratio).sum() / w.sum()
    assert r["n_instruments"] == 3 and r["method"] == "IVW" and abs(r["beta"] - b) < 1e-12 and abs(r["se"] - np.sqrt(1 / 1400)) < 1e-12
    assert abs(r["p"] - 2 * stats.norm.sf(abs(b / np.sqrt(1 / 1400)))) < 1e-12 and abs(r["or_per_sd"] - np.exp(b)) < 1e-12
    q = (w * (ratio - b) ** 2).sum()
    assert abs(r["heterogeneity_p"] - np.exp(-q / 2)) < 1e-12                              # chi-square with 2 degrees of freedom
    assert r["min_p_exposure"] == 1e-9 and r["lead_instrument"] == "b" and not r["uses_tag_variant"]
    one = M.per_study(_h([0.2], [0.05], [0.02], pp=[0.4])).iloc[0]
    assert one["method"] == "Wald ratio" and one["heterogeneity_p"] is None and one["beta"] == 0.25 and abs(one["se"] - 0.1) < 1e-12 and bool(one["uses_tag_variant"])


def test_a_negative_exposure_effect_flips_the_ratio_but_not_its_standard_error():
    r = M.per_study(_h([-0.2], [0.05], [0.02])).iloc[0]
    assert abs(r["beta"] + 0.25) < 1e-12 and abs(r["se"] - 0.1) < 1e-12 and r["p"] == pytest.approx(2 * stats.norm.sf(2.5))


def test_the_estimates_of_different_genes_and_studies_are_kept_apart():
    h = pd.concat([_h([0.1], [0.02], [0.01], gene="A", study="S1"), _h([0.1], [0.04], [0.01], gene="A", study="S2"), _h([0.1], [0.06], [0.01], gene="B", study="S1")])
    r = M.per_study(h).set_index(["gene", "studyId"])
    assert len(r) == 3 and abs(r.loc[("A", "S2"), "beta"] - 0.4) < 1e-12


def _est(rows):
    return pd.DataFrame([{"gene": g, "studyId": s, "n_instruments": n, "min_p_exposure": mp, "p": p} for g, s, n, mp, p in rows])


def test_a_protein_or_tissue_layer_keeps_the_study_with_most_instruments_then_the_strongest_exposure():
    est = _est([("A", "S1", 1, 1e-12, 0.001), ("A", "S2", 3, 1e-9, 0.2), ("A", "S3", 3, 1e-10, 0.3), ("B", "S1", 1, 1e-9, 0.01), ("C", "S1", 2, 1e-9, 0.5)])
    for kind in ("protein", "tissue"):
        best = M.summarise(est, kind).set_index("gene")
        assert best.loc["A", "studyId"] == "S3" and best.loc["A", "studies"] == 3 and best.loc["B", "studies"] == 1     # most instruments, ties by the smaller exposure p
        assert list(M.summarise(est, kind)["gene"]) == ["B", "A", "C"]                                                # sorted by p
        assert np.allclose(best.loc[["B", "A", "C"], "q"], [0.03, 0.45, 0.5])                                          # Benjamini-Hochberg over the three genes: 0.01 * 3, 0.3 * 3 / 2, 0.5


def test_a_cell_layer_is_bonferroni_corrected_for_the_number_of_cell_types_of_the_gene():
    est = _est([("A", "S1", 1, 1e-9, 0.02), ("A", "S2", 1, 1e-9, 0.2), ("A", "S3", 1, 1e-9, 0.5), ("B", "S1", 1, 1e-9, 0.04)])
    best = M.summarise(est, "cell").set_index("gene")
    assert best.loc["A", "n_celltypes"] == 3 and abs(best.loc["A", "p"] - 0.06) < 1e-12 and best.loc["A", "p_raw"] == 0.02 and best.loc["A", "studyId"] == "S1"
    assert best.loc["B", "n_celltypes"] == 1 and best.loc["B", "p"] == 0.04
    assert list(M.summarise(est, "cell")["gene"]) == ["B", "A"] and np.allclose(M.summarise(est, "cell").set_index("gene").loc[["B", "A"], "q"], [0.06, 0.06])
    capped = M.summarise(_est([("A", "S1", 1, 1e-9, 0.6), ("A", "S2", 1, 1e-9, 0.7)]), "cell")
    assert capped["p"].iloc[0] == 1.0                                                                    # 0.6 * 2 is capped at 1
    with pytest.raises(ValueError):
        M.summarise(est, "other")


# ------------------------------------------------------------------------------------------------------------------------------------ controls and inflation
def _layer(rows):
    return pd.DataFrame([{"gene": g, "beta": b, "se": 0.1, "p": p, "q": 0.5, "n_instruments": 2, "method": "IVW", "or_per_sd": float(np.exp(b))} for g, b, p in rows])


def test_a_positive_control_is_recovered_with_the_published_sign_and_p_strictly_below_alpha():
    t = _layer([("UP", 0.3, 0.01), ("WRONG", -0.3, 0.01), ("EDGE", 0.3, 0.05), ("DOWN", -0.2, 0.001)])
    r = M.evaluate_positive(t, [{"gene": "UP", "direction": 1}, {"gene": "WRONG", "direction": 1}, {"gene": "EDGE", "direction": 1}, {"gene": "DOWN", "direction": -1}, {"gene": "GONE", "direction": 1}])
    items = {i["gene"]: i for i in r["items"]}
    assert r["recovered"] == 2 and items["UP"]["recovered"] and items["DOWN"]["recovered"]
    assert items["WRONG"]["same_direction"] is False and items["WRONG"]["recovered"] is False
    assert items["EDGE"]["same_direction"] is True and items["EDGE"]["recovered"] is False                  # p = alpha is not below alpha
    assert items["GONE"] == {"gene": "GONE", "published_direction": 1, "estimate": False, "recovered": False}
    assert items["UP"]["beta"] == 0.3 and items["UP"]["se"] == 0.1 and items["UP"]["n_instruments"] == 2 and items["UP"]["method"] == "IVW" and items["UP"]["p"] == 0.01 and items["UP"]["or_per_sd"] == round(float(np.exp(0.3)), 3)
    assert M.evaluate_positive(t, [{"gene": "EDGE", "direction": 1}], alpha=0.06)["recovered"] == 1


def test_the_negative_controls_are_judged_by_an_exact_one_sided_binomial_against_alpha():
    genes = [f"N{i}" for i in range(20)]
    t = _layer([(g, 0.1, 0.01 if i < 5 else 0.5) for i, g in enumerate(genes)])
    r = M.evaluate_negative(t, genes + ["ABSENT"])
    assert (r["genes_in_panel"], r["with_an_estimate"], r["p_below_alpha"], r["expected_by_chance"]) == (21, 20, 5, 1.0)
    assert r["binomial_p_one_sided"] == round(float(stats.binomtest(5, 20, 0.05, alternative="greater").pvalue), 4) and r["no_systematic_signal"] is False
    few = M.evaluate_negative(_layer([(g, 0.1, 0.01 if i < 2 else 0.5) for i, g in enumerate(genes)]), genes)
    assert few["p_below_alpha"] == 2 and few["no_systematic_signal"] is True
    edge = M.evaluate_negative(_layer([("A", 0.1, 0.05), ("B", 0.1, 0.2)]), ["A", "B"])
    assert edge["p_below_alpha"] == 0                                                                    # p = alpha is not below alpha
    none = M.evaluate_negative(t, ["ABSENT"])
    assert none["with_an_estimate"] == 0 and none["p_below_alpha"] == 0 and none["binomial_p_one_sided"] is None and none["no_systematic_signal"] is None


def test_the_inflation_factor_is_the_median_chi_square_over_its_expectation():
    z = np.array([0.5, np.sqrt(0.4549364), 3.0])                                                         # the median of a chi-square with one degree of freedom is 0.4549364
    lam = M.inflation(pd.DataFrame({"beta": z * 0.1, "se": 0.1}))
    assert abs(lam - 1.0) < 1e-9
    assert abs(M.inflation(pd.DataFrame({"beta": [0.2, -0.4, 0.6], "se": [0.1, 0.1, 0.1]})) - np.median([4.0, 16.0, 36.0]) / 0.4549364) < 1e-9
    assert M.inflation(pd.DataFrame({"beta": [], "se": []})) is None


# ------------------------------------------------------------------------------------------------------------------------------------ the remaining edges
def _part(rows):
    import io as _io

    import pyarrow as pa
    import pyarrow.parquet as pq
    locus = [[{"variantId": "1_5_A_C", "posteriorProbability": 0.123456, "beta": 0.2, "is95CredibleSet": True},
              {"variantId": "1_6_A_G", "posteriorProbability": None, "beta": 0.1, "is95CredibleSet": True},
              {"variantId": "1_7_A_G", "posteriorProbability": 0.2, "beta": 0.1, "is95CredibleSet": False},
              {"variantId": "1_8_A_G", "posteriorProbability": 0.3, "beta": None, "is95CredibleSet": True}]] * len(rows)
    t = pa.table({"studyLocusId": [f"x{i}" for i in range(len(rows))], "studyId": ["keep"] * len(rows), "variantId": ["1_5_A_C"] * len(rows), "chromosome": ["1"] * len(rows), "position": [5] * len(rows),
                  "beta": [0.2] * len(rows), "zScore": [6.0] * len(rows), "pValueMantissa": [m for m, _ in rows], "pValueExponent": [e for _, e in rows], "isTransQtl": [False] * len(rows), "locus": locus})
    buf = _io.BytesIO()
    pq.write_table(t, buf)
    return buf.getvalue()


def test_the_part_filter_keeps_p_values_strictly_below_the_limit_and_reduces_the_locus_to_the_credible_set():
    kept = M.filter_part_bytes(_part([(9.9, -9), (1.0, -8), (2.0, -8)]), {"keep"}, 1e-8)
    assert list(kept["studyLocusId"]) == ["x0"]                                                           # 1e-8 is not below 1e-8
    assert json.loads(kept["locus"].iloc[0]) == [["1_5_A_C", 0.1235, 0.2], ["1_6_A_G", 0.0, 0.1]]       # credible-set members with an effect only; a missing probability is 0; four decimals


def test_a_tag_is_chosen_by_posterior_probability_and_not_by_effect_size():
    locus = json.dumps([["1_110_C_T", 0.6, 0.10], ["1_120_G_A", 0.3, 0.50]])
    cs = pd.DataFrame([_cs(variantId="1_100_A_G", locus=locus)])
    g = _gw([["1", "110", "T", "C", 0.04, 0.02, 0.3, "rsC"], ["1", "120", "A", "G", 0.06, 0.02, 0.2, "rsG"]])
    h = M.harmonise(cs, g).iloc[0]
    assert h["gwas_variant"] == "1_110_C_T" and h["beta_exposure"] == 0.10 and h["substitute_pp"] == 0.6


def test_two_instruments_are_enough_to_test_heterogeneity():
    r = M.per_study(_h([0.1, 0.2], [0.01, 0.05], [0.01, 0.01])).iloc[0]
    w = np.array([100.0, 400.0]); ratio = np.array([0.1, 0.25]); b = (w * ratio).sum() / w.sum()
    assert r["method"] == "IVW" and abs(r["heterogeneity_p"] - stats.chi2.sf((w * (ratio - b) ** 2).sum(), 1)) < 1e-12 and 0 < r["heterogeneity_p"] < 1


def test_the_control_report_rounds_the_estimate_to_four_digits_and_the_expectation_to_two():
    t = pd.DataFrame([{"gene": "UP", "beta": 0.123456, "se": 0.0987654, "p": 0.0123456, "q": 0.045678, "n_instruments": 2, "method": "IVW", "or_per_sd": float(np.exp(0.123456))}])
    item = M.evaluate_positive(t, [{"gene": "UP", "direction": 1}])["items"][0]
    assert (item["beta"], item["se"], item["or_per_sd"], item["p"], item["q"]) == (0.1235, 0.0988, 1.131, 0.0123, 0.0457)
    panel = _layer([(f"N{i}", 0.1, 0.5) for i in range(10)])
    assert M.evaluate_negative(panel, [f"N{i}" for i in range(10)], alpha=0.0123)["expected_by_chance"] == 0.12
