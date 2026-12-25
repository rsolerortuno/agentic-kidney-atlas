"""B17 (post hoc): the comparison of the plasma layer with the 33 published proteins is tested on worked answers (the statistics) and on the stored table and result (the numbers of the history).

The module is ccrcc.published_plasma; no estimate is made again by it and no result of an earlier block changes."""
import hashlib
import json

import numpy as np
import pandas as pd
import pytest
from scipy import stats

from ccrcc import published_plasma as P


def test_the_cells_of_the_table_are_read_as_printed():
    assert P.parse_number("\u2212.05") == -0.05 and P.parse_number(".07") == 0.07 and P.parse_number("0.01") == 0.01
    assert P.parse_number("7.3×10-06") == pytest.approx(7.3e-06) and P.parse_number("1.0×10-13") == pytest.approx(1.0e-13)
    assert P.parse_number("0.0E + 00") == 0.0 and P.parse_number("NAN") is None and P.parse_number("  .00 ") == 0.0
    assert P.parse_number("2.0×10-18") == pytest.approx(2.0e-18) and P.parse_number("\u2212.46") == -0.46
    assert P.parse_number("1.5E + 02") == 150.0 and P.parse_number("2.0E - 03") == pytest.approx(0.002) and P.parse_number("\u22121.5E + 01") == -15.0     # the form of the one P that the paper prints as 0.0E + 00
    with pytest.raises(ValueError):
        P.parse_number("787. 8")


def _published():
    cells = [("A", -0.1, 0.001), ("B", 0.2, 0.03), ("C", -0.3, None), ("D", 0.05, 0.5), ("E", -0.2, 0.01), ("F", 0.1, 0.04), ("G", -0.1, 0.2), ("H", 0.3, 0.8), ("I", -0.4, 0.9)]
    return [{"gene": g, "region": "1p1", "beta": b, "p": 1e-4, "cis_beta": b, "cis_p": c} for g, b, c in cells]


def _ours():
    rows = [("A", -0.5, 0.001, 0.01, 4), ("B", -0.1, 0.3, 0.6, 3), ("C", -0.2, 0.04, 0.2, 2), ("D", 0.3, 0.02, 0.04, 5), ("E", np.nan, np.nan, np.nan, 2), ("G", 0.1, 0.5, 0.9, 6), ("H", 0.2, 0.2, 0.5, 2), ("I", 0.3, 0.01, 0.03, 4), ("Z", 0.4, 0.001, 0.002, 7)]
    return pd.DataFrame([{"gene": g, "beta": b, "se": 0.1, "p": p, "q": q, "n_instruments": n} for g, b, p, q, n in rows])


def test_the_counts_of_a_worked_example():
    c = P.compare(_ours(), _published())
    assert c["published"] == 9 and c["with_estimate"] == 7 and c["without_estimate"] == ["E", "F"]       # E has no beta and F is not in the layer; Z is not published
    assert c["same_sign"]["k"] == 4 and c["same_sign"]["n"] == 7                                         # A, C, D and H
    assert c["same_sign"]["one_sided_binomial_p"] == pytest.approx(64 / 128)                             # P(X >= 4 of 7) = (35 + 21 + 7 + 1) / 128
    assert c["nominal_p"]["n"] == 4 and c["nominal_p"]["same_sign"] == ["A", "C", "D"] and c["nominal_p"]["opposite_sign"] == ["I"]      # H has the sign but p = 0.2; I has p = 0.01 and the other sign
    assert c["significant_q"] == {"genes": ["A", "D", "I"], "same_sign": ["A", "D"]}
    assert [o["gene"] for o in c["opposite_sign"]] == ["B", "G", "I"] and c["opposite_sign"][0]["beta"] == -0.1 and c["opposite_sign"][0]["published_beta"] == 0.2
    s = c["published_cis_p_below_alpha"]                                                                   # A, B, E and F have a published cis P below 0.05
    assert s["published"] == 4 and s["with_estimate"] == 2 and s["without_estimate"] == ["E", "F"] and s["opposite_sign"] == ["B"]
    assert s["same_sign"]["k"] == 1 and s["same_sign"]["n"] == 2 and s["same_sign"]["one_sided_binomial_p"] == pytest.approx(3 / 4)
    assert [r["in_cis_subset"] for r in c["rows"]] == [True, True, False, False, True, True, False, False, False]       # a missing cis P (C) is not in the subset; 0.5 and 0.2 are not below 0.05


def test_a_zero_estimate_has_neither_the_published_sign_nor_the_opposite_one_and_a_gene_twice_is_refused():
    ours = _ours()
    ours.loc[ours.gene == "A", "beta"] = 0.0
    a = next(r for r in P.compare(ours, _published())["rows"] if r["gene"] == "A")
    assert a["has_estimate"] and not a["same_sign"] and not a["opposite_sign"]
    with pytest.raises(ValueError):
        P.compare(pd.concat([ours, ours.iloc[[0]]]), _published())


def test_the_exact_binomial_p_is_the_tail_of_a_fair_coin():
    assert P._binomial(11, 15)["one_sided_binomial_p"] == pytest.approx(1941 / 32768)                      # (1365 + 455 + 105 + 15 + 1) / 2**15
    assert P._binomial(18, 29)["one_sided_binomial_p"] == pytest.approx(stats.binom.sf(17, 29, 0.5))
    assert P._binomial(0, 0) == {"k": 0, "n": 0, "one_sided_binomial_p": None}


def test_the_alpha_is_a_strict_threshold():
    pub = [{"gene": g, "region": "", "beta": 1.0, "p": 0.0, "cis_beta": 1.0, "cis_p": c} for g, c in (("A", 0.05), ("B", 0.0499), ("C", 0.5))]
    ours = pd.DataFrame([{"gene": "A", "beta": 1.0, "se": 1.0, "p": 0.05, "q": 0.05, "n_instruments": 2}, {"gene": "B", "beta": 1.0, "se": 1.0, "p": 0.0499, "q": 0.0499, "n_instruments": 2},
                         {"gene": "C", "beta": -1.0, "se": 1.0, "p": 0.05, "q": 0.05, "n_instruments": 2}])
    c = P.compare(ours, pub)
    assert c["nominal_p"] == {"n": 1, "same_sign": ["B"], "opposite_sign": []}                       # p = 0.05 is not below 0.05, whatever the sign
    assert c["significant_q"] == {"genes": ["B"], "same_sign": ["B"]}
    assert c["published_cis_p_below_alpha"]["published"] == 1


# ---- the stored table of the publication
def test_the_stored_table_has_its_hash_and_the_inverse_associations_that_the_paper_reports():
    rec = json.loads(P.PUBLISHED.read_text(encoding="utf-8"))
    canon = json.dumps(rec["rows"], ensure_ascii=False, separators=(",", ":"))
    assert hashlib.sha256(canon.encode("utf-8")).hexdigest() == rec["rows_sha256"] and len(rec["rows"]) == 33
    rows = P.load_published()
    assert len(rows) == 33 and sum(r["beta"] < 0 for r in rows) == 23                                     # "23 had plasma levels inversely associated" (the paper)
    assert sorted(r["gene"] for r in rows if r["cis_p"] is None) == ["CLEC4C", "CTSE", "EDA2R"] and sum(r["cis_p"] is not None and r["cis_p"] < 0.05 for r in rows) == 17
    assert {r["gene"] for r in rows} >= {"TYMP", "UMOD", "USP28", "CRELD1", "CDA"} and all(r["p"] is not None for r in rows)


def test_a_table_that_does_not_match_its_hash_is_refused(tmp_path):
    rec = json.loads(P.PUBLISHED.read_text(encoding="utf-8"))
    rec["rows"][0]["beta"] = "\u2212.40"
    bad = tmp_path / "t.json"
    bad.write_text(json.dumps(rec), encoding="utf-8")
    with pytest.raises(ValueError):
        P.load_published(bad)


# ---- the stored result: its numbers are those of the entry of the history
def test_the_stored_result_is_consistent_with_its_rows_and_has_the_registered_numbers():
    s = json.loads(P.SUMMARY.read_text(encoding="utf-8"))
    assert s["published"]["rows_sha256"] == json.loads(P.PUBLISHED.read_text(encoding="utf-8"))["rows_sha256"]
    for key in ("first", "second"):
        c = s[key]
        est = [r for r in c["rows"] if r["has_estimate"]]
        assert c["with_estimate"] == len(est) and c["same_sign"]["k"] == sum(r["same_sign"] for r in est) and c["same_sign"]["n"] == len(est)
        assert c["published"] == 33 and len(c["rows"]) == 33 and len(c["without_estimate"]) == 33 - len(est)
        assert c["significant_q"]["genes"] == [r["gene"] for r in est if r["q"] < 0.05]
        assert all(r["opposite_sign"] != r["same_sign"] for r in est if r["beta"] != 0)
    f, g = s["first"], s["second"]
    assert (f["with_estimate"], f["same_sign"]["k"], f["nominal_p"]["n"]) == (29, 18, 10) and f["without_estimate"] == ["EDA2R", "PDCD6", "SCGN", "USP28"]
    assert f["significant_q"] == {"genes": ["CDA", "CRELD1", "TYMP"], "same_sign": ["CDA", "CRELD1", "TYMP"]}
    assert f["published_cis_p_below_alpha"]["same_sign"]["k"] == 11 and f["published_cis_p_below_alpha"]["same_sign"]["n"] == 15
    assert sorted(f["published_cis_p_below_alpha"]["opposite_sign"]) == ["OBP2B", "PILRA", "PILRB", "TNFRSF6B"]
    assert (g["with_estimate"], g["same_sign"]["k"], g["nominal_p"]["n"]) == (29, 18, 9) and g["significant_q"]["genes"] == ["CDA", "CRELD1", "TYMP"]
    assert s["genes_significant_in_the_first_outcome_and_in_the_published_list"] == ["CDA", "CRELD1", "TYMP"]
