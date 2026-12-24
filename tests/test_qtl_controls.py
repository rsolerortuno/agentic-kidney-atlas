"""B13-M64/M65: structural controls of the QTL layers (synthetic tables)."""
import pandas as pd

from ccrcc import qtl_controls as qc


def _t(genes, q, beta=0.1, p=None, n=1):
    q = list(q)
    return pd.DataFrame({"gene": genes, "q": q, "beta": beta if not isinstance(beta, list) else beta, "p": p if p is not None else q,
                         "n_instruments": n, "or_per_sd": 1.1})


def test_overlap_is_judged_only_with_enough_significant_genes():
    genes = [f"G{i}" for i in range(100)]
    a = _t(genes, [0.01 if i < 10 else 0.5 for i in range(100)])
    b = _t(genes, [0.01 if i < 12 else 0.5 for i in range(100)])             # the same ten genes plus two: strong overlap
    r = qc.overlap_control(a, b)
    assert r["testable"] and r["met"] is True and r["significant_in_both"] == 10 and r["odds_ratio"] > 10
    c = _t(genes, [0.01 if i >= 90 else 0.5 for i in range(100)])             # ten significant genes with no overlap at all
    assert qc.overlap_control(a, c)["met"] is False
    few = _t(genes, [0.01 if i < 3 else 0.5 for i in range(100)])
    r2 = qc.overlap_control(a, few)
    assert r2["testable"] is False and r2["met"] is None and "fewer than 5" in r2["reason"]    # not testable is never a pass


def test_sign_agreement_needs_enough_genes_and_beats_chance():
    genes = [f"G{i}" for i in range(30)]
    a = _t(genes, [0.5] * 30, beta=[0.2] * 30, p=[0.01] * 30)
    agree = _t(genes, [0.5] * 30, beta=[0.3] * 30, p=[0.2] * 30)
    r = qc.sign_agreement_control(a, agree)
    assert r["testable"] and r["same_sign"] == 30 and r["met"] is True
    disagree = _t(genes, [0.5] * 30, beta=[-0.3] * 30, p=[0.2] * 30)
    assert qc.sign_agreement_control(a, disagree)["met"] is False
    small = qc.sign_agreement_control(a.iloc[:4], agree.iloc[:4])
    assert small["testable"] is False and small["met"] is None


def test_splicing_only_example_ignores_genes_seen_elsewhere_and_picks_the_strongest():
    splice = {"sqtl": pd.DataFrame({"gene": ["A", "B", "C"], "q": [0.001, 0.01, 0.02], "n_instruments": [2, 3, 1], "or_per_sd": [1.2, 1.3, 1.4], "p": [1e-4, 1e-3, 1e-3]}),
              "tuqtl": pd.DataFrame({"gene": ["B"], "q": [0.01], "n_instruments": [5], "or_per_sd": [1.3], "p": [1e-3]})}
    others = [pd.DataFrame({"gene": ["A"], "q": [0.001]}), pd.DataFrame({"gene": ["C"], "q": [0.4]})]       # A is seen in an expression layer; C is not significant there
    r = qc.splicing_only_example(splice, others)
    assert r["found"] and r["gene"] == "B" and r["layer"] == "tuqtl" and r["n_instruments"] == 5          # tie on q: the one with more instruments
    assert qc.splicing_only_example(splice, [pd.DataFrame({"gene": ["A", "B", "C"], "q": [0.001] * 3})])["found"] is False
