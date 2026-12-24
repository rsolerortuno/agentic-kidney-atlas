"""B13-M64/M65: structural controls for the QTL Mendelian-randomisation layers. Byte-identical in the colitis and ccRCC repositories.

There is no gene-level ground truth for splicing or single-cell MR, so a layer is checked for internal consistency instead, with rules that were fixed before
any estimate existed (evals/history.md) and that say when a control is NOT TESTABLE: a layer without the power to be judged is reported as such and never
counted as a pass.
  overlap_control         genes significant in one layer are over-represented among those significant in another (one-sided Fisher)
  sign_agreement_control  two layers of the same genes agree in sign more often than chance (one-sided exact binomial)
  splicing_only_example   the gene with the strongest splicing signal that no expression or protein layer detects
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import stats


def overlap_control(a: pd.DataFrame, b: pd.DataFrame, alpha: float = 0.05, min_significant: int = 5) -> dict:
    both = set(a["gene"]) & set(b["gene"])
    sa = set(a.loc[a["q"] < alpha, "gene"]) & both
    sb = set(b.loc[b["q"] < alpha, "gene"]) & both
    n, k = len(both), len(sa & sb)
    out = {"genes_tested_in_both": n, "significant_in_a": len(sa), "significant_in_b": len(sb), "significant_in_both": k}
    if n == 0 or len(sa) < min_significant or len(sb) < min_significant:
        return {**out, "testable": False, "met": None, "reason": f"fewer than {min_significant} significant genes in one of the tables"}
    odds, p = stats.fisher_exact([[k, len(sa) - k], [len(sb) - k, n - len(sa) - len(sb) + k]], alternative="greater")
    return {**out, "testable": True, "odds_ratio": round(float(odds), 3), "p_one_sided": float(f"{p:.3g}"), "met": bool(p < 0.05)}


def sign_agreement_control(a: pd.DataFrame, b: pd.DataFrame, alpha: float = 0.05, min_genes: int = 10) -> dict:
    m = a[["gene", "beta", "p"]].merge(b[["gene", "beta", "p"]], on="gene", suffixes=("_a", "_b"))
    m = m[(m["p_a"] < alpha) | (m["p_b"] < alpha)]
    n = len(m)
    out = {"genes_considered": n}
    if n < min_genes:
        return {**out, "testable": False, "met": None, "reason": f"fewer than {min_genes} genes with an estimate in both layers and p < {alpha} in at least one"}
    k = int((np.sign(m["beta_a"]) == np.sign(m["beta_b"])).sum())
    p = stats.binomtest(k, n, 0.5, alternative="greater").pvalue
    return {**out, "same_sign": k, "share": round(k / n, 3), "p_one_sided": float(f"{p:.3g}"), "testable": True, "met": bool(p < 0.05)}


def splicing_only_example(splice: dict[str, pd.DataFrame], others: list[pd.DataFrame], alpha: float = 0.05) -> dict:
    """Among genes significant (q < alpha) in a splicing layer and not significant, or without an estimate, in every other layer: the smallest q, then more instruments."""
    seen = set().union(*[set(o.loc[o["q"] < alpha, "gene"]) for o in others]) if others else set()
    cands = []
    for name, t in splice.items():
        for r in t[(t["q"] < alpha) & ~t["gene"].isin(seen)].itertuples():
            cands.append((float(r.q), -int(r.n_instruments), str(r.gene), name, r))
    if not cands:
        return {"found": False, "reason": "no gene is significant in a splicing layer and invisible to the expression and protein layers"}
    q, _, gene, layer, r = sorted(cands, key=lambda x: x[:3])[0]
    return {"found": True, "gene": gene, "layer": layer, "or_per_sd": round(float(r.or_per_sd), 3), "p": float(f"{r.p:.3g}"), "q": float(f"{q:.3g}"),
            "n_instruments": int(r.n_instruments), "candidates": len(cands)}
