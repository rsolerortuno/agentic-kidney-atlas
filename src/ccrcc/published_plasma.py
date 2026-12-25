"""B17 (post hoc): the plasma layer of the ccRCC atlas against the 33 proteins that a published two-step Mendelian randomisation reports for renal cell carcinoma.

The 33 rows are Table 2 of Sajal et al., JNCI Cancer Spectrum 2026 (doi 10.1093/jncics/pkag074, PMC13619313), stored with their hash in
evals/block13/b17_sajal2026_table2.json. The atlas side is the plasma layer of B13-M65 (outcome GCST90320058, clear cell renal cell carcinoma) and the
second outcome of B15 (GCST90320057, all renal cell carcinoma); no estimate is made again. The rule is in evals/history.md (entry "B17 (post hoc)"),
written after an informal first look at the result: the comparison is post hoc, and it is not a validation (same outcome GWAS, the same family of exposure
data, other instrument sets). Nothing here enters the lists, the lights, the convergence scores or the graph.

Output: the tracked summary evals/block13/b17_published_plasma_ccrcc.json.
"""
from __future__ import annotations

import hashlib
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

from .paths import PROCESSED, ROOT

PUBLISHED = ROOT / "evals" / "block13" / "b17_sajal2026_table2.json"
SUMMARY = ROOT / "evals" / "block13" / "b17_published_plasma_ccrcc.json"
FIRST = PROCESSED / "germline_mr_plasma.parquet"                 # B13-M65: clear cell renal cell carcinoma, GCST90320058
SECOND = PROCESSED / "second_outcome_plasma_mr.parquet"          # B15: all renal cell carcinoma, GCST90320057
ALPHA = 0.05
DATE = "2026-12-25"
PREREGISTERED = "evals/history.md (this repository), entry 'B17 (post hoc)': the rule was written after an informal first look at the result"
LABEL = ("post hoc comparison, not a validation: the same outcome GWAS and the same family of exposure data as the publication, other instrument sets, "
         "and a list of proteins that is conditioned on association with a risk factor")

_SCI = re.compile(r"^([0-9]*\.?[0-9]+)×10(-?[0-9]+)$")
_EXP = re.compile(r"^([0-9]*\.?[0-9]+)E\s*([+-])\s*([0-9]+)$")


def parse_number(cell: str) -> float | None:
    """A cell of the table as printed: '−.05' (minus U+2212) is -0.05, '7.3×10-06' is 7.3e-06, '0.0E + 00' is 0.0 and 'NAN' (the missing value of the paper) is None."""
    s = cell.strip().replace("\u2212", "-")
    if s == "NAN":
        return None
    sign = -1.0 if s.startswith("-") else 1.0
    body = s.lstrip("+-")
    m = _SCI.match(body)
    if m:
        return sign * float(m.group(1)) * 10.0 ** int(m.group(2))
    m = _EXP.match(body)
    if m:
        return sign * float(m.group(1)) * 10.0 ** (int(m.group(3)) * (1 if m.group(2) == "+" else -1))
    return sign * float(body)                                  # a ValueError for any other text


def load_published(path: Path = PUBLISHED) -> list[dict]:
    """The 33 rows of Table 2, with their numbers parsed; the rows must match the hash that was stored when they were read."""
    rec = json.loads(Path(path).read_text(encoding="utf-8"))
    canon = json.dumps(rec["rows"], ensure_ascii=False, separators=(",", ":"))
    if hashlib.sha256(canon.encode("utf-8")).hexdigest() != rec["rows_sha256"]:
        raise ValueError("the stored rows of Table 2 do not match their hash")
    return [{"gene": r["name"], "region": r["region"], "beta": parse_number(r["beta"]), "p": parse_number(r["p"]),
             "cis_beta": parse_number(r["cis_beta"]), "cis_p": parse_number(r["cis_p"])} for r in rec["rows"]]


def _binomial(k: int, n: int) -> dict:
    """k proteins of n with the published sign, and the exact one-sided p of that many or more under a fair coin."""
    return {"k": k, "n": n, "one_sided_binomial_p": float(stats.binomtest(k, n, 0.5, alternative="greater").pvalue) if n else None}


def _r(x: float) -> float:
    return float(f"{x:.6g}")


def compare(ours: pd.DataFrame, published: list[dict], alpha: float = ALPHA) -> dict:
    """One outcome of the plasma layer (a row per gene with beta, se, p, q and n_instruments) against the published rows."""
    if not ours["gene"].is_unique:
        raise ValueError("the plasma layer has more than one row for a gene")
    t = ours.set_index("gene")
    rows = []
    for r in published:
        g, pub = r["gene"], int(np.sign(r["beta"]))
        row = {"gene": g, "published_beta": r["beta"], "published_cis_p": r["cis_p"], "in_cis_subset": r["cis_p"] is not None and r["cis_p"] < alpha,
               "has_estimate": bool(g in t.index and np.isfinite(t.loc[g, "beta"]))}
        if row["has_estimate"]:
            x = t.loc[g]
            s = int(np.sign(x["beta"]))
            row.update(beta=_r(x["beta"]), se=_r(x["se"]), p=_r(x["p"]), q=_r(x["q"]), n_instruments=int(x["n_instruments"]),
                       same_sign=bool(s == pub), opposite_sign=bool(s == -pub))
        rows.append(row)
    est = [r for r in rows if r["has_estimate"]]
    cis = [r for r in rows if r["in_cis_subset"]]
    cis_est = [r for r in cis if r["has_estimate"]]
    return {
        "published": len(rows),
        "with_estimate": len(est),
        "without_estimate": [r["gene"] for r in rows if not r["has_estimate"]],
        "same_sign": _binomial(sum(r["same_sign"] for r in est), len(est)),
        "nominal_p": {"n": sum(r["p"] < alpha for r in est), "same_sign": [r["gene"] for r in est if r["p"] < alpha and r["same_sign"]],
                      "opposite_sign": [r["gene"] for r in est if r["p"] < alpha and r["opposite_sign"]]},
        "significant_q": {"genes": [r["gene"] for r in est if r["q"] < alpha], "same_sign": [r["gene"] for r in est if r["q"] < alpha and r["same_sign"]]},
        "opposite_sign": [{k: r[k] for k in ("gene", "published_beta", "published_cis_p", "beta", "p", "n_instruments")} for r in est if r["opposite_sign"]],
        "published_cis_p_below_alpha": {"published": len(cis), "with_estimate": len(cis_est), "without_estimate": [r["gene"] for r in cis if not r["has_estimate"]],
                                       "same_sign": _binomial(sum(r["same_sign"] for r in cis_est), len(cis_est)),
                                       "opposite_sign": [r["gene"] for r in cis_est if r["opposite_sign"]]},
        "rows": rows,
    }


def _sha256(path: Path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def run(write: bool = True, first: Path = FIRST, second: Path = SECOND, out: Path = SUMMARY) -> dict:
    rec = json.loads(PUBLISHED.read_text(encoding="utf-8"))
    published = load_published()
    first_df, second_df = pd.read_parquet(first), pd.read_parquet(second)
    a, b = compare(first_df, published), compare(second_df, published)
    summary = {
        "milestone": "B17 (post hoc)", "date": DATE, "atlas": "ccrcc", "label": LABEL, "preregistered_in": PREREGISTERED,
        "published": {"citation": rec["source"]["citation"], "doi": rec["source"]["doi"], "pmid": rec["source"]["pmid"], "pmcid": rec["source"]["pmcid"],
                      "rows_sha256": rec["rows_sha256"], "rows": len(published)},
        "outcomes": {"first": "clear cell renal cell carcinoma (Purdue 2024, GCST90320058; 14,627 cases), the outcome of B13-M65",
                     "second": "all renal cell carcinoma (Purdue 2024, GCST90320057; 25,890 cases), the second outcome of B15"},
        "inputs_sha256": {"first": _sha256(first), "second": _sha256(second)},
        "genes_significant_in_the_first_outcome_and_in_the_published_list": sorted(set(first_df.loc[first_df["q"] < ALPHA, "gene"]) & {r["gene"] for r in published}),
        "first": a, "second": b,
        "not_done": "no other layer, no re-estimation with the published instruments; nothing enters the lists, the lights, the convergence scores or the graph",
    }
    if write:
        out.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8", newline="\n")
    return summary


if __name__ == "__main__":
    s = run()
    for k in ("first", "second"):
        print(k, {x: s[k][x] for x in ("with_estimate", "same_sign", "published_cis_p_below_alpha")})
