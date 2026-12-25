"""B15: the plasma layer of ccRCC against a second outcome, all renal cell carcinoma (GCST90320057).

Designed AFTER the positive control of B13-M65 failed (1 of 3) and written down before any estimate existed (evals/history.md, "B15 pre-registration: a second
outcome (all renal cell carcinoma, GCST90320057) for the plasma-pQTL positive control of ccRCC"). The engine is the one of B13-M65, unchanged (ccrcc.qtl_mr is
byte-identical to the colitis one); only the outcome file changes, from `SECOND_OUTCOME` below (not from `config.yaml`, which is a scoring file that stays byte-identical to the audited one). The original verdict is never replaced: this result is
written beside it and labelled as an outcome chosen after the failure. Nothing here enters the lists, the lights, the convergence scores or the graph.

Output: data/processed/second_outcome_plasma_mr.parquet (not named germline_mr_*, a pattern the lists read as layers) and the tracked summary
evals/block13/b15_plasma_second_outcome_ccrcc.json.
"""
from __future__ import annotations

import copy
import hashlib
import json
from datetime import date

import numpy as np
import pandas as pd
from scipy import stats

from . import germline, qtl_mr
from .paths import PROCESSED, RAW, ROOT

SUMMARY = ROOT / "evals" / "block13" / "b15_plasma_second_outcome_ccrcc.json"
M65 = ROOT / "evals" / "block13" / "m65_germline_ccrcc.json"
PREREGISTERED = "evals/history.md (this repository), commit 5f247fb, before the file was downloaded and before any estimate existed"
SECOND_OUTCOME = {      # GWAS Catalog metadata read before the pre-registration: 25,890 European-ancestry cases and 743,585 controls (UK Biobank, FinnGen, BBJ); n_total is the largest per-variant n_samples of the file
    "name": "kidney cancer, all renal cell carcinoma (Purdue 2024, GCST90320057; European; 25,890 cases and 743,585 controls)",
    "file": "gwas_all_rcc/GCST90320057.tsv.gz", "format": "gwas_ssf", "log_odds": True, "n_total": 770648,
    "url": "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90320001-GCST90321000/GCST90320057/GCST90320057.tsv.gz",
    "md5": "6770641cf969a07ecb7fc371ddde9d40", "bytes": 527287388}
LABEL = "an outcome chosen after the first positive control failed: not independent of the failure, and it does not replace the original verdict"


def second_config(c: dict | None = None) -> dict:
    """The config of the engine with the second outcome in place of the first; the dictionary that is passed in is left as it is."""
    c = copy.deepcopy(c or qtl_mr.cfg())
    c["outcome"] = dict(SECOND_OUTCOME)
    return c


def verdict(recovered: int, required: int) -> str:
    """The wording fixed in the pre-registration (rule 4): the result is never presented as an independent confirmation."""
    return ("met with a second outcome chosen after the first failed, not independent of it" if recovered >= required else "not met")


def agreement(first: pd.DataFrame, second: pd.DataFrame) -> dict:
    """The proteins tested in both outcomes, with no threshold: correlation and sign agreement of their MR betas, and how much the standard errors shrank."""
    cols = ["gene", "beta", "se", "q"]
    m = first[cols].merge(second[cols], on="gene", suffixes=("_first", "_second"))
    if len(m) < 3:
        return {"genes_tested_in_both": int(len(m))}
    same = np.sign(m.beta_first) == np.sign(m.beta_second)
    sig = m.q_first < 0.05
    rho = stats.spearmanr(m.beta_first, m.beta_second)[0]
    return {"genes_tested_in_both": int(len(m)), "spearman_rho_of_the_betas": round(float(rho), 4),
            "pearson_r_of_the_betas": round(float(np.corrcoef(m.beta_first, m.beta_second)[0, 1]), 4),
            "same_sign": int(same.sum()), "same_sign_among_the_genes_significant_in_the_first": [int(same[sig].sum()), int(sig.sum())],
            "median_standard_error_ratio_second_over_first": round(float((m.se_second / m.se_first).median()), 3),
            "expected_ratio_from_the_cases": round(float(np.sqrt(14627 / 25890)), 3)}


def _md5(path) -> str:
    h = hashlib.md5()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _layer_summary(t: pd.DataFrame) -> dict:
    lam = qtl_mr.inflation(t)
    return {"genes_tested": int(len(t)), "significant_q05": int((t["q"] < 0.05).sum()), "lambda_inflation": None if lam is None else round(float(lam), 3)}


def run(write: bool = True) -> dict:
    c = qtl_mr.cfg()
    c2 = second_config(c)
    o = c2["outcome"]
    path = RAW / o["file"]
    md5 = _md5(path)
    if md5 != o["md5"] or path.stat().st_size != o["bytes"]:
        raise ValueError(f"{o['file']} is not the file that was approved: md5 {md5}, {path.stat().st_size} bytes")
    sample = germline._outcome_sample(c2)
    r = qtl_mr.run_layer("plasma", c2, with_coloc=False)
    if r["status"] != "ok":
        raise ValueError(f"the plasma extract is missing: {r}")
    t2 = r["genes"]
    first = pd.read_parquet(PROCESSED / "germline_mr_plasma.parquet")
    ctl = c["controls"]
    pos2 = qtl_mr.evaluate_positive(t2, ctl["positive"], ctl["alpha"])
    pos2.update(required=ctl["positive_min"], met=bool(pos2["recovered"] >= ctl["positive_min"]), verdict=verdict(pos2["recovered"], ctl["positive_min"]))
    m65 = json.loads(M65.read_text(encoding="utf-8"))
    pos1 = m65["controls"]["positive"]
    new = t2[(t2["q"] < 0.05) & ~t2["gene"].isin(set(first.loc[first["q"] < 0.05, "gene"]))].sort_values("q")
    summary = {"milestone": "B15", "date": date.today().isoformat(), "atlas": "ccrcc", "preregistered_in": PREREGISTERED, "label": LABEL,
               "engine_sha256": hashlib.sha256((ROOT / "src" / "ccrcc" / "qtl_mr.py").read_bytes().replace(b"\r\n", b"\n")).hexdigest(),
               "outcomes": {"first": {"name": c["outcome"]["name"], "n_cases": m65["outcome"]["n_cases"], "n_controls": m65["outcome"]["n_controls"]},
                            "second": {"name": o["name"], "md5": md5, "md5_verified": True, "bytes": path.stat().st_size, **sample}},
               "plasma_layer": {"first": _layer_summary(first), "second": {**_layer_summary(t2), "instruments_used": int(len(r["instruments"])), "credible_sets": r["credible_sets"]}},
               "positive_control": {"first_outcome_original_verdict": {"recovered": pos1["recovered"], "required": pos1["required"], "met": pos1["met"],
                                                                      "items": [{k: i.get(k) for k in ("gene", "estimate", "n_instruments", "or_per_sd", "p", "same_direction", "recovered")} for i in pos1["items"]]},
                                    "second_outcome": {**pos2, "items": [{k: i.get(k) for k in ("gene", "estimate", "n_instruments", "or_per_sd", "p", "same_direction", "recovered")} for i in pos2["items"]]}},
               "agreement_of_the_two_outcomes": agreement(first, t2),
               "significant_in_the_second_and_not_in_the_first": [{"gene": x.gene, "or_per_sd": round(float(x.or_per_sd), 3), "p": float(f"{x.p:.3g}"), "q": float(f"{x.q:.3g}"),
                                                                    "n_instruments": int(x.n_instruments)} for x in new.head(25).itertuples()],
               "not_done": "no other layer against the second outcome; no colocalisation; nothing enters the lists, the lights, the convergence scores or the graph"}
    if write:
        t2.to_parquet(PROCESSED / "second_outcome_plasma_mr.parquet", index=False)
        SUMMARY.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8", newline="\n")
    return summary


if __name__ == "__main__":
    print(json.dumps(run(), indent=1))
