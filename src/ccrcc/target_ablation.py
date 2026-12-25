"""B16: leave-one-stream-out ablation of the target profile of ccRCC (post hoc).

Pre-registered in evals/history.md ("B16 pre-registration: leave-one-stream-out ablation of the target profile of ccRCC") before it was computed. For each stream the score
without it is the stored target score minus the weight times the component, nothing renormalised; the measures are those of `ccrcc.outcomes` (AUROC with its bootstrap
interval, exact tie range of the recall), imported and not changed. A stream carries the result if the AUROC without it falls below the lower limit of the interval of the
full profile. Nothing here changes a score, a list or the graph.
Output: the tracked summary evals/block13/b16_ablation_ccrcc.json.
"""
from __future__ import annotations

import json
from datetime import date

import numpy as np

from . import integrate, outcomes
from .config import load
from .paths import ROOT

SUMMARY = ROOT / "evals" / "block13" / "b16_ablation_ccrcc.json"
PREREGISTERED = "evals/history.md (this repository), commit d351e01, before it was computed"
FULL = "target profile"
LABEL = "post hoc ablation: which stream carries the retrospective result; nothing here changes a score"


def reading(auroc_without: float, full_ci_low: float) -> str:
    """The rule fixed before the computation: the AUROC without the stream below the lower limit of the interval of the full profile."""
    return "carries the result" if auroc_without < full_ci_low else "not detectable"


def run(write: bool = True) -> dict:
    t = integrate.compute().copy()
    gold = set(outcomes.clinical_targets()["gene"])
    g = t["gene"].isin(gold).to_numpy()
    w = load()["profiles"]["target"]
    diff = float(np.max(np.abs(sum(wk * t[f"c_{k}"] for k, wk in w.items()) - t["score_target"])))
    if diff > 1e-9:
        raise ValueError(f"the stored target score is not the weighted sum of its streams (maximum difference {diff})")
    cols = {FULL: "score_target"}
    for k, wk in w.items():
        t[f"ablate_{k}"] = t["score_target"] - wk * t[f"c_{k}"]
        cols[f"without {k}"] = f"ablate_{k}"
    rows = {}
    for label, col in cols.items():
        m = outcomes.metrics(t, col, gold)
        rows[label] = {"weight": w.get(label.replace("without ", "")) if label != FULL else None, "auroc": m["auroc"], "auroc_ci95": m["auroc_ci95"],
                       "recall_at_20": outcomes.tie_range(t[col].to_numpy(float), g, 20), "recall_at_100": outcomes.tie_range(t[col].to_numpy(float), g, 100)}
    low = rows[FULL]["auroc_ci95"][0]
    for label in rows:
        if label != FULL:
            rows[label]["reading"] = reading(rows[label]["auroc"], low)
    summary = {"milestone": "B16", "date": date.today().isoformat(), "atlas": "ccrcc", "preregistered_in": PREREGISTERED, "label": LABEL, "n_gold": int(g.sum()), "universe": int(len(t)),
               "weights": w, "stored_score_equals_the_weighted_sum": True, "max_abs_difference": diff, "full_profile_lower_limit": low, "profiles": rows,
               "not_computed": "average precision (the ccRCC repository has no tie-aware average precision)", "reading": "reported whatever it is; nothing here changes a score, a list or the graph"}
    if write:
        SUMMARY.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8", newline="\n")
    return summary


if __name__ == "__main__":
    print(json.dumps(run(), indent=1))
