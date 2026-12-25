"""B16: Open Targets association as a comparator of the target profile of ccRCC (post hoc).

Pre-registered in evals/history.md ("B16 pre-registration: Open Targets association as a comparator of the target profile") and its amendment 1, before it was computed.
The comparators are the columns of the table that feeds the engine (`external_ot_associations.parquet`): the overall association score, the genetic_association datatype
score and the somatic_mutation datatype score. The genetic and somatic comparators ARE the two components of the genetics stream of the convergence scores (their maximum),
and the overall score is circular by construction (it contains the known-drug datatype, which comes from the clinical-precedence records that define the clinical target
labels). The repository has no tie-aware average precision (amendment 1), so the measures are the AUROC with its bootstrap interval and the recall at 20 and at 100 with the
exact tie range of `ccrcc.outcomes`, imported and not changed. Nothing here changes a score, a list or the graph.
Output: the tracked summary evals/block13/b16_open_targets_comparator_ccrcc.json.
"""
from __future__ import annotations

import json
from datetime import date

import numpy as np

from . import integrate, outcomes
from .config import load
from .paths import ROOT

SUMMARY = ROOT / "evals" / "block13" / "b16_open_targets_comparator_ccrcc.json"
ARCHIVED = ROOT / "evals" / "results.json"
PREREGISTERED = "evals/history.md (this repository), commit 1cf2f3212996 and its amendment 1 (cd6238b), before the comparators were computed"
TARGET, TARGET_NL = "target profile", "target profile, tractability without ligand history"
C1, C2, C3 = ("Open Targets overall association (c1, circular: contains known drugs)", "Open Targets genetic association alone (c2)",
              "Open Targets somatic mutation alone (c3)")
SCORES = {TARGET: "score_target", TARGET_NL: "score_target_no_ligand", C1: "ot_score", C2: "ot_genetic", C3: "ot_somatic"}
LABEL = "post hoc comparator asked for by the reviewer simulation; c2 and c3 are the two components of the genetics stream of the profiles, not an independent resource"


def describe(values) -> dict:
    """How many genes carry a record and how many distinct scores there are (a block of ties at 0 is expected for the genes without a record)."""
    v = np.asarray(values, float)
    return {"genes_with_a_record": int((v > 0).sum()), "distinct_scores": int(np.unique(v).size), "genes": int(v.size)}


def run(write: bool = True) -> dict:
    t = integrate.compute().copy()
    wt = load()["profiles"]["target"]
    w_tr = wt.get("tractability_predicted", 0)
    t["score_target_no_ligand"] = t["score_target"] - w_tr * t["c_tractability_predicted"] + w_tr * t["c_tractability_predicted_no_ligand"]      # as in ccrcc.outcomes.tie_report
    gold = set(outcomes.clinical_targets()["gene"])
    g = t["gene"].isin(gold).to_numpy()
    scores = {}
    for label, col in SCORES.items():
        s = t[col].to_numpy(float)
        m = outcomes.metrics(t, col, gold)
        scores[label] = {"column": col, "auroc": m["auroc"], "auroc_ci95": m["auroc_ci95"], "recall_at_20": outcomes.tie_range(s, g, 20), "recall_at_100": outcomes.tie_range(s, g, 100), **describe(s)}
    arch = json.loads(ARCHIVED.read_text(encoding="utf-8"))["outcomes"]["clinical_targets"]["target profile"] if ARCHIVED.exists() else None
    check = None if arch is None else {"archived_auroc": arch["auroc"], "archived_ci95": arch["auroc_ci95"], "recomputed_auroc": scores[TARGET]["auroc"], "recomputed_ci95": scores[TARGET]["auroc_ci95"],
                                       "equal": bool(arch["auroc"] == scores[TARGET]["auroc"] and arch["auroc_ci95"] == scores[TARGET]["auroc_ci95"])}
    summary = {"milestone": "B16", "date": date.today().isoformat(), "atlas": "ccrcc", "preregistered_in": PREREGISTERED, "label": LABEL, "n_gold": int(g.sum()), "universe": int(len(t)),
               "source": "data/processed/external_ot_associations.parquet, the table that feeds the engine", "scores": scores, "check_against_the_archived_evaluation": check,
               "not_computed": "average precision (amendment 1: the repository has no tie-aware average precision)", "reading": "reported whatever it is; nothing here changes a score, a list or the graph"}
    if write:
        SUMMARY.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8", newline="\n")
    return summary


if __name__ == "__main__":
    print(json.dumps(run(), indent=1))
