"""B13-M70, ccRCC: convergence v4 beside v3. Nothing is written into runs/ or into evals/results.json.

  1. v3 is recomputed with the current code and compared with the published run (runs/2026-11-03/convergence.json).
  2. v4 is computed (only the replication component changes; the weights are the ones pinned in config.yaml before this was run: evals/history.md, commit 72e00c9).
  3. The displacement v3 -> v4 is measured, and the outcome benchmark is run under both, with the tie-aware recall.
  uv run python scripts/convergence_v4.py
"""
import hashlib
import json
from datetime import date

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from ccrcc import integrate, outcomes
from ccrcc.config import load
from ccrcc.paths import ROOT

PREREG_COMMIT = "72e00c9fab19"
RUN = ROOT / "runs" / "2026-11-03"
KEYS = ("auroc", "recall_at_100", "recall_at_500", "median_rank")


def weights_sha(c: dict) -> str:
    w = {"convergence.stream_weights": c["convergence"]["stream_weights"], "convergence.omics_layer_weights": c["convergence"]["omics_layer_weights"], "profiles": c["profiles"]}
    return hashlib.sha256(json.dumps(w, sort_keys=True, separators=(",", ":")).encode("utf-8")).hexdigest()


def bench(t: pd.DataFrame) -> dict:
    r, ties = outcomes.run(t), outcomes.tie_report(t, 100)
    out = {}
    for key in ("clinical_targets", "temporal_holdout", "clearcode34"):
        out[key] = {}
        for label, m in r[key].items():
            tr = ties[key].get(label, {})
            out[key][label] = {**{k: m[k] for k in KEYS}, "n_gold": m["n_gold"], "tied_genes_at_the_cut": tr.get("tied_genes_at_the_cut"), "tie_straddles_the_cut": tr.get("tie_straddles_the_cut"),
                               "gold_found_at_100_min_max": [tr.get("gold_found_min"), tr.get("gold_found_max")]}
    return out


def main() -> dict:
    c = load()
    t3, t4 = integrate.compute("v3"), integrate.compute("v4")
    pub = json.loads((RUN / "convergence.json").read_text(encoding="utf-8"))["ranking"]
    same_order = [r["gene"] for r in pub] == list(t3["gene"].head(len(pub)))
    max_diff = max(abs(round(float(s), 4) - r["score"]) for s, r in zip(t3["score"].head(len(pub)), pub))
    rank3 = {g: i + 1 for i, g in enumerate(t3["gene"])}
    rank4 = {g: i + 1 for i, g in enumerate(t4["gene"])}
    top = lambda t, n: list(t["gene"].head(n))
    m = t3.merge(t4[["gene", "score", "c_replication", "replication_cohorts_tested", "replication_cohorts_agree"]], on="gene", suffixes=("_v3", "_v4"))
    rho = float(spearmanr(m["score_v3"], m["score_v4"]).statistic)
    p3, p4 = t3.set_index("gene"), t4.set_index("gene")
    prof_rho = {n: float(spearmanr(p3[f"score_{n}"], p4.loc[p3.index, f"score_{n}"]).statistic) for n in c["profiles"]}
    prof_moved = {n: int((p3[f"score_{n}"].to_numpy() != p4.loc[p3.index, f"score_{n}"].to_numpy()).sum()) for n in c["profiles"]}
    n25, n100 = c["convergence"]["top_n_report"], c["convergence"]["top_n_eval"]
    share = t4["c_replication"]
    out = {"milestone": "B13-M70", "atlas": "ccrcc", "date": date.today().isoformat(), "preregistered_in": f"evals/history.md, commit {PREREG_COMMIT}",
           "weights": {"pinned_sha256": c["convergence_v4"]["v3_weights_sha256"], "current_sha256": weights_sha(c), "unchanged": c["convergence_v4"]["v3_weights_sha256"] == weights_sha(c)},
           "v3_reproduction": {"published_run": "runs/2026-11-03", "top100_same_genes_same_order": same_order, "top100_max_abs_score_difference": round(max_diff, 6)},
           "replication_component": {"genes": int(len(t4)), "v3_positive": int((t3["c_replication"] > 0).sum()), "v4_positive": int((share > 0).sum()),
                                     "v4_share_values": {str(k): int(v) for k, v in share.round(3).value_counts().sort_index().items()},
                                     "genes_measured_by_at_least_two_cohorts": int((t4["replication_cohorts_tested"] >= 2).sum()),
                                     "genes_in_all_five_cohorts_and_agreeing_in_all": int(((t4["replication_cohorts_tested"] == 5) & (t4["replication_cohorts_agree"] == 5)).sum())},
           "displacement": {"spearman_convergence_all_genes": round(rho, 4), "spearman_profiles": {k: round(v, 4) for k, v in prof_rho.items()}, "genes_whose_profile_score_changed": prof_moved,
                            f"top{n25}_overlap": len(set(top(t3, n25)) & set(top(t4, n25))), f"top{n100}_overlap": len(set(top(t3, n100)) & set(top(t4, n100))),
                            f"entered_top{n25}": sorted(set(top(t4, n25)) - set(top(t3, n25))), f"left_top{n25}": sorted(set(top(t3, n25)) - set(top(t4, n25))),
                            f"v3_top{n25}_in_v4": [{"gene": g, "v3_rank": rank3[g], "v4_rank": rank4[g]} for g in top(t3, n25)]},
           "benchmark_v3": bench(t3), "benchmark_v4": bench(t4),
           "top100_v4": [{"rank": i + 1, "gene": r.gene, "score": round(float(r.score), 4), "v3_rank": rank3[r.gene], "replication_v3": round(float(r.c_replication_v3), 3),
                          "replication_v4": round(float(r.c_replication), 3), "cohorts_tested": int(r.replication_cohorts_tested), "cohorts_agree": int(r.replication_cohorts_agree)}
                         for i, r in enumerate(t4.head(n100).itertuples())]}
    (ROOT / "evals" / "block13" / "m70_convergence_v4_ccrcc.json").write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8", newline="\n")
    return out


if __name__ == "__main__":
    r = main()
    print("weights unchanged:", r["weights"]["unchanged"], "| v3 reproduced (top100 same order, max diff):", r["v3_reproduction"])
    print("replication:", {k: v for k, v in r["replication_component"].items() if k != "v4_share_values"})
    print("share values:", r["replication_component"]["v4_share_values"])
    d = r["displacement"]
    print({k: v for k, v in d.items() if "v3_top" not in k})
    print("v3 top25 in v4:", [(x["gene"], x["v3_rank"], x["v4_rank"]) for x in d["v3_top25_in_v4"]])
    for key in ("clinical_targets", "clearcode34"):
        for label in ("target profile", "biomarker profile", "convergence v3 (incl. literature + drugs)"):
            a, b = r["benchmark_v3"][key][label], r["benchmark_v4"][key][label]
            print(f"{key:17} {label[:40]:40} auroc {a['auroc']}->{b['auroc']} | recall@100 {a['recall_at_100']}->{b['recall_at_100']} | median rank {a['median_rank']}->{b['median_rank']}")
