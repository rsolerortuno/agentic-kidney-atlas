"""B14: the deterministic arm of ccRCC at k = 20 (and a dose-response over k), declared after the k = 12 result (evals/history.md).

k = 12 must reproduce the Block 12 artifact of the colitis repository exactly (UC_ROOT, default the sibling folder uc-graphrag); if that file is not reachable the check is reported as not done.
  uv run python scripts/arms_k_extension.py
"""
import json
import os
from datetime import date
from pathlib import Path

import numpy as np

from ccrcc import integrate, outcomes
from ccrcc.config import load
from ccrcc.paths import ROOT

ARMS = {"deterministic_target_profile": ("score_target", "deterministic_target_profile_top12"),
        "deterministic_convergence_v3": ("score", "deterministic_convergence_v3_top12"),
        "deterministic_convergence_data_only": ("score_data_only", "deterministic_convergence_data_only_top12")}
KS = (12, 14, 16, 20, 25, 30)


def wilson(k: int, n: int, z: float = 1.959963984540054) -> list[float]:
    p = k / n
    den = 1 + z * z / n
    c = (p + z * z / (2 * n)) / den
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return [round(float(max(0.0, c - h)), 4), round(float(min(1.0, c + h)), 4)]


def main() -> dict:
    sw = load()["convergence"]["stream_weights"]
    t = integrate.compute("v3")
    t["score_data_only"] = t["score"] - t["c_literature"] * sw["literature"] - t["c_tractability"] * sw["tractability"]
    clin = set(outcomes.clinical_targets()["gene"])

    def top(col, k):
        return t.sort_values([col, "gene"], ascending=[False, True])["gene"].head(k).tolist()

    ref_path = Path(os.environ.get("UC_ROOT", ROOT.parent / "uc-graphrag")) / "docs" / "block-12" / "artifacts" / "m55_agent_arms_comparison.json"
    repro = None
    if ref_path.exists():
        ref = json.loads(ref_path.read_text(encoding="utf-8"))["ccrcc"]["arm_A_deterministic"]
        repro = {name: top(col, 12) == ref[key]["genes"] for name, (col, key) in ARMS.items()}
    out = {"milestone": "B14-k-extension", "date": date.today().isoformat(), "atlas": "ccrcc", "n_clinical_gold": len(clin), "universe": int(len(t)),
           "preregistered_in": "evals/history.md (this repository), 'B14 pre-registration: the deterministic arm of ccRCC at k = 20', written before the k = 20 figures were computed",
           "k12_reproduces_block12_exactly": repro if repro is not None else "not checked: the colitis repository's artifact was not reachable"}
    if repro is not None and not all(repro.values()):
        out["stopped"] = "the k = 12 lists do not reproduce the Block 12 artifact; no k = 20 figure is reported"
    else:
        out["by_k"] = {name: {str(k): {"genes": top(col, k), "clinical_hits": {"k": len(set(top(col, k)) & clin), "n": k, "rate": round(len(set(top(col, k)) & clin) / k, 4),
                                                                              "wilson_95_ci": wilson(len(set(top(col, k)) & clin), k)},
                                       "clinical_genes_hit": sorted(set(top(col, k)) & clin)} for k in KS} for name, (col, _) in ARMS.items()}
        out["agent_arms"] = {"status": "not extended", "reason": "the archived team shortlists have 11 to 13 genes; k = 20 needs new runs with a decision of twenty targets (author-launched)"}
    (ROOT / "evals" / "block13" / "b14_k_extension_ccrcc.json").write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8", newline="\n")
    return out


if __name__ == "__main__":
    r = main()
    print("k=12 reproduces Block 12:", r["k12_reproduces_block12_exactly"])
    for name in ARMS:
        if "by_k" in r:
            print(f"{name:38s}", {k: f"{v['clinical_hits']['k']}/{v['clinical_hits']['n']}" for k, v in r["by_k"][name].items()}, "| k=20 hit:", r["by_k"][name]["20"]["clinical_genes_hit"])
