"""The agent arms of ccRCC at k = 20, evaluated like the deterministic arm of arms_k_extension.py (the design of the colitis arms of B15).

For each run folder named on the command line that exists: its targets (findings.json, else narrative.json), the clinical hits among them with
the 95 % Wilson interval against the same clinical gold as the deterministic arms, the recall and the enrichment over the base rate, the share of
its genes in the top 500 of the target and biomarker profiles (measurements only), its exact overlap (Jaccard) with each deterministic list at
k = 20, the pairwise overlap among the team runs, the unsupported claims of its verification_final.json, and the cost, minutes and turns of its
session.json. Whether a run beats a deterministic arm is decided only by the rule written beforehand: the 95 % Wilson intervals must not overlap.
The pre-registration of the design belongs in evals/history.md before the first run.

  uv run python scripts/arms_k20_agents_ccrcc.py --team 2026-12-27_k20team1 2026-12-27_k20team2 2026-12-27_k20team3 \\
      --single 2026-12-27_k20single --out evals/block13/<name>.json --preregistered "evals/history.md, commit <sha>"
"""
import argparse
import importlib.util
import json
from datetime import date
from itertools import combinations
from pathlib import Path

import numpy as np

from ccrcc.config import load
from ccrcc.paths import ROOT

# The deterministic arms and the interval of B14 live in the script next to this one. It is loaded by path, not through sys.path:
# a scripts/ folder on sys.path would let scripts/coverage.py shadow the coverage package that numba imports.
_spec = importlib.util.spec_from_file_location("arms_k_extension", Path(__file__).resolve().parent / "arms_k_extension.py")
_ake = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_ake)
ARMS, wilson = _ake.ARMS, _ake.wilson

K = 20


def targets_of(run: Path) -> list[str]:
    """The genes of the run's front page, in its order: the assembled findings, else the narrative."""
    for name in ("findings.json", "narrative.json"):
        p = run / name
        if p.exists():
            t = json.loads(p.read_text(encoding="utf-8")).get("targets") or []
            if t:
                return [x["gene"] for x in t if x.get("gene")]
    return []


def session_of(run: Path) -> dict:
    """Cost, minutes and turns of the headless session (the file starts with a byte-order mark)."""
    p = run / "session.json"
    if not p.exists():
        return {"status": "no session.json"}
    try:
        d = json.loads(p.read_text(encoding="utf-8-sig"))
    except ValueError as e:
        return {"status": f"unreadable session.json: {e}"}
    if d.get("billing") == "subscription":
        return {"status": "subscription", "cost_usd": None, "calls": d["calls"],
                "is_error": not d["complete"], "strong": d["strong"], "weak": d["weak"]}
    return {"status": "ok", "cost_usd": round(float(d.get("total_cost_usd", 0)), 2), "api_minutes": round(d.get("duration_api_ms", 0) / 60000, 1),
            "wall_minutes": round(d.get("duration_ms", 0) / 60000, 1), "turns": d.get("num_turns"), "stop_reason": d.get("stop_reason"),
            "is_error": d.get("is_error"), "models": {k: round(v.get("costUSD", 0), 2) for k, v in (d.get("modelUsage") or {}).items()}}


def verification_of(run: Path) -> dict:
    p = run / "verification_final.json"
    if not p.exists():
        return {"status": "no verification_final.json"}
    d = json.loads(p.read_text(encoding="utf-8"))
    return {"status": "ok", "statements": d.get("statements"), "unsupported": d.get("unsupported"), "target_rule": d.get("target_rule", "standard")}


def jaccard(a: list[str], b: list[str]) -> float:
    sa, sb = {g.upper() for g in a}, {g.upper() for g in b}
    return round(len(sa & sb) / len(sa | sb), 4) if sa | sb else 0.0


def detectable(a: dict, b: dict) -> bool:
    """The pre-registered rule: a difference is detectable only if the 95 % Wilson intervals of the two proportions do not overlap."""
    (alo, ahi), (blo, bhi) = a["wilson_95_ci"], b["wilson_95_ci"]
    return bool(alo > bhi or blo > ahi)


def evaluate(genes: list[str], clin: set[str], universe: int, top500: set[str]) -> dict:
    """The measures of one list of genes: clinical hits with Wilson, recall, enrichment over the base rate, share in the profile top 500."""
    n, hit = len(genes), sorted({g for g in genes if g in clin})
    rate = len(hit) / n if n else 0.0
    inside = sorted({g for g in genes if g in top500})
    return {"k": n, "genes": genes,
            "clinical_hits": {"k": len(hit), "n": n, "rate": round(rate, 4), "wilson_95_ci": wilson(len(hit), n) if n else [0.0, 0.0]},
            "clinical_genes_hit": hit, "recall_of_gold": round(len(hit) / len(clin), 4),
            "enrichment_over_base_rate": round(rate / (len(clin) / universe), 2),
            "in_profile_top500": {"k": len(inside), "n": n, "genes": inside}}


def context() -> dict:
    """What every list is measured against: the clinical gold, the top-500 set of the target and biomarker profiles (measurements only), the metric function and the deterministic lists at k = 20."""
    from ccrcc import integrate, outcomes
    sw = load()["convergence"]["stream_weights"]
    t = integrate.compute("v3")
    t["score_data_only"] = t["score"] - t["c_literature"] * sw["literature"] - t["c_tractability"] * sw["tractability"]
    clin = set(outcomes.clinical_targets()["gene"])
    universe = len(t)
    top500 = set(t.nlargest(500, "score_target")["gene"]) | set(t.nlargest(500, "score_biomarker")["gene"])
    det_lists = {name: t.sort_values([col, "gene"], ascending=[False, True])["gene"].head(K).tolist() for name, (col, _) in ARMS.items()}
    det = {name: evaluate(g, clin, universe, top500) for name, g in det_lists.items()}
    return {"clin": clin, "universe": universe, "top500": top500, "metrics": lambda genes: evaluate(genes, clin, universe, top500), "det_lists": det_lists, "det": det}


def main(team: list[str], single: list[str], out: Path, preregistered: str, team_equal_power: list[str] | None = None) -> dict:
    c = context()
    clin, universe, top500, det_lists, det = c["clin"], c["universe"], c["top500"], c["det_lists"], c["det"]
    res = {"milestone": "agent-arms-k20-ccrcc", "date": date.today().isoformat(), "atlas": "ccrcc", "preregistered_in": preregistered,
           "n_clinical_gold": len(clin), "universe": universe,
           "deterministic_k20": {n: {"clinical_hits": d["clinical_hits"]} for n, d in det.items()}, "runs": {}}
    lists = {}
    for arm, names in (("team", team), ("single", single), ("team_equal_power", team_equal_power or [])):
        for name in names:
            run = ROOT / "runs" / name
            if not run.exists():
                res["runs"][name] = {"arm": arm, "status": "not run"}
                continue
            genes = targets_of(run)
            e = {"arm": arm, "status": "evaluated" if genes else "no targets", "session": session_of(run), "verification": verification_of(run)}
            if genes:
                m = evaluate(genes, clin, universe, top500)
                lists[name] = genes
                e.update(m)
                e["versus_deterministic"] = {n: {"jaccard": jaccard(genes, det_lists[n]),
                                                 "clinical_hits_difference_detectable": detectable(m["clinical_hits"], det[n]["clinical_hits"])}
                                             for n in det_lists}
            res["runs"][name] = e
    evaluated = [n for n in team if n in lists]
    if len(evaluated) >= 2:
        pj = [jaccard(lists[a], lists[b]) for a, b in combinations(evaluated, 2)]
        res["team_pairwise_jaccard"] = {"pairs": len(pj), "mean": round(float(np.mean(pj)), 4), "range": [min(pj), max(pj)]}
    if evaluated:
        hits = [res["runs"][n]["clinical_hits"]["k"] for n in evaluated]
        res["team_mean_clinical_hits"] = {"mean": round(float(np.mean(hits)), 2), "per_run": hits, "k": [res["runs"][n]["k"] for n in evaluated]}
    eq = [n for n in (team_equal_power or []) if n in lists]      # the team arm whose subagents are as strong as the single agent (docs/model-tiers.md): its own summaries, never pooled with the team arm
    if len(eq) >= 2:
        pj = [jaccard(lists[a], lists[b]) for a, b in combinations(eq, 2)]
        res["team_equal_power_pairwise_jaccard"] = {"pairs": len(pj), "mean": round(float(np.mean(pj)), 4), "range": [min(pj), max(pj)]}
    if eq:
        hits = [res["runs"][n]["clinical_hits"]["k"] for n in eq]
        res["team_equal_power_mean_clinical_hits"] = {"mean": round(float(np.mean(hits)), 2), "per_run": hits, "k": [res["runs"][n]["k"] for n in eq]}
    costs = [r["session"]["cost_usd"] for r in res["runs"].values() if r.get("session", {}).get("status") == "ok"]
    res["total_cost_usd"] = None if any(r.get("session", {}).get("status") == "subscription" for r in res["runs"].values()) else round(float(sum(costs)), 2)
    out.write_text(json.dumps(res, indent=1) + "\n", encoding="utf-8", newline="\n")
    return res


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--team", nargs="*", default=[], help="run folder names of the team arm, in runs/")
    ap.add_argument("--single", nargs="*", default=[], help="run folder names of the single-agent arm, in runs/")
    ap.add_argument("--team-equal-power", nargs="*", default=[], help="run folder names of the team arm whose subagents are as strong as the single agent, reported apart")
    ap.add_argument("--out", type=Path, required=True, help="the JSON file to write")
    ap.add_argument("--preregistered", required=True, help="where the design was written before the first run")
    a = ap.parse_args()
    r = main(a.team, a.single, a.out if a.out.is_absolute() else ROOT / a.out, a.preregistered, a.team_equal_power)
    print("deterministic k=20 clinical hits:", {n: f"{v['clinical_hits']['k']}/{v['clinical_hits']['n']}" for n, v in r["deterministic_k20"].items()})
    for n, e in r["runs"].items():
        print(f"{n:28s}", f"k={e['k']:2d} clinical {e['clinical_hits']['k']:2d} {e['clinical_hits']['wilson_95_ci']}" if e["status"] == "evaluated" else e["status"])
    print("total cost:", r["total_cost_usd"])
