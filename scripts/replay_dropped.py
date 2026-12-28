"""Replay the findings a run's verifier dropped through the verifier of today (no model call, nothing written in the run): how many would now pass, and why the rest still fail.

  uv run python scripts/replay_dropped.py 2026-12-26_v2decision1c --out evals/block13/b18v2_replay_dropped_uc.json

Post hoc: it measures the effect of `semantic.strip_adjacent_duplicates` (the plain copy of an annotated number is removed before the check) on findings that were dropped before it existed.
The same file is in both atlas repositories (the package name is read from the repository)."""
from __future__ import annotations

import argparse
import collections
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
PKG = "ccrcc" if (ROOT / "src" / "ccrcc").exists() else "ucatlas"
verify = __import__(f"{PKG}.verify", fromlist=["x"])
provenance = __import__(f"{PKG}.provenance", fromlist=["x"])


def replay(run: str) -> dict:
    run_dir = ROOT / "runs" / run
    store = provenance.run_store(run_dir)
    v = verify.Verifier(store=store, conv_path=run_dir / "convergence.json", basis=provenance.load_basis(run_dir))
    agents = json.loads((run_dir / "verification_agents.json").read_text(encoding="utf-8-sig"))["agents"]
    out = {"run": run, "dropped": 0, "would_now_pass": 0, "by_agent": {}, "still_dropped": [], "not_matched": 0}
    for name, a in agents.items():
        if not a.get("dropped_detail"):
            continue
        orig = json.loads((run_dir / name).read_text(encoding="utf-8-sig"))["findings"]
        c = collections.Counter()
        for d in a["dropped_detail"]:
            out["dropped"] += 1
            key = next((k for k in ("statement", "text", "rationale") if orig and k in orig[0]), "statement")
            f = next((f for f in orig if f.get("gene") == d.get("gene") and str(f.get(key, "")).startswith(str(d.get("text", ""))[:60])), None)
            if f is None:
                out["not_matched"] += 1
                continue
            ok, log = v.check_statement(f)
            c["would_now_pass" if ok else "still_dropped"] += 1
            if ok:
                out["would_now_pass"] += 1
            else:
                out["still_dropped"].append({"agent": name, "gene": d.get("gene"), **{k: log[k] for k in ("unmatched_numbers", "numeric_binding_errors", "direction_contradiction", "not_linked_to_gene") if log.get(k)}})
        out["by_agent"][name] = dict(c)
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("run")
    ap.add_argument("--out", type=Path, default=None)
    a = ap.parse_args()
    res = {"label": "post hoc replay, no model call", **replay(a.run)}
    if a.out:
        a.out.write_text(json.dumps(res, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps({k: res[k] for k in ("run", "dropped", "would_now_pass", "by_agent")}, ensure_ascii=False))
