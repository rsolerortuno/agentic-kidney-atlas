"""Where the claims that the final reading check flags come from, and how many the repair loops had already removed (post hoc, no model call).

  uv run python scripts/analyse_flagged_claims.py evals/claim_check.json 2026-12-28 --out evals/block13/b18v2_flagged_claims_ccrcc.json

Input: the summary of the reading check (`claim_check.py summarize`) and the run folder. For each place (a specialist, the narrative, the decision statements) it counts the flagged claims and
sorts the reader's reasons into a few kinds; from the run's `revisions_*.json` it counts the claims that were flagged at the first loop (before the specialists and the orchestrator repaired them).
The same file is in both atlas repositories."""
from __future__ import annotations

import argparse
import collections
import glob
import json
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
KINDS = (("the cited records do not state it", r"no cited record|not stated|no record|is not in|does not (state|say|contain)|not recorded|states? no"),
         ("background knowledge, no record cited", r"background|general knowledge|not cited|no .{0,40}cited"),
         ("a comparison or a ranking beyond the record", r"compar|higher|lower|exceeds|more than|stronger|highest|strongest|ranks?\b"))


def place(loc: str) -> str:
    if loc.startswith("agent_findings."):
        return loc.split(".")[0] + "." + loc.split(".")[1].split("[")[0]
    if loc.startswith("narrative.sections."):
        return "narrative.sections"
    return loc.split(".")[0] if not loc.startswith("targets.") else "targets"


def analyse(summary: Path, run: str) -> dict:
    s = json.loads(summary.read_text(encoding="utf-8"))
    by_place, by_kind, n = collections.Counter(), collections.Counter(), 0
    for loc, claims in s["flagged"].items():
        for c in claims:
            n += 1
            by_place[place(loc)] += 1
            reason = c.get("reason", "").lower()
            by_kind[next((k for k, rx in KINDS if re.search(rx, reason)), "other")] += 1
    first = {}
    for f in sorted(glob.glob(str(ROOT / "runs" / run / "revisions_*.json"))):
        x = json.loads(Path(f).read_text(encoding="utf-8-sig"))
        name = Path(f).stem.replace("revisions_", "")
        if "claims_to_fix" in x:
            first[name] = sum(len(i["claims"]) for i in x["claims_to_fix"])
        elif name == "narrative":
            first[name] = sum(len(v["claims"]) for v in x.values())
    return {"label": "post hoc analysis, no model call", "run": run, "summary": summary.name, "claims": s.get("claims"), "flagged": n, "contradicted": s.get("claims_contradicted"),
            "not_in_evidence": s.get("claims_not_in_evidence"), "flagged_by_place": dict(by_place), "flagged_by_reason": dict(by_kind),
            "flagged_at_the_first_loop": first, "flagged_at_the_first_loop_total": sum(first.values())}


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("summary", type=Path)
    ap.add_argument("run")
    ap.add_argument("--out", type=Path, default=None)
    a = ap.parse_args()
    res = analyse(a.summary, a.run)
    if a.out:
        a.out.write_text(json.dumps(res, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps({k: res[k] for k in ("run", "claims", "flagged", "flagged_by_place", "flagged_by_reason", "flagged_at_the_first_loop_total")}, ensure_ascii=False))
