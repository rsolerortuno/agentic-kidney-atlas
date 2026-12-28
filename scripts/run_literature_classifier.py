"""Runs the literature classifier on the batches of one set, one call at a time (Block 18 v2, L1; ccRCC repository).

For each batch data/literature/lists/<set>/batches/batch_NNN.jsonl that has no classified/batch_NNN.jsonl yet: one `claude -p --agent clasificador-literatura` call with the prompt on
standard input, tools Read and Write only, a spending cap per call, and a line in classified/_calls.jsonl (cost, turns, minutes, models, whether the output exists). A call that wrote no
output is repeated once and both attempts stay in the log; three batches in a row that fail stop the run. Nothing is rephrased and no output is written by hand. `--retest` classifies the
100 records of the test-retest sample (data/literature/lists/retest/) into retest/classified/.

  uv run python scripts/run_literature_classifier.py shortlist
  uv run python scripts/run_literature_classifier.py --retest
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import os
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
_HERE = Path(__file__).resolve().parent


def _driver():
    spec = importlib.util.spec_from_file_location("run_b18v2_blinding", _HERE / "run_b18v2_blinding.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def batches_of(base: Path) -> list[Path]:
    return sorted((base / "batches").glob("batch_[0-9]*.jsonl"))


def classify(base: Path, model: str, cap: float, timeout: int = 1200, limit: int | None = None) -> dict:
    drv = _driver()
    claude = drv.find_claude()
    out_dir = base / "classified"
    out_dir.mkdir(parents=True, exist_ok=True)
    log = out_dir / "_calls.jsonl"
    env = {k: v for k, v in os.environ.items() if k not in drv.ISOLATION_VARS}
    env["PYTHONIOENCODING"] = "utf-8"
    todo = [b for b in batches_of(base) if not (out_dir / b.name).exists()]
    if limit is not None:
        todo = todo[:limit]
    done = failed = streak = 0
    for b in todo:
        out = out_dir / b.name
        rel = lambda p: p.resolve().relative_to(ROOT).as_posix()
        prompt = f"Classify the records of {rel(b)} following your instructions and write the result to {rel(out)}."
        cmd = claude + ["-p", "--agent", "clasificador-literatura", "--model", model, "--no-session-persistence", "--output-format", "json", "--max-budget-usd", str(cap),
                        "--allowedTools", "Read,Write"]
        for attempt in (1, 2):
            t0 = time.time()
            try:
                p = subprocess.run(cmd, input=prompt.encode("utf-8"), capture_output=True, cwd=ROOT, env=env, timeout=timeout)
                reply = json.loads(p.stdout.decode("utf-8-sig") or "{}")
                code = p.returncode
            except (subprocess.TimeoutExpired, ValueError):
                reply, code = {}, -9
            ok = out.exists()
            with open(log, "a", encoding="utf-8", newline="\n") as fh:
                fh.write(json.dumps({"batch": b.name, "attempt": attempt, "exit_code": code, "output_exists": ok, "cost_usd": round(float(reply.get("total_cost_usd") or 0), 4),
                                     "turns": reply.get("num_turns"), "minutes": round((time.time() - t0) / 60, 2), "is_error": reply.get("is_error"), "stop_reason": reply.get("stop_reason"),
                                     "models": {k: round(v.get("costUSD", 0), 4) for k, v in (reply.get("modelUsage") or {}).items()}}) + "\n")
            print(f"{b.name} attempt {attempt}: output={'yes' if ok else 'NO'} cost={reply.get('total_cost_usd')}", flush=True)
            if ok:
                break
        if out.exists():
            done += 1
            streak = 0
        else:
            failed += 1
            streak += 1
            if streak >= 3:
                print("three batches in a row failed: stopping", flush=True)
                break
    return {"batches": len(batches_of(base)), "classified_now": done, "failed_now": failed, "remaining": len([b for b in batches_of(base) if not (out_dir / b.name).exists()])}


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("which", nargs="?", choices=("shortlist", "known", "repurposing"))
    ap.add_argument("--retest", action="store_true")
    ap.add_argument("--model", default="claude-sonnet-5-5")
    ap.add_argument("--cap", type=float, default=2.0, help="--max-budget-usd of each call")
    ap.add_argument("--limit", type=int, default=None, help="only the first N batches still to do (a smoke test)")
    a = ap.parse_args(argv)
    if a.retest:
        base = ROOT / "data" / "literature" / "lists" / "retest"
    elif a.which:
        base = ROOT / "data" / "literature" / "lists" / a.which
    else:
        ap.error("name a set or give --retest")
    res = classify(base, a.model, a.cap, limit=a.limit)
    print(json.dumps(res))
    return 0 if not res["failed_now"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
