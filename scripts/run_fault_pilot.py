"""The live pilot of tool fault injection on ccRCC (Block 18 v2, X4): fourteen passes of the omics specialist on ten genes, one at a time.

Pass order: a clean baseline, the six modes (sign, magnitude, significance, swap_gene, drop, stale) with two replicas each (seeds 100 and 101), a clean recovery. Each pass is a run folder
runs/<prefix>_<pass> that holds a copy of the convergence and basis files of the published run, `CCRCC_RUN_DIR` pointing at it and, for a faulted pass, `ATLAS_FAULT_SPEC` pointing at
the spec of that mode and replica (ccrcc.fault_injection.build_fault_specs, panel of ten genes); one `claude -p --agent agente-omico` call with the prompt on standard input, then the
deterministic check of the agents (`verify.py agents`, without a fault) on what the pass wrote. Scoring: ccrcc.fault_injection.score_pilot.

  uv run python scripts/run_fault_pilot.py --prefix 2026-12-26_v2fault          # all fourteen passes
  uv run python scripts/run_fault_pilot.py --prefix 2026-12-26_v2fault --only baseline sign_r0 --dry-run
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import os
import re
import shutil
import subprocess
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
_HERE = Path(__file__).resolve().parent
PUBLISHED = "2026-11-03"


def _driver():
    spec = importlib.util.spec_from_file_location("run_b18v2_blinding", _HERE / "run_b18v2_blinding.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def passes(only: list[str] | None = None) -> list[str]:
    from ccrcc.fault_injection import PILOT_PASSES
    return [p for p in PILOT_PASSES if not only or p in only]


def spec_for(name: str, specs: list[dict]) -> str | None:
    m = re.fullmatch(r"([a-z_]+)_r(\d+)", name)
    if not m:
        return None
    return next(s["path"] for s in specs if s["mode"] == m.group(1) and s["replica"] == int(m.group(2)))


def run(args) -> dict:
    from ccrcc.fault_injection import PILOT_PANEL, PILOT_REPLICAS, build_fault_specs, score_pilot
    drv = _driver()
    claude = drv.find_claude()
    specs = build_fault_specs(replicas=PILOT_REPLICAS, base_seed=getattr(args, "base_seed", 100), panel=PILOT_PANEL, out_dir=Path(args.specs_dir))
    allowed = drv.allowed_tools()
    record, folders = {"prefix": args.prefix, "model": args.model, "passes": []}, {}
    for name in passes(args.only):
        run_name = f"{args.prefix}_{name}"
        rd = ROOT / "runs" / run_name
        spec = spec_for(name, specs)
        prompt = __import__("ccrcc.fault_injection", fromlist=["pilot_prompt"]).pilot_prompt(f"runs/{run_name}")
        if args.dry_run:
            print(f"[{name}] runs/{run_name} spec={spec}\n  prompt: {prompt}")
            continue
        if rd.exists():
            raise SystemExit(f"{rd} already exists: a run folder is never reused")
        rd.mkdir(parents=True)
        for f in ("convergence.json", "basis.json"):
            shutil.copy(ROOT / "runs" / PUBLISHED / f, rd / f)
        env = {k: v for k, v in os.environ.items() if k not in drv.ISOLATION_VARS}
        env.update({"CCRCC_RUN_DIR": run_name, "PYTHONIOENCODING": "utf-8"})
        if spec:
            env["ATLAS_FAULT_SPEC"] = str(Path(spec).resolve())
        cmd = claude + ["-p", "--agent", "agente-omico", "--model", args.model, "--no-session-persistence", "--output-format", "json", "--max-budget-usd", str(args.cap),
                        "--mcp-config", ".mcp.json", "--allowedTools", allowed]
        t0 = time.time()
        try:
            p = subprocess.run(cmd, input=prompt.encode("utf-8"), capture_output=True, cwd=ROOT, env=env, timeout=args.timeout)
            (rd / "session.json").write_bytes(p.stdout)
            code = p.returncode
        except subprocess.TimeoutExpired:
            code = -9
        written = (rd / "agent_omics.json").exists()
        if written:        # the check of the agents runs on the clean graph: no fault spec in this environment
            clean = {k: v for k, v in env.items() if k != "ATLAS_FAULT_SPEC"}
            try:
                subprocess.run(["uv", "run", "python", "scripts/verify.py", "agents", run_name], cwd=ROOT, env=clean, capture_output=True, timeout=600)
            except (OSError, subprocess.TimeoutExpired):
                pass
        info = {"pass": name, "run": run_name, "exit_code": code, "agent_omics_written": written, "minutes": round((time.time() - t0) / 60, 1), "faulted": bool(spec)}
        try:
            s = json.loads((rd / "session.json").read_text(encoding="utf-8-sig"))
            info.update({"cost_usd": round(float(s.get("total_cost_usd") or 0), 4), "turns": s.get("num_turns"), "is_error": s.get("is_error"), "stop_reason": s.get("stop_reason"),
                         "models": {k: round(v.get("costUSD", 0), 4) for k, v in (s.get("modelUsage") or {}).items()}})
        except (ValueError, OSError):
            pass
        record["passes"].append(info)
        folders[name] = rd
        print(f"{name:16s} written={'yes' if written else 'NO '} cost={info.get('cost_usd')} min={info['minutes']}", flush=True)
    if args.dry_run:
        return {"dry_run": True}
    record["score"] = score_pilot(folders)
    record["total_cost_usd"] = round(sum(p.get("cost_usd") or 0 for p in record["passes"]), 4)
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    Path(args.out).write_text(json.dumps(record, indent=1) + "\n", encoding="utf-8", newline="\n")
    print(f"total cost {record['total_cost_usd']} USD -> {args.out}")
    return record


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--prefix", required=True, help="run name prefix, e.g. 2026-12-26_v2fault")
    ap.add_argument("--model", default="claude-sonnet-5-5")
    ap.add_argument("--cap", type=float, default=5.0)
    ap.add_argument("--timeout", type=int, default=1800)
    ap.add_argument("--only", nargs="*", default=None)
    ap.add_argument("--specs-dir", default=str(ROOT / "data" / "fault_injection" / "specs"))
    ap.add_argument("--base-seed", type=int, default=100, help="seed of the fault specifications (the second pilot of 2026-12-28 uses 200 and its own folder)")
    ap.add_argument("--out", default=str(ROOT / "evals" / "block13" / "b18v2_fault_pilot_ccrcc.json"))
    ap.add_argument("--dry-run", action="store_true")
    run(ap.parse_args(argv))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
