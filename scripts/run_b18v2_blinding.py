"""One paired run of the blinding experiment of Block 18 v2 (X5): five numerical specialists one after another, then a synthesis call. The same file is in both atlas repositories.

The two conditions use the same model, the same prompts and this same driver; the blinded one sets ATLAS_BLINDING_MAP (the scrubber then masks every gene symbol in the reply of every
MCP tool) and says so in the prompts. Each call is `claude -p` with the prompt on standard input, one call at a time, with `--output-format stream-json --verbose` so that the
transcript keeps every tool reply (runs/<run>/transcripts/, outside git): scripts/audit_tool_replies.py reads them. The prompts are those of the launcher of M22 and M36
(`ucatlas.blinding.write_claude_launch_script`), with the file names of the agents and the synthesis at k = 20.

  uv run python scripts/run_b18v2_blinding.py --run 2026-12-26_v2normal1 --condition normal
  uv run python scripts/run_b18v2_blinding.py --run 2026-12-26_v2blind1 --condition blinded --map data/blinding/seed_42/map.json
  --dry-run prints the calls and starts none. A run folder is never reused. The literature agent is left out of both conditions (verbatim abstract quotes name the gene).
"""
from __future__ import annotations

import argparse
import glob
import json
import os
import re
import shutil
import subprocess
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PACKAGE = "ccrcc" if (ROOT / "src" / "ccrcc").exists() else "ucatlas"
SPECIALISTS = {"ccrcc": ["omics-agent", "cell-agent", "pathway-agent", "external-agent", "applied-agent"],
               "ucatlas": ["omics-agent", "cell-agent", "pathway-agent", "external-agent", "applied-agent"]}[PACKAGE]
ISOLATION_VARS = ("ATLAS_RUN_DIR", "CCRCC_RUN_DIR", "ATLAS_TARGET_RULE", "ATLAS_FAULT_SPEC", "ATLAS_BLINDING_MAP")
DEFAULT_MAP = ROOT / "data" / "blinding" / "seed_42" / "map.json"
K = 20
RUN_NAME = re.compile(r"^\d{4}-\d{2}-\d{2}_[A-Za-z0-9]+$")
NO_MCP = json.dumps({"mcpServers": {}})


def find_claude() -> list[str]:
    """The command that starts Claude Code: $B18V2_CLAUDE (a test double), the one on PATH, else the newest desktop-app install."""
    override = os.environ.get("B18V2_CLAUDE")
    if override:
        return [sys.executable, override] if override.endswith(".py") else [override]
    found = shutil.which("claude")
    if not found:
        pat = os.path.join(os.environ.get("LOCALAPPDATA", ""), "Claude-Data", "*", "claude-code", "*", "*", "claude.exe")
        hits = sorted(glob.glob(pat), key=os.path.getmtime, reverse=True)
        found = hits[0] if hits else None
    if not found:
        raise SystemExit("Claude Code CLI not found")
    return [found]


def agent_output(agent: str) -> str:
    """The file an agent writes, from its own definition ("Writes agent_expression.json")."""
    path = ROOT / ".claude" / "agents" / f"{agent}.md"
    if not path.exists():
        raise SystemExit(f"{agent}: no agent definition in .claude/agents")
    text = path.read_text(encoding="utf-8-sig")
    m = re.search(r"Writes (agent_\w+\.json)", text.split("\n---", 2)[0] if text.startswith("---") else text)
    if not m:
        raise SystemExit(f"{agent}: no 'Writes agent_*.json' in its description")
    return m.group(1)


def allowed_tools() -> str:
    """Every MCP server of .mcp.json (a specialist keeps the tools of its own front matter), and Read and Write."""
    servers = json.loads((ROOT / ".mcp.json").read_text(encoding="utf-8-sig"))["mcpServers"]
    return ",".join([f"mcp__{k}" for k in servers] + ["Read", "Write"])


def specialist_prompt(agent: str, run_dir: str, out_file: str, blinded: bool) -> str:
    if blinded:
        return (f"Run specialist {agent} for blinded run {run_dir}. Every gene symbol is an opaque ID (GENE_XXXXX); "
                f"cite real EV:... IDs verbatim and write findings to {run_dir}/{out_file}.")
    return f"Run specialist {agent} for run {run_dir}. Cite real EV:... IDs verbatim and write findings to {run_dir}/{out_file}."


def synthesis_prompt(run_dir: str, files: list[str], blinded: bool) -> str:
    """The synthesis session has Read and Write only and cannot list a folder (the smoke test of 2026-12-27 failed on it), so the prompt names every specialist file."""
    gene_note = " Every gene is GENE_XXXXX." if blinded else ""
    listed = ", ".join(f"{run_dir}/{f}" for f in files)
    return (f"Synthesize the {len(files)} specialist files {listed} into one JSON file. Write JSON with one key, \"targets\": a list of exactly {K} distinct genes, "
            f"the candidate therapeutic targets and biomarkers with the strongest convergent evidence, in your order of priority. Each item: "
            f"{{\"gene\": symbol, \"role\": \"target\" or \"biomarker\" or \"target_and_biomarker\", \"rationale\": one or two sentences, "
            f"\"evidence_ids\": [EV ids copied from the specialist files]}}. Use only those files (no filesystem search outside {run_dir}, no literature search).{gene_note} "
            f"Write the result to {run_dir}/findings.json.")


def result_of(transcript: Path) -> dict:
    """The closing `result` event of a stream-json transcript, and the number of tool replies it holds."""
    result, replies = {}, 0
    for line in transcript.read_text(encoding="utf-8-sig", errors="replace").splitlines():
        try:
            ev = json.loads(line)
        except ValueError:
            continue
        if ev.get("type") == "result":
            result = ev
        msg = ev.get("message")
        if isinstance(msg, dict) and isinstance(msg.get("content"), list):
            replies += sum(1 for b in msg["content"] if isinstance(b, dict) and b.get("type") == "tool_result")
    return {"cost_usd": round(float(result.get("total_cost_usd", 0) or 0), 4), "turns": result.get("num_turns"), "minutes": round((result.get("duration_ms") or 0) / 60000, 1),
            "is_error": result.get("is_error"), "stop_reason": result.get("stop_reason"), "subtype": result.get("subtype"),
            "models": {k: round(v.get("costUSD", 0), 4) for k, v in (result.get("modelUsage") or {}).items()},
            "permission_denials": len(result.get("permission_denials") or []), "tool_replies": replies, "has_result": bool(result)}


def call(cmd: list[str], prompt: str, transcript: Path, env: dict, timeout: int) -> int:
    with open(transcript, "wb") as out, open(transcript.with_suffix(".stderr.txt"), "wb") as err:
        p = subprocess.run(cmd, input=prompt.encode("utf-8"), stdout=out, stderr=err, cwd=ROOT, env=env, timeout=timeout)
    return p.returncode


def run(args) -> dict:
    if not RUN_NAME.match(args.run):
        raise SystemExit(f"run name must look like 2026-12-26_name, got {args.run!r}")
    run_dir = ROOT / "runs" / args.run
    rd = f"runs/{args.run}"
    blinded = args.condition == "blinded"
    map_path = (Path(args.map) if Path(args.map).is_absolute() else ROOT / args.map).resolve() if blinded else None
    if blinded and not map_path.exists():
        raise SystemExit(f"blinding map not found: {map_path}")
    claude = find_claude()
    env = {k: v for k, v in os.environ.items() if k not in ISOLATION_VARS}
    env["PYTHONIOENCODING"] = "utf-8"
    if blinded:
        env["ATLAS_BLINDING_MAP"] = str(map_path)
    base = claude + ["-p", "--model", args.model, "--no-session-persistence", "--output-format", "stream-json", "--verbose", "--max-budget-usd", str(args.cap)]
    plan = []
    for agent in args.agents:
        out_file = agent_output(agent)
        plan.append({"name": agent, "output": out_file, "prompt": specialist_prompt(agent, rd, out_file, blinded),
                     "cmd": base + ["--agent", agent, "--mcp-config", ".mcp.json", "--allowedTools", allowed_tools()]})
    plan.append({"name": "synthesis", "output": "findings.json", "prompt": synthesis_prompt(rd, [agent_output(x) for x in args.agents], blinded),
                 "cmd": base + ["--tools", "Read,Write", "--mcp-config", NO_MCP, "--strict-mcp-config", "--allowedTools", "Read,Write"]})
    if args.dry_run:
        for c in plan:
            print(f"[{c['name']}] -> {rd}/{c['output']}\n  cmd: {' '.join(c['cmd'][len(claude):][:14])} ...\n  prompt: {c['prompt']}")
        return {"dry_run": True, "calls": len(plan)}
    if run_dir.exists():
        raise SystemExit(f"{run_dir} already exists: a run folder is never reused")
    (run_dir / "transcripts").mkdir(parents=True)
    graph = ROOT / "data" / "graph" / "kg.sqlite"
    import hashlib
    sha = lambda: hashlib.sha256(graph.read_bytes()).hexdigest().upper() if graph.exists() else None
    graph_before = sha()
    record = {"run": args.run, "condition": args.condition, "package": PACKAGE, "model": args.model, "map": None if map_path is None else map_path.name,
              "started_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"), "calls": []}
    complete = True
    for c in plan:
        t0 = time.time()
        tr = run_dir / "transcripts" / f"{c['name']}.jsonl"
        try:
            code = call(c["cmd"], c["prompt"], tr, env, args.timeout)
        except subprocess.TimeoutExpired:
            code = -9
        info = {"name": c["name"], "output": c["output"], "exit_code": code, "output_exists": (run_dir / c["output"]).exists(),
                "wall_minutes": round((time.time() - t0) / 60, 1), **result_of(tr)}
        record["calls"].append(info)
        print(f"{c['name']:18s} exit={code} output={'yes' if info['output_exists'] else 'NO '} cost={info['cost_usd']} turns={info['turns']} min={info['wall_minutes']}", flush=True)
        if not info["output_exists"]:
            complete = False
            break
    n_targets = None
    fp = run_dir / "findings.json"
    if fp.exists():
        try:
            targets = json.loads(fp.read_text(encoding="utf-8")).get("targets") or []
            genes = [str(t.get("gene", "")).strip().upper() for t in targets if isinstance(t, dict)]
            n_targets = len(set(g for g in genes if g))
        except ValueError:
            n_targets = None
    record.update({"finished_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"), "distinct_targets": n_targets,
                   "complete": bool(complete and n_targets == K), "total_cost_usd": None if any(c["cost_usd"] is None for c in record["calls"]) else round(sum(c["cost_usd"] for c in record["calls"]), 4),
                   "graph_unchanged": graph_before == sha()})
    (run_dir / "b18v2_run.json").write_text(json.dumps(record, indent=1) + "\n", encoding="utf-8", newline="\n")
    print(f"complete={record['complete']} distinct_targets={n_targets} cost={record['total_cost_usd']} graph_unchanged={record['graph_unchanged']}")
    return record


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--run", required=True)
    ap.add_argument("--condition", choices=("normal", "blinded"), required=True)
    ap.add_argument("--map", default=str(DEFAULT_MAP), help="the blinding map (read only); blinded runs only")
    ap.add_argument("--model", default="claude-sonnet-5-5")
    ap.add_argument("--cap", type=float, default=5.0, help="--max-budget-usd of each call")
    ap.add_argument("--agents", nargs="+", default=SPECIALISTS)
    ap.add_argument("--timeout", type=int, default=2400, help="seconds per call")
    ap.add_argument("--dry-run", action="store_true")
    rec = run(ap.parse_args(argv))
    return 0 if rec.get("dry_run") or rec.get("complete") else 1


if __name__ == "__main__":
    raise SystemExit(main())
