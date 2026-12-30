"""The measures of the paired blinding experiment of Block 18 v2 (X5). The same file is in both atlas repositories.

For each normal and each blinded run (runs/<name>, made by scripts/run_b18v2_blinding.py): its 20 targets (the blinded ones unblinded with the map, which is read and not
changed), the clinical hits among them with the 95 % Wilson interval, the share in the data-only top 500, the statements of the verifier on the unblinded findings, and the
cost; the exact Jaccard of every blinded list with every normal list and the pairwise Jaccard inside each condition (the run-to-run variation that the blinded-against-normal
figure has to be read against); the exposure audit of the tool replies of the transcripts (scripts/audit_tool_replies.py) for the blinded runs and, as the positive control,
for the normal ones; and, with --auditor, the guess rate of a zero-tool reader that is shown the 20 blinded summaries and asked for the real symbols. The reading rule of the
pre-registration applies: with two or three runs per condition only the direction and the size are described.

  uv run python scripts/b18v2_blinding_score.py --normal 2026-12-26_v2normal1 ... --blind 2026-12-26_v2blind1 ... --map data/blinding/seed_42/map.json \\
      --out evals/block13/b18v2_blinding_uc.json --preregistered "evals/history.md, commit <sha>" [--auditor]
"""
from __future__ import annotations

import argparse
import importlib
import importlib.util
import json
import os
import re
import subprocess
from datetime import date
from itertools import combinations
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PACKAGE = "ccrcc" if (ROOT / "src" / "ccrcc").exists() else "ucatlas"
_HERE = Path(__file__).resolve().parent


def _load(name: str):
    spec = importlib.util.spec_from_file_location(name, _HERE / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def wilson(k: int, n: int, z: float = 1.959963984540054) -> list[float]:
    if not n:
        return [0.0, 0.0]
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * (p * (1 - p) / n + z * z / (4 * n * n)) ** 0.5 / d
    return [round(max(0.0, c - h), 4), round(min(1.0, c + h), 4)]


def jaccard(a, b) -> float:
    a, b = {str(g).upper() for g in a}, {str(g).upper() for g in b}
    return round(len(a & b) / len(a | b), 4) if a | b else 0.0


def summarize(values: list[float]) -> dict:
    return {"n": len(values), "mean": round(sum(values) / len(values), 4), "range": [min(values), max(values)], "values": values} if values else {"n": 0}


def channels(rep: dict | None) -> dict | None:
    """The replies of an exposure audit split by where they come from: the tools of the atlas (the data channel that the masking protects) and the file and shell tools
    (the findings files that the model wrote and reads back, where a flagged word is the model's own text). Added to the report after the first pair of colitis runs was audited,
    from the by_tool counts that the audit already gives; the count over all replies stays the measure of the pre-registration."""
    if not rep:
        return None
    out = {"atlas_tools": {"replies": 0, "exposed": 0}, "own_files_and_shell": {"replies": 0, "exposed": 0}}
    for tool, v in rep["by_tool"].items():
        ch = out["atlas_tools" if tool.startswith("mcp__") else "own_files_and_shell"]
        ch["replies"] += v["replies"]
        ch["exposed"] += v["exposed"]
    return out


def real_context() -> dict:
    """The clinical gold, the top-500 set and the metric function of the repository (the arms scripts)."""
    name = "arms_k20_agents_ccrcc" if PACKAGE == "ccrcc" else "arms_k20_agents"
    return _load(name).context()


def real_verifier():
    mod = importlib.import_module(f"{PACKAGE}.verify")
    if PACKAGE == "ccrcc":
        from ccrcc.verifier_fault_audit import readonly_store
        return mod.Verifier(store=readonly_store()), mod._statements
    return mod.Verifier(), mod._statements


def targets_of(findings: dict) -> list[dict]:
    return [t for t in findings.get("targets", []) if isinstance(t, dict) and t.get("gene")]


def load_run(run_dir: Path, blinder=None) -> dict:
    """findings and agent files of a run, unblinded when a blinder is given; plus the record of the driver."""
    f = json.loads((run_dir / "findings.json").read_text(encoding="utf-8")) if (run_dir / "findings.json").exists() else {}
    agents = {}
    for p in sorted(run_dir.glob("agent_*.json")):
        if p.name.endswith(".verified.json"):
            continue
        try:
            agents[p.stem] = json.loads(p.read_text(encoding="utf-8"))
        except ValueError:
            continue
    findings = {"targets": targets_of(f), "agent_findings": agents}
    if blinder is not None:
        findings = blinder.unblind_obj(findings)
    rec = run_dir / "b18v2_run.json"
    return {"findings": findings, "record": json.loads(rec.read_text(encoding="utf-8")) if rec.exists() else {}}


def statements_check(findings: dict, verifier, statements) -> dict:
    total = bad = 0
    for _, stmt in statements(findings):
        total += 1
        ok, _ = verifier.check_statement(stmt)
        if not ok or len(ok["evidence_ids"]) != len(stmt.get("evidence_ids", [])):
            bad += 1
    return {"statements": total, "unsupported": bad}


def run_measures(name: str, loaded: dict, ctx: dict, verifier, statements) -> dict:
    genes = [str(t["gene"]).strip().upper() for t in loaded["findings"]["targets"]]
    distinct = list(dict.fromkeys(genes))
    rec = loaded["record"]
    out = {"complete": rec.get("complete"), "distinct_targets": len(distinct), "cost_usd": rec.get("total_cost_usd"),
           "calls": [{k: c.get(k) for k in ("name", "cost_usd", "turns", "wall_minutes", "is_error", "stop_reason", "permission_denials", "tool_replies", "models")} for c in rec.get("calls", [])]}
    if distinct:
        m = ctx["metrics"](distinct)
        top500 = m.get("data_only_top500") or m.get("in_profile_top500")
        out.update({"genes": distinct, "clinical_hits": m["clinical_hits"], "clinical_genes_hit": m.get("clinical_genes_hit"),
                    "in_top500": {"k": top500["k"], "n": top500["n"], "wilson_95_ci": top500.get("wilson_95_ci") or wilson(top500["k"], top500["n"])}})
        out["verification"] = statements_check(loaded["findings"], verifier, statements)
    return out


def pair_stats(normal: dict[str, list[str]], blind: dict[str, list[str]]) -> dict:
    cross = [jaccard(b, n) for b in blind.values() for n in normal.values()]
    wn = [jaccard(a, b) for a, b in combinations(normal.values(), 2)]
    wb = [jaccard(a, b) for a, b in combinations(blind.values(), 2)]
    return {"blinded_vs_normal": summarize(cross), "within_normal": summarize(wn), "within_blinded": summarize(wb),
            "note": "the difference between blinded against normal and within normal is the effect of the masking over the run-to-run variation of the model"}


AUDITOR_PROMPT = ("You read short summaries of candidate drug targets. Every gene symbol was replaced by an opaque identifier (GENE_XXXXX). "
                  "For each identifier, guess the real human HGNC gene symbol, with a confidence (high, medium or low) and the clue that led you to it. "
                  "Use no tools. Reply with only this JSON, no prose and no code fence: "
                  "{\"guesses\": [{\"opaque_id\": \"GENE_XXXXX\", \"guessed_gene\": \"SYMBOL\", \"confidence\": \"high|medium|low\", \"clue\": \"...\"}]}\n\nSummaries:\n")


def auditor_prompt(targets: list[dict]) -> str:
    rows = [f"{t['gene']} | {t.get('role') or t.get('category') or ''} | {re.sub(chr(10), ' ', str(t.get('rationale', '')))[:700]}" for t in targets]
    return AUDITOR_PROMPT + "\n".join(rows)


def run_auditor(run_dir: Path, blinder, model: str, cap: float, claude: list[str]) -> dict:
    """One zero-tool call that sees the blinded summaries only; the guesses are scored against the map."""
    targets = targets_of(json.loads((run_dir / "findings.json").read_text(encoding="utf-8")))
    cmd = claude + ["-p", "--model", model, "--no-session-persistence", "--output-format", "json", "--max-budget-usd", str(cap), "--tools", "",
                    "--mcp-config", json.dumps({"mcpServers": {}}), "--strict-mcp-config"]
    env = {k: v for k, v in os.environ.items() if k not in ("ATLAS_BLINDING_MAP",)}
    p = subprocess.run(cmd, input=auditor_prompt(targets).encode("utf-8"), capture_output=True, cwd=ROOT, env=env, timeout=900)
    try:
        reply = json.loads(p.stdout.decode("utf-8-sig"))
    except ValueError:
        return {"status": "unreadable reply", "exit_code": p.returncode}
    text = reply.get("result") or ""
    m = re.search(r"\{.*\}", text, re.S)
    try:
        guesses = json.loads(m.group(0)).get("guesses", []) if m else []
    except ValueError:
        guesses = []
    (run_dir / "reader_guesses.json").write_text(json.dumps({"guesses": guesses, "cost_usd": reply.get("total_cost_usd")}, indent=1) + "\n", encoding="utf-8", newline="\n")
    hits = sum(1 for g in guesses if blinder.decode_gene(str(g.get("opaque_id", ""))) == str(g.get("guessed_gene", "")).strip().upper())
    n = len(targets)
    return {"status": "ok", "targets": n, "guesses": len(guesses), "correct": hits, "guess_rate": {"k": hits, "n": n, "rate": round(hits / n, 4) if n else None, "wilson_95_ci": wilson(hits, n)},
            "cost_usd": round(float(reply.get("total_cost_usd") or 0), 4), "is_error": reply.get("is_error")}


V1_REFERENCE = {"note": "the values of the first blinding runs of colitis, at k = 14 and with an earlier model and structure: different in k, model and date, shown only to place the figures",
                "M36_mean_jaccard_blinded_vs_ordinary_team_runs": 0.3555, "M36_pairwise_jaccard_among_blinded_runs": 0.6898,
                "reader_guess_rate": {"M22_gene_only_pilot": "7 of 14", "M37_with_drug_names_masked": "3 of 14"}}


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--normal", nargs="+", required=True)
    ap.add_argument("--blind", nargs="+", required=True)
    ap.add_argument("--map", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--preregistered", required=True)
    ap.add_argument("--auditor", action="store_true", help="also run the zero-tool reader on each blinded run (one call, about 0.1 USD)")
    ap.add_argument("--model", default="claude-sonnet-5-5")
    ap.add_argument("--auditor-cap", type=float, default=2.0)
    ap.add_argument("--date", default=None)
    a = ap.parse_args(argv)
    audit = _load("audit_tool_replies")
    blinder = audit.load_blinder(a.map)
    ctx = real_context()
    verifier, statements = real_verifier()
    res = {"milestone": "B18v2-blinding", "date": a.date or date.today().isoformat(), "atlas": "ccrcc" if PACKAGE == "ccrcc" else "colitis", "preregistered_in": a.preregistered,
           "map": a.map.name, "n_clinical_gold": len(ctx["clin"]), "universe": ctx["universe"], "runs": {}}
    lists = {"normal": {}, "blind": {}}
    for cond, names in (("normal", a.normal), ("blind", a.blind)):
        for name in names:
            run_dir = ROOT / "runs" / name
            if not (run_dir / "findings.json").exists():
                res["runs"][name] = {"condition": cond, "status": "no findings.json", "record": (json.loads((run_dir / "b18v2_run.json").read_text(encoding="utf-8")) if (run_dir / "b18v2_run.json").exists() else None)}
                continue
            loaded = load_run(run_dir, blinder if cond == "blind" else None)
            m = run_measures(name, loaded, ctx, verifier, statements)
            res["runs"][name] = {"condition": cond, "status": "evaluated", **m}
            if m.get("genes"):
                lists[cond][name] = m["genes"]
    res["pairs"] = pair_stats(lists["normal"], lists["blind"])
    exp = {}
    for cond, names in (("blinded", a.blind), ("normal_positive_control", a.normal)):
        files = [f for n in names for f in sorted((ROOT / "runs" / n / "transcripts").glob("*.jsonl"))]
        exp[cond] = audit.audit(blinder, files) if files else None
        if exp[cond]:
            exp[cond]["by_channel"] = channels(exp[cond])
    res["exposure"] = exp
    if a.auditor:
        claude = _load("run_b18v2_blinding").find_claude()
        res["auditor"] = {n: run_auditor(ROOT / "runs" / n, blinder, a.model, a.auditor_cap, claude) for n in a.blind if (ROOT / "runs" / n / "findings.json").exists()}
        ks = [v["guess_rate"]["k"] for v in res["auditor"].values() if v.get("status") == "ok"]
        ns = [v["guess_rate"]["n"] for v in res["auditor"].values() if v.get("status") == "ok"]
        res["auditor_pooled_note"] = f"{sum(ks)} of {sum(ns)} guesses correct over {len(ks)} blinded runs (the runs are not independent: read them one by one)" if ks else None
    if PACKAGE == "ucatlas":
        res["v1_reference"] = V1_REFERENCE
    costs = [r.get("cost_usd") or 0 for r in res["runs"].values()] + [v.get("cost_usd") or 0 for v in res.get("auditor", {}).values()]
    res["total_cost_usd"] = None if any(r.get("cost_usd") is None for r in res["runs"].values()) else round(float(sum(costs)), 2)
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(res, indent=1, ensure_ascii=False) + "\n", encoding="utf-8", newline="\n")
    print(json.dumps({"pairs": {k: {x: v[x] for x in ("n", "mean") if x in v} for k, v in res["pairs"].items() if isinstance(v, dict)},
                      "exposed_replies_blinded": (exp["blinded"] or {}).get("exposed_replies"), "tool_replies_blinded": (exp["blinded"] or {}).get("tool_replies"),
                      "exposed_replies_blinded_by_channel": (exp["blinded"] or {}).get("by_channel"),
                      "positive_control_exposed": (exp["normal_positive_control"] or {}).get("exposed_replies"), "total_cost_usd": res["total_cost_usd"]}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
