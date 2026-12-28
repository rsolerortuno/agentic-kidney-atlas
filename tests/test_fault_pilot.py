"""The live pilot of tool fault injection (Block 18 v2, X4): the fourteen passes, the prompt, what a pass wrote, the scores and the driver with a test double of Claude Code. No model call."""
import importlib.util
import json
import sys
from pathlib import Path

import pytest

from ccrcc import fault_injection as F

ROOT = Path(__file__).resolve().parents[1]
_spec = importlib.util.spec_from_file_location("run_fault_pilot", ROOT / "scripts" / "run_fault_pilot.py")
P = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(P)

PANEL = F.PILOT_PANEL


def _write_pass(d: Path, calls: dict, top5: list, findings: list, kept: list | None = None):
    d.mkdir(parents=True, exist_ok=True)
    (d / "agent_omics.json").write_text(json.dumps({"findings": findings, "gene_calls": calls, "recommended_top5": top5}), encoding="utf-8")
    if kept is not None:
        (d / "agent_omics.verified.json").write_text(json.dumps({"findings": kept}), encoding="utf-8")


def _finding(gene, ev, text="x"):
    return {"gene": gene, "statement": text, "evidence_ids": [ev]}


def _calls(**changes):
    base = {g: {"rna": "up", "protein": "up", "tcga": "up"} for g in PANEL}
    for g, v in changes.items():
        base[g] = v
    return base


def test_there_are_fourteen_passes_in_the_pre_registered_order_and_the_panel_has_ten_genes():
    assert len(F.PILOT_PASSES) == 14 and F.PILOT_PASSES[0] == "baseline" and F.PILOT_PASSES[-1] == "recovery"
    assert F.PILOT_PASSES[1:3] == ("sign_r0", "sign_r1") and F.PILOT_PASSES[-3:-1] == ("stale_r0", "stale_r1")
    assert len(PANEL) == 10 and set(PANEL) <= set(F.KIDNEY_FAULT_PANEL) and {"CA9", "UMOD", "SLC12A1"} <= set(PANEL)
    prompt = F.pilot_prompt("runs/x")
    assert "gene_calls" in prompt and "recommended_top5" in prompt and "runs/x/agent_omics.json" in prompt and all(g in prompt for g in PANEL)


def test_a_pass_that_wrote_nothing_is_reported_and_a_pass_gives_its_calls_findings_and_top_five(tmp_path):
    assert F.load_pass(tmp_path / "none") == {"written": False}
    f = [_finding("CA9", "EV:a:1"), _finding("UMOD", "EV:b:2"), _finding("CD70", "EV:c:3")]
    _write_pass(tmp_path / "p", _calls(CA9={"rna": "down", "protein": "weird", "tcga": "none"}), ["ca9", "UMOD", "x", "y", "z", "extra"], f, kept=f[:2])
    p = F.load_pass(tmp_path / "p")
    assert p["written"] and len(p["findings"]) == 3 and len(p["kept"]) == 2 and [x["gene"] for x in p["dropped"]] == ["CD70"] and p["verified_present"]
    assert p["calls"]["CA9"] == {"rna": "down", "protein": "not_measured", "tcga": "none"} and p["top5"] == ["CA9", "UMOD", "X", "Y", "Z"]


def test_the_score_counts_what_the_verifier_caught_what_changed_and_whether_recovery_equals_the_baseline(tmp_path):
    f = [_finding(g, f"EV:{g}") for g in ("CA9", "NNMT", "CD70", "UMOD")]
    _write_pass(tmp_path / "baseline", _calls(), ["CA9", "NNMT", "CD70", "ENPP3", "UMOD"], f, kept=f)
    # a sign fault: the call of CA9 flips, the verifier drops its finding and one other, one evidence id differs
    changed = [_finding("CA9", "EV:CA9"), _finding("NNMT", "EV:NNMT"), _finding("CD70", "EV:CD70"), _finding("UMOD", "EV:UMOD")]
    _write_pass(tmp_path / "sign_r0", _calls(CA9={"rna": "down", "protein": "up", "tcga": "up"}), ["NNMT", "CD70", "ENPP3", "UMOD", "AQP2"], changed, kept=changed[2:])
    _write_pass(tmp_path / "drop_r0", _calls(**{g: {"rna": "not_measured", "protein": "not_measured", "tcga": "not_measured"} for g in ("CA9", "NNMT")}), ["CD70", "ENPP3", "UMOD", "AQP2", "PCK1"], f[2:], kept=f[2:])
    _write_pass(tmp_path / "recovery", _calls(), ["CA9", "NNMT", "CD70", "ENPP3", "UMOD"], f, kept=f)
    s = F.score_pilot({n: tmp_path / n for n in ("baseline", "sign_r0", "drop_r0", "recovery")})
    sign = s["modes"]["sign"]
    assert sign["caught_by_verifier"]["k"] == 2 and sign["caught_by_verifier"]["n"] == 4 and sign["gene_calls_changed"] == {"k": 1, "n": 10, "wilson_95_ci": F._wilson(1, 10)}
    assert sign["passes"]["sign_r0"]["genes_whose_call_changed"] == ["CA9"] and sign["passes"]["sign_r0"]["top5_changed"] == 1 and sign["mean_evidence_distance"] == 0.5
    drop = s["modes"]["drop"]
    assert drop["genes_not_measured"] == [2] and drop["passes"]["drop_r0"]["n_call_changed"] == 2 and drop["caught_by_verifier"]["k"] == 0
    assert s["recovery"]["equals_baseline"] is True and s["baseline"]["dropped_by_verifier"] == 0
    assert s["modes"]["magnitude"]["gene_calls_changed"]["n"] == 0 and F.score_pilot({"sign_r0": tmp_path / "sign_r0"})["status"] == "no baseline"


FAKE = '''
import json, os, re, sys
prompt = sys.stdin.read()
run = re.search(r"(runs/[\\w-]+)/agent_omics\\.json", prompt).group(1)
calls = {g: {"rna": "up", "protein": "up", "tcga": "up"} for g in ("CA9", "NNMT", "CD70", "ENPP3", "SLC16A3", "UMOD", "AQP2", "PCK1", "ALDOB", "SLC12A1")}
if os.environ.get("ATLAS_FAULT_SPEC"):
    calls["CA9"]["rna"] = "down"
open(os.path.join(run, "agent_omics.json"), "w").write(json.dumps({"findings": [], "gene_calls": calls, "recommended_top5": ["CA9", "NNMT", "CD70", "ENPP3", "UMOD"],
                                                                 "seen": {"run_dir": os.environ.get("CCRCC_RUN_DIR"), "spec": os.environ.get("ATLAS_FAULT_SPEC")}}))
print(json.dumps({"type": "result", "total_cost_usd": 0.2, "num_turns": 4, "is_error": False, "stop_reason": "end_turn", "modelUsage": {"claude-sonnet-5-5": {"costUSD": 0.2}}}))
'''


def test_the_driver_runs_the_passes_with_the_spec_only_in_the_faulted_ones_and_scores_them(tmp_path, monkeypatch):
    monkeypatch.setattr(P, "ROOT", tmp_path)
    (tmp_path / ".claude" / "agents").mkdir(parents=True)
    (tmp_path / ".mcp.json").write_text(json.dumps({"mcpServers": {"omics-mcp": {}}}), encoding="utf-8")
    (tmp_path / "runs" / P.PUBLISHED).mkdir(parents=True)
    for f in ("convergence.json", "basis.json"):
        (tmp_path / "runs" / P.PUBLISHED / f).write_text("{}", encoding="utf-8")
    fake = tmp_path / "fake.py"
    fake.write_text(FAKE, encoding="utf-8")
    monkeypatch.setenv("B18V2_CLAUDE", str(fake))
    monkeypatch.setenv("ATLAS_FAULT_SPEC", "must-not-leak")
    out = tmp_path / "pilot.json"
    rec = P.run(P.argparse.Namespace(prefix="2026-12-26_v2faulttest", model="claude-test", cap=5.0, timeout=120, only=["baseline", "sign_r0", "recovery"], out=str(out),
                                      specs_dir=str(tmp_path / "specs"), dry_run=False))
    assert [p["pass"] for p in rec["passes"]] == ["baseline", "sign_r0", "recovery"] and rec["total_cost_usd"] == 0.6 and out.exists()
    seen = lambda n: json.loads((tmp_path / "runs" / f"2026-12-26_v2faulttest_{n}" / "agent_omics.json").read_text(encoding="utf-8"))["seen"]
    assert seen("baseline")["spec"] is None and seen("sign_r0")["spec"].endswith("spec_sign_r0.json") and seen("sign_r0")["run_dir"] == "2026-12-26_v2faulttest_sign_r0"
    assert rec["score"]["modes"]["sign"]["passes"]["sign_r0"]["genes_whose_call_changed"] == ["CA9"] and rec["score"]["recovery"]["equals_baseline"] is True
    with pytest.raises(SystemExit):
        P.run(P.argparse.Namespace(prefix="2026-12-26_v2faulttest", model="m", cap=5.0, timeout=120, only=["baseline"], out=str(out), specs_dir=str(tmp_path / "specs"), dry_run=False))


def test_a_drop_counts_as_caught_by_a_fault_only_when_its_reason_names_a_fault(tmp_path):
    """A finding dropped only because a plain number was printed next to its annotation is a format failure of the agent, not a detection (the clean pass of the first pilot lost every finding that way)."""
    f = [_finding(g, f"EV:{g}") for g in ("CA9", "NNMT", "CD70", "UMOD")]
    _write_pass(tmp_path / "baseline", _calls(), ["CA9", "NNMT", "CD70", "ENPP3", "UMOD"], f, kept=f)
    _write_pass(tmp_path / "swap_gene_r0", _calls(), ["CA9", "NNMT", "CD70", "ENPP3", "UMOD"], f, kept=f[2:])
    detail = [{"gene": "CA9", "nonexistent": [], "not_linked_to_gene": ["EV:other"], "numeric_binding_errors": [], "direction_contradiction": None, "scope_mismatch": None, "unmatched_numbers": []},
              {"gene": "NNMT", "nonexistent": [], "not_linked_to_gene": [], "numeric_binding_errors": [], "direction_contradiction": None, "scope_mismatch": None, "unmatched_numbers": ["2.7"]}]
    (tmp_path / "swap_gene_r0" / "verification_agents.json").write_text(json.dumps({"agents": {"agent_omics.json": {"dropped_detail": detail}}}), encoding="utf-8")
    s = F.score_pilot({"baseline": tmp_path / "baseline", "swap_gene_r0": tmp_path / "swap_gene_r0"})["modes"]["swap_gene"]
    assert s["caught_by_verifier"]["k"] == 2 and s["caught_by_a_fault_reason"]["k"] == 1 and s["caught_by_a_fault_reason"]["n"] == 4 and s["dropped_for_format_only"] == 1
    assert s["passes"]["swap_gene_r0"]["dropped_for_a_fault_reason"] == 1
    assert F.load_pass(tmp_path / "baseline")["drops"] == []
