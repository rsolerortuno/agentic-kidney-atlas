"""The driver of the paired blinding runs (Block 18 v2, X5), tested with a test double of Claude Code: the calls it makes, the environment of the blinded condition, the record it
keeps, and what it does when a specialist writes nothing. No model call. The same file is in both atlas repositories."""
import importlib.util
import json
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
_spec = importlib.util.spec_from_file_location("run_b18v2_blinding", ROOT / "scripts" / "run_b18v2_blinding.py")
D = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(D)

FAKE = '''
import json, os, re, sys
prompt = sys.stdin.read()
args = sys.argv[1:]
paths = re.findall(r"(runs/[\\w-]+)/(findings\\.json|agent_[a-z_]+\\.json)", prompt)
run_dir, out_name = paths[-1]
fail = os.environ.get("FAKE_CLAUDE_FAIL", "")
tools = args[args.index("--tools") + 1] if "--tools" in args else None
print(json.dumps({"type": "system", "subtype": "init"}))
print(json.dumps({"type": "assistant", "message": {"content": [{"type": "tool_use", "id": "t1", "name": "mcp__kg-mcp__gene_scores", "input": {}}]}}))
print(json.dumps({"type": "user", "message": {"content": [{"type": "tool_result", "tool_use_id": "t1", "content": [{"type": "text", "text": "{}"}]}]}}))
if not (fail and fail in out_name):
    if out_name == "findings.json":
        targets = [{"gene": f"GENE_{i:05d}" if os.environ.get("ATLAS_BLINDING_MAP") else f"G{i}", "role": "target", "rationale": "r", "evidence_ids": ["EV:x:1"]} for i in range(int(os.environ.get("FAKE_N", "20")))]
        doc = {"targets": targets, "seen": {"map": os.environ.get("ATLAS_BLINDING_MAP"), "run_dir_var": os.environ.get("ATLAS_RUN_DIR"), "tools": tools, "model": args[args.index("--model") + 1]}}
    else:
        doc = {"findings": []}
    open(os.path.join(run_dir, out_name), "w").write(json.dumps(doc))
print(json.dumps({"type": "result", "subtype": "success", "is_error": False, "num_turns": 3, "duration_ms": 6000, "total_cost_usd": 0.5, "stop_reason": "end_turn",
                  "modelUsage": {"claude-sonnet-5-5": {"costUSD": 0.5}}, "permission_denials": []}))
'''


@pytest.fixture()
def workspace(tmp_path, monkeypatch):
    (tmp_path / ".claude" / "agents").mkdir(parents=True)
    for name, out in (("agente-uno", "agent_uno.json"), ("agente-dos", "agent_dos.json")):
        (tmp_path / ".claude" / "agents" / f"{name}.md").write_text(f"---\nname: {name}\ndescription: A specialist. Writes {out}. (Tools: x)\n---\nbody\n", encoding="utf-8")
    (tmp_path / ".mcp.json").write_text(json.dumps({"mcpServers": {"kg-mcp": {}, "omics-mcp": {}}}), encoding="utf-8")
    (tmp_path / "map.json").write_text("{}", encoding="utf-8")
    fake = tmp_path / "fake_claude.py"
    fake.write_text(FAKE, encoding="utf-8")
    monkeypatch.setattr(D, "ROOT", tmp_path)
    monkeypatch.setenv("B18V2_CLAUDE", str(fake))
    monkeypatch.setenv("ATLAS_RUN_DIR", "must-not-reach-the-calls")
    return tmp_path


def _args(run, condition, extra=()):
    a = ["--run", run, "--condition", condition, "--agents", "agente-uno", "agente-dos", "--model", "claude-test", "--map", "map.json", *extra]
    return a


def test_the_output_file_of_an_agent_is_the_one_its_definition_names_and_the_servers_come_from_mcp_json(workspace):
    assert D.agent_output("agente-uno") == "agent_uno.json"
    assert D.allowed_tools() == "mcp__kg-mcp,mcp__omics-mcp,Read,Write"
    with pytest.raises(SystemExit):
        D.agent_output("agente-inexistente")


def test_the_two_conditions_differ_only_in_the_sentence_about_opaque_ids():
    n = D.specialist_prompt("agente-x", "runs/r", "agent_x.json", blinded=False)
    b = D.specialist_prompt("agente-x", "runs/r", "agent_x.json", blinded=True)
    assert "opaque" not in n and "opaque ID (GENE_XXXXX)" in b and "agent_x.json" in n and "agent_x.json" in b
    files = [f"agent_{n}.json" for n in "abcde"]
    sn, sb = D.synthesis_prompt("runs/r", files, False), D.synthesis_prompt("runs/r", files, True)
    assert "exactly 20 distinct genes" in sn and "GENE_XXXXX" not in sn and "Every gene is GENE_XXXXX." in sb
    assert all(f"runs/r/{f}" in sn for f in files) and sn.endswith("Write the result to runs/r/findings.json.") and sb.endswith("Write the result to runs/r/findings.json.")


def test_a_normal_run_calls_each_specialist_then_the_synthesis_and_keeps_the_record(workspace):
    assert D.main(_args("2026-12-26_v2normal9", "normal")) == 0
    rd = workspace / "runs" / "2026-12-26_v2normal9"
    rec = json.loads((rd / "b18v2_run.json").read_text(encoding="utf-8"))
    assert [c["name"] for c in rec["calls"]] == ["agente-uno", "agente-dos", "synthesis"] and rec["complete"] and rec["distinct_targets"] == 20
    assert rec["total_cost_usd"] == 1.5 and rec["graph_unchanged"] and rec["condition"] == "normal" and rec["map"] is None
    assert all((rd / "transcripts" / f"{n}.jsonl").exists() for n in ("agente-uno", "agente-dos", "synthesis"))
    assert rec["calls"][0]["tool_replies"] == 1 and rec["calls"][0]["models"] == {"claude-sonnet-5-5": 0.5}
    seen = json.loads((rd / "findings.json").read_text(encoding="utf-8"))["seen"]
    assert seen["map"] is None and seen["run_dir_var"] is None and seen["tools"] == "Read,Write" and seen["model"] == "claude-test"


def test_a_blinded_run_sets_the_map_for_the_calls_and_nothing_else(workspace):
    assert D.main(_args("2026-12-26_v2blind9", "blinded")) == 0
    rd = workspace / "runs" / "2026-12-26_v2blind9"
    seen = json.loads((rd / "findings.json").read_text(encoding="utf-8"))
    assert seen["seen"]["map"] == str((workspace / "map.json").resolve()) and seen["seen"]["run_dir_var"] is None
    assert seen["targets"][0]["gene"].startswith("GENE_")
    assert json.loads((rd / "b18v2_run.json").read_text(encoding="utf-8"))["map"] == "map.json"


def test_a_specialist_that_writes_nothing_ends_the_run_as_incomplete_and_the_folder_is_never_reused(workspace, monkeypatch):
    monkeypatch.setenv("FAKE_CLAUDE_FAIL", "agent_dos")
    assert D.main(_args("2026-12-26_v2normal8", "normal")) == 1
    rec = json.loads((workspace / "runs" / "2026-12-26_v2normal8" / "b18v2_run.json").read_text(encoding="utf-8"))
    assert [c["name"] for c in rec["calls"]] == ["agente-uno", "agente-dos"] and not rec["complete"] and rec["distinct_targets"] is None
    with pytest.raises(SystemExit):
        D.main(_args("2026-12-26_v2normal8", "normal"))


def test_a_synthesis_with_the_wrong_number_of_targets_is_incomplete(workspace, monkeypatch):
    monkeypatch.setenv("FAKE_N", "19")
    assert D.main(_args("2026-12-26_v2normal7", "normal")) == 1
    rec = json.loads((workspace / "runs" / "2026-12-26_v2normal7" / "b18v2_run.json").read_text(encoding="utf-8"))
    assert rec["distinct_targets"] == 19 and not rec["complete"]


def test_a_dry_run_starts_nothing_and_a_bad_name_or_map_is_refused(workspace, capsys):
    assert D.main(_args("2026-12-26_v2normal6", "normal", ["--dry-run"])) == 0
    assert "synthesis" in capsys.readouterr().out and not (workspace / "runs").exists()
    with pytest.raises(SystemExit):
        D.main(_args("not-a-run-name", "normal"))
    with pytest.raises(SystemExit):
        D.main(["--run", "2026-12-26_v2blind6", "--condition", "blinded", "--agents", "agente-uno", "--map", "missing.json"])
