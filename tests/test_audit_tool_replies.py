"""The exposure audit of blinded runs (Block 18 v2): a reply that the scrubber still changes is reported with the tool and the real words, a clean reply is not, and a
normal run audited with the same map is the positive control. Synthetic stream-json transcripts, a hand-made map. The same file is in both atlas repositories."""
import importlib.util
import json
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
_spec = importlib.util.spec_from_file_location("audit_tool_replies", ROOT / "scripts" / "audit_tool_replies.py")
A = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(A)

MAP = {"seed": 1, "gene_to_opaque": {"CXCR2": "GENE_00001", "CA9": "GENE_00002"},
       "opaque_to_gene": {"GENE_00001": "CXCR2", "GENE_00002": "CA9"},
       "alias_to_opaque": {"CXCR2": "GENE_00001", "CA9": "GENE_00002", "CAIX": "GENE_00002"}}


def _transcript(path: Path, calls: list[tuple[str, str]]) -> Path:
    lines = [json.dumps({"type": "system", "subtype": "init"})]
    for i, (tool, reply) in enumerate(calls):
        lines.append(json.dumps({"type": "assistant", "message": {"content": [{"type": "tool_use", "id": f"toolu_{i}", "name": tool, "input": {}}]}}))
        lines.append(json.dumps({"type": "user", "message": {"content": [{"type": "tool_result", "tool_use_id": f"toolu_{i}", "content": [{"type": "text", "text": reply}]}]}}))
    lines.append(json.dumps({"type": "result", "subtype": "success"}))
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


@pytest.fixture()
def blinder(tmp_path):
    p = tmp_path / "map.json"
    p.write_text(json.dumps(MAP), encoding="utf-8")
    return A.load_blinder(p)


def test_a_clean_reply_is_a_fixed_point_and_a_leaking_one_is_reported_with_its_words(blinder, tmp_path):
    clean = json.dumps({"gene": "GENE_00001", "log2fc": 2.1, "evidence_id": "EV:expression_meta:abc123def456"})
    leak = json.dumps({"gene": "CXCR2", "neighbours": ["CA9"], "note": "CAIX is high"})
    read = '     1\t{"gene": "CA9", "log2fc": 3.2}'
    msg = "File created successfully at: runs/x/agent_expression.json"
    t = _transcript(tmp_path / "specialist.jsonl", [("mcp__expression-mcp__get_de_results", clean), ("mcp__kg-mcp__neighbors", leak), ("Read", read), ("Write", msg)])
    res = A.audit(blinder, [t])
    assert res["tool_replies"] == 4 and res["audited_replies"] == 4 and res["error_replies_not_audited"] == 0 and res["exposed_replies"] == 2
    assert res["by_tool"]["mcp__kg-mcp__neighbors"] == {"replies": 1, "exposed": 1}
    assert res["by_tool"]["mcp__expression-mcp__get_de_results"] == {"replies": 1, "exposed": 0}
    assert res["by_tool"]["Read"]["exposed"] == 1 and res["by_tool"]["Write"]["exposed"] == 0
    assert set(res["real_symbols"]) == {"CXCR2", "CA9", "CAIX"} and res["distinct_real_symbols"] == 3
    assert {e["tool"] for e in res["examples"]} == {"mcp__kg-mcp__neighbors", "Read"}


def test_a_normal_run_is_the_positive_control(blinder, tmp_path):
    normal = _transcript(tmp_path / "normal.jsonl", [("mcp__kg-mcp__gene_scores", json.dumps({"gene": "CXCR2", "rank": 1})),
                                                     ("mcp__kg-mcp__gene_scores", json.dumps({"gene": "CA9", "rank": 2}))])
    res = A.audit(blinder, [normal])
    assert res["exposed_replies"] == 2 and res["exposed_share"] == 1.0


def test_the_command_line_reads_a_folder_and_writes_the_report(blinder, tmp_path):
    d = tmp_path / "transcripts"
    d.mkdir()
    _transcript(d / "a.jsonl", [("Read", "nothing to see")])
    _transcript(d / "b.jsonl", [("mcp__omics-mcp__top_genes", json.dumps({"genes": [{"gene": "GENE_00002"}]}))])
    (tmp_path / "map.json").write_text(json.dumps(MAP), encoding="utf-8")
    out = tmp_path / "report.json"
    assert A.main(["--map", str(tmp_path / "map.json"), "--transcripts", str(d), "--out", str(out)]) == 0
    rep = json.loads(out.read_text(encoding="utf-8"))
    assert rep["transcripts"] == 2 and rep["tool_replies"] == 2 and rep["exposed_replies"] == 0 and rep["distinct_real_symbols"] == 0


def test_an_unreadable_line_and_an_error_reply_do_not_stop_the_audit(blinder, tmp_path):
    t = tmp_path / "t.jsonl"
    t.write_text("not json\n" + json.dumps({"type": "user", "message": {"content": [{"type": "tool_result", "tool_use_id": "x", "content": "plain text reply"}]}}) + "\n", encoding="utf-8")
    res = A.audit(blinder, [t])
    assert res["tool_replies"] == 1 and res["exposed_replies"] == 0 and "?" in res["by_tool"]


def test_a_reply_of_the_harness_that_is_an_error_is_counted_and_not_audited(blinder, tmp_path):
    lines = [json.dumps({"type": "assistant", "message": {"content": [{"type": "tool_use", "id": "t1", "name": "Bash", "input": {}}]}}),
             json.dumps({"type": "user", "message": {"content": [{"type": "tool_result", "tool_use_id": "t1", "is_error": True, "content": "Error: No such tool available: CXCR2 is a word here"}]}}),
             json.dumps({"type": "assistant", "message": {"content": [{"type": "tool_use", "id": "t2", "name": "mcp__kg-mcp__gene_scores", "input": {}}]}}),
             json.dumps({"type": "user", "message": {"content": [{"type": "tool_result", "tool_use_id": "t2", "content": [{"type": "text", "text": json.dumps({"gene": "CXCR2"})}]}]}})]
    t = tmp_path / "t.jsonl"
    t.write_text("\n".join(lines) + "\n", encoding="utf-8")
    res = A.audit(blinder, [t])
    assert res["tool_replies"] == 2 and res["error_replies_not_audited"] == 1 and res["audited_replies"] == 1 and res["exposed_replies"] == 1 and res["exposed_share"] == 1.0
