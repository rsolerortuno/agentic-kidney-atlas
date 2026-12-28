"""The measures of the paired blinding experiment (Block 18 v2, X5): the Jaccard of lists, the unblinding of a run with the map, the verifier statements on the unblinded findings,
the pairs within and between the conditions, the zero-tool reader scored against the map, and the whole script on synthetic runs. No model call (a test double stands in for Claude
Code), no data files (a fake context and a fake verifier). The same file is in both atlas repositories."""
import importlib.util
import json
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
_spec = importlib.util.spec_from_file_location("b18v2_blinding_score", ROOT / "scripts" / "b18v2_blinding_score.py")
S = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(S)

MAP = {"seed": 1, "gene_to_opaque": {"AAA": "GENE_00001", "BBB": "GENE_00002", "CCC": "GENE_00003"},
       "opaque_to_gene": {"GENE_00001": "AAA", "GENE_00002": "BBB", "GENE_00003": "CCC"},
       "alias_to_opaque": {"AAA": "GENE_00001", "BBB": "GENE_00002", "CCC": "GENE_00003"}}

DOUBLE = '''
import json, sys
sys.stdin.read()
guesses = [{"opaque_id": "GENE_00001", "guessed_gene": "aaa", "confidence": "high", "clue": "c"}, {"opaque_id": "GENE_00002", "guessed_gene": "ZZZ", "confidence": "low", "clue": "c"}]
print(json.dumps({"result": "```json\\n" + json.dumps({"guesses": guesses}) + "\\n```", "total_cost_usd": 0.05, "is_error": False}))
'''


class FakeVerifier:
    def check_statement(self, stmt):
        return (dict(stmt), {}) if stmt.get("evidence_ids") else (None, {})


def fake_statements(findings):
    for agent, block in findings.get("agent_findings", {}).items():
        for i, f in enumerate(block.get("findings", [])):
            yield f"agent_findings.{agent}[{i}]", f
    for t in findings.get("targets", []):
        yield f"targets.{t.get('gene')}", t


def fake_ctx():
    def metrics(genes):
        hit = [g for g in genes if g in {"AAA", "BBB"}]
        return {"clinical_hits": {"k": len(hit), "n": len(genes), "rate": len(hit) / len(genes), "wilson_95_ci": S.wilson(len(hit), len(genes))}, "clinical_genes_hit": hit,
                "data_only_top500": {"k": len(genes), "n": len(genes), "wilson_95_ci": S.wilson(len(genes), len(genes))}}
    return {"clin": {"AAA", "BBB"}, "universe": 100, "metrics": metrics}


def make_run(root: Path, name: str, genes: list[str], blinded: bool, with_transcript: bool = True, leak: bool = False) -> Path:
    rd = root / "runs" / name
    (rd / "transcripts").mkdir(parents=True)
    ids = {"AAA": "GENE_00001", "BBB": "GENE_00002", "CCC": "GENE_00003"}
    shown = [ids.get(g, g) if blinded else g for g in genes]
    (rd / "findings.json").write_text(json.dumps({"targets": [{"gene": g, "role": "target", "rationale": f"{g} rises", "evidence_ids": ["EV:x:1"]} for g in shown]}), encoding="utf-8")
    (rd / "agent_uno.json").write_text(json.dumps({"findings": [{"gene": shown[0], "statement": f"{shown[0]} is up", "evidence_ids": ["EV:x:1"]}, {"gene": shown[0], "statement": "x", "evidence_ids": []}]}), encoding="utf-8")
    (rd / "b18v2_run.json").write_text(json.dumps({"complete": True, "total_cost_usd": 1.25, "calls": [{"name": "agente-uno", "cost_usd": 1.25, "turns": 3}]}), encoding="utf-8")
    if with_transcript:
        reply = json.dumps({"gene": "AAA" if (leak or not blinded) else "GENE_00001", "log2fc": 1.0})
        lines = [json.dumps({"type": "assistant", "message": {"content": [{"type": "tool_use", "id": "t1", "name": "mcp__kg-mcp__gene_scores", "input": {}}]}}),
                 json.dumps({"type": "user", "message": {"content": [{"type": "tool_result", "tool_use_id": "t1", "content": [{"type": "text", "text": reply}]}]}})]
        (rd / "transcripts" / "agente-uno.jsonl").write_text("\n".join(lines) + "\n", encoding="utf-8")
    return rd


@pytest.fixture()
def blinder(tmp_path):
    (tmp_path / "map.json").write_text(json.dumps(MAP), encoding="utf-8")
    return S._load("audit_tool_replies").load_blinder(tmp_path / "map.json")


def test_jaccard_wilson_and_summary_of_the_pairs():
    assert S.jaccard(["a", "B", "c"], ["C", "b", "d"]) == 0.5 and S.jaccard([], []) == 0.0
    assert S.wilson(19, 19) == [0.8318, 1.0] and S.wilson(0, 0) == [0.0, 0.0]
    p = S.pair_stats({"n1": ["A", "B"], "n2": ["A", "C"]}, {"b1": ["A", "B"], "b2": ["B", "C"]})
    assert p["blinded_vs_normal"]["n"] == 4 and p["within_normal"]["values"] == [0.3333] and p["within_blinded"]["values"] == [0.3333]
    assert p["blinded_vs_normal"]["values"] == [1.0, 0.3333, 0.3333, 0.3333] and p["blinded_vs_normal"]["range"] == [0.3333, 1.0]
    assert S.pair_stats({}, {})["blinded_vs_normal"] == {"n": 0}


def test_a_blinded_run_is_unblinded_with_the_map_and_its_statements_are_checked(tmp_path, blinder):
    rd = make_run(tmp_path, "2026-12-26_v2blind1", ["AAA", "BBB", "CCC"], blinded=True)
    loaded = S.load_run(rd, blinder)
    assert [t["gene"] for t in loaded["findings"]["targets"]] == ["AAA", "BBB", "CCC"]
    assert loaded["findings"]["agent_findings"]["agent_uno"]["findings"][0]["statement"] == "AAA is up"
    m = S.run_measures("v2blind1", loaded, fake_ctx(), FakeVerifier(), fake_statements)
    assert m["distinct_targets"] == 3 and m["clinical_hits"]["k"] == 2 and m["genes"] == ["AAA", "BBB", "CCC"]
    assert m["verification"] == {"statements": 5, "unsupported": 1} and m["cost_usd"] == 1.25 and m["calls"][0]["name"] == "agente-uno"
    normal = S.load_run(make_run(tmp_path, "2026-12-26_v2normal1", ["AAA", "CCC"], blinded=False))
    assert [t["gene"] for t in normal["findings"]["targets"]] == ["AAA", "CCC"]


def test_the_replies_are_split_into_the_atlas_tools_and_the_files_the_model_wrote_itself():
    rep = {"by_tool": {"Read": {"replies": 5, "exposed": 3}, "mcp__kg-mcp__gene_scores": {"replies": 7, "exposed": 0}, "Bash": {"replies": 1, "exposed": 0},
                       "mcp__cell-mcp__celltype_expression": {"replies": 2, "exposed": 1}}}
    assert S.channels(rep) == {"atlas_tools": {"replies": 9, "exposed": 1}, "own_files_and_shell": {"replies": 6, "exposed": 3}}
    assert S.channels(None) is None


def test_a_run_without_findings_is_reported_and_not_measured(tmp_path):
    (tmp_path / "runs" / "r").mkdir(parents=True)
    loaded = S.load_run(tmp_path / "runs" / "r")
    assert S.run_measures("r", loaded, fake_ctx(), FakeVerifier(), fake_statements)["distinct_targets"] == 0


def test_the_reader_is_shown_only_the_blinded_summaries_and_scored_against_the_map(tmp_path, blinder, monkeypatch):
    rd = make_run(tmp_path, "2026-12-26_v2blind1", ["AAA", "BBB"], blinded=True)
    targets = S.targets_of(json.loads((rd / "findings.json").read_text(encoding="utf-8")))
    prompt = S.auditor_prompt(targets)
    assert "GENE_00001 | target | GENE_00001 rises" in prompt and "AAA" not in prompt and "Use no tools" in prompt
    fake = tmp_path / "double.py"
    fake.write_text(DOUBLE, encoding="utf-8")
    monkeypatch.setattr(S, "ROOT", tmp_path)
    res = S.run_auditor(rd, blinder, "claude-test", 2.0, [sys.executable, str(fake)])
    assert res["status"] == "ok" and res["correct"] == 1 and res["targets"] == 2 and res["guess_rate"]["rate"] == 0.5 and res["cost_usd"] == 0.05
    assert len(json.loads((rd / "reader_guesses.json").read_text(encoding="utf-8"))["guesses"]) == 2


def test_the_script_on_synthetic_runs_reports_the_pairs_the_exposure_and_the_positive_control(tmp_path, monkeypatch):
    (tmp_path / "map.json").write_text(json.dumps(MAP), encoding="utf-8")
    make_run(tmp_path, "2026-12-26_v2normal1", ["AAA", "BBB", "CCC"], blinded=False)
    make_run(tmp_path, "2026-12-26_v2normal2", ["AAA", "BBB"], blinded=False)
    make_run(tmp_path, "2026-12-26_v2blind1", ["AAA", "BBB", "CCC"], blinded=True)
    make_run(tmp_path, "2026-12-26_v2blind2", ["AAA", "CCC"], blinded=True, leak=True)
    monkeypatch.setattr(S, "ROOT", tmp_path)
    monkeypatch.setattr(S, "real_context", fake_ctx)
    monkeypatch.setattr(S, "real_verifier", lambda: (FakeVerifier(), fake_statements))
    out = tmp_path / "out.json"
    assert S.main(["--normal", "2026-12-26_v2normal1", "2026-12-26_v2normal2", "--blind", "2026-12-26_v2blind1", "2026-12-26_v2blind2", "--map", str(tmp_path / "map.json"),
                   "--out", str(out), "--preregistered", "test", "--date", "2026-12-26"]) == 0
    res = json.loads(out.read_text(encoding="utf-8"))
    assert res["map"] == "map.json" and res["runs"]["2026-12-26_v2blind1"]["genes"] == ["AAA", "BBB", "CCC"] and res["total_cost_usd"] == 5.0
    assert res["pairs"]["blinded_vs_normal"]["n"] == 4 and res["pairs"]["within_blinded"]["n"] == 1
    assert res["exposure"]["blinded"]["tool_replies"] == 2 and res["exposure"]["blinded"]["exposed_replies"] == 1      # the run that was made to leak
    assert res["exposure"]["normal_positive_control"]["exposed_replies"] == 2                                          # a normal run audited with the map is fully exposed
    assert res["exposure"]["blinded"]["by_channel"] == {"atlas_tools": {"replies": 2, "exposed": 1}, "own_files_and_shell": {"replies": 0, "exposed": 0}}
    assert ("v1_reference" in res) == (S.PACKAGE == "ucatlas")
