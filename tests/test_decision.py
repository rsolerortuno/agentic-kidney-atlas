"""The orchestrator's decision (decision.py): the pools, the rule, the final verification and the report, with no model call."""
import json
import shutil
from pathlib import Path

import pytest

from ccrcc import decision
from ccrcc.paths import GRAPH_DB, PROCESSED, ROOT

RUN = "2026-11-03"
pytestmark = pytest.mark.skipif(not ((PROCESSED / "lists_pool.json").exists() and GRAPH_DB.exists() and (ROOT / "runs" / RUN / "findings.json").exists()),
                                reason="needs the processed data and the graph of a full local workspace")


def _choice(P: dict, n: int = 5) -> list[dict]:
    return [{"gene": r["gene"], "list": k, "category": "target", "rationale": f"{r['gene']} chosen as the first of its pool.", "evidence_ids": r["evidence_ids"]}
            for k, rows in P.items() for r in rows[:n]]


def test_the_pools_hold_the_genes_the_fixed_rule_picked():
    P = decision.pool()
    assert set(P) == {"first", "known", "repurposing", "genetic"} and all(len(v) >= decision.PER_LIST for v in P.values())
    fixed = json.loads((PROCESSED / "lists_pool.json").read_text(encoding="utf-8"))
    for k, rows in P.items():
        genes = {r["gene"] for r in rows}
        assert {c["gene"] for c in fixed[k]} <= genes, k                         # the data-side picks are inside the pool the orchestrator reads
        assert all(r["evidence_ids"] and r["list"] == k for r in rows)
        if k != "genetic":
            assert all(r["group"] == "A" or r["from_group_b"] for r in rows)
            assert set(rows[0]["lights"]) == {"reproducible", "protein", "tissue", "cell", "genetics", "druggable", "safety", "literature", "mouse"}


def test_the_rule_accepts_five_per_list_and_names_every_breach():
    P = decision.pool()
    ok = decision.check({"targets": _choice(P)})
    assert ok["problems"] == [] and ok["chosen"] == 20 and ok["per_list"] == {k: 5 for k in P} and ok["conditional_coverage"] == 1.0
    t = _choice(P)
    assert any("not in the pool of first" in p for p in decision.check({"targets": [{**t[0], "gene": "NOT_A_GENE"}] + t[1:]})["problems"])
    assert any("chosen twice" in p for p in decision.check({"targets": [t[1]] + t[1:]})["problems"])
    assert any("cites no evidence" in p for p in decision.check({"targets": [{**t[0], "evidence_ids": []}] + t[1:]})["problems"])
    assert any("is not one of" in p for p in decision.check({"targets": [{**t[0], "list": "other"}] + t[1:]})["problems"])
    assert any("slots required" in p for p in decision.check({"targets": t[1:]})["problems"])             # one gene short, no abstention
    assert any("maximum 5" in p for p in decision.check({"targets": t + [{**P["first"][5], "list": "first", "category": "target", "evidence_ids": ["x"]}]})["problems"])


def test_an_explicit_abstention_fills_a_slot_and_a_bad_one_does_not():
    P = decision.pool()
    t = [x for x in _choice(P) if x["gene"] != P["known"][4]["gene"]]
    ab = {"list": "known", "status": "insufficient_evidence", "reason": "no record supports a fifth gene of this list", "slots": 1}
    r = decision.check({"targets": t, "abstentions": [ab]})
    assert r["problems"] == [] and r["abstained_slots"] == 1 and r["abstention_rate"] == pytest.approx(1 / 20)
    assert decision.check({"targets": t, "abstentions": [{**ab, "reason": "no"}]})["problems"]
    assert decision.check({"targets": t, "abstentions": [{**ab, "status": "unsure"}]})["problems"]


def test_write_makes_the_pool_file_the_specialists_read(tmp_path: Path):
    out = json.loads(decision.write(tmp_path).read_text(encoding="utf-8"))
    assert out["per_list"] == 5 and out["criteria"] == decision.CRITERIA
    assert [L["key"] for L in out["lists"]] == ["first", "known", "repurposing", "genetic"] and all(L["pool"] for L in out["lists"])


@pytest.fixture
def run_copy(tmp_path):
    shutil.copytree(ROOT / "runs" / RUN, tmp_path / RUN)
    return tmp_path / RUN


def test_the_final_verification_applies_the_rule_only_to_a_run_with_a_decision(run_copy, monkeypatch):
    from ccrcc.verify import verify_final
    monkeypatch.delenv("ATLAS_TARGET_RULE", raising=False)
    published = verify_final(run_copy / "findings.json")
    assert "decision" not in published                                          # the published run: the report has no new key
    assert published["unsupported"] == json.loads((ROOT / "runs" / RUN / "verification_final.json").read_text(encoding="utf-8"))["unsupported"]
    f = json.loads((run_copy / "findings.json").read_text(encoding="utf-8"))
    f["targets"] = [{**t, "list": "first"} for t in f["targets"]]               # ten targets of one list, none from the pool
    (run_copy / "findings.json").write_text(json.dumps(f), encoding="utf-8")
    rep = verify_final(run_copy / "findings.json")
    assert rep["decision"]["problems"] and rep["unsupported"] > published["unsupported"]
    assert any("decision_rule" in d for d in rep["detail"])
    monkeypatch.setenv("ATLAS_TARGET_RULE", "front_page")                       # the k = 20 runs have their own rule, not this one
    assert "decision" not in verify_final(run_copy / "findings.json")


def test_the_report_shows_the_decision_only_when_the_run_has_one(run_copy, tmp_path):
    from ccrcc.render import render
    assert decision.view(json.loads((run_copy / "findings.json").read_text(encoding="utf-8"))) is None
    f = json.loads((run_copy / "findings.json").read_text(encoding="utf-8"))
    P = decision.pool()
    f["targets"] = _choice(P)
    f["narrative"]["sections"]["decision"] = [{"list": "first", "text": "The other genes of the pool were left out for lack of a record.", "evidence_ids": P["first"][0]["evidence_ids"]}]
    (run_copy / "findings.json").write_text(json.dumps(f), encoding="utf-8")
    html = render(run_copy / "findings.json", out=tmp_path / "report.html").read_text(encoding="utf-8")
    assert "Orchestrator decision: targets to test first" in html and "Why the orchestrator chose it" in html and P["first"][0]["gene"] in html
    assert "free-form selection of the published run" not in html and "No language-model orchestrator and no reviewer were run" not in html
    published = (ROOT / "reports" / "ccrcc_report.html").read_text(encoding="utf-8")
    # the published report is the one of the complete run X3 (runs/2026-12-28, a copy of 2026-12-26_v2decision1): it has a decision and the reviewer's verdicts
    assert "Orchestrator decision: targets to test first" in published and "Why the orchestrator chose it" in published and "free-form selection of the published run" not in published
    assert published.count("Reviewer (Claude Sonnet 5.5): ") == 20      # the 20 cards show the reviewer's verdict (the renderer used to hand over the whole verdict file, so none was shown)


def _fake_row():
    c = {k: ["green", "x"] for k in ("reproducible", "protein", "tissue", "cell", "genetics", "druggable", "safety", "literature", "mouse")}
    return {"gene": "GENEX", "group": "A", "evidence_ids": ["EV:a:1"], "log2fc": 1.5, "stability": 6, "lineage": "RCC", "track": "tumor", "papers": 7, "score": 9, "criteria": c,
            "experiment": "e", "drugs": "", "stage": None}


def test_the_dossier_carries_the_classified_literature_and_its_record_when_the_registry_holds_the_gene(monkeypatch):
    from ccrcc import shortlist_literature as S
    from ccrcc.graph import evidence_id
    entry = {"set": "known", "evidence_type": "known_literature", "light": "green", "verdict": "1 functional study with a pathogenic role", "papers_about_gene": 3, "functional": 1,
             "pathogenic": 1, "protective": 0, "by_kind": {"functional": 1}, "key_papers": [{"pmid": "1", "quote": "q"}]}
    monkeypatch.setattr(S, "classified_of", lambda g: entry if g == "GENEX" else None)
    d = decision._dossier("known", _fake_row(), False)
    assert d["literature_classified"]["light"] == "green" and d["literature_classified"]["key_papers"][0]["pmid"] == "1" and "set" not in d["literature_classified"]
    assert d["evidence_ids"] == ["EV:a:1", evidence_id("known_literature", "GENEX")]
    monkeypatch.setattr(S, "classified_of", lambda g: None)
    plain = decision._dossier("known", _fake_row(), False)
    assert "literature_classified" not in plain and plain["evidence_ids"] == ["EV:a:1"]


def test_the_command_line_loads_the_registry_into_the_working_graph_and_a_plain_write_does_not(monkeypatch, tmp_path):
    from ccrcc import shortlist_literature as S
    calls = []
    monkeypatch.setattr(S, "load", lambda store=None: calls.append(1) or 0)
    monkeypatch.setattr(decision, "pool", lambda: {k: [] for k, _ in decision.LISTS})
    decision.write(tmp_path)
    assert calls == []
    decision.write(tmp_path, load_literature=True)
    assert calls == [1]
