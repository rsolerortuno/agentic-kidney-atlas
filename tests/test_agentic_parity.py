"""The agentic-layer contract (docs/agentic-layer-contract.json) is true of this repository's code and complete.

scripts/agentic_parity.py reads .claude/agents, .mcp.json, the MCP server modules, .claude/commands, AGENT_FILES in verify.py
and the audit modules. These tests run it on the real repository and on deliberately broken copies of the contract, to show
that each kind of drift is caught: an agent, tool or command missing from the contract, an artifact the contract names but the
code does not have, a difference without a reason, a state outside the coverage vocabulary, and a page that is not the one
generated from the contract. The same file is in both atlas repositories.
"""
import copy
import importlib.util
import os
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
_spec = importlib.util.spec_from_file_location("agentic_parity", ROOT / "scripts" / "agentic_parity.py")
ap = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(ap)

CONTRACT = ap.load_contract(ROOT)
OWN = ap.atlas_of(CONTRACT, ap.detect_package(ROOT))
OTHER = next(a for a in CONTRACT["atlases"] if a != OWN)


def broken(edit):
    c = copy.deepcopy(CONTRACT)
    edit(c)
    return c


def slot(c, sid):
    return next(s for sec in c["sections"] for s in sec["slots"] if s["id"] == sid)


def problems(c, doc=False):
    return ap.check(ROOT, contract=c, check_doc=doc)


def test_the_contract_is_true_of_the_code_and_complete():
    assert ap.check(ROOT) == []


def test_the_page_is_the_one_generated_from_the_contract():
    page = (ROOT / ap.DOC).read_text(encoding="utf-8")
    assert page == ap.render(CONTRACT, ROOT)


def test_every_slot_has_an_entry_for_both_atlases_and_a_known_state():
    for sec in CONTRACT["sections"]:
        for s in sec["slots"]:
            for a in CONTRACT["atlases"]:
                assert s[a]["state"] in ap.STATES, (s["id"], a)


def test_a_tool_missing_from_the_contract_is_caught():
    def edit(c):
        slot(c, "tool.kg_core")[OWN]["tools"].pop()
    assert any(p.startswith("undeclared tool: kg-mcp.") for p in problems(broken(edit)))


def test_an_agent_missing_from_the_contract_is_caught():
    def edit(c):
        s = slot(c, "agent.cells")
        s[OWN] = {"state": "not_implemented", "reason": "test"}
    found = problems(broken(edit))
    assert any(p.startswith("undeclared agent: .claude/agents/cell-agent.md") for p in found)


def test_an_artifact_the_code_does_not_have_is_caught():
    def edit(c):
        slot(c, "agent.literature")[OWN]["agent"] = "agent-ghost"
    assert any("agent-ghost.md does not exist" in p for p in problems(broken(edit)))


def test_a_command_missing_from_the_contract_is_caught():
    def edit(c):
        slot(c, "command.report_single")[OWN] = {"state": "not_implemented", "reason": "test"}
    assert any(p == "undeclared command: .claude/commands/report_single.md" for p in problems(broken(edit)))


def test_a_pipeline_step_the_command_does_not_run_is_caught():
    def edit(c):
        slot(c, "step.coverage")[OWN]["contains"] = "a step that is not in the command"
    assert any(p.startswith("step.coverage:") and "does not contain" in p for p in problems(broken(edit)))


def test_a_difference_without_a_reason_is_caught():
    def edit(c):
        s = next(s for sec in c["sections"] for s in sec["slots"] if s[OTHER]["state"] != "functional_real")
        s[OTHER].pop("reason")
    assert any("without a reason" in p for p in problems(broken(edit)))


def test_a_state_outside_the_coverage_vocabulary_is_caught():
    def edit(c):
        slot(c, "agent.literature")[OTHER]["state"] = "done"
    assert any("is not one of the coverage states" in p for p in problems(broken(edit)))


def test_different_artifacts_without_a_note_are_caught():
    def edit(c):
        s = slot(c, "agent.omics")
        s["ccrcc"]["agent"] = "cell-agent"          # the two atlases now use different artifacts in the slot...
        s.pop("note")                              # ...and it has no note
    assert any(p.startswith("agent.omics:") and "no note" in p for p in problems(broken(edit)))


def test_agent_files_of_the_verifier_must_match_the_analysis_agents():
    def edit(c):
        slot(c, "agent.cells")["kind"] = "support"
    assert any(p.startswith("AGENT_FILES of verify.py differs") for p in problems(broken(edit)))


def test_an_agent_listing_a_tool_that_does_not_exist_is_caught(monkeypatch):
    fake = copy.deepcopy(ap.inventory(ROOT))
    fake["agents"][sorted(fake["agents"])[0]]["tools"].append("mcp__kg-mcp__no_such_tool")
    monkeypatch.setattr(ap, "inventory", lambda root=ROOT: fake)
    assert any("no_such_tool" in p for p in ap.check(ROOT, check_doc=False))


def test_a_page_that_is_not_the_generated_one_is_caught():
    def edit(c):
        slot(c, "agent.literature")["note"] = "edited without regenerating the page"
    assert any("is not the page generated from the contract" in p for p in problems(broken(edit), doc=True))


@pytest.mark.skipif(not os.environ.get("ATLAS_PEER_REPO"), reason="set ATLAS_PEER_REPO to the other atlas checkout")
def test_the_contract_is_identical_in_the_other_atlas_repository():
    peer = Path(os.environ["ATLAS_PEER_REPO"]) / ap.CONTRACT
    assert peer.read_text(encoding="utf-8") == (ROOT / ap.CONTRACT).read_text(encoding="utf-8")
