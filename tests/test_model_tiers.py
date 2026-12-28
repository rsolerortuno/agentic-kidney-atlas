"""The rule of the model tiers (docs/model-tiers.json, docs/model-tiers.md): the single agent and the orchestrator are the strong model, the subagents a weaker one, and the launcher
that runs the Claude arms uses exactly those models by default. The same file is in both atlas repositories."""
import json
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
TIERS = json.loads((ROOT / "docs" / "model-tiers.json").read_text(encoding="utf-8"))
DOC = (ROOT / "docs" / "model-tiers.md").read_text(encoding="utf-8")


def test_the_roles_follow_the_rule_and_the_two_tiers_differ():
    assert TIERS["roles"] == {"single_agent": "strong", "orchestrator": "strong", "subagents": "weak"}
    for name, fam in TIERS["families"].items():
        if fam["strong"] and fam["weak"]:
            assert fam["strong"] != fam["weak"], f"{name}: the subagents must be a less powerful model than the single agent"
    assert TIERS["families"]["claude"]["strong"] and TIERS["families"]["claude"]["weak"]
    assert set(TIERS["arms"]) == {"single", "team", "team_equal_power"}


def test_the_claude_launcher_uses_the_tiers_by_default():
    claude = TIERS["families"]["claude"]
    text = (ROOT / "scripts" / "run_informe_k20.ps1").read_text(encoding="utf-8")
    assert f"[string]$Model = '{claude['strong']}'" in text, "the orchestrator and the single agent run on the strong tier by default"
    assert f"[string]$SubagentModel = '{claude['weak']}'" in text, "the subagents run on the weak tier by default"
    assert "CLAUDE_CODE_SUBAGENT_MODEL_FORCE" in text and '$Mode -eq "team"' in text


def test_the_document_states_the_rule_the_models_and_what_is_repeated():
    claude = TIERS["families"]["claude"]
    for needle in (claude["strong"], claude["weak"], "team_equal_power", "Codex", "Gemini", "four-option benchmark", "less powerful model"):
        assert needle in DOC, needle
    ids = set(re.findall(r"`(claude-[a-z0-9-]+)`", DOC))
    assert {claude["strong"], claude["weak"]} <= ids
    for fam in ("codex", "gemini"):
        assert TIERS["families"][fam]["b18_v1"] and "equal power" in TIERS["families"][fam]["b18_v1"]


def test_not_available_models_are_not_the_tiers():
    claude = TIERS["families"]["claude"]
    assert claude["strong"] not in claude["not_available"] and claude["weak"] not in claude["not_available"]
