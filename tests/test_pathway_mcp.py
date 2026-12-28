"""The ccRCC pathway server (a port of the colitis one) and the sixth specialist it serves.

The wiring tests need no data. The record tests read the v4 graph and the processed parquets of pathways.py (both
git-ignored), so they skip in a clean clone, like the other tests that need local data.
"""
import importlib.util
import json
import re

import pytest
from jinja2 import Environment, FileSystemLoader

from ccrcc.paths import GRAPH_DB, PROCESSED, ROOT
from ccrcc.verify import AGENT_FILES, OPTIONAL_AGENT_FILES

NEED = ("pathway_activity.parquet", "tf_activity.parquet", "communication.parquet")
HAVE = GRAPH_DB.exists() and GRAPH_DB.stat().st_size > 0 and all((PROCESSED / f).exists() for f in NEED)
needs_data = pytest.mark.skipif(not HAVE, reason="needs the v4 graph and data/processed/{pathway_activity,tf_activity,communication}.parquet")
TOOLS = ("pathway_activity", "tf_activity", "top_tfs", "communication")


def _text(*parts):
    return (ROOT.joinpath(*parts)).read_text(encoding="utf-8")


def test_the_sixth_specialist_is_wired():
    assert "agent_pathways.json" in AGENT_FILES and "agent_pathways.json" in OPTIONAL_AGENT_FILES
    servers = json.loads(_text(".mcp.json"))["mcpServers"]
    assert "ccrcc.mcp_servers.pathway" in " ".join(servers["pathway-mcp"]["args"])
    agent = _text(".claude", "agents", "pathway-agent.md")
    assert "Writes agent_pathways.json" in agent
    for tool in TOOLS:
        assert f"mcp__pathway-mcp__{tool}" in agent
    for command in ("report.md", "report_single.md"):
        text = _text(".claude", "commands", command)
        assert "pathway-agent" in text and '"pathways": [...]' in text
    assert "agent_pathways.json" in _text(".claude", "commands", "report.md")


def test_the_prompts_keep_the_rules_the_live_test_taught():
    agent = _text(".claude", "agents", "pathway-agent.md")
    assert "carries NO\n  `gene` field" in agent and "Never type a value you annotated" in agent
    assert "Do not quote the control's numbers" in agent or "do not quote the control's numbers" in _text("src", "ccrcc", "mcp_servers", "pathway.py")


def test_the_server_defines_the_four_tools():
    text = _text("src", "ccrcc", "mcp_servers", "pathway.py")
    assert tuple(re.findall(r"@mcp\.tool\([^)]*\)\s*\n\s*def\s+(\w+)", text)) == TOOLS


def test_mcp_call_knows_the_cell_and_pathway_servers():
    spec = importlib.util.spec_from_file_location("mcp_call", ROOT / "scripts" / "mcp_call.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    assert mod.SERVERS["pathway"] == "ccrcc.mcp_servers.pathway" and mod.SERVERS["cell"] == "ccrcc.mcp_servers.cell"


def test_the_pathways_tab_template_compiles():
    env = Environment(loader=FileSystemLoader(ROOT / "src" / "ccrcc" / "report_assets"))
    env.filters.update({name: str for name in ("evattr", "cite", "statement_html", "fmt")})   # render.py defines these
    env.get_template("block13_tabs.html.j2")


@needs_data
def test_pathway_activity_returns_the_14_pathways_with_both_cohorts():
    from ccrcc.mcp_servers.pathway import pathway_activity
    recs = pathway_activity()
    assert len(recs) == 14
    for r in recs:
        assert r["evidence_id"].startswith("EV:pathway_activity:")
        assert set(r["per_cohort"]) == {"CPTAC", "TCGA-KIRC"}
        assert r["cohorts_up"] + r["cohorts_down"] <= 2
    for name in ("Hypoxia", "VEGF"):          # two of the pre-registered controls (M61): up in both cohorts
        (r,) = pathway_activity(name)
        assert r["name"] == name and r["cohorts_up"] == 2


@needs_data
def test_tf_activity_and_top_tfs():
    from ccrcc.mcp_servers.pathway import tf_activity, top_tfs
    for tf in ("HIF1A", "EPAS1"):              # the other controls
        assert tf_activity(tf)["cohorts_up"] == 2
    assert "message" in tf_activity("NOT_A_TF")

    def mean_t(r):
        return sum(v["t"] for v in r["per_cohort"].values()) / len(r["per_cohort"])

    up = top_tfs("up", 12)
    assert len(up) == 12
    keys = [(r["cohorts_up"], mean_t(r)) for r in up]
    assert keys == sorted(keys, reverse=True)
    down = top_tfs("down", 12)
    keys = [(-r["cohorts_down"], mean_t(r)) for r in down]
    assert keys == sorted(keys)


@needs_data
def test_communication_returns_pairs_that_contain_the_gene_in_tumour_score_order():
    from ccrcc.mcp_servers.pathway import communication
    recs = communication("VEGFA", 5)
    assert 1 <= len(recs) <= 5
    for r in recs:
        assert "VEGFA" in r["ligand"].split("_") + r["receptor"].split("_")
        assert {"sender", "receiver", "score_tumor", "score_normal", "log2_change"} <= set(r)
    scores = [r["score_tumor"] for r in recs]
    assert scores == sorted(scores, reverse=True)
    miss = communication("ZZZ_NOT_A_GENE")
    assert len(miss) == 1 and "message" in miss[0]


@needs_data
def test_every_record_the_tools_return_exists_in_the_graph():
    from ccrcc.mcp_servers.common import store
    from ccrcc.mcp_servers.pathway import communication, pathway_activity, tf_activity, top_tfs
    ids = [r["evidence_id"] for r in pathway_activity() + top_tfs("up", 10) + top_tfs("down", 10) + communication("VEGFA", 10)]
    ids.append(tf_activity("HIF1A")["evidence_id"])
    res = store().check_evidence_ids(ids)
    assert res["invalid"] == [] and len(res["valid"]) == len(set(ids))


@pytest.mark.skipif(not (GRAPH_DB.exists() and GRAPH_DB.stat().st_size > 0), reason="needs the v4 graph")
def test_the_archived_live_test_verifies_as_recorded(tmp_path):
    """Attempt 4 of the short live test (runs/2026-12-26_pathways_smoke4): 9 findings submitted, 8 kept; the one dropped is a
    CA9 statement that said 'replicated in TCGA' while citing only CPTAC records (the cohort-scope guard)."""
    import shutil
    from ccrcc.verify import verify_agents
    src = ROOT / "runs" / "2026-12-26_pathways_smoke4"
    note = json.loads((src / "attempt_note.json").read_text(encoding="utf-8"))
    assert note["passed"] is True and note["criteria"]["argument_errors"] == 0
    for name in ("agent_pathways.json", "basis.json", "convergence.json"):
        shutil.copy(src / name, tmp_path / name)
    rep = verify_agents(tmp_path)["agents"]["agent_pathways.json"]
    assert (rep["submitted"], rep["kept"], rep["dropped"], rep["ids_removed"]) == (9, 8, 1, 0)
    assert "TCGA-KIRC" in rep["dropped_detail"][0]["scope_mismatch"]
