"""The read-only MCP server of the ccRCC atlas: the real stdio start in a clean subprocess, the eight tools and two prompts, the claim check (an altered value, a reversed
direction, a wrong gene and a cohort-scope violation are rejected), and the configuration of each client (JSON and TOML). The real graph is used only when it is on the machine."""
import asyncio
import json
import os
import sys
import tomllib
from pathlib import Path

import pytest

from ccrcc.atlas_app import mcp_server as M
from ccrcc.atlas_app import packages as P
from ccrcc.paths import GRAPH_DB, ROOT

TOOLS = {"list_atlases", "list_cohorts", "explore_gene", "search_evidence", "get_evidence", "plot_data_gene", "numeric_annotation", "verify_claims"}
PROMPTS = {"verified_atlas_answer", "atlas_with_literature"}


@pytest.fixture()
def home(tmp_path):
    h = tmp_path / "home"
    P.PackageManager(home=h).install("demo")
    return h


@pytest.fixture()
def svc(home):
    return M.AtlasMCPService(home=home)


def _ids(svc, gene="DEMO_CA9"):
    recs = svc.explore_gene("demo", gene)["records"]
    return {(r["type"], r["props"].get("layer")): r for r in recs}


def test_the_server_starts_over_stdio_in_a_clean_subprocess_and_serves_the_tools_and_prompts(home):
    from mcp import ClientSession, StdioServerParameters
    from mcp.client.stdio import stdio_client

    async def go():
        env = {**os.environ, "ATLAS_HOME": str(home), "PYTHONPATH": str(ROOT / "src"), "PYTHONUNBUFFERED": "1"}
        params = StdioServerParameters(command=sys.executable, args=["-m", "ccrcc.atlas_app.mcp_server"], env=env)
        async with stdio_client(params) as (r, w):
            async with ClientSession(r, w) as s:
                await s.initialize()
                tools = {t.name for t in (await s.list_tools()).tools}
                prompts = {p.name for p in (await s.list_prompts()).prompts}
                atl = await s.call_tool("list_atlases", {})
                gene = await s.call_tool("explore_gene", {"atlas_id": "demo", "gene": "DEMO_CA9"})
                return tools, prompts, json.loads(atl.content[0].text), json.loads(gene.content[0].text)
    tools, prompts, atl, gene = asyncio.run(asyncio.wait_for(go(), timeout=90))
    assert tools == TOOLS and prompts == PROMPTS
    assert atl["all_integrity_ok"] and atl["atlases"][0]["atlas_id"] == "demo"
    assert gene["found"] and gene["records"][0]["type"] == "omics_de"


def test_search_get_evidence_cohorts_and_plot_data_come_from_the_package(svc):
    assert svc.list_cohorts("demo")["count"] == 3
    hits = svc.search_evidence("demo", "DEMO_CA9 protein higher in tumour")["records"]
    assert hits and all(h["atlas_id"] == "demo" for h in hits)
    ids = [r["evidence_id"] for r in svc.explore_gene("demo", "DEMO_CA9")["records"]][:2]
    got = svc.get_evidence("demo", ids + ["EV:omics_de:000000000000"])
    assert got["valid_count"] == 2 and got["invalid_ids"] == ["EV:omics_de:000000000000"]
    plot = svc.plot_data_gene("demo", "DEMO_CA9")
    assert plot["found"] and {s["layer"] for s in plot["expression_by_cohort"]} == {"rna", "protein"} and plot["composition_or_purity"]
    assert svc.plot_data_gene("demo", "NOT_A_GENE")["found"] is False


def test_a_claim_with_its_annotation_passes_and_altered_claims_do_not(svc):
    rna = _ids(svc)[("omics_de", "rna")]
    ann = svc.numeric_annotation("demo", rna["evidence_id"], ["log2fc"], "6.2")
    assert ann["annotation"].startswith("[gene=DEMO_CA9") and ann["numeric_claim"]["field"] == ["log2fc"]
    good = {"statement": f"DEMO_CA9 RNA is higher in tumour than normal kidney in the CPTAC cohort (log2FC {ann['annotation']}).", "gene": "DEMO_CA9",
            "evidence_ids": [rna["evidence_id"]], "numeric_claims": [ann["numeric_claim"]]}
    assert svc.verify_claims("demo", [good])["all_passed"]
    cases = {
        "value": ("DEMO_CA9 RNA is higher in tumour than normal kidney (log2FC 9.99).", "unmatched numbers"),
        "direction": ("DEMO_CA9 RNA is lower in tumour than normal kidney (log2FC 6.20).", "direction contradiction"),
        "cohort scope": ("DEMO_CA9 RNA replicates in the TCGA cohort (log2FC 6.20).", "cohort scope"),
    }
    for name, (text, why) in cases.items():
        res = svc.verify_claims("demo", [{"statement": text, "gene": "DEMO_CA9", "evidence_ids": [rna["evidence_id"]]}])
        assert not res["all_passed"] and why in " ".join(res["errors"]), name
    umod = svc.explore_gene("demo", "DEMO_UMOD")["records"][0]["evidence_id"]
    wrong = svc.verify_claims("demo", [{"statement": "DEMO_UMOD RNA is lower in tumour (log2FC -6.50).", "gene": "DEMO_CA9", "evidence_ids": [umod]}])
    assert not wrong["all_passed"] and "not linked to gene" in " ".join(wrong["errors"])
    assert not svc.verify_claims("demo", [{"statement": "no evidence cited", "evidence_ids": []}])["all_passed"]       # the schema needs an evidence id


def test_the_server_never_writes_to_the_package_and_a_missing_atlas_is_an_error_not_a_crash(svc, home):
    before = {p: p.stat().st_mtime_ns for p in home.rglob("*") if p.is_file()}
    svc.explore_gene("demo", "DEMO_CA9"); svc.search_evidence("demo", "DEMO_UMOD"); svc.plot_data_gene("demo", "DEMO_CA9")
    assert before == {p: p.stat().st_mtime_ns for p in home.rglob("*") if p.is_file()}
    assert "error" in svc.explore_gene("ccrcc", "CA9")


def test_the_client_configurations_are_valid_json_and_toml(tmp_path):
    for client in ("claude-desktop", "claude-code", "antigravity", "generic"):
        doc = json.loads(M.render_mcp_config(client, home=tmp_path))
        entry = doc["mcpServers"]["kidney-atlas"]
        assert Path(entry["command"]).is_absolute() and entry["args"] == ["-m", "ccrcc.atlas_app.mcp_server"]
        assert entry["env"]["PYTHONUNBUFFERED"] == "1" and entry["env"]["ATLAS_HOME"] == str(tmp_path.resolve())
        assert (entry.get("type") == "stdio") == (client == "claude-code")
    toml = tomllib.loads(M.render_mcp_config("codex"))
    srv = toml["mcp_servers"]["kidney_atlas"]
    assert srv["startup_timeout_sec"] == 30 and srv["args"] == ["-m", "ccrcc.atlas_app.mcp_server"] and srv["env"]["PYTHONUNBUFFERED"] == "1"
    assert M.render_mcp_config("claude-code-command").startswith("claude mcp add kidney-atlas --scope user")
    assert "\\\\" not in M.render_mcp_config("claude-code-command") and "-e PYTHONUNBUFFERED=1 -- \"" in M.render_mcp_config("claude-code-command")
    with pytest.raises(ValueError):
        M.render_mcp_config("vscode")
    assert "ucatlas" not in M.render_mcp_config("generic") and "agentic-atlas" not in M.render_mcp_config("generic")


def test_the_cli_installs_checks_explores_and_prints_a_configuration(home, tmp_path, capsys):
    from ccrcc.atlas_app import cli
    h = tmp_path / "cli_home"
    assert cli.main(["--home", str(h), "install", "demo", "--json"]) == 0
    assert json.loads(capsys.readouterr().out)["atlas_id"] == "demo"
    assert cli.main(["--home", str(h), "doctor", "--json"]) == 0
    assert json.loads(capsys.readouterr().out)["ok"] is True
    assert cli.main(["--home", str(h), "explore", "--atlas", "demo", "--gene", "DEMO_CA9", "--json"]) == 0
    assert json.loads(capsys.readouterr().out)[0]["gene"] == "DEMO_CA9"
    assert cli.main(["--home", str(h), "mcp", "config", "--client", "codex"]) == 0
    assert tomllib.loads(capsys.readouterr().out)["mcp_servers"]["kidney_atlas"]["startup_timeout_sec"] == 30
    assert cli.main(["--home", str(h), "explore", "--atlas", "ccrcc"]) == 1                       # not installed: an error message, not a traceback
    assert cli.main(["--home", str(h), "remove", "demo"]) == 0


@pytest.mark.skipif(not GRAPH_DB.exists(), reason="needs the local ccRCC graph")
def test_on_the_real_graph_ca9_enpp3_and_hk2_are_explored_annotated_and_verified(tmp_path):
    h = tmp_path / "real"
    P.PackageManager(home=h).install("ccrcc")
    svc = M.AtlasMCPService(home=h)
    for gene in ("CA9", "ENPP3", "HK2"):
        recs = svc.explore_gene("ccrcc", gene, limit=15)["records"]
        rna = next(r for r in recs if r["type"] == "omics_de" and r["props"].get("layer") == "rna")
        lfc = rna["props"]["log2fc"]
        ann = svc.numeric_annotation("ccrcc", rna["evidence_id"], ["log2fc"], f"{lfc:.3g}")
        direction = "higher" if lfc > 0 else "lower"
        claim = {"statement": f"{gene} RNA is {direction} in the CPTAC tumours than in normal kidney (log2FC {ann['annotation']}).", "gene": gene,
                 "evidence_ids": [rna["evidence_id"]], "numeric_claims": [ann["numeric_claim"]]}
        assert svc.verify_claims("ccrcc", [claim])["all_passed"], gene
        altered = {**claim, "statement": f"{gene} RNA is {direction} in the CPTAC tumours than in normal kidney (log2FC {lfc + 3:.3g})."}
        altered.pop("numeric_claims")
        assert not svc.verify_claims("ccrcc", [altered])["all_passed"], gene
        tcga = next((r for r in recs if r["type"] == "tcga_de"), None)
        if tcga is not None:
            scope = {"statement": f"{gene} RNA is {direction} in the CPTAC cohort (log2FC {tcga['props']['log2fc']:.3g}).", "gene": gene, "evidence_ids": [tcga["evidence_id"]]}
            assert not svc.verify_claims("ccrcc", [scope])["all_passed"], gene
