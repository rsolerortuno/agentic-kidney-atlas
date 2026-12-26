"""The germline Mendelian-randomisation tools of the ccRCC external server (B19-P3): the records that germline.py loaded into
the v4 graph (one per gene and layer) become readable by the external agent. The wiring tests need no data; the record tests
read the graph and data/processed/germline_mr_*.parquet (git-ignored) and skip in a clean clone."""
import re

import pytest

from ccrcc.paths import GRAPH_DB, PROCESSED, ROOT

LAYERS = ("plasma", "kidney_tissue_eqtl", "kidney_tissue_sqtl", "kidney_tissue_tuqtl", "immune_cell")
HAVE = GRAPH_DB.exists() and GRAPH_DB.stat().st_size > 0 and all((PROCESSED / f"germline_mr_{l}.parquet").exists() for l in LAYERS)
needs_data = pytest.mark.skipif(not HAVE, reason="needs the v4 graph and data/processed/germline_mr_<layer>.parquet")


def _text(*parts):
    return ROOT.joinpath(*parts).read_text(encoding="utf-8")


def test_the_tools_are_defined_and_the_external_agent_may_call_them():
    tools = re.findall(r"@mcp\.tool\([^)]*\)\s*\n\s*def\s+(\w+)", _text("src", "ccrcc", "mcp_servers", "external.py"))
    assert "mendelian_randomization" in tools and "mr_hits" in tools
    agent = _text(".claude", "agents", "agente-externo.md")
    for t in ("mendelian_randomization", "mr_hits", "mouse_phenotype"):
        assert f"mcp__external-mcp__{t}" in agent
    assert "never that inhibiting the gene treats an established" in agent
    for command in ("informe.md", "informe_single.md"):
        assert "germline Mendelian randomisation shows" in _text(".claude", "commands", command)


def test_the_tool_text_does_not_repeat_the_digits_of_the_failed_plasma_control():
    doc = _text("src", "ccrcc", "mcp_servers", "external.py")
    assert "The plasma positive control was not met" in doc and "1 of 3" not in doc


@needs_data
def test_a_gene_tested_in_every_layer_returns_five_cited_blocks():
    from ccrcc.mcp_servers.common import store
    from ccrcc.mcp_servers.external import mendelian_randomization
    r = mendelian_randomization("NAPRT")                       # one of the four genes tested in all five layers
    blocks = [k for k in r if k != "gene"]
    assert blocks == ["plasma_protein", "kidney_tissue_expression", "kidney_splicing", "kidney_transcript_usage", "immune_cell_expression"]
    ids = []
    for k in blocks:
        b = r[k]
        assert b["evidence_id"].startswith("EV:germline_etiology_mr:") and b["gene"] == "NAPRT"
        assert {"beta", "odds_ratio_per_sd", "p", "q", "direction", "n_instruments"} <= set(b)
        ids.append(b["evidence_id"])
    assert store().check_evidence_ids(ids)["invalid"] == []
    miss = mendelian_randomization("ZZZ_NOT_A_GENE")
    assert all("message" in miss[k] for k in miss if k != "gene")


@needs_data
def test_mr_hits_orders_by_p_and_cites_each_row():
    from ccrcc.mcp_servers.common import store
    from ccrcc.mcp_servers.external import mr_hits
    rows = mr_hits("plasma", 6)
    assert len(rows) == 6 and [r["p"] for r in rows] == sorted(r["p"] for r in rows)
    assert "TYMP" in [r["gene"] for r in mr_hits("plasma", 25)]      # recovered in Block 17 against the published list
    assert store().check_evidence_ids([r["evidence_id"] for r in rows])["invalid"] == []
    assert {"odds_ratio_per_sd", "q", "direction", "colocalises_with_kidney_cancer_gwas"} <= set(rows[0])
    assert "message" in mr_hits("not_a_layer")[0]
