"""Regression tests for the 2026-12-29 scientific integrity audit fixes (ccRCC).

Covers:
- Contradiction-aware structured QA grading (v2) and v4 44-arm chromosome-loss check (3p top at median 0.80 across 486 genes),
  preserving historical evals/qa.yaml and evals/qa_answers.json untouched.
- HGNC previous-symbol alias resolution (NDUFA4L2 -> COXFA4L2) in the standalone read-only MCP package server.
- Persistence of duplicates_removed counts in verify_agents() and verify_final().
- Per-transcript SHA-256 and byte-size traceability in X5 audit_tool_replies.
"""
from __future__ import annotations

import importlib.util
import json
from pathlib import Path

import pytest

from ccrcc import evaluate, semantic, verify
from ccrcc.atlas_app import mcp_server as M
from ccrcc.atlas_app import packages as P
from ccrcc.atlas_app.contracts import SUPPORTED_SCHEMA_VERSION
from ccrcc.graph import GraphStore
from ccrcc.paths import PROCESSED, ROOT


def test_structured_qa_rejects_contradictions_and_preserves_concise_negatives():
    r1 = evaluate.grade_answer_structured("CA9 decreased, not increased", {"expected_direction": "up"})
    assert not r1["correct"] and r1["reasons"]

    r2 = evaluate.grade_answer_structured("EGFR ranks first, not CA9", {"expected_top_gene": "CA9"})
    assert not r2["correct"] and r2["reasons"]

    r3 = evaluate.grade_answer_structured(
        "CA9 is increased, log2FC = -6.3",
        {"expected_direction": "up", "expected_numeric": {"value": 6.31, "tol": 0.2}},
    )
    assert not r3["correct"] and len(r3["reasons"]) >= 2

    r4 = evaluate.grade_answer_structured(
        "CA9 is increased in ccRCC tumours (log2FC = +6.31).",
        {"expected_direction": "up", "expected_numeric": {"value": 6.31, "tol": 0.2}},
    )
    assert r4["correct"], r4["reasons"]

    r5 = evaluate.grade_answer_structured("No", {"expected_boolean": False})
    assert r5["correct"], r5["reasons"]


@pytest.mark.skipif(not (PROCESSED / "cnv_arm_summary.parquet").exists(), reason="Needs local cnv_arm_summary.parquet")
def test_v4_arm_loss_check_confirms_3p_leads_44_arms():
    res = evaluate.v4_arm_loss_check()
    assert res["n_arms_compared"] == 44
    assert res["top_arm"] == "3p"
    assert res["top_arm_n_genes"] == 486
    assert abs(res["top_arm_median_loss_freq"] - 0.80) < 1e-3


def test_atlas_app_resolves_hgnc_previous_symbols_without_fabricating(tmp_path: Path):
    src = tmp_path / "src_alias"
    src.mkdir()
    st = GraphStore(src / "kg.sqlite")
    st.add_node("HGNC:29834", "Gene", "COXFA4L2", symbol="COXFA4L2")
    st.add_node("MONDO:0005005", "Disease", "ccRCC")
    ev = "EV:omics_de:coxfa4l2alias"
    st.add_evidence(
        ev, "omics_de", "DATASET:CPTAC", date="2026-11-03",
        gene="COXFA4L2", layer="rna", log2fc=6.75, padj=1e-40, significant=True,
    )
    st.add_claim("HGNC:29834", "upregulated_in", "MONDO:0005005", ev)
    st.conn.commit()
    st.conn.close()
    (src / "chunks.json").write_text("[]", encoding="utf-8")
    P._write_manifest(
        src,
        {
            "atlas_id": "alias_ccrcc",
            "title": "Alias test ccRCC",
            "version": "1.0.0",
            "schema_version": SUPPORTED_SCHEMA_VERSION,
            "disease": "clear cell renal cell carcinoma",
            "contrast_label": "tumour vs normal",
            "is_synthetic": True,
            "redistributable": True,
            "license": "MIT",
            "provenance": "synthetic test",
        },
        ["kg.sqlite", "chunks.json"],
    )
    pm = P.PackageManager(home=tmp_path / "home")
    pm.install("alias_ccrcc", source=src)
    svc = M.AtlasMCPService(home=tmp_path / "home")

    # NDUFA4L2 resolves explicitly to COXFA4L2
    res = svc.explore_gene("alias_ccrcc", "NDUFA4L2", limit=5)
    assert res["found"] is True and res["count"] == 1
    assert res["resolved_gene"] == "COXFA4L2" and res["alias_resolved"] is True

    # plot_data_gene also resolves NDUFA4L2 -> COXFA4L2 explicitly
    pdata = svc.plot_data_gene("alias_ccrcc", "NDUFA4L2")
    assert pdata["found"] is True and pdata["resolved_gene"] == "COXFA4L2" and pdata["alias_resolved"] is True

    # Nonexistent gene never fabricates
    missing = svc.explore_gene("alias_ccrcc", "FAKEGENE999")
    assert missing["found"] is False and missing["count"] == 0 and "resolved_gene" not in missing


def test_verify_persists_duplicates_removed_in_agents_and_final(tmp_path: Path, monkeypatch):
    st = GraphStore(tmp_path / "kg.sqlite")
    ev = "EV:omics_de:dupcheck01"
    with st.batch():
        st.add_node("HGNC:1", "Gene", "CA9")
        st.add_node("MONDO:0005005", "Disease", "ccRCC")
        st.add_evidence(
            ev, "omics_de", "DATASET:CPTAC", date="2026-11-03",
            gene="CA9", layer="rna", log2fc=6.31, padj=1e-40, significant=True,
        )
        st.add_claim("HGNC:1", "upregulated_in", "MONDO:0005005", ev)
    monkeypatch.setattr(verify, "GraphStore", lambda: st)
    monkeypatch.setattr(verify.provenance, "run_store", lambda _d: st)
    monkeypatch.setattr(verify.provenance, "load_basis", lambda _d: None)
    monkeypatch.setattr(verify, "resolve_gene", lambda g: g)

    run_dir = tmp_path / "run"
    run_dir.mkdir()
    claim = {"evidence_id": ev, "field": ["log2fc"], "display": "6.31", "unit": "native"}
    ann = semantic.numeric_claim_text(claim, st.get_evidence([ev])[0])
    stmt = {
        "gene": "CA9",
        "statement": f"CA9 RNA increases by 6.31 {ann}.",
        "evidence_ids": [ev],
        "numeric_claims": [claim],
    }
    (run_dir / "agent_omics.json").write_text(json.dumps({"findings": [stmt]}), encoding="utf-8")
    rep_agents = verify.verify_agents(run_dir)
    assert rep_agents["agents"]["agent_omics.json"]["duplicates_removed"] == 1
    assert rep_agents["duplicates_removed_total"] == 1

    findings = {"agent_findings": {"omics": {"findings": [stmt]}}, "narrative": {"summary": [], "sections": {}}, "targets": []}
    fpath = run_dir / "findings.json"
    fpath.write_text(json.dumps(findings), encoding="utf-8")
    rep_final = verify.verify_final(fpath, write=False)
    assert rep_final["duplicates_removed"] == 1
    assert not (run_dir / "verification_final.json").exists()


def test_audit_tool_replies_records_transcript_sha256_and_policy(tmp_path: Path):
    spec = importlib.util.spec_from_file_location("audit_tool_replies_ccrcc", ROOT / "scripts" / "audit_tool_replies.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)

    class _DummyBlinder:
        def blind_obj(self, obj):
            return obj

        def blind_text(self, s):
            return s

        def encode_gene(self, g):
            return g

    tdir = tmp_path / "2026-12-26_v2blind1" / "transcripts"
    tdir.mkdir(parents=True)
    tfile = tdir / "omics-agent.jsonl"
    tfile.write_text(
        json.dumps({"message": {"content": [{"type": "tool_use", "id": "t1", "name": "mcp__omics-mcp__get_de_results"}]}}) + "\n"
        + json.dumps({"message": {"content": [{"type": "tool_result", "tool_use_id": "t1", "content": "{\"gene\":\"GENE_00001\"}"}]}}) + "\n",
        encoding="utf-8",
    )
    res = mod.audit(_DummyBlinder(), [tfile])
    assert res["exposed_replies"] == 0 and res["tool_replies"] == 1
    entry = res["per_transcript"][0]
    assert entry["run"] == "2026-12-26_v2blind1"
    assert len(entry["sha256"]) == 64 and entry["bytes"] == tfile.stat().st_size
    assert "outside git" in res["transcript_archive_policy"]
