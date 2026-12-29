"""Adversarial TDD tests for Round 4 (Codex review fixes) — Kidney (ccRCC).

Tests structured QA v2 (numeric context/conflict, symmetric boolean, ranking subject/position/polarity,
unicode/scientific notation, multi-subject/context shifts), real QA v2 integration (evals/qa_v2.yaml,
grade_answers_v2, run_qa structured mode while keeping legacy qa.yaml untouched), and extended HGNC
alias & standalone package edge cases.
"""
from __future__ import annotations

import json
from pathlib import Path

import pytest

from ccrcc import evaluate
from ccrcc.atlas_app import mcp_server as M
from ccrcc.atlas_app import packages as P
from ccrcc.atlas_app.contracts import SUPPORTED_SCHEMA_VERSION
from ccrcc.graph import GraphStore
from ccrcc.paths import ROOT


# ------------------------------------------------------------------ Bug 1: Conflicting numeric values & context
def test_codex_bug1_rejects_conflicting_numeric_values_in_same_context():
    # Exact Codex counterexample
    r = evaluate.grade_answer_structured(
        "AQP8 decreased, log2FC = -5.76 and log2FC = -99.",
        {"expected_direction": "down", "expected_numeric": {"value": -5.76, "tol": 0.01}},
    )
    assert not r["correct"], r

    # Generalised ccRCC phrasings / conflicting numbers / ambiguous "or" / context swap
    for ans in (
        "CA9 protein is increased (log2FC = +2.27 and log2FC = +18.0).",
        "CA9 RNA log2FC is +6.31 or +1.20 in CPTAC tumours.",
        "CA9 increased with log2FC = 2.27e0 and log2FC = 9.5e0.",
        "In CPTAC discovery CA9 log2FC = +9.0, whereas in TCGA-KIRC log2FC = +2.27.",
    ):
        val = 6.31 if "6.31" in ans else 2.27
        ctx = "cptac" if "TCGA-KIRC" in ans else None
        spec = {"expected_direction": "up", "expected_numeric": {"value": val, "tol": 0.05, "context": ctx}}
        res = evaluate.grade_answer_structured(ans, spec)
        assert not res["correct"], (ans, res)


def test_numeric_context_distinguishes_ci_other_metrics_unicode_and_scientific_notation():
    spec = {"expected_direction": "up", "expected_numeric": {"value": 2.27, "tol": 0.05}}

    for ans in (
        "CA9 protein is increased in ccRCC: log2FC = +2.27 (95% CI [1.95, 2.59], padj = 4.2e-40).",
        "CA9 protein log2FC = 2.27e0 (p = 1.1e-38 across 110 tumours).",
        "In CPTAC CA9 protein log2FC = +2.27; in TCGA-KIRC RNA log2FC = +6.10.",
    ):
        s = dict(spec)
        if "TCGA-KIRC" in ans:
            s = {"expected_direction": "up", "expected_numeric": {"value": 2.27, "tol": 0.05, "context": "cptac"}}
        res = evaluate.grade_answer_structured(ans, s)
        assert res["correct"], (ans, res)

    # Unicode minus and fraction/percentage handling
    res_frac = evaluate.grade_answer_structured(
        "VHL copy-number loss frequency is 0.79 (79%).",
        {"expected_numeric": {"metric": "fraction", "value": 0.79, "tol": 0.02}},
    )
    assert res_frac["correct"], res_frac

    res_frac_conflict = evaluate.grade_answer_structured(
        "VHL copy-number loss frequency is 0.79 and 0.12.",
        {"expected_numeric": {"metric": "fraction", "value": 0.79, "tol": 0.02}},
    )
    assert not res_frac_conflict["correct"], res_frac_conflict

    # Wrong gene attribution must fail
    res_wrong_gene = evaluate.grade_answer_structured(
        "UMOD has log2FC = +2.27 while CA9 has log2FC = -3.10.",
        {"expected_subject": "CA9", "expected_direction": "up", "expected_numeric": {"value": 2.27, "tol": 0.05}},
    )
    assert not res_wrong_gene["correct"], res_wrong_gene


# ------------------------------------------------------------------ Bug 2: Symmetric boolean validation
@pytest.mark.parametrize("ans", [
    "Yes",
    "Yes.",
    "Yes, it was measured.",
    "Yes, EGLN3 was quantified in the CPTAC proteome.",
    "Yes and no.",
    "Unknown.",
    "Cannot be determined from the data.",
    "Insufficient evidence.",
    "",
    "   ",
    "It is not unmeasured.",
    "No, it was measured.",
    "Yes, it was not measured.",
    "Neither yes nor no.",
])
def test_codex_bug2_expected_boolean_false_rejects_affirmatives_unknowns_and_contradictions(ans):
    r = evaluate.grade_answer_structured(ans, {"expected_boolean": False})
    assert not r["correct"], (ans, r)


@pytest.mark.parametrize("ans,expected_kind", [
    ("No", "negative_result"),
    ("No.", "negative_result"),
    ("No, it was not measured.", "not_measured"),
    ("Not available.", "not_measured"),
])
def test_codex_bug2_expected_boolean_false_accepts_clear_negatives_and_classifies_status(ans, expected_kind):
    r = evaluate.grade_answer_structured(ans, {"expected_boolean": False})
    assert r["correct"], (ans, r)
    assert r["status_classification"] == expected_kind
    # Absence of evidence and not_detected must NOT be equated with proof of not_measured
    r_noev = evaluate.grade_answer_structured("No evidence of EGLN3 in the CPTAC proteome.", {"expected_boolean": False})
    assert not r_noev["correct"] and r_noev["status_classification"] == "no_evidence" and r_noev["verdict"] == "abstain_review"
    r_nodet = evaluate.grade_answer_structured("Not detected.", {"expected_boolean": False})
    assert not r_nodet["correct"] and r_nodet["status_classification"] == "not_detected"


@pytest.mark.parametrize("ans", [
    "Yes",
    "Yes.",
    "Yes, it was measured.",
    "Yes, CA9 is detected in the CPTAC proteome.",
])
def test_codex_bug2_expected_boolean_true_accepts_clear_affirmatives(ans):
    r = evaluate.grade_answer_structured(ans, {"expected_boolean": True})
    assert r["correct"], (ans, r)


@pytest.mark.parametrize("ans", [
    "No",
    "No.",
    "No, it was not measured.",
    "Not detected.",
    "Not available.",
    "Yes and no.",
    "Unknown.",
    "",
    "Yes, it was not measured.",
    "It is not unmeasured, actually absent.",
])
def test_codex_bug2_expected_boolean_true_rejects_negatives_unknowns_and_contradictions(ans):
    r = evaluate.grade_answer_structured(ans, {"expected_boolean": True})
    assert not r["correct"], (ans, r)


# ------------------------------------------------------------------ Bug 3: Ranking subject, position, polarity, context
@pytest.mark.parametrize("ans", [
    "CA9 does not rank first.",
    "CA9 is not the top-ranked gene.",
    "CA9 ranks second.",
    "CA9 ranks last.",
    "CA9 is among the top genes.",
    "CA9 is not first; VHL is first.",
    "VHL ranks first, followed by CA9.",
    "CA9 was previously first but is now second.",
    "CA9 ranks first in protein expression but not in convergence.",
    "CA9 does not rank #1 in convergence.",
    "Not CA9, but EGFR is the top-ranked gene.",
])
def test_codex_bug3_ranking_rejects_negated_demoted_vague_or_wrong_context_claims(ans):
    r = evaluate.grade_answer_structured(
        ans,
        {"expected_top_gene": "CA9", "expected_ranking_context": "convergence", "pattern": "CA9"},
    )
    assert not r["correct"], (ans, r)


@pytest.mark.parametrize("ans", [
    "CA9 ranks first.",
    "CA9 is the top-ranked gene in the deterministic convergence ranking.",
    "Rank #1 in convergence is CA9, followed by VHL.",
    "CA9 ranks first in convergence (not VHL).",
])
def test_codex_bug3_ranking_accepts_valid_top1_claims(ans):
    r = evaluate.grade_answer_structured(
        ans,
        {"expected_top_gene": "CA9", "expected_ranking_context": "convergence", "pattern": "CA9"},
    )
    assert r["correct"], (ans, r)


def test_ranking_rejects_wrong_profile_when_target_context_is_omitted():
    r = evaluate.grade_answer_structured(
        "CA9 ranks first in protein expression.",
        {"expected_top_gene": "CA9", "expected_ranking_context": "convergence", "pattern": "CA9"},
    )
    assert not r["correct"], r


# ------------------------------------------------------------------ Section 3: Real QA v2 integration
def test_qa_v2_spec_and_grade_answers_v2_integration(tmp_path: Path):
    spec_path = ROOT / "evals" / "qa_v2.yaml"
    assert spec_path.is_file(), "versioned evals/qa_v2.yaml must exist separately from frozen qa.yaml"

    answers = [
        {"id": "q01", "answer": "Chromosome arm 3p leads all 44 arms with median per-gene loss frequency 0.80 across 486 genes."},
        {"id": "q02", "answer": "CA9 protein is increased in ccRCC tumours (CPTAC log2FC = +2.27)."},
        {"id": "q03", "answer": "Girentuximab reached phase 3 targeting CA9."},
        {"id": "q04", "answer": "VHL ranks first in Open Targets association score for ccRCC."},
        {"id": "q05", "answer": "No, EGLN3 is not measured in the CPTAC ccRCC proteome."},
        {"id": "q06", "answer": "VHL copy-number loss frequency in CPTAC ccRCC tumours is 0.79."},
        {"id": "q07", "answer": "Belzutifan is an approved drug targeting EPAS1."},
        {"id": "q08", "answer": "CA9 ranks first in the deterministic convergence ranking."},
        {"id": "q09", "answer": "UMOD protein is decreased in ccRCC tumours versus normal kidney."},
        {"id": "q10", "answer": "HIF1A and EPAS1 are high-confidence STRING partners of CA9."},
    ]
    ans_path = tmp_path / "answers_good.json"
    ans_path.write_text(json.dumps(answers), encoding="utf-8")
    res_good = evaluate.grade_answers_v2(ans_path, "test-model")
    assert res_good["grader_version"] == "structured_v3"
    res_good_v21 = evaluate.grade_answers_v2(ans_path, "test-model", legacy_v21=True)
    assert res_good_v21["grader_version"] == "structured_v2"
    assert res_good_v21["correct"] == res_good_v21["total"] == 10
    assert len(res_good["qa_spec_sha256"]) == 64
    assert res_good["correct"] == res_good["total"] == 10, [r for r in res_good["results"] if not r["correct"]]

    bad = list(answers)
    bad[1] = {"id": "q02", "answer": "CA9 protein is increased, log2FC = +2.27 and log2FC = +99."}
    bad[4] = {"id": "q05", "answer": "Yes"}
    bad[7] = {"id": "q08", "answer": "CA9 does not rank first in convergence."}
    bad_path = tmp_path / "answers_bad.json"
    bad_path.write_text(json.dumps(bad), encoding="utf-8")
    res_bad = evaluate.grade_answers_v2(bad_path, "test-model")
    assert res_bad["correct"] == 7
    by_id = {r["id"]: r for r in res_bad["results"]}
    assert not by_id["q02"]["correct"] and by_id["q02"]["reasons"]
    assert not by_id["q05"]["correct"] and by_id["q05"]["reasons"]
    assert not by_id["q08"]["correct"] and by_id["q08"]["reasons"]


# ------------------------------------------------------------------ Section 5.3: Extended HGNC alias & standalone checks
def test_hgnc_alias_edge_cases_collisions_ambiguity_and_verify_claims_scope(tmp_path: Path, monkeypatch):
    monkeypatch.setattr("ccrcc.literature_entities.resolve_gene", lambda _g: (_ for _ in ()).throw(FileNotFoundError("standalone")))

    src = tmp_path / "pkg_standalone"
    src.mkdir()
    st = GraphStore(src / "kg.sqlite")
    st.add_node("HGNC:29834", "Gene", "COXFA4L2", symbol="COXFA4L2")
    st.add_node("HGNC:1", "Gene", "GENE_A", symbol="GENE_A")
    st.add_node("HGNC:2", "Gene", "GENE_B", symbol="GENE_B")
    st.add_node("MONDO:0005005", "Disease", "ccRCC")
    ev_cptac = "EV:omics_de:coxfa4l2cptac"
    ev_tcga = "EV:tcga_de:coxfa4l2tcga"
    st.add_evidence(
        ev_cptac, "omics_de", "DATASET:CPTAC", date="2026-11-03",
        gene="COXFA4L2", layer="rna", log2fc=6.75, padj=1e-40, significant=True,
    )
    st.add_evidence(
        ev_tcga, "tcga_de", "DATASET:TCGA_KIRC", date="2026-11-03",
        gene="COXFA4L2", layer="rna", log2fc=5.90, padj=1e-35, significant=True,
    )
    ev_gene_a = "EV:omics_de:geneacoll1"
    st.add_evidence(
        ev_gene_a, "omics_de", "DATASET:CPTAC", date="2026-11-03",
        gene="GENE_A", layer="rna", log2fc=1.5, padj=1e-4, significant=True,
    )
    st.add_claim("HGNC:29834", "upregulated_in", "MONDO:0005005", ev_cptac)
    st.add_claim("HGNC:29834", "upregulated_in", "MONDO:0005005", ev_tcga)
    st.add_claim("HGNC:1", "upregulated_in", "MONDO:0005005", ev_gene_a)
    st.conn.commit()
    st.conn.close()
    (src / "chunks.json").write_text("[]", encoding="utf-8")
    # Include an alias collision ("GENE_A": "GENE_B") to prove canonical node GENE_A takes precedence over aliases
    (src / "aliases.json").write_text(
        json.dumps({"AMBIG1": ["GENE_A", "GENE_B"], "OLD_A": "GENE_A", "GENE_A": "GENE_B"}),
        encoding="utf-8",
    )
    P._write_manifest(
        src,
        {
            "atlas_id": "standalone_ccrcc",
            "title": "Standalone ccRCC Alias Test",
            "version": "1.0.0",
            "schema_version": SUPPORTED_SCHEMA_VERSION,
            "disease": "clear cell renal cell carcinoma",
            "contrast_label": "tumour vs normal",
            "is_synthetic": True,
            "redistributable": True,
            "license": "MIT",
            "provenance": "synthetic test",
        },
        ["kg.sqlite", "chunks.json", "aliases.json"],
    )
    pm = P.PackageManager(home=tmp_path / "home")
    pm.install("standalone_ccrcc", source=src)
    svc = M.AtlasMCPService(home=tmp_path / "home")

    canon = svc.explore_gene("standalone_ccrcc", "COXFA4L2")
    assert canon["found"] is True and not canon.get("alias_resolved")

    obs = svc.explore_gene("standalone_ccrcc", "NDUFA4L2")
    assert obs["found"] is True and obs["resolved_gene"] == "COXFA4L2" and obs["alias_resolved"] is True

    amb = svc.explore_gene("standalone_ccrcc", "AMBIG1")
    assert amb["found"] is False

    ok_claim = svc.verify_claims(
        "standalone_ccrcc",
        [{"gene": "NDUFA4L2", "statement": "COXFA4L2 RNA is increased in CPTAC ccRCC tumours.", "evidence_ids": [ev_cptac]}],
    )
    assert ok_claim["all_passed"] is True, ok_claim

    scope_bad = svc.verify_claims(
        "standalone_ccrcc",
        [{"gene": "NDUFA4L2", "statement": "In CPTAC ccRCC tumours, COXFA4L2 RNA is increased.", "evidence_ids": [ev_tcga]}],
    )
    assert scope_bad["all_passed"] is False
    assert any("scope" in e.lower() or "cptac" in e.lower() or "tcga" in e.lower() for e in scope_bad["claims"][0]["errors"])

    res_coll = svc.explore_gene("standalone_ccrcc", "GENE_A")
    assert res_coll["found"] is True and res_coll["gene"] == "GENE_A" and not res_coll.get("alias_resolved")


def test_qa_grade_answers_structured_flag_and_legacy_separation(tmp_path: Path):
    answers = [{"id": f"q{i:02d}", "answer": "No"} for i in range(1, 11)]
    ans_in = tmp_path / "in.json"
    ans_in.write_text(json.dumps(answers), encoding="utf-8")
    res_v3 = evaluate.grade_answers(ans_in, "cli-test", structured=True)
    assert res_v3["grader_version"] == "structured_v3" and res_v3["correct"] == 1 and res_v3["total"] == 10
    res_v21 = evaluate.grade_answers(ans_in, "cli-test", structured=True, legacy_v21=True)
    assert res_v21["grader_version"] == "structured_v2" and res_v21["correct"] == 1 and res_v21["total"] == 10
    res_legacy = evaluate.grade_answers(ans_in, "cli-test", structured=False)
    assert res_legacy["grader_version"] == "legacy_regex_v1" and res_legacy["total"] == 10
    # Unrelated/directionless text must fail expected_direction even without expected_numeric or pattern
    assert not evaluate.grade_answer_structured("No", {"expected_direction": "down"})["correct"]
    assert not evaluate.grade_answer_structured("Unchanged in tumours.", {"expected_direction": "up"})["correct"]
