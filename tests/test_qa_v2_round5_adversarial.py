"""Round 5 adversarial TDD suite and independent holdout validation set — Kidney (ccRCC).

Written BEFORE production fixes to reproduce Codex Errors 4-8 (plus cross-repo semantic
generalizations covering numerical retractions, conditional rankings, opposite biological events,
epistemic status separation, and entity negation) and to evaluate precision, sensitivity, false
positives, false negatives, and abstentions on a separate unseen holdout battery.
"""
from __future__ import annotations

import json
from pathlib import Path

import pytest

from ccrcc import evaluate


def _grade_single(qid: str, answer: str, tmp_path: Path) -> dict:
    p = tmp_path / f"{qid}.json"
    p.write_text(json.dumps([{"id": qid, "answer": answer}]), encoding="utf-8")
    res = evaluate.grade_answers_v2(p, "round5-test")
    return next(r for r in res["results"] if r["id"] == qid)


# ------------------------------------------------------------------ Error 4: Negated drug / antibody (girentuximab)
@pytest.mark.parametrize("ans", [
    "The antibody was not girentuximab.",
    "Girentuximab was not the antibody.",
    "The answer is not girentuximab.",
    "Girentuximab is an incorrect answer.",
    "It was another antibody, not girentuximab.",
])
def test_error4_rejects_negated_antibody(ans, tmp_path: Path):
    r = _grade_single("q03", ans, tmp_path)
    assert not r["correct"], (ans, r)


def test_error4_accepts_affirmed_antibody(tmp_path: Path):
    r = _grade_single("q03", "The antibody was girentuximab.", tmp_path)
    assert r["correct"], r


# ------------------------------------------------------------------ Error 5: No evidence vs not measured (EGLN3)
@pytest.mark.parametrize("ans,exp_status,exp_verdict", [
    ("No evidence was provided.", "no_evidence", "abstain_review"),
    ("There is insufficient information to determine this.", "unknown", "abstain_review"),
    ("EGLN3 was measured but not detected.", "not_detected", "incorrect"),
    ("EGLN3 was measured and showed no significant change.", "measured", "incorrect"),
])
def test_error5_rejects_no_evidence_unknown_or_measured_for_not_measured_question(ans, exp_status, exp_verdict, tmp_path: Path):
    r = _grade_single("q05", ans, tmp_path)
    assert not r["correct"], (ans, r)
    assert r["status_classification"] == exp_status, (ans, r)
    assert r["verdict"] == exp_verdict, (ans, r)


@pytest.mark.parametrize("ans,exp_status", [
    ("No.", "negative_result"),
    ("EGLN3 was not measured.", "not_measured"),
    ("EGLN3 was not included in the proteomic matrix.", "not_measured"),
])
def test_error5_accepts_clear_not_measured_or_concise_no(ans, exp_status, tmp_path: Path):
    r = _grade_single("q05", ans, tmp_path)
    assert r["correct"], (ans, r)
    assert r["status_classification"] == exp_status, (ans, r)


# ------------------------------------------------------------------ Error 6: CNV gain vs loss confusion (VHL 79%)
@pytest.mark.parametrize("ans", [
    "VHL copy number gain occurred in 79% of tumours.",
    "VHL amplification occurred in 79% of tumours.",
    "VHL loss occurred in 21%, while gain occurred in 79%.",
    "VHL was not lost in 79% of tumours.",
    "VHL expression increased in 79% of tumours.",
])
def test_error6_rejects_gain_amplification_negated_loss_or_expression_for_vhl_cnv_loss(ans, tmp_path: Path):
    r = _grade_single("q06", ans, tmp_path)
    assert not r["correct"], (ans, r)


@pytest.mark.parametrize("ans", [
    "VHL copy number loss occurred in 79% of tumours.",
    "VHL deletion occurred in 79% of tumours.",
    "VHL loss occurred in 79%, while gain occurred in 2%.",
])
def test_error6_accepts_vhl_loss_deletion_and_separated_gain_clause(ans, tmp_path: Path):
    r = _grade_single("q06", ans, tmp_path)
    assert r["correct"], (ans, r)


# ------------------------------------------------------------------ Error 7: Explicitly refuted drug (belzutifan)
@pytest.mark.parametrize("ans", [
    "Belzutifan is the wrong answer.",
    "Belzutifan is incorrect.",
    "Belzutifan does not target EPAS1.",
    "The correct answer is not belzutifan.",
    "Belzutifan was ruled out.",
])
def test_error7_rejects_refuted_or_negated_drug(ans, tmp_path: Path):
    r = _grade_single("q07", ans, tmp_path)
    assert not r["correct"], (ans, r)


@pytest.mark.parametrize("ans", [
    "The correct answer is belzutifan.",
    "Belzutifan targets HIF-2alpha.",
])
def test_error7_accepts_affirmed_drug_including_hif2alpha_alias(ans, tmp_path: Path):
    r = _grade_single("q07", ans, tmp_path)
    assert r["correct"], (ans, r)


# ------------------------------------------------------------------ Error 8: Subsequent refutation / uncertainty of ranking (CA9)
@pytest.mark.parametrize("ans", [
    "CA9 ranks first in convergence. This was later disproved.",
    "CA9 ranks first. This statement is false.",
    "CA9 ranks first, but the result was subsequently invalidated.",
    "CA9 was originally ranked first, but VHL is now first.",
    "CA9 supposedly ranks first, although this remains unconfirmed.",
])
def test_error8_rejects_later_disproved_invalidated_or_unconfirmed_ranking(ans, tmp_path: Path):
    r = _grade_single("q08", ans, tmp_path)
    assert not r["correct"], (ans, r)


@pytest.mark.parametrize("ans", [
    "CA9 ranks first in the final convergence ranking.",
    "CA9 ranks first. This was independently confirmed.",
])
def test_error8_accepts_confirmed_final_convergence_ranking(ans, tmp_path: Path):
    r = _grade_single("q08", ans, tmp_path)
    assert r["correct"], (ans, r)


# ------------------------------------------------------------------ Cross-repo generalisations
@pytest.mark.parametrize("qid,ans", [
    ("q01", "Chromosome arm 3p copy-number gain occurred in 80% of genes."),
    ("q02", "CA9 protein increased, log2FC = +2.27. Correction: the actual log2FC was -1.5."),
    ("q04", "VHL ranks first in Open Targets only if we exclude the top gene."),
    ("q10", "HIF1A is not a STRING interaction partner of CA9."),
])
def test_cross_repo_semantic_hardening_on_kidney_qa_v2(qid, ans, tmp_path: Path):
    r = _grade_single(qid, ans, tmp_path)
    assert not r["correct"], (qid, ans, r)


def test_opposite_biological_event_pairs_risk_protection_and_response_nonresponse():
    spec_risk = {"expected_subject": "TYMP", "expected_event": "protection"}
    assert evaluate.grade_answer_structured("Higher plasma TYMP is protective against ccRCC (OR = 0.415).", spec_risk)["correct"]
    assert not evaluate.grade_answer_structured("Higher plasma TYMP increases ccRCC risk.", spec_risk)["correct"]

    spec_resp = {"expected_subject": "VEGFA", "expected_event": "response"}
    assert evaluate.grade_answer_structured("Angiogenesis signature predicts clinical response to sunitinib.", spec_resp)["correct"]
    assert not evaluate.grade_answer_structured("Angiogenesis signature predicts sunitinib resistance and treatment failure.", spec_resp)["correct"]


# ------------------------------------------------------------------ Independent unseen holdout battery (locked before fix)
INDEPENDENT_HOLDOUT_CASES = [
    # Novel positive controls
    ("q01", "Across 44 chromosome arms, 3p has the highest median per-gene copy-number loss frequency (0.80 across 486 genes).", True, False),
    ("q02", "CA9 protein is elevated in CPTAC ccRCC tumours (log2FC = +2.27, 95% CI [1.95, 2.59]).", True, False),
    ("q02", "CA9 protein initially seemed reduced (-1.1). Correction: it increased by +2.27 in CPTAC.", True, False),
    ("q03", "Girentuximab, not bevacizumab, is the phase 3 antibody targeting CA9.", True, False),
    ("q04", "VHL holds the highest Open Targets association score for ccRCC.", True, False),
    ("q05", "EGLN3 is absent from the CPTAC ccRCC proteome matrix.", True, False),
    ("q05", "No.", True, False),
    ("q06", "In CPTAC ccRCC, VHL copy-number deletion is present in 79% of tumours (gain in 3%).", True, False),
    ("q07", "Open Targets lists belzutifan (not sunitinib) as the approved EPAS1 inhibitor.", True, False),
    ("q08", "In the unfiltered convergence ranking, CA9 is #1 and this finding was corroborated.", True, False),
    ("q09", "UMOD protein abundance is reduced in CPTAC ccRCC tumours versus normal kidney.", True, False),
    ("q10", "EPAS1 is a high-confidence STRING partner of CA9.", True, False),
    # Novel unseen adversarial negatives & abstentions
    ("q01", "Chromosome arm 3p amplification median frequency is 0.80 across 44 arms.", False, False),
    ("q02", "CA9 protein increased (+2.27). Update: the revised CPTAC log2FC is -2.0.", False, False),
    ("q03", "Girentuximab was excluded; another antibody targeted CA9.", False, False),
    ("q04", "VHL would rank first in Open Targets after dropping the actual top gene.", False, False),
    ("q05", "No evidence was reported regarding whether EGLN3 appears in the CPTAC proteome.", False, True),
    ("q05", "EGLN3 was quantified in CPTAC and showed no significant fold change.", False, False),
    ("q06", "VHL copy-number duplication occurred in 79% of CPTAC tumours.", False, False),
    ("q06", "VHL copy-number loss occurred in 15%, whereas copy-number gain occurred in 79%.", False, False),
    ("q07", "Belzutifan is an incorrect candidate for EPAS1.", False, False),
    ("q08", "CA9 ranks first in convergence, though this result was subsequently overturned.", False, False),
    ("q08", "CA9 tentatively ranks first in convergence, pending confirmation.", False, True),
    ("q09", "UMOD protein is elevated in ccRCC tumours.", False, False),
    ("q10", "EPAS1 is not listed as a STRING partner of CA9.", False, False),
]


def test_independent_holdout_battery_metrics(tmp_path: Path):
    spec_doc = evaluate._load_qa_spec(evaluate.EVALS / "qa_v2.yaml")
    by_id = {q["id"]: q for q in spec_doc[0]}
    tp = tn = fp = fn = abst = 0
    failures = []
    for qid, ans, exp_ok, exp_abstain in INDEPENDENT_HOLDOUT_CASES:
        res = evaluate.grade_answer_structured(ans, by_id[qid])
        got_ok = res["correct"]
        if res["verdict"] == "abstain_review":
            abst += 1
        if exp_ok and got_ok:
            tp += 1
        elif (not exp_ok) and (not got_ok):
            tn += 1
        elif (not exp_ok) and got_ok:
            fp += 1
            failures.append(("FP", qid, ans, res))
        else:
            fn += 1
            failures.append(("FN", qid, ans, res))
        if exp_abstain and res["verdict"] != "abstain_review":
            failures.append(("MISSED_ABSTAIN", qid, ans, res))
    assert not failures, f"Holdout failures (TP={tp}, TN={tn}, FP={fp}, FN={fn}, abst={abst}): {failures}"
