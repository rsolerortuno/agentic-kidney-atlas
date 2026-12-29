"""Unit tests for QA v3 statistical accounting, trace structure, and legacy compatibility."""
from __future__ import annotations

import math

from ccrcc.qa_v3 import _wilson_ci, evaluate_confusion, grade_answer_v3


def test_evaluate_confusion_accounting_identity_no_double_counting():
    """Abstentions must NEVER be double-counted inside TN or FN."""
    records = [
        {"expected_verdict": "correct", "predicted_verdict": "correct", "question_id": "q01", "category": "pos"},
        {"expected_verdict": "correct", "predicted_verdict": "correct", "question_id": "q01", "category": "pos"},
        {"expected_verdict": "correct", "predicted_verdict": "correct", "question_id": "q02", "category": "pos"},
        {"expected_verdict": "correct", "predicted_verdict": "correct", "question_id": "q02", "category": "pos"},
        {"expected_verdict": "correct", "predicted_verdict": "incorrect", "question_id": "q03", "category": "pos"},
        {"expected_verdict": "correct", "predicted_verdict": "abstain_review", "question_id": "q03", "category": "pos"},
        {"expected_verdict": "incorrect", "predicted_verdict": "incorrect", "question_id": "q04", "category": "neg"},
        {"expected_verdict": "incorrect", "predicted_verdict": "incorrect", "question_id": "q04", "category": "neg"},
        {"expected_verdict": "incorrect", "predicted_verdict": "incorrect", "question_id": "q05", "category": "neg"},
        {"expected_verdict": "incorrect", "predicted_verdict": "correct", "question_id": "q05", "category": "neg"},
        {"expected_verdict": "incorrect", "predicted_verdict": "abstain_review", "question_id": "q06", "category": "neg"},
        {"expected_verdict": "incorrect", "predicted_verdict": "abstain_review", "question_id": "q06", "category": "neg"},
        {"expected_verdict": "abstain_review", "predicted_verdict": "abstain_review", "question_id": "q07", "category": "amb"},
        {"expected_verdict": "abstain_review", "predicted_verdict": "incorrect", "question_id": "q07", "category": "amb"},
    ]
    st = evaluate_confusion(records)
    assert st["total_cases"] == 14
    assert st["accounting_identity_ok"] is True
    assert st["definitive_decisions"] == 10
    assert st["abstentions_total"] == 4
    sel = st["selective_evaluation"]
    assert sel["TP"] == 4 and sel["FN"] == 1 and sel["TN"] == 4 and sel["FP"] == 1
    assert sel["TP"] + sel["TN"] + sel["FP"] + sel["FN"] + st["abstentions_total"] == st["total_cases"]
    assert st["abstentions_by_true_class"] == {"correct": 1, "incorrect": 2, "ambiguous": 1}

    assert math.isclose(sel["precision"], round(4 / 5, 4))
    assert math.isclose(sel["recall"], round(4 / 5, 4))
    assert math.isclose(sel["specificity"], round(4 / 5, 4))
    assert math.isclose(sel["unambiguous_coverage"], round(9 / 12, 4))
    assert sel["precision_ci95"] is not None and 0.0 <= sel["precision_ci95"][0] <= sel["precision_ci95"][1] <= 1.0

    op = st["operational_evaluation"]
    assert op["accepted_correct_TP"] == 4
    assert op["accepted_incorrect_FP"] == 1
    assert op["non_accepted_true_correct_FN_plus_abst"] == 2
    assert math.isclose(op["operational_recall"], round(4 / 6, 4))
    assert math.isclose(op["exact_abstain_hit_rate"], 0.5)


def test_evaluate_confusion_zero_denominator_returns_none():
    st = evaluate_confusion([{"expected_verdict": "incorrect", "predicted_verdict": "abstain_review"}])
    sel = st["selective_evaluation"]
    assert sel["precision"] is None and sel["precision_ci95"] is None
    assert sel["recall"] is None and sel["recall_ci95"] is None
    assert sel["specificity"] is None and sel["specificity_ci95"] is None
    assert st["operational_evaluation"]["operational_precision"] is None
    assert st["operational_evaluation"]["operational_recall"] is None
    assert _wilson_ci(0, 0) is None


def test_qa_v3_trace_structure_and_reason_codes():
    spec = {
        "id": "q02",
        "expected_claim": {
            "subject": "CA9",
            "relation": "differential_expression",
            "object": "ccRCC",
            "polarity": "positive",
            "direction": "up",
            "event": "expression_up",
            "metric": "log2fc",
            "value": 2.27,
            "tol": 0.15,
            "species": "human",
            "disease": "ccrcc",
            "cohort": "cptac",
            "modality": "protein",
            "exposed_group": "tumour",
            "reference_group": "normal",
        },
    }
    res_ok = grade_answer_v3("CA9 protein increased in CPTAC ccRCC tumours vs normal kidney (log2FC = +2.27).", spec)
    assert res_ok["correct"] is True and res_ok["verdict"] == "correct"
    assert res_ok["grader_version"] == "structured_v3"
    assert res_ok["reason_codes"] == []
    assert res_ok["expected"]["subject"] == "CA9"
    assert isinstance(res_ok["observed"], dict)

    res_bad = grade_answer_v3("CA9 protein increased in CPTAC matched normal kidney compared with tumours (log2FC = +2.27).", spec)
    assert res_bad["correct"] is False and res_bad["verdict"] == "incorrect"
    assert "CONTRAST_REVERSED" in res_bad["reason_codes"]

    # General epistemic non-answer on non-boolean entity claim -> abstain_review (never false positive)
    ent_spec = {"id": "e1", "expected_claim": {"subject": "CA9", "relation": "targets", "entities": ["girentuximab"]}}
    res_noev = grade_answer_v3("No evidence was provided on whether girentuximab targets CA9.", ent_spec)
    assert res_noev["correct"] is False and res_noev["verdict"] == "abstain_review"
    assert "INSUFFICIENT_EVIDENCE" in res_noev["reason_codes"]

    # Markdown emphasis, ChEMBL IDs, and Greek/ASCII entity normalization
    res_md = grade_answer_v3("Open Targets lists **girentuximab** (CHEMBL1743027) as the CA9-targeting antibody.", ent_spec)
    assert res_md["correct"] is True and res_md["verdict"] == "correct"

    greek_spec = {"id": "g1", "expected_claim": {"subject": "CA9", "relation": "interacts_with", "entities": ["HIF-2\u03b1"]}}
    res_greek = grade_answer_v3("HIF-2alpha is a high-confidence STRING partner of CA9.", greek_spec)
    assert res_greek["correct"] is True and res_greek["verdict"] == "correct"
