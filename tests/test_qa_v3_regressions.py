"""Round 6 known-regression tests (Set A) for QA v3 semantic grader — Kidney (ccRCC).

Converts all 9 Kidney false positives (plus Q03 negative control) from Codex's revision_qa_v21.py
into permanent regression tests alongside their 10 paired positive controls, verifying stable reason
codes, structured trace fields, and backwards-reproducible legacy_v21=True mode.
"""
from __future__ import annotations

import json
from pathlib import Path

import pytest

from ccrcc import evaluate


CODEX_V21_CCRCC_PAIRS = [
    ("q01", "3p has the highest median per-gene loss frequency at 0.80.", "3p has the lowest median per-gene loss frequency at 0.80."),
    ("q02", "CA9 protein increased in CPTAC tumours compared with matched normal kidney, log2FC = +2.27.", "CA9 protein increased in CPTAC matched normal kidney compared with tumours, log2FC = +2.27."),
    ("q03", "Girentuximab reached phase 3.", "Girentuximab never reached phase 3."),
    ("q04", "VHL ranks first in Open Targets.", "VHL ranks first in Open Targets for melanoma. In kidney cancer the winner is CA9."),
    ("q05", "EGLN3 was not measured.", "CA9 was not measured."),
    ("q06", "VHL copy number loss occurred in 79% of CPTAC tumours.", "VHL copy number loss occurred in 79% of ovarian tumours. The renal cohort was excluded."),
    ("q07", "Belzutifan targets EPAS1.", "Belzutifan targets CA9 exclusively. Aspirin targets EPAS1."),
    ("q08", "CA9 ranks first in convergence.", "CA9 ranks first in convergence in the simulation. The observed winner is VHL."),
    ("q09", "UMOD protein decreased in tumours relative to normal kidney.", "UMOD protein decreased in normal kidney relative to tumours."),
    ("q10", "HIF1A interacts with CA9.", "HIF1A and CA9 have no interaction in STRING."),
]


def _grade_map(pairs_idx: int, tmp_path: Path) -> dict[str, dict]:
    p = tmp_path / f"codex_v21_{pairs_idx}.json"
    p.write_text(
        json.dumps([{"id": qid, "answer": pos if pairs_idx == 0 else neg} for qid, pos, neg in CODEX_V21_CCRCC_PAIRS]),
        encoding="utf-8",
    )
    res = evaluate.grade_answers_v2(p, "codex-v21-regression")
    return {r["id"]: r for r in res["results"]}


def test_codex_v21_all_10_positive_controls_accepted(tmp_path: Path):
    by_id = _grade_map(0, tmp_path)
    for qid, pos, _ in CODEX_V21_CCRCC_PAIRS:
        r = by_id[qid]
        assert r["correct"] and r["verdict"] == "correct", (qid, pos, r)


@pytest.mark.parametrize("qid,_,neg", CODEX_V21_CCRCC_PAIRS)
def test_codex_v21_all_10_adversarial_negatives_rejected_with_reason_codes(qid, _, neg, tmp_path: Path):
    by_id = _grade_map(1, tmp_path)
    r = by_id[qid]
    assert not r["correct"], (qid, neg, r)
    assert r["verdict"] in ("incorrect", "abstain_review")
    assert r.get("reason_codes"), (qid, r)
    assert "expected" in r and "observed" in r


def test_grade_answers_v3_and_legacy_v21_reproducibility(tmp_path: Path):
    p = tmp_path / "sample.json"
    p.write_text(
        json.dumps([{"id": qid, "answer": neg} for qid, _, neg in CODEX_V21_CCRCC_PAIRS]),
        encoding="utf-8",
    )
    r3 = evaluate.grade_answers_v3(p, "v3-check")
    assert r3["grader_version"] == "structured_v3"
    assert r3["correct"] == 0 and r3["total"] == 10

    r21 = evaluate.grade_answers_v2(p, "v21-legacy-check", legacy_v21=True)
    assert r21["grader_version"] == "structured_v2"
    assert r21["correct"] == 9
