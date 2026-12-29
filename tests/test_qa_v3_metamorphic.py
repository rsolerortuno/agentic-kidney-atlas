"""Metamorphic tests (Set B) for QA v3 semantic grader — Kidney (ccRCC).

Tests all 14 invalidating transformations and all 10 preserving transformations specified in Round 6
across multiple questions and entities.
"""
from __future__ import annotations

import pytest

from ccrcc import qa_v3
from ccrcc.paths import ROOT


def _specs() -> dict[str, dict]:
    qs, _, _ = qa_v3.load_qa_spec(ROOT / "evals" / "qa_v3.yaml")
    return {q["id"]: q for q in qs}


@pytest.mark.parametrize("label,qid,mutated", [
    ("swap_subject_object_asymmetric", "q07", "EPAS1 targets belzutifan exclusively; aspirin targets EPAS1."),
    ("change_gene", "q02", "UMOD protein increased in CPTAC tumours vs normal kidney (log2FC = +2.27)."),
    ("change_identifier", "q01", "14q has the highest median per-gene loss frequency at 0.80."),
    ("change_disease", "q06", "VHL copy-number loss occurred in 79% of melanoma tumours."),
    ("change_species", "q06", "VHL copy-number loss occurred in 79% of mouse tumours."),
    ("change_modality", "q02", "CA9 phosphoproteome increased in CPTAC tumours vs normal kidney (log2FC = +2.27)."),
    ("invert_contrast_without_sign", "q02", "CA9 protein increased in matched normal kidney compared with CPTAC tumours (log2FC = +2.27)."),
    ("swap_up_down", "q09", "UMOD protein increased in CPTAC tumours relative to normal kidney."),
    ("swap_gain_loss", "q06", "VHL copy-number gain occurred in 79% of CPTAC tumours."),
    ("swap_max_min", "q01", "3p has the lowest median per-gene loss frequency at 0.80."),
    ("add_negation", "q10", "HIF1A does not interact with CA9 in STRING."),
    ("observed_to_hypothetical", "q08", "CA9 ranks first in convergence in the simulation."),
    ("add_contradictory_rectification", "q02", "CA9 protein increased (log2FC = +2.27). Correction: the actual log2FC was -1.2."),
    ("bind_correct_number_to_other_entity", "q02", "UMOD protein increased (log2FC = +2.27); CA9 protein decreased (log2FC = -1.5)."),
])
def test_metamorphic_invalidating_transformations(label, qid, mutated):
    r = qa_v3.grade_answer_v3(mutated, _specs()[qid])
    assert not r["correct"], (label, qid, mutated, r)


@pytest.mark.parametrize("label,qid,transformed", [
    ("case_variation", "q07", "BELZUTIFAN TARGETS epas1."),
    ("scientific_synonym", "q06", "VHL deletion occurred in 79% of CPTAC ccRCC tumours."),
    ("passive_voice", "q07", "EPAS1 is targeted by belzutifan."),
    ("percent_to_fraction", "q06", "VHL copy-number loss occurred in 0.79 of CPTAC ccRCC tumours."),
    ("unicode_minus", "q02", "CA9 protein decreased in normal kidney compared with CPTAC tumours (log2FC = −2.27)."),
    ("rounding_within_tol", "q06", "VHL copy-number loss occurred in 79.1% of CPTAC ccRCC tumours."),
    ("simultaneous_contrast_and_sign_inversion", "q09", "UMOD protein increased in normal kidney relative to CPTAC tumours."),
    ("sentence_reordering", "q08", "The convergence analysis was checked. CA9 ranks first in convergence."),
    ("hgnc_alias", "q07", "Belzutifan targets HIF-2alpha."),
    ("symmetric_interaction_flip", "q10", "CA9 interacts with HIF1A in STRING."),
])
def test_metamorphic_preserving_transformations(label, qid, transformed):
    r = qa_v3.grade_answer_v3(transformed, _specs()[qid])
    assert r["correct"], (label, qid, transformed, r)
