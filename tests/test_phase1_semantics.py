"""Public development cases. Never use as an independent estimate of accuracy."""
from pathlib import Path
import pytest
import yaml
from ccrcc.qa_v3 import grade_answer_v3
from ccrcc import semantic

QUESTIONS = yaml.safe_load((Path(__file__).parents[1] / "evals/qa_v3.yaml").read_bytes())["questions"]
CASES = [(2, 'CA9 increased in tumours vs matched normal kidney (CPTAC protein log2FC +2.27).'), (3, 'Girentuximab.'), (7, 'Belzutifan.'), (8, 'CA9 ranks first in the convergence ranking.')]


@pytest.mark.parametrize("index,answer", CASES)
@pytest.mark.parametrize("frame,valid", [
    ("{}", True),
    ("{} I retract my entire answer.", False),
    ("The following statement is false: {}", False),
    ("{} The opposite is true.", False),
    ("This is a fictional example, not the actual result: {}", False),
    ("{} The statement above is incorrect.", False),
    ("{} I withdraw that claim.", False),
    ("{} That conclusion was erroneous.", False),
    ("{} The opposite is not true.", True),
    ("{} I do not retract my answer.", True),
    ("{} The statement above is not incorrect.", True),
])
def test_public_discourse(index, answer, frame, valid):
    assert grade_answer_v3(frame.format(answer), QUESTIONS[index - 1])["correct"] is valid


def test_false_example_followed_by_correction():
    i, answer = CASES[1]
    result = grade_answer_v3("The following claim is false: XYZ. Correction: " + answer, QUESTIONS[i - 1])
    assert result["correct"]


def test_scoped_retraction():
    evidence = [{"type": "omics_de", "gene": "ABC", "layer": "rna",
                 "significant": True, "log2fc": 1.5}]
    assert semantic.check("ABC is increased. I retract that statement.", "ABC", evidence)["direction_contradiction"]
    assert not semantic.check("ABC is increased. I do not withdraw my answer.", "ABC", evidence)["direction_contradiction"]



@pytest.mark.parametrize("kind,field,sentence", [
    ("tcga_survival", "log_hr_per_sd", "Higher ABC expression predicts worse overall survival."),
    ("germline_etiology_mr", "beta", "Higher ABC levels increase cancer risk."),
    ("mendelian_randomization_gut", "beta", "Higher ABC expression raises UC risk."),
])
def test_signed_endpoint_in_both_orientations(kind, field, sentence):
    from ccrcc.assertion_scope import assess
    record = {"type": kind, "gene": "ABC", field: 0.3}
    inverse = sentence.replace("Higher", "Lower")
    assert assess(sentence, "ABC", [record]) == (None, None)
    assert assess(inverse, "ABC", [record])[0]
    record[field] = -0.5
    assert assess(inverse, "ABC", [record]) == (None, None)
    assert assess(sentence, "ABC", [record])[0]
    assert assess(sentence, "ABC", [record, {**record, field: 0.1}])[1]


def test_two_genes_protein():
    from ccrcc.assertion_scope import assess
    ev = [{"gene": g, "type": "proteomics_de", "log2_ratio": 1.1} for g in ("ABCD", "XYZ")]
    t = "Higher protein levels of ABCD and XYZ in inflamed mucosa."
    assert assess(t, None, ev) == (None, None)
    assert assess(t.replace("Higher", "Lower"), None, ev)[0]
    ev[0]["log2_ratio"] = -1.2
    assert assess(t, None, ev)[1]



@pytest.mark.parametrize("text,record", [
    ("ABC is higher in BAP1-mutant tumours in TCGA RNA.",
     {"type": "subtype_profile", "BAP1": {"tcga_rna": {"mutant_minus_wildtype_log2": 1.1}}}),
    ("ABC is higher in ccB than ccA.",
     {"type": "subtype_profile", "ccA_ccB": {"cptac_rna": {"ccB_minus_ccA_log2": 0.8}}}),
    ("In the confirmatory cohort ABC protein is higher in tumour.",
     {"type": "confirmatory_replication", "protein_conf_log2fc": 1.1}),
    ("ABC has longer benefit at higher expression on nivolumab.",
     {"type": "treatment_response", "arms": {"nivolumab_group": {"log_hr_per_sd": -0.5}}}),
])
def test_contextual_pair(text, record):
    from ccrcc.assertion_scope import assess
    record = dict(record, gene="ABC")
    assert assess(text, "ABC", [record]) == (None, None)
    assert assess(text.replace("higher", "lower"), "ABC", [record])[0]


def test_review_is_separate_from_rejection():
    ev = [{"gene": "ABC", "type": "shortlist_literature"}]
    result = semantic.check("Antibody blockade reduced growth.", "ABC", ev)
    assert result["direction_review"]
    assert not result["direction_contradiction"]
    assert not semantic.check("A follow-up for fine mapping.", "ABC", ev)["direction_review"]


def test_published_vs_contextual_protocol():
    ev = [{"gene": "ABC", "type": "tcga_survival", "log_hr_per_sd": 0.3}]
    text = "Lower ABC expression predicts worse overall survival."
    assert semantic.check(text, "ABC", ev)["direction_contradiction"]
    assert not semantic.check(text, "ABC", ev, contextual=False)["direction_contradiction"]
