"""Development tests for evidence-specific direction triage."""
import pytest
from ccrcc import semantic


def check(text, records, gene="ABC"):
    result = semantic.check(text, gene, records)
    if result["direction_contradiction"]:
        return "reject"
    return "review" if result["direction_review"] else "pass"


@pytest.mark.parametrize("text,record", [
    ("Higher ABC expression predicts worse overall survival.",
     {"type": "tcga_survival", "log_hr_per_sd": 0.3}),
    ("Higher ABC levels lower cancer risk.",
     {"type": "germline_etiology_mr", "beta": -0.5}),
    ("ABC is higher in ccB in both RNA cohorts.",
     {"type": "subtype_profile", "ccA_ccB": {"tcga_rna": {"ccB_minus_ccA_log2": 1.1},
                                            "cptac_rna": {"ccB_minus_ccA_log2": 0.9}}}),
    ("ABC has longer benefit at higher expression on nivolumab.",
     {"type": "treatment_response", "arms": {"nivolumab_group": {"log_hr_per_sd": -0.4}}}),
])
def test_scoped_pair(text, record):
    rec = dict(record, gene="ABC")
    assert check(text, [rec]) == "pass"
    assert check(text.lower().replace("higher", "lower"), [rec]) == "reject"
    assert check(text + " A separate study reported reduced growth.", [rec]) == "review"


def test_conflicting_estimates_still_reviewed():
    records = [dict(gene="ABC", type="tcga_survival", log_hr_per_sd=x) for x in [0.2, -0.3]]
    assert check("Higher ABC expression predicts worse overall survival.", records) == "review"


def test_citation_requires_endpoint_and_subject():
    rec = {"gene": "ABC", "type": "shortlist_literature", "key_papers": [
        {"pmid": "12345678", "quote": "Silencing of ABC reduced the cell number in ccRCC."}]}
    text = "Silencing ABC increased cell number in ccRCC."
    assert check(text, [rec]) == "reject"
    assert check(text.replace("increased", "reduced"), [rec]) == "pass"
    assert check(text.replace("cell number", "migration"), [rec]) == "review"
    assert check(text, [dict(rec, gene="XYZ")]) == "review"
    assert check("PMID 99999999: " + text, [rec]) == "review"
    assert check("Silencing ABC did not increase cell number.", [rec]) != "reject"


def test_summary_alone_never_clears_review():
    record = {"gene": "ABC", "type": "known_literature", "key_papers": [
        {"summary": "Silencing ABC reduced proliferation in ccRCC."}]}
    assert check("Silencing ABC reduced proliferation in ccRCC.", [record]) == "review"


def test_rank_and_regulon():
    ev = [{"type": "rank_context", "gene": "ABC", "set": "meta_up", "meta_log2fc": 2.3}]
    assert check("ABC ranks among genes down in UC by pooled log2FC.", ev) == "reject"
    ev = [{"type": "tf_activity", "name": g, "per_cohort": {
        "TCGA-KIRC": {"t": 3.2}, "CPTAC": {"t": 2.1}}} for g in ("ABC", "DEF")]
    assert check("ABC and DEF have regulon activity lower in both cohorts.", ev, None) == "reject"
    ev[1]["per_cohort"]["CPTAC"]["t"] = -2.0
    assert check("ABC and DEF have regulon activity lower in both cohorts.", ev, None) == "review"


def test_missing_arm_and_missing_cohort():
    record = {"gene": "ABC", "type": "treatment_response",
              "arms": {"nivolumab_group": {"log_hr_per_sd": -0.5}}}
    assert check("ABC has longer benefit at higher expression on nivolumab and everolimus.", [record]) == "review"
    incomplete = {"gene": "ABC", "type": "subtype_profile",
                  "ccA_ccB": {"cptac_rna": {"ccB_minus_ccA_log2": 1.0}}}
    assert check("ABC is higher in ccB in both cohorts.", [incomplete]) == "review"


def test_unresolved_citation_and_opposed_quotes():
    record = {"gene": "ABC", "type": "shortlist_literature", "key_papers": [
        {"quote": "Silencing ABC reduced migration in ccRCC."},
        {"quote": "Silencing ABC increased migration in ccRCC."}]}
    assert check("Silencing ABC reduced migration in ccRCC.", [record]) == "review"
    record["key_papers"].pop()
    assert check("Silencing ABC reduced migration in ACHN in ccRCC.", [record]) == "review"
    assert check("Silencing ABC increased migration in mouse ccRCC.", [record]) == "review"


def test_communication_pair_needs_both_endpoints():
    e = dict(type="cell_communication", ligand="LIG", receptor="REC", sender="NK",
             receiver="Fibroblast", log2_change=1.5)
    text = "LIG from NK to REC on fibroblasts has a lower score in tumour than in adjacent normal."
    assert check(text, [e], None) == "reject"
    assert check(text.replace("lower", "higher"), [e], None) == "pass"
    assert check(text.replace("REC", "XYZ"), [e], None) == "review"


def test_same_genes_must_replicate():
    ev = [dict(gene=g, type="tcga_de", log2fc=1.0) for g in ("ABC", "DEF")]
    t = "ABC and DEF are down in tumour and replicate in TCGA."
    assert check(t, ev, None) == "reject"
    assert check(t, ev[:1], None) == "review"
    ev[1]["log2fc"] = -0.1
    assert check(t, ev, None) == "review"


def test_a_different_endpoint_cannot_clear_a_direction():
    record = {"gene": "ABC", "type": "shortlist_literature", "key_papers": [
        {"quote": "Knockdown of ABC repressed proliferation in ccRCC."}]}
    text = "In ccRCC ABC knockdown repressed proliferation; a paper lists it as decreased in ccRCC."
    assert check(text, [record]) == "review"
    assert check(text.replace("; a paper", ", and a paper"), [record]) == "review"


def test_prediction_must_match_cell_context():
    record = dict(gene="ABC", type="genetic_target", effect_of_risk_allele=-0.08,
                  context="blood monocytes")
    text = "The ABC risk allele is predicted to lower expression in blood monocytes."
    assert check(text, [record]) == "pass"
    assert check(text.replace("lower", "higher"), [record]) == "reject"
    assert check(text.replace("blood monocytes", "liver"), [record]) == "review"
    assert check(text, [record, dict(record, effect_of_risk_allele=0.1)]) == "review"


def test_partial_regulon_pair():
    rec = dict(type="tf_activity", name="ABC", per_cohort={"CPTAC": {"t": 1.5}})
    assert check("ABC and DEF show regulon activity higher in CPTAC.", [rec], None) == "review"


def test_functional_manipulation_is_not_a_tissue_measurement():
    records = [dict(type="omics_de", gene="ABC", layer="rna", significant=True, log2fc=1.5)]
    text = "ABC is raised in tumours and its downregulation impairs cell growth."
    assert check(text, records) == "review"
    assert semantic.check(text, "ABC", records, contextual=False)["direction_contradiction"]
    assert check(text.replace("raised", "decreased"), records) == "reject"
    assert check("ABC shows downregulation in tumours.", records) == "reject"


@pytest.mark.parametrize("context", ["both cohorts", "CPTAC and TCGA", "CPTAC protein"])
def test_citations_do_not_multiply_cohorts_or_modalities(context):
    record = dict(gene="ABC", type="subtype_profile",
                  ccA_ccB={"cptac_rna": {"ccB_minus_ccA_log2": 1.0}})
    for level in ("higher", "lower"):
        assert check(f"ABC is {level} in ccB in {context}.", [record, record.copy()]) == "review"
