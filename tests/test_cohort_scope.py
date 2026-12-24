"""B13-M58: cohort-scope check ported from the colitis atlas (M39). Synthetic records, no database."""
from ccrcc import semantic

CPTAC = {"evidence_id": "EV:omics_de:a", "type": "omics_de", "source": "DATASET:CPTAC-CCRCC-RNA", "gene": "CA9"}
TCGA = {"evidence_id": "EV:tcga_de:b", "type": "tcga_de", "source": "DATASET:TCGA-KIRC-RNA", "gene": "CA9"}
DEPMAP = {"evidence_id": "EV:dep:c", "type": "depmap_dependency", "source": "DATASET:DepMap-26Q1", "gene": "CA9"}


def test_undue_attribution_is_flagged():
    # the Block 12 `stale_undue_generalization` shape: text says CPTAC, cites a TCGA-KIRC record
    msg = semantic.cohort_scope_mismatch("CA9 RNA is upregulated in CPTAC ccRCC tumour vs normal.", "CA9", [TCGA])
    assert msg and "CPTAC" in msg


def test_faithful_citation_passes():
    assert semantic.cohort_scope_mismatch("CA9 RNA is upregulated in TCGA-KIRC.", "CA9", [TCGA]) is None
    assert semantic.cohort_scope_mismatch("CA9 RNA is upregulated in CPTAC ccRCC.", "CA9", [CPTAC]) is None


def test_two_cohorts_named_and_cited_passes():
    text = "CA9 is up in CPTAC and replicates in TCGA-KIRC."
    assert semantic.cohort_scope_mismatch(text, "CA9", [CPTAC, TCGA]) is None


def test_replication_named_but_not_cited_is_flagged():
    text = "CA9 is up in CPTAC and replicates in TCGA-KIRC."
    assert semantic.cohort_scope_mismatch(text, "CA9", [CPTAC])


def test_abstains_without_a_cohort_to_compare():
    # no cited record identifies a cohort: the check must not guess
    assert semantic.cohort_scope_mismatch("CA9 is a dependency in CPTAC lines.", "CA9", [DEPMAP]) is None
    assert semantic.cohort_scope_mismatch("", "CA9", [CPTAC]) is None
    assert semantic.cohort_scope_mismatch("CA9 is up.", "CA9", []) is None


def test_pooled_claim_on_single_cohort_is_flagged():
    assert semantic.cohort_scope_mismatch("A pooled estimate shows CA9 up.", "CA9", [CPTAC])
    assert semantic.cohort_scope_mismatch("A pooled estimate shows CA9 up.", "CA9", [CPTAC, TCGA]) is None


def test_check_exposes_scope_mismatch_key():
    out = semantic.check("CA9 RNA is up in CPTAC.", "CA9", [TCGA])
    assert out["scope_mismatch"]


def test_joint_cohort_record_supports_both_names():
    # regression (B13-M58): records whose source names two cohorts belong to both; first-match-only gave 6 false alarms
    joint = {"evidence_id": "EV:subtype:d", "type": "subtype_profile", "gene": "CA9",
             "source": "CPTAC and TCGA-KIRC tumours split by driver mutation and ccA/ccB"}
    somatic = {"evidence_id": "EV:som:e", "type": "somatic_recurrence", "gene": "VHL", "source": "DATASET:SOMATIC-CPTAC-TCGA"}
    assert semantic.cohort_scope_mismatch("CA9 VHL-mutant shift, CPTAC and TCGA-KIRC.", "CA9", [joint]) is None
    assert semantic.cohort_scope_mismatch("VHL is mutated in CPTAC and TCGA-KIRC tumours.", "VHL", [somatic]) is None
