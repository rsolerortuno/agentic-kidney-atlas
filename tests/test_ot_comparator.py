"""B16: the Open Targets comparator of ccRCC. The result needs the data; these tests fix what is written before it: the labels and the columns."""
from ccrcc import ot_comparator as oc


def test_the_overall_score_is_labelled_circular_and_the_two_datatypes_are_components_of_the_genetics_stream():
    assert "circular" in oc.C1 and "known drugs" in oc.C1
    assert "components" in oc.LABEL and "post hoc" in oc.LABEL
    assert (oc.SCORES[oc.C1], oc.SCORES[oc.C2], oc.SCORES[oc.C3]) == ("ot_score", "ot_genetic", "ot_somatic")


def test_describe_counts_the_genes_with_a_record_and_the_distinct_scores():
    assert oc.describe([0, 0, 0.5, 0.5, 0.9]) == {"genes_with_a_record": 3, "distinct_scores": 3, "genes": 5}
