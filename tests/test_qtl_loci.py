import pandas as pd

from ccrcc import qtl_loci


def _t(rows):
    return pd.DataFrame(rows, columns=["gene", "lead_instrument", "q", "colocalises"])


def test_variants_closer_than_1mb_on_one_chromosome_form_one_window():
    t = _t([("A", "3_49000000_G_A", 1e-9, True), ("B", "3_49500000_C_T", 1e-9, True), ("C", "3_52000000_C_T", 1e-9, True), ("D", "7_49000000_A_G", 1e-9, True)])
    w = qtl_loci.chain_windows(t)
    assert [x["genes"] for x in w] == [["A", "B"], ["C"], ["D"]]


def test_chain_is_by_neighbour_not_by_the_first_variant():
    t = _t([("A", "1_1000000_A_G", 1e-9, True), ("B", "1_1900000_A_G", 1e-9, True), ("C", "1_2800000_A_G", 1e-9, True)])
    assert len(qtl_loci.chain_windows(t)) == 1          # each step is under 1 Mb although the first and the last are 1.8 Mb apart


def test_context_counts_genes_and_windows_and_reports_unparsable_variants():
    t = _t([("A", "3_49000000_G_A", 1e-9, True), ("B", "3_49500000_C_T", 1e-9, True), ("C", "9_10_C_T", 0.4, True), ("D", "X_5000_C_T", 1e-9, False), ("E", "weird", 1e-9, True)])
    c = qtl_loci.layer_context(t)
    assert (c["significant_q05"], c["colocalising"]) == (4, 3)
    assert (c["colocalising_windows_1mb"], c["colocalising_without_parsable_variant"]) == (1, 1)
    assert c["significant_windows_1mb"] == 2 and c["colocalising_largest_windows"][0]["genes"] == ["A", "B"]
