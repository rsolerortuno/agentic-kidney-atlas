"""B14: the lights, points, stability groups and decision pool of the ccRCC lists follow the pre-registered rules."""
import json

import numpy as np
import pandas as pd
import pytest

from ccrcc import lists as L


def test_reproducible_counts_tcga_and_geo_cohorts_and_needs_three_measuring_cohorts():
    base = {"rna_log2fc": 2.0, "tcga_log2fc": 1.0, "tcga_padj": 0.01}
    assert L.l_reproducible({**base, "cohorts_tested": 4, "same_direction_sig_as_discovery": 3})[0] == "green"      # 3 GEO + TCGA = 4 of 5
    assert L.l_reproducible({**base, "cohorts_tested": 4, "same_direction_sig_as_discovery": 2})[0] == "amber"      # 3 of 5
    assert L.l_reproducible({**base, "cohorts_tested": 4, "same_direction_sig_as_discovery": 1})[0] == "red"        # 2 of 5
    assert L.l_reproducible({"rna_log2fc": 2.0, "tcga_padj": np.nan, "cohorts_tested": 2, "same_direction_sig_as_discovery": 2})[0] == "grey"   # measured in 2 cohorts
    assert L.l_reproducible({**base, "tcga_log2fc": -1.0, "cohorts_tested": 4, "same_direction_sig_as_discovery": 3})[0] == "amber"          # TCGA goes the other way


def test_protein_light_needs_the_confirmatory_cohort_for_green():
    x = {"protein_log2fc": 1.2, "protein_sig": True}
    assert L.l_protein({**x, "conf_replicates": True})[0] == "green"
    assert L.l_protein({**x, "conf_replicates": False})[0] == "red"
    assert L.l_protein({**x, "conf_replicates": np.nan})[0] == "amber"
    assert L.l_protein({"protein_log2fc": 0.2, "protein_sig": False})[0] == "red"
    assert L.l_protein({"protein_log2fc": np.nan})[0] == "grey"


def test_immune_genes_are_amber_by_design_on_the_tissue_light():
    assert L.l_tissue({"track": "immune", "purity_robust": False, "rna_lfc_at_purity1": 0.3, "infiltration_driven": True})[0] == "amber"
    assert L.l_tissue({"track": "immune", "purity_robust": True, "rna_lfc_at_purity1": 1.4})[0] == "green"
    assert L.l_tissue({"track": "tumor", "purity_robust": True, "rna_lfc_at_purity1": 2.0, "infiltration_driven": False})[0] == "green"
    assert L.l_tissue({"track": "stroma", "purity_robust": False, "rna_lfc_at_purity1": 0.4, "infiltration_driven": False})[0] == "amber"


def test_genetics_takes_the_best_source_and_a_protective_colocalising_estimate_is_red():
    assert L.l_genetics({"mr_q": 1e-5, "mr_coloc": True, "mr_or": 1.3, "mr_layer": "plasma"})[0] == "green"
    assert L.l_genetics({"mr_q": 1e-5, "mr_coloc": True, "mr_or": 0.4, "mr_layer": "plasma"})[0] == "red"
    assert L.l_genetics({"mr_q": 1e-5, "mr_coloc": False, "mr_or": 1.3, "mr_layer": "plasma"})[0] == "amber"
    assert L.l_genetics({"mr_q": 0.4, "mr_coloc": False, "mr_or": 1.0, "mr_layer": "plasma"})[0] == "amber"
    assert L.l_genetics({"mr_q": 0.4, "ot_genetic": 0.7, "mr_coloc": False, "mr_layer": "plasma"})[0] == "green"
    assert L.l_genetics({"mut_padj": 1e-9, "mut_freq": 0.3})[0] == "green"
    assert L.l_genetics({})[0] == "grey"


def test_safety_thresholds_follow_the_discovery_rule():
    assert L.l_safety({"vital_max_ntpm": 30, "vital_protein_enriched": False})[0] == "green"
    assert L.l_safety({"vital_max_ntpm": 100, "vital_protein_enriched": False})[0] == "amber"
    assert L.l_safety({"vital_max_ntpm": 30, "vital_protein_enriched": True})[0] == "amber"
    assert L.l_safety({"vital_max_ntpm": 80, "vital_protein_enriched": True})[0] == "red"
    assert L.l_safety({"vital_max_ntpm": 400, "vital_protein_enriched": False})[0] == "red"
    assert L.l_safety({"vital_max_ntpm": np.nan})[0] == "grey"


def _row(gene, lights, rna=2.0):
    c = {k: [v, ""] for k, v in lights.items()}
    return {"gene": gene, "criteria": json.dumps(c), "score": L.points(c), "greens": sum(v == "green" for v in lights.values()), "rna_log2fc": rna}


def test_points_scorings_and_groups():
    full = dict.fromkeys(L.CRITERIA, "green")
    weak = {**full, "protein": "red", "literature": "red", "genetics": "grey"}
    c = {k: [v, ""] for k, v in full.items()}
    assert L.points(c) == 16 and L.points(c, drop=("protein", "literature")) == 12                      # eight scored lights; the mouse light is not scored
    assert L.points({k: [v, ""] for k, v in weak.items()}, red=-2) < L.points({k: [v, ""] for k, v in weak.items()})
    rows = [_row("BEST", full)] + [_row(f"MID{i}", {**full, "safety": "amber"}) for i in range(12)] + [_row("WEAK", weak)]
    t = L.rank(rows).set_index("gene")
    assert t.at["BEST", "group"] == "A" and t.at["BEST", "stability"] == 6
    assert t.at["WEAK", "group"] == "C"                                                                # never in the top ten of any scoring


def test_decision_pool_has_five_genes_per_list_and_one_gene_per_window():
    first = pd.DataFrame({"gene": [f"F{i}" for i in range(8)], "group": ["A"] * 3 + ["B"] * 5})
    gen = pd.DataFrame({"gene": ["G1", "G2", "G3", "G4", "G5", "G6", "G7"], "kind": "germline MR", "tier": ["A", "B", "B", "B", "B", "B", "B"],
                        "window": ["w1", "w1", "w2", "w3", "w4", "w5", "w6"]})
    empty = pd.DataFrame({"gene": [], "group": []})
    pool = L.decision_pool({"first": first, "known": empty, "repurposing": empty, "genetic": gen})
    assert [x["gene"] for x in pool["first"]] == ["F0", "F1", "F2", "F3", "F4"] and [x["from_group_b"] for x in pool["first"]] == [False] * 3 + [True] * 2
    assert [x["gene"] for x in pool["genetic"]] == ["G1", "G3", "G4", "G5", "G6"]                       # G2 shares the window of G1


def test_the_recorded_summary_is_twenty_genes_in_four_lists_each_inside_its_list():
    s = json.loads((L.SUMMARY).read_text(encoding="utf-8"))
    assert s["per_list"] == 5 and s["decision_pool_size"] == 20 and set(s["decision_pool"]) == {"first", "known", "repurposing", "genetic"}
    assert all(len(v) == 5 for v in s["decision_pool"].values())


def test_a_splicing_estimate_is_a_sentence_never_a_colour():
    spl = {"spl_q": 1e-8, "spl_or": 1.3, "spl_coloc": True, "spl_layer": "kidney_tissue_sqtl"}
    for base in ({}, {"mr_q": 0.4, "mr_coloc": False, "mr_or": 1.0, "mr_layer": "plasma", "mr_tested": "plasma"},
                 {"mr_q": 1e-5, "mr_coloc": True, "mr_or": 1.3, "mr_layer": "plasma", "mr_tested": "plasma"},
                 {"mr_q": 1e-5, "mr_coloc": True, "mr_or": 0.4, "mr_layer": "immune_cell", "mr_tested": "immune_cell, plasma"}):
        without, with_ = L.l_genetics(base), L.l_genetics({**base, **spl})
        assert with_[0] == without[0]                                              # the colour is the same with or without the splicing estimate
        assert "splicing estimate (kidney_tissue_sqtl): OR 1.30 per SD" in with_[1] and "does not set the colour" in with_[1]
        assert "splicing" not in without[1]
    assert "splicing" not in L.l_genetics({"spl_q": 0.3, "spl_or": 1.1, "spl_coloc": False, "spl_layer": "kidney_tissue_sqtl"})[1]     # not significant: no sentence
    assert "splicing" not in L.l_genetics({"spl_q": np.nan, "spl_layer": np.nan})[1]                                                 # absent: no sentence
    # a splicing layer handed in as the strongest estimate cannot colour the light either
    assert L.l_genetics({"mr_q": 1e-9, "mr_coloc": True, "mr_or": 2.0, "mr_layer": "kidney_tissue_tuqtl"})[0] == "grey"
    # a gene with no instrument in the layers that set the colour and a splicing estimate is grey, and the text says what it has
    col, txt = L.l_genetics(spl)
    assert col == "grey" and "no genetic instrument (plasma, kidney tissue, immune cells)" in txt and "splicing estimate" in txt
    # the amber text names the layers that were tested, so it never claims that a gene with a splicing estimate has no effect anywhere
    assert "tested without effect in immune_cell, plasma" in L.l_genetics({"mr_q": 0.4, "mr_coloc": False, "mr_or": 1.0, "mr_layer": "plasma", "mr_tested": "immune_cell, plasma"})[1]


def test_best_mr_has_three_views_and_the_directional_one_has_no_splicing_layer(tmp_path, monkeypatch):
    def layer(name, rows):
        pd.DataFrame(rows, columns=["gene", "or_per_sd", "q", "colocalises", "layer", "lead_instrument"]).to_parquet(tmp_path / f"germline_mr_{name}.parquet")
    layer("plasma", [("A", 1.2, 0.2, False, "plasma", "rs1"), ("B", 1.2, 0.01, True, "plasma", "rs2")])
    layer("kidney_tissue_sqtl", [("A", 0.8, 1e-9, True, "kidney_tissue_sqtl", "rs3"), ("C", 1.1, 0.03, False, "kidney_tissue_sqtl", "rs4")])
    monkeypatch.setattr(L, "PROCESSED", tmp_path)
    allv, direc, spl = L.best_mr(), L.best_mr("directional"), L.best_mr("splicing")
    assert set(allv.index) == {"A", "B", "C"} and allv.at["A", "mr_layer"] == "kidney_tissue_sqtl"      # the five-layer rule of the genetics-first list keeps splicing
    assert allv.at["A", "mr_tested"] == "kidney_tissue_sqtl, plasma"
    assert set(direc.index) == {"A", "B"} and direc.at["A", "mr_layer"] == "plasma" and direc.at["A", "mr_tested"] == "plasma"
    assert set(spl.index) == {"A", "C"} and set(spl.mr_layer) == {"kidney_tissue_sqtl"}
    with pytest.raises(ValueError):
        L.best_mr("other")


def test_the_direction_column_does_not_read_a_splicing_exposure():
    assert L.mr_direction("kidney_tissue_sqtl", 1.3) == L.mr_direction("kidney_tissue_tuqtl", 0.7) == "splicing estimate: direction not interpretable"
    assert L.mr_direction("plasma", 1.3) == "a higher level raises ccRCC risk" and L.mr_direction("immune_cell", 0.7) == "a higher level lowers ccRCC risk"


def test_genes_tied_on_tier_and_q_are_ordered_by_a_rule_that_prefers_the_gene_to_its_read_through():
    t = pd.DataFrame({"gene": ["PMF1-BGLAP", "PMF1", "ABC", "ZZZ"], "tier": ["B", "B", "B", "A"], "kind": "germline MR", "q": [4.2e-16, 4.2e-16, 1e-9, 0.5]})
    assert L.order_genetic(t).gene.tolist() == ["ZZZ", "PMF1", "PMF1-BGLAP", "ABC"]          # tier first, then q, then a plain symbol before a hyphenated one
    assert L.order_genetic(t.iloc[::-1]).gene.tolist() == L.order_genetic(t).gene.tolist()    # the order does not depend on the input order
    # a plain symbol goes before a hyphenated one even when the hyphenated one comes first alphabetically
    u = pd.DataFrame({"gene": ["AAA-BBB", "ZZZ9"], "tier": ["B", "B"], "kind": "germline MR", "q": [1e-9, 1e-9]})
    assert L.order_genetic(u).gene.tolist() == ["ZZZ9", "AAA-BBB"]
