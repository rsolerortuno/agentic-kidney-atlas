"""B13-M59: coverage_declaration records resolve through the graph without modifying kg.sqlite."""
import json

from ccrcc import graph
from ccrcc.paths import ROOT


def test_registry_is_well_formed():
    data = json.loads((ROOT / "reproducibility" / "coverage_declarations.json").read_text(encoding="utf-8"))
    decls = data["declarations"]
    assert {d["slot"] for d in decls} == {"germline_mr_somatic_target", "germline_etiology_plasma", "germline_etiology_kidney_tissue", "germline_etiology_immune_cell",
                                          "kidney_cell_sceqtl", "rcc_survival_progression_gwas"}
    for d in decls:
        assert d["evidence_id"] == graph.evidence_id("coverage_declaration", "ccrcc", d["slot"])
        assert d["classification"] in {"functional_real", "unavailable_data", "blocked_permissions", "not_implemented",
                                       "not_applicable_construct", "fixture_only", "pending_review"}


def test_somatic_slot_states_the_three_pieces_in_order():
    d = graph.load_coverage_declarations()[graph.evidence_id("coverage_declaration", "ccrcc", "germline_mr_somatic_target")]
    t = d["statement"]
    assert d["classification"] == "not_applicable_construct"
    assert t.index("data exist") < t.index("different construct") < t.index("filled by somatic evidence")
    assert "GCST90320058" in t and "752,817" in t and "d570db0decf89e52566ac3d7d514fc48" in t
    assert "aetiology or prevention" in t


def test_declaration_ids_resolve_without_a_database_row(tmp_path):
    store = graph.GraphStore(tmp_path / "empty.sqlite")
    ids = list(graph.load_coverage_declarations())
    assert store.check_evidence_ids(ids) == {"valid": sorted(ids), "invalid": []}
    assert store.check_evidence_ids(["EV:coverage_declaration:000000000000"])["invalid"]


def test_statement_citing_a_declaration_passes_the_verifier(tmp_path):
    from ccrcc.verify import Verifier
    store = graph.GraphStore(tmp_path / "empty.sqlite")
    did = graph.evidence_id("coverage_declaration", "ccrcc", "kidney_cell_sceqtl")
    kept, log = Verifier(store).check_statement(
        {"statement": "No kidney cell-type sc-eQTL exists in the sources checked.", "evidence_ids": [did]})
    assert kept is not None and log["kept"] and log["nonexistent"] == []
