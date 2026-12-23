"""M47: Verify ccrcc germline MR coverage_declaration resolves read-only and passes Verifier."""
from __future__ import annotations

from pathlib import Path

from ccrcc.graph import GraphStore, evidence_id, load_coverage_declarations
from ccrcc.render import evidence_view
from ccrcc.verify import Verifier


def test_ccrcc_germline_mr_coverage_declaration(tmp_path: Path):
    decls = load_coverage_declarations()
    expected_id = evidence_id("coverage_declaration", "ccrcc", "germline_pqtl_mendelian_randomisation")
    assert expected_id in decls
    rec = decls[expected_id]
    assert rec["type"] == "coverage_declaration"
    assert rec["classification"] == "not_applicable_construct"
    assert rec["gwas_accession"] == "GCST90320058"
    assert rec["n_individuals"] == 752817
    assert rec["http_status"] == 200
    assert "If the atlas's question were extended to cancer etiology or prevention, this layer would become applicable." in rec["statement"]

    store = GraphStore(tmp_path / "toy.sqlite")
    assert store.check_evidence_ids([expected_id]) == {"valid": [expected_id], "invalid": []}
    ev_list = store.get_evidence([expected_id])
    assert len(ev_list) == 1
    view = evidence_view(ev_list[0])
    assert view["id"] == expected_id
    assert "GCST90320058" in view["detail"]

    verifier = Verifier(store)
    kept, rep = verifier.check_statement({
        "text": rec["statement"],
        "evidence_ids": [expected_id],
        "numeric_claims": rec.get("numeric_claims", []),
    })
    assert kept is not None and rep["kept"] is True, f"Verifier failed: {rep}"
    assert rep["nonexistent"] == [] and rep["unmatched_numbers"] == [] and rep["numeric_binding_errors"] == []
