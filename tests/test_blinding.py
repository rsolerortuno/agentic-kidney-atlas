"""Epistemic blinding (src/ccrcc/blinding.py): exact invariance when off, zero leaks on the ccRCC aliases, protein and drug names, replies that
do not go through clean(), unblinding, determinism, HGNC family labels and the scope of the blinded specialists. The checks of the colitis atlas."""
import importlib
import inspect
import json
from pathlib import Path

import pytest

from ccrcc.blinding import (BLINDED_SPECIALISTS, PILOT_LEAKED_DRUGS, Blinder, _scrub_gene_family, audit_drug_leaks, audit_family_leaks,
                            audit_known_leaks, build_blinding_map)
from ccrcc.mcp_servers import common
from ccrcc.paths import RAW, ROOT

GENES = ["CA9", "EPAS1", "CD274", "PDCD1", "VEGFA", "HIF1A", "KDR", "NNMT", "CD70"]


def offline_map(tmp_path: Path, **kw):
    return build_blinding_map(seed=42, out_path=tmp_path / "map.json", hgnc_path=tmp_path / "missing_hgnc.txt", extra_genes=GENES, **kw)


def serve(reply):
    """A reply as a tool of a server of this repository would return it."""
    @common.audited
    def tool():
        return reply
    return tool()


def test_the_reply_and_the_gene_lookup_are_unchanged_without_the_variable(monkeypatch):
    monkeypatch.delenv("ATLAS_BLINDING_MAP", raising=False)
    monkeypatch.delenv("ATLAS_FAULT_SPEC", raising=False)
    sample = {"gene": "CA9", "log2fc": 6.31, "evidence_id": "EV:omics_de:1234567890ab", "note": "CAIX / G250 / PD-L1 / HIF-2alpha unchanged when blinding is off"}
    assert serve(sample) is sample
    assert common.canonical_gene("CAIX") == "CA9" and common.canonical_gene("GENE_00001") == "GENE_00001"


def test_zero_leaks_on_aliases_protein_names_and_the_whole_pipeline(tmp_path: Path, monkeypatch):
    payload = offline_map(tmp_path)
    blinder = Blinder(payload)
    audit = audit_known_leaks(blinder)
    assert audit["passed"] is True, audit["leaks"]
    monkeypatch.setenv("ATLAS_BLINDING_MAP", str(tmp_path / "map.json"))
    assert common.canonical_gene(payload["gene_to_opaque"]["CA9"]) == "CA9"            # the tool input is decoded
    reply = serve({"gene": "CAIX", "protein_name": "carbonic anhydrase IX", "log2fc": 6.31, "evidence_id": "EV:omics_de:abcdef123456",
                   "summary": "CAIX (G250, CA9), HIF-2alpha (EPAS1) and PD-L1 (CD274) stay numeric: log2FC 6.31."})
    blob = json.dumps(reply)
    for leaked in ("CAIX", "G250", "CA9", "carbonic anhydrase IX", "HIF-2alpha", "EPAS1", "PD-L1", "CD274"):
        assert leaked.lower() not in blob.lower(), f"leaked {leaked} in {blob}"
    assert reply["log2fc"] == 6.31 and reply["evidence_id"] == "EV:omics_de:abcdef123456"
    restored = blinder.unblind_obj(reply)
    assert restored["gene"] == "CA9" and "EPAS1" in restored["summary"] and restored["evidence_id"] == "EV:omics_de:abcdef123456"


def test_the_map_is_deterministic_for_a_seed_and_changes_with_it(tmp_path: Path):
    a, b = offline_map(tmp_path), offline_map(tmp_path)
    assert a["gene_to_opaque"] == b["gene_to_opaque"] and a["opaque_to_gene"] == b["opaque_to_gene"]
    other = build_blinding_map(seed=43, hgnc_path=tmp_path / "none.txt", extra_genes=GENES)
    assert other["gene_to_opaque"] != a["gene_to_opaque"]


def test_drug_names_are_pseudonymized_without_changing_the_gene_map(tmp_path: Path):
    plain = offline_map(tmp_path)
    withdrugs = offline_map(tmp_path, blind_drugs=True, extra_drugs=["zorbotinib"])
    assert withdrugs["gene_to_opaque"] == plain["gene_to_opaque"]                    # a derived seed keeps the genes identical
    blinder = Blinder(withdrugs)
    audit = audit_drug_leaks(blinder)
    assert audit["passed"] is True and audit["drugs_checked"] >= len(PILOT_LEAKED_DRUGS), audit["leaks"][:2]
    reply = blinder.blind_obj({"gene": "CA9", "drug": "sunitinib", "url": "https://platform.opentargets.org/drug/CHEMBL535",
                               "evidence_id": "EV:open_targets_drug:abc123def456", "summary": "Sunitinib and zorbotinib were tested."})
    blob = json.dumps(reply)
    assert "sunitinib" not in blob.lower() and "zorbotinib" not in blob.lower() and "CHEMBL535" not in blob
    assert reply["evidence_id"] == "EV:open_targets_drug:abc123def456"
    assert "sunitinib" in blinder.unblind_obj(reply)["summary"].lower()


def test_a_family_label_never_names_the_gene_or_a_member():
    assert _scrub_gene_family("CA9", "Carbonic anhydrases|CA9 related", {"CA9", "CA2"}) == "Carbonic anhydrases"
    assert _scrub_gene_family("CD70", "TNF superfamily|Cluster of differentiation CD27 CD70", {"CD70", "CD27"}) == "TNF superfamily"
    assert _scrub_gene_family("X", None, set()) is None


@pytest.mark.skipif(not (RAW / "hgnc_complete_set.txt").exists(), reason="needs the HGNC table")
def test_with_the_real_hgnc_table_the_zero_leak_gates_pass_and_families_attach(tmp_path: Path):
    payload = build_blinding_map(seed=42, out_path=tmp_path / "map.json", include_gene_family=True)
    blinder = Blinder(payload)
    assert audit_known_leaks(blinder)["passed"] is True
    fam = audit_family_leaks(blinder)
    assert fam["passed"] is True and fam["genes_annotated_with_family"] > 0, fam["leaks"][:2]
    assert payload["n_genes"] > 15000


def test_the_blinded_specialists_exist_and_the_literature_agent_is_left_out():
    for name in BLINDED_SPECIALISTS:
        assert (ROOT / ".claude" / "agents" / f"{name}.md").exists(), name
    assert "agente-literatura" not in BLINDED_SPECIALISTS and len(BLINDED_SPECIALISTS) == 5


def test_a_reply_that_never_went_through_clean_is_blinded_too(tmp_path: Path, monkeypatch):
    """The messages for a gene that is not measured, the errors and the rankings read from a file carry the real symbol unless the server
    itself blinds them: this is why the audits sit at the server boundary and not in clean()."""
    offline_map(tmp_path)
    monkeypatch.setenv("ATLAS_BLINDING_MAP", str(tmp_path / "map.json"))
    opaque = json.loads((tmp_path / "map.json").read_text(encoding="utf-8"))["gene_to_opaque"]
    assert common.canonical_gene(opaque["CA9"]) == "CA9"
    for reply in ({"gene": common.canonical_gene(opaque["CA9"]), "message": "not in CNV data"},
                  [{"gene": "EPAS1", "message": "no PRISM compound is annotated to this gene"}],
                  {"error": "entity 'CAIX' not found"},
                  [{"rank": 1, "gene": "CD274", "score": 0.91, "evidence_ids": ["EV:convergence_v4:abcdef123456"]}]):
        blob = json.dumps(serve(reply))
        for real in ("CA9", "CAIX", "EPAS1", "CD274"):
            assert real not in blob, (real, blob)
    assert serve([{"rank": 1, "gene": "CD274", "score": 0.91, "evidence_ids": ["EV:convergence_v4:abcdef123456"]}])[0]["score"] == 0.91


def test_a_real_tool_is_called_with_an_opaque_id_and_answers_with_one(tmp_path: Path, monkeypatch):
    from ccrcc.paths import GRAPH_DB, PROCESSED
    if not (GRAPH_DB.exists() and (PROCESSED / "de_results.parquet").exists()):
        pytest.skip("needs the v4 graph and the processed omics tables")
    from ccrcc.mcp_servers.omics import get_de_results
    monkeypatch.delenv("ATLAS_BLINDING_MAP", raising=False)
    plain = get_de_results("CA9", "rna")
    offline_map(tmp_path)
    monkeypatch.setenv("ATLAS_BLINDING_MAP", str(tmp_path / "map.json"))
    opaque = json.loads((tmp_path / "map.json").read_text(encoding="utf-8"))["gene_to_opaque"]["CA9"]
    blinded = get_de_results(opaque, "rna")
    assert blinded[0]["gene"] == opaque and "CA9" not in json.dumps(blinded)
    assert blinded[0]["log2fc"] == plain[0]["log2fc"] and blinded[0]["evidence_id"] == plain[0]["evidence_id"]


def test_hyphen_and_underscore_compounds_are_scrubbed_part_by_part(tmp_path: Path):
    """A title that says 'the SERPINB5-mediated pathway' named the gene in a blinded colitis run: a word with a hyphen or an underscore is one token."""
    blinder = Blinder(offline_map(tmp_path))
    for text, gone in (("the CA9-mediated signalling", "CA9"), ("entry EPAS1_HUMAN", "EPAS1"), ("a CAIX-positive clone", "CAIX"), ("PD-L1-high tumours", "PD-L1"),
                       ("VEGFA-induced angiogenesis", "VEGFA")):
        out = blinder.blind_text(text)
        assert gone.lower() not in out.lower() and "GENE_" in out, (text, out)
    assert blinder.blind_text("non-inflamed T-cell score_total") == "non-inflamed T-cell score_total"      # words that are not names stay


def test_blinding_twice_gives_what_blinding_once_gives(tmp_path: Path):
    blinder = Blinder(offline_map(tmp_path, blind_drugs=True, include_gene_family=True))
    payload = {"gene": "CAIX", "drug": "sunitinib", "summary": "CAIX-driven; EPAS1_HUMAN; sunitinib and PD-L1 [EV:omics_de:abcdef123456]",
               "arms": {"sunitinib": {"hr": 0.4}}, "url": "https://platform.opentargets.org/drug/CHEMBL535"}
    once = blinder.blind_obj(payload)
    assert blinder.blind_obj(once) == once


def test_residues_units_and_test_names_are_data_and_not_names(tmp_path: Path):
    blinder = Blinder(offline_map(tmp_path))
    rec = {"gene": "CA9", "site": "S164", "unit": "TMT log2 ratio", "method": "paired t-test, BH"}
    out = blinder.blind_obj(rec)
    assert out["gene"].startswith("GENE_") and {k: out[k] for k in ("site", "unit", "method")} == {k: rec[k] for k in ("site", "unit", "method")}


@pytest.mark.skipif(not (RAW / "hgnc_complete_set.txt").exists(), reason="needs the HGNC table")
def test_statistics_and_assay_abbreviations_that_are_also_gene_aliases_stay(tmp_path: Path):
    blinder = Blinder(build_blinding_map(seed=42, out_path=tmp_path / "map.json"))
    text = "TMT log2 ratio; paired t-test, BH; poor OS in RCC (HR 1.4, CI 1.1-1.8); MR with an ADC target in PRISM"
    assert blinder.blind_text(text) == text


@pytest.mark.skipif(not (RAW / "hgnc_complete_set.txt").exists(), reason="needs the HGNC table")
@pytest.mark.parametrize("server", ("omics", "kg", "external", "cell", "pathway"))
def test_no_tool_shows_the_real_symbol_of_a_gene_it_has_no_data_for(server, tmp_path: Path, monkeypatch):
    """The probe that found the leaks of the colitis atlas: a gene with no record anywhere gets a message, and the message used to carry the symbol."""
    payload = build_blinding_map(seed=42, out_path=tmp_path / "map.json")
    monkeypatch.setenv("ATLAS_BLINDING_MAP", str(tmp_path / "map.json"))
    probe = "OR1A1"                                                    # an olfactory receptor: not measured in any layer
    opaque = payload["gene_to_opaque"][probe]
    mod = importlib.import_module(f"ccrcc.mcp_servers.{server}")
    leaks = []
    for tool in mod.mcp._tool_manager.list_tools():
        params = inspect.signature(tool.fn).parameters
        gene_param = next((p for p in ("gene", "entity", "symbol") if p in params), None)
        if gene_param is None or any(v.default is inspect.Parameter.empty for k, v in params.items() if k != gene_param):
            continue
        try:
            reply = json.dumps(tool.fn(**{gene_param: opaque}), default=str)
        except Exception:                                              # the data of this tool is not in this workspace: nothing to leak
            continue
        if probe in reply:
            leaks.append(tool.name)
    assert leaks == []
