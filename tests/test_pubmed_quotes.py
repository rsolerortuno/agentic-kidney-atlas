"""The PubMed quote registry (pubmed_quotes.py): what may be cited, what the registry writes and what it never touches. No network, no real graph."""
import json
from pathlib import Path

import pytest

from ccrcc import pubmed_quotes as P


def _rec(**kw):
    return {"pmid": 1, "title": "t", "journal": "j", "year": "2020", "doi": None, "retracted": False,
            "publication_types": ["Journal Article"], "abstract": "Belzutifan binds the PAS-B domain of HIF-2alpha. It was tested in ccRCC.", **kw}


class FakeStore:
    """Records what the registry writes; the real graph is never opened."""
    def __init__(self):
        self.nodes, self.evidence, self.claims = [], [], []

    def batch(self):
        import contextlib
        return contextlib.nullcontext()

    def resolve(self, g):
        return {"id": f"HGNC:{g}", "type": "Gene"} if g in ("EPAS1", "CA9") else None

    def add_node(self, node_id, node_type, name, **props):
        self.nodes.append((node_id, node_type, name, props))

    def add_evidence(self, ev_id, ev_type, source, date=None, **props):
        self.evidence.append((ev_id, ev_type, source, props))
        return ev_id

    def add_claim(self, subject, predicate, obj, ev_id):
        self.claims.append((subject, predicate, obj, ev_id))


def test_quotes_must_be_verbatim_and_the_paper_peer_reviewed():
    assert P.problems(_rec(), ["Belzutifan binds  the PAS-B domain of HIF-2alpha."]) == []        # whitespace is normalised
    assert P.problems(_rec(), ["Belzutifan binds the PAS-A domain."])                              # not in the abstract
    assert P.problems(_rec(publication_types=["Preprint"]), [])
    assert P.problems(_rec(publication_types=["Journal Article", "Letter"]), [])
    assert P.problems(_rec(retracted=True), [])
    assert P.problems(_rec(abstract=""), [])
    assert P.problems(_rec(publication_types=["Review"]), []) == []                                # a review is a peer-reviewed article


def test_add_registers_the_quote_in_the_graph_the_registry_and_the_basis(tmp_path: Path, monkeypatch):
    store, basis = FakeStore(), []
    monkeypatch.setattr(P, "DATA", tmp_path / "pubmed_quotes.json")
    monkeypatch.setattr(P, "fetch", lambda pmid: _rec(pmid=int(pmid)))
    monkeypatch.setattr("ccrcc.graph.GraphStore", lambda: store)
    monkeypatch.setattr("ccrcc.provenance.extend_basis", lambda run_dir, st, ids: basis.append((Path(run_dir).name, list(ids))))
    ids = P.add("2026-11-03", "reviewer", 1, ["EPAS1", "NOT_A_GENE"], ["It was tested in ccRCC."], drug="belzutifan")
    assert len(ids) == 1 and ids[0].startswith("EV:pubmed_quote:")                                 # the unknown gene gets no record
    (_, ev_type, source, props), = store.evidence
    assert ev_type == "pubmed_quote" and source == "PMID:1" and props["gene"] == "EPAS1" and props["sentence"] == "It was tested in ccRCC."
    assert props["drug"] == "belzutifan" and props["added_by"] == "reviewer" and store.claims[0][1] == "quoted_in"
    assert basis == [("2026-11-03", ids)]
    saved = json.loads((tmp_path / "pubmed_quotes.json").read_text(encoding="utf-8"))["entries"]
    assert len(saved) == 1 and saved[0]["pmid"] == 1 and saved[0]["quotes"] == ["It was tested in ccRCC."]
    # the same paper and quote again replaces its entry; load() writes the stored entries into another graph
    P.add("2026-11-03", "reviewer", 1, ["EPAS1"], ["It was tested in ccRCC."])
    assert len(P.entries()) == 1
    other = FakeStore()
    assert P.load(other) == 1 and other.evidence[0][0] == ids[0]


def test_add_refuses_a_paper_or_a_quote_that_may_not_be_cited(tmp_path: Path, monkeypatch):
    monkeypatch.setattr(P, "DATA", tmp_path / "pubmed_quotes.json")
    monkeypatch.setattr(P, "fetch", lambda pmid: _rec(publication_types=["Preprint"]))
    with pytest.raises(SystemExit):
        P.add("2026-11-03", "reviewer", 1, ["EPAS1"], ["It was tested in ccRCC."])
    monkeypatch.setattr(P, "fetch", lambda pmid: _rec())
    with pytest.raises(SystemExit):
        P.add("2026-11-03", "reviewer", 1, ["EPAS1"], ["A sentence that is not in the abstract."])
    assert not (tmp_path / "pubmed_quotes.json").exists()


def test_add_needs_a_gene_node_of_the_graph(tmp_path: Path, monkeypatch):
    monkeypatch.setattr(P, "DATA", tmp_path / "pubmed_quotes.json")
    monkeypatch.setattr(P, "fetch", lambda pmid: _rec())
    monkeypatch.setattr("ccrcc.graph.GraphStore", lambda: FakeStore())
    with pytest.raises(SystemExit):
        P.add("2026-11-03", "reviewer", 1, ["NOT_A_GENE"], ["It was tested in ccRCC."])


def test_check_refetches_every_stored_paper(tmp_path: Path, monkeypatch):
    monkeypatch.setattr(P, "DATA", tmp_path / "pubmed_quotes.json")
    (tmp_path / "pubmed_quotes.json").write_text(json.dumps({"entries": [
        {"key": "k1", "pmid": 1, "quotes": ["It was tested in ccRCC."]}, {"key": "k2", "pmid": 2, "quotes": ["x"]}]}), encoding="utf-8")
    monkeypatch.setattr(P, "fetch_many", lambda pmids: {1: _rec(retracted=True)})
    out = P.check()
    assert out["entries"] == 2 and out["problems"]["k1"] == ["retracted"] and out["problems"]["k2"] == ["not found in PubMed"]


def test_a_run_reads_the_snapshot_of_the_registry_it_kept(tmp_path):
    """A later run may re-register an entry with its own run and date; the runs before it keep reading the registry, the run itself reads its snapshot (runs/<run>/pubmed_quotes_at_run.json)."""
    snap = tmp_path / "pubmed_quotes_at_run.json"
    snap.write_text(json.dumps({"entries": [{"key": "k1", "run": "later"}]}), encoding="utf-8")
    assert [e["key"] for e in P.entries(snap)] == ["k1"] and P.entries(tmp_path / "missing.json") == []
    assert P.entries() == P.entries(P.DATA)
