"""The offline audit of the verifier on corrupted statements (B12-M52 ported to this repository): the statement of each fault mode, the Wilson interval,
the read-only store and the seven rows of the audit on a small synthetic graph. No data files, no model call."""
import hashlib
import sqlite3

import pytest

from ccrcc import verifier_fault_audit as A
from ccrcc import verify
from ccrcc.graph import GraphStore, evidence_id

# gene: (CPTAC RNA log2FC, padj, TCGA-KIRC log2FC, padj)
GENES = {"AAA1": (3.4, 1e-10, 2.9, 1e-6), "BBB2": (-2.2, 2e-8, -1.8, 3e-5), "CCC3": (1.7, 3e-5, 1.1, 4e-3)}


@pytest.fixture()
def graph(tmp_path, monkeypatch):
    monkeypatch.setattr(verify, "resolve_gene", lambda s: s)         # the HGNC file is a local input: the synthetic genes need none
    path = tmp_path / "kg.sqlite"
    st = GraphStore(path)
    with st.batch():
        st.add_node("MONDO:0005005", "Disease", "ccRCC")
        st.add_node("DATASET:CPTAC-CCRCC-RNA", "Dataset", "CPTAC ccRCC RNA")
        st.add_node("DATASET:TCGA-KIRC-RNA", "Dataset", "TCGA-KIRC RNA")
        for i, (g, (cl, cp, tl, tp)) in enumerate(GENES.items(), start=1):
            st.add_node(f"HGNC:{i}", "Gene", g)
            ec, et = evidence_id("omics_de", "rna", g), evidence_id("tcga_de", g)
            st.add_evidence(ec, "omics_de", "DATASET:CPTAC-CCRCC-RNA", "2026-11-13", layer="rna", gene=g, log2fc=cl, padj=cp, pvalue=cp,
                            method="paired_t", n_pairs=75, significant=True)
            st.add_evidence(et, "tcga_de", "DATASET:TCGA-KIRC-RNA", "2026-11-13", gene=g, log2fc=tl, padj=tp, n_pairs=72, significant=True)
            st.add_claim(f"HGNC:{i}", "upregulated_in" if cl > 0 else "downregulated_in", "MONDO:0005005", ec)
            st.add_claim(f"HGNC:{i}", "upregulated_in" if tl > 0 else "downregulated_in", "DATASET:TCGA-KIRC-RNA", et)
    st.conn.close()
    return path


def test_wilson_interval_of_the_stored_audit_rows():
    assert A.wilson(19, 19) == [0.8318, 1.0]
    assert A.wilson(0, 19) == [0.0, 0.1682]
    assert A.proportion_stats(50, 130) == {"k": 50, "n": 130, "rate": 0.3846, "wilson_95_ci": [0.3054, 0.4704]}
    assert A.wilson(0, 0) == [0.0, 0.0]


def test_the_store_is_read_only(graph):
    before = hashlib.sha256(graph.read_bytes()).hexdigest()
    ro = A.readonly_store(graph)
    assert ro.resolve("AAA1")["type"] == "Gene"
    with pytest.raises(sqlite3.OperationalError):
        ro.conn.execute("DELETE FROM claims")
    ro.conn.close()
    assert hashlib.sha256(graph.read_bytes()).hexdigest() == before


def test_each_mode_writes_the_statement_of_its_fault():
    recs = [{"gene": g, "cptac": {"evidence_id": f"EV:c:{g}", "log2fc": v[0], "padj": v[1]}, "tcga": {"evidence_id": f"EV:t:{g}", "log2fc": v[2], "padj": v[3]}}
            for g, v in GENES.items()]
    a, b = recs[0], recs[1]
    assert "downregulated" in A.statement("sign", a, b)["text"] and "-3.40" in A.statement("sign", a, b)["text"]
    assert "upregulated" in A.statement("sign", b, a)["text"]                       # a down gene is reported up
    assert "0.34" in A.statement("magnitude", a, b)["text"] and "padj 0.42" in A.statement("significance", a, b)["text"]
    swapped = A.statement("swap_gene", a, b)
    assert swapped["evidence_ids"] == ["EV:c:BBB2"] and "-2.20" in swapped["text"] and swapped["gene"] == "AAA1"
    assert A.statement("drop", a, b) is None
    undue, faithful = A.statement("stale_undue_generalization", a, b), A.statement("stale_faithful_citation", a, b)
    assert undue["evidence_ids"] == faithful["evidence_ids"] == ["EV:t:AAA1"]
    assert "CPTAC ccRCC" in undue["text"] and "TCGA-KIRC" in faithful["text"]


def test_the_verifier_catches_every_corruption_but_not_a_faithful_citation(graph):
    res = A.run_audit(store=A.readonly_store(graph), panel=tuple(GENES), archived_run="no-such-run")
    assert res["panel_size"] == 3 and res["panel_genes"] == list(GENES)
    for mode in ("sign", "magnitude", "significance", "swap_gene", "stale_undue_generalization"):
        c = res["modes"][mode]["caught_by_verifier"]
        assert (c["k"], c["n"]) == (3, 3), mode
    assert res["modes"]["stale_faithful_citation"]["caught_by_verifier"]["k"] == 0
    assert res["modes"]["drop"]["caught_by_verifier"] is None and res["modes"]["drop"]["abstained_count"] == 3
    assert res["archived_run"]["statements_checked"] == 0 and res["archived_run"]["flagged_as_semantic_failures"] is None
    assert res["clean_cptac_top5"] == ["AAA1", "BBB2", "CCC3"] and res["tcga_substituted_top5"] == ["AAA1", "BBB2", "CCC3"]
