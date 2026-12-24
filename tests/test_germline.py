"""B13-M65: germline aetiology slot of ccRCC (synthetic; the real run is evals/block13/m65_germline_ccrcc.json)."""
import hashlib
import json

import pandas as pd

from ccrcc import germline, qtl_mr


def test_engine_is_the_colitis_file():
    """The two atlases must run the same code: the hash recorded in the summary is the one of the colitis engine at the time."""
    assert hashlib.sha256((germline.ROOT / "src" / "ccrcc" / "qtl_mr.py").read_bytes().replace(b"\r\n", b"\n")).hexdigest().startswith("7174fe0a905edacf")   # line endings of the checkout do not matter


def test_negative_genes_reads_only_genes_without_a_drug_and_reports_a_hash(tmp_path):
    rows = [{"real_gene": "GA", "has_documented_drug": False}, {"real_gene": "GB", "has_documented_drug": True}, {"real_gene": "GC", "has_documented_drug": False}]
    p = tmp_path / "panel.json"
    p.write_text(json.dumps({"n_total": 3, "pairs": rows}), encoding="utf-8")
    out = germline.negative_genes([{"path": str(p)}, {"path": str(tmp_path / "missing.json")}])
    assert out["genes"] == ["GA", "GC"] and out["n"] == 2 and out["panel_files_found"] == 1
    assert out["sha256_of_sorted_list"] == hashlib.sha256(b"GA\nGC").hexdigest()


def test_a_missing_panel_is_reported_not_treated_as_a_pass(tmp_path):
    out = germline.negative_genes([{"path": str(tmp_path / "nope.json")}])
    assert out["n"] == 0 and out["panel_files_found"] == 0


def test_missing_extracts_are_reported_for_the_four_unbuilt_layers():
    c = qtl_mr.cfg()
    unbuilt = [n for n in c["layers"] if n != "plasma" and not (germline.RAW / c["layers"][n]["extract"]).exists()]
    assert set(unbuilt) <= {"kidney_tissue_eqtl", "kidney_tissue_sqtl", "kidney_tissue_tuqtl", "immune_cell"}
    for n in unbuilt:
        assert qtl_mr.run_layer(n, c) == {"status": "extract_missing", "extract": c["layers"][n]["extract"]}


def test_load_writes_etiology_evidence_with_its_own_predicate(tmp_path, monkeypatch):
    from ccrcc import graph
    t = pd.DataFrame({"gene": ["TYMP"], "layer": ["plasma"], "exposure_kind": ["plasma pQTL"], "label": ["UKB"], "method": ["Wald ratio"],
                      "n_instruments": [1], "beta": [-0.2], "se": [0.05], "or_per_sd": [0.82], "p": [1e-4], "q": [0.01], "studyId": ["UKB_PPP_EUR_x"]})
    t.to_parquet(tmp_path / "germline_mr_plasma.parquet", index=False)
    monkeypatch.setattr(germline, "PROCESSED", tmp_path)
    store = graph.GraphStore(tmp_path / "t.sqlite")
    store.add_node("GENE:TYMP", "Gene", "TYMP")
    assert germline.load(store) == 1
    row = store.conn.execute("SELECT predicate FROM claims").fetchone()
    assert row[0] == "germline_risk_estimate_for"                  # not "causal_estimate_for": it is not target evidence


def _tab(genes, q, beta, p=None, n=1):
    return pd.DataFrame({"gene": genes, "q": q, "beta": beta, "p": p if p is not None else q, "n_instruments": n, "method": "Wald ratio",
                         "se": 0.1, "or_per_sd": 1.1})


def test_layer_controls_report_what_cannot_be_judged_and_never_count_it_as_met():
    genes = [f"G{i}" for i in range(40)]
    plasma = _tab(genes, [0.5] * 40, [0.2] * 40, p=[0.01] * 40)
    tables = {"plasma": plasma,
              "kidney_tissue_eqtl": _tab(genes, [0.5] * 40, [0.3] * 40, p=[0.2] * 40),                  # same sign as plasma: K2 met
              "kidney_tissue_sqtl": _tab(genes[:3], [0.01] * 3, [0.1] * 3),                              # only 3 significant genes: K3 not testable
              "immune_cell": _tab(genes[:4], [0.5] * 4, [0.1] * 4, p=[0.01] * 4)}                        # 4 genes: K2 not testable
    r = germline.layer_controls(tables, {"positive": [{"gene": "TYMP", "direction": -1}], "alpha": 0.05})
    assert r["K2_sign_agreement_with_plasma"]["kidney_tissue_eqtl"]["met"] is True
    assert r["K3_splicing_overlaps_expression"]["kidney_tissue_sqtl"]["testable"] is False
    assert r["K2_sign_agreement_with_plasma"]["immune_cell"]["testable"] is False
    assert r["judged"] == 1 and sorted(r["not_testable"]) == ["K2_sign_agreement_with_plasma:immune_cell", "K3_splicing_overlaps_expression:kidney_tissue_sqtl"]
    assert r["every_judged_control_met"] is True
    assert set(r["K1_published_genes_reported_without_threshold"]) == {"kidney_tissue_eqtl", "kidney_tissue_sqtl", "immune_cell"}
