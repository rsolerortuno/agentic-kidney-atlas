"""B13-M67: GEO replication cohorts (synthetic series matrices and annotation; no download)."""
import gzip

import numpy as np
import pandas as pd

from ccrcc import geo_cohorts as gc


def _series(tmp_path, values: dict[str, list[float]], samples, chars, titles):
    p = tmp_path / "s_series_matrix.txt.gz"
    with gzip.open(p, "wt") as f:
        f.write("!Series_title\t\"x\"\n")
        f.write("!Sample_title\t" + "\t".join(f'"{t}"' for t in titles) + "\n")
        f.write("!Sample_geo_accession\t" + "\t".join(f'"{s}"' for s in samples) + "\n")
        for row in chars:
            f.write("!Sample_characteristics_ch1\t" + "\t".join(f'"{c}"' for c in row) + "\n")
        f.write("!series_matrix_table_begin\n")
        f.write("\"ID_REF\"\t" + "\t".join(f'"{s}"' for s in samples) + "\n")
        for probe, v in values.items():
            f.write(f'"{probe}"\t' + "\t".join(str(x) for x in v) + "\n")
        f.write("!series_matrix_table_end\n")
    return p


def test_read_series_matrix_and_classify_use_the_annotation_only(tmp_path):
    p = _series(tmp_path, {"p1": [1, 2, 3, 4, 5]}, ["G1", "G2", "G3", "G4", "G5"],
                [["tissue: tumour", "tissue: normal", "tissue: tumour", "tissue: metastasis", "tissue: normal"]],
                ["patient 1, t", "patient 1, n", "patient 2, t", "patient 3, m", "patient 2, n"])
    x, meta = gc.read_series_matrix(p)
    assert list(x.columns) == ["G1", "G2", "G3", "G4", "G5"] and x.loc["p1"].tolist() == [1, 2, 3, 4, 5]
    spec = {"tumour": ["tissue: tumour"], "normal": ["tissue: normal"], "pair_key": {"source": "title", "regex": r"patient (\d+),"}}
    cls = gc.classify(meta, spec, list(x.columns))
    assert cls["group"].tolist() == ["tumour", "normal", "tumour", "excluded", "normal"]      # the metastasis is excluded, whatever its values
    assert cls["pair_key"].tolist() == ["1", "1", "2", "3", "2"]


def test_to_genes_drops_ambiguous_and_unannotated_probes_and_keeps_the_highest_mean():
    x = pd.DataFrame({"s1": [10.0, 1.0, 5.0, 7.0, 3.0], "s2": [12.0, 1.0, 5.0, 7.0, 3.0]}, index=["a", "b", "c", "d", "e"])
    annot = pd.DataFrame({"ID": ["a", "b", "c", "d", "e"], "Gene symbol": ["G1", "G1", "G2///G3", "", None]})
    g, info = gc.to_genes(x, annot)
    assert list(g.index) == ["G1"] and g.loc["G1", "s1"] == 10.0                                  # the higher-mean probe of G1
    assert info["multi_symbol_dropped"] == 1 and info["unannotated"] == 2 and info["genes"] == 1


def test_build_groups_pairs_by_key_and_averages_replicates():
    g = pd.DataFrame(np.arange(12, dtype=float).reshape(2, 6), index=["A", "B"], columns=["t1", "t2", "n1", "n2", "t3", "x"])
    cls = pd.DataFrame({"sample": ["t1", "t2", "n1", "n2", "t3", "x"], "group": ["tumour", "tumour", "normal", "normal", "tumour", "excluded"],
                        "pair_key": ["p1", "p1", "p1", "p2", "p2", None]})
    t, n, how = gc.build_groups(g, cls)
    assert how["paired_by"] == "pair_key" and sorted(t.columns) == ["p1", "p2"] and sorted(n.columns) == ["p1", "p2"]
    assert t.loc["A", "p1"] == 0.5                                                                  # mean of the two tumour replicates of p1
    cls["pair_key"] = None
    t2, n2, how2 = gc.build_groups(g, cls)
    assert how2["paired_by"] is None and not set(t2.columns) & set(n2.columns)                       # unpaired: names never coincide


def test_controls_must_hold_in_every_cohort():
    up = pd.DataFrame({"gene": ["CA9", "NDUFA4L2"], "log2fc": [3.0, 2.0], "padj": [1e-9, 1e-6]})
    weak = pd.DataFrame({"gene": ["CA9", "NDUFA4L2"], "log2fc": [3.0, 0.1], "padj": [1e-9, 0.4]})
    ok = gc.evaluate_controls({"A": up, "B": up}, ["CA9", "NDUFA4L2"], 0.05)
    assert ok["all_met"] is True
    bad = gc.evaluate_controls({"A": up, "B": weak}, ["CA9", "NDUFA4L2"], 0.05)
    assert bad["all_met"] is False and bad["items"]["CA9"]["met"] is True and bad["items"]["NDUFA4L2"]["met"] is False
    missing = gc.evaluate_controls({"A": up, "B": up.iloc[:1]}, ["CA9", "NDUFA4L2"], 0.05)
    assert missing["items"]["NDUFA4L2"]["per_cohort"]["B"]["present"] is False                       # a missing gene is not a pass


def test_combine_counts_same_direction_cohorts(tmp_path, monkeypatch):
    monkeypatch.setattr(gc, "PROCESSED", tmp_path)
    a = pd.DataFrame({"gene": ["G"], "log2fc": [1.0], "padj": [0.01]})
    b = pd.DataFrame({"gene": ["G"], "log2fc": [-1.0], "padj": [0.01]})
    c = pd.DataFrame({"gene": ["G"], "log2fc": [1.0], "padj": [0.5]})
    out = gc.combine({"A": a, "B": b, "C": c}, 0.05).iloc[0]
    assert out["cohorts_tested"] == 3 and out["cohorts_up_sig"] == 1 and out["cohorts_down_sig"] == 1


def test_a_former_symbol_is_evaluated_under_its_current_one():
    de = pd.DataFrame({"gene": ["CA9", "COXFA4L2"], "log2fc": [3.0, 2.0], "padj": [1e-9, 1e-6]})
    res = gc.evaluate_controls({"A": de}, ["CA9", "NDUFA4L2"], 0.05, {"NDUFA4L2": {"current": "COXFA4L2"}})
    assert res["all_met"] is True and res["items"]["NDUFA4L2"]["former_symbol"] is True and res["items"]["NDUFA4L2"]["evaluated_as"] == "COXFA4L2"
    assert gc.evaluate_controls({"A": de}, ["NDUFA4L2"], 0.05)["all_met"] is False                    # without the resolution the gene is not found


def test_failing_cohorts_are_named_and_not_removed():
    good = pd.DataFrame({"gene": ["CA9"], "log2fc": [3.0], "padj": [1e-9]})
    weak = pd.DataFrame({"gene": ["CA9"], "log2fc": [2.0], "padj": [0.8]})
    res = gc.evaluate_controls({"A": good, "B": weak}, ["CA9"], 0.05)
    assert res["all_met"] is False and res["items"]["CA9"]["failing_cohorts"] == ["B"] and res["cohorts_where_every_control_holds"] == ["A"]


def test_load_writes_one_replication_record_per_gene_with_its_cohorts(tmp_path, monkeypatch):
    from ccrcc import graph
    pd.DataFrame({"gene": ["CA9"], "log2fc": [4.0], "padj": [1e-9]}).to_parquet(tmp_path / "replication_cohort_GSE53757.parquet", index=False)
    pd.DataFrame({"gene": ["CA9"], "log2fc": [2.0], "padj": [0.8]}).to_parquet(tmp_path / "replication_cohort_GSE105261.parquet", index=False)
    pd.DataFrame({"gene": ["CA9", "NOTINGRAPH"], "cohorts_tested": [2, 1], "cohorts_up_sig": [1, 0], "cohorts_down_sig": [0, 0], "mean_log2fc": [3.0, 0.1],
                  "discovery_log2fc": [5.0, 0.0], "same_direction_sig_as_discovery": [1, 0]}).to_parquet(tmp_path / "replication_multi.parquet", index=False)
    monkeypatch.setattr(gc, "PROCESSED", tmp_path)
    monkeypatch.setattr(gc, "_cfg", lambda: {"cohorts": {"GSE53757": {}, "GSE105261": {}}})
    store = graph.GraphStore(tmp_path / "t.sqlite")
    store.add_node("GENE:CA9", "Gene", "CA9")
    assert gc.load(store) == 1
    rec = store.get_evidence([graph.evidence_id("replication_cohorts", "CA9")])[0]
    assert rec["cohorts_up_significant"] == 1 and set(rec["per_cohort"]) == {"GSE53757", "GSE105261"} and rec["per_cohort"]["GSE105261"]["padj"] == 0.8
