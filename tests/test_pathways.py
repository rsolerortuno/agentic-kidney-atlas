"""B13-M61: pathway / TF activity layer (synthetic data; no network, no raw files)."""
import numpy as np
import pandas as pd
import pytest

from ccrcc import pathways

decoupler = pytest.importorskip("decoupler")


def _mats(rng_seed=0, n=14):
    rng = np.random.default_rng(rng_seed)
    genes = [f"G{i}" for i in range(80)]
    tum = [f"T{i}" for i in range(n)]
    nor = [f"N{i}" for i in range(n)]
    x = pd.DataFrame(rng.normal(0, 1, (80, 2 * n)), index=genes, columns=tum + nor)
    x.loc[[f"G{i}" for i in range(10)], tum] += 3.0            # targets of source A go up in tumour
    x.loc[[f"G{i}" for i in range(10, 20)], tum] -= 3.0        # targets of source B go down
    return {"S": {"x": x, "tumour": tum, "normal": nor, "pairs": list(zip(tum, nor)), "genes_dropped_missing": 0}}


def _net():
    rows = [("A", f"G{i}", 1.0) for i in range(10)] + [("B", f"G{i}", 1.0) for i in range(10, 20)] \
        + [("C", f"G{i}", 1.0) for i in range(30, 40)]
    return pd.DataFrame(rows, columns=["source", "target", "weight"])


def test_activity_recovers_direction_and_counts_cohorts():
    d = pathways.activity(_net(), "tf", _mats(), tmin=5)
    a, b, c = (d[d.source == s].iloc[0] for s in "ABC")
    assert a["diff"] > 0 and a["padj"] < 0.05 and a["cohorts_up"] == 1 and a["cohorts_down"] == 0
    assert b["diff"] < 0 and b["padj"] < 0.05 and b["cohorts_down"] == 1
    assert c["padj"] > 0.05 and c["cohorts_up"] == 0
    assert a["paired_diff"] > 0 and a["n_pairs"] == 14 and a["kind"] == "tf"


def test_controls_require_every_cohort():
    both = pd.DataFrame({"source": ["HIF1A"] * 2, "cohort": ["CPTAC", "TCGA-KIRC"], "diff": [1.0, 0.5], "t": [9, 5], "padj": [1e-9, 0.01]})
    one = both.assign(padj=[1e-9, 0.2])
    ctl = {"transcription_factors": ["HIF1A"], "pathway_hypoxia": "HIF1A", "pathway_angiogenesis": "HIF1A"}
    assert pathways.evaluate_controls(both, both, ctl, 2, 0.05)["all_met"] is True
    res = pathways.evaluate_controls(one, both, ctl, 2, 0.05)
    assert res["all_met"] is False and res["2_pathway_hypoxia"]["met"] is False
    wrong_sign = both.assign(diff=[1.0, -0.5])
    assert pathways.evaluate_controls(wrong_sign, both, ctl, 2, 0.05)["3_pathway_angiogenesis_VEGF"]["met"] is False


def test_rekey_prefers_the_approved_symbol_then_the_higher_mean():
    hgnc = pd.DataFrame({"hgnc_id": ["H1", "H2"], "symbol": ["NEW1", "KEEP"], "name": ["", ""], "locus_group": ["", ""],
                         "location": ["", ""], "alias_symbol": ["", ""], "prev_symbol": ["OLD1", ""], "entrez_id": ["1", "2"],
                         "ensembl_gene_id": ["E1", "E2"], "uniprot_ids": ["", ""]})
    x = pd.DataFrame([[1.0, 1.0], [9.0, 9.0], [2.0, 2.0]], index=["OLD1", "NEW1", "KEEP"], columns=["s1", "s2"])
    out = pathways._rekey(x, hgnc)
    assert sorted(out.index) == ["KEEP", "NEW1"] and out.loc["NEW1", "s1"] == 9.0   # the approved row wins over the alias


def test_load_writes_activity_nodes_and_evidence(tmp_path, monkeypatch):
    from ccrcc import graph
    d = pathways.activity(_net(), "tf", _mats(), tmin=5)
    d.to_parquet(tmp_path / "tf_activity.parquet", index=False)
    d.assign(kind="pathway").to_parquet(tmp_path / "pathway_activity.parquet", index=False)
    monkeypatch.setattr(pathways, "PROCESSED", tmp_path)
    store = graph.GraphStore(tmp_path / "t.sqlite")
    assert pathways.load(store) == 6                       # 3 pathways + 3 transcription factors
    assert store.conn.execute("SELECT count(*) FROM evidence WHERE type='tf_activity'").fetchone()[0] == 3
