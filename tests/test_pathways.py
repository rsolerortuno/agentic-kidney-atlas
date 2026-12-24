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


# ---------------------------------------------------------------- B13-M62 communication
def _sh():
    """Two conditions, three groups. VEGFA is made by RCC in tumour; KDR by Endothelial in both; a decoy pair is flat."""
    rows = []
    for health in ("tumor", "normal"):
        for cluster, n in (("RCC", 200 if health == "tumor" else 10), ("Endothelial", 120), ("T", 300)):
            for gene, cp10k, pct in (("VEGFA", 40.0 if cluster == "RCC" and health == "tumor" else 1.0, 60.0),
                                     ("KDR", 25.0 if cluster == "Endothelial" else 0.0, 50.0 if cluster == "Endothelial" else 2.0),
                                     ("LIGX", 5.0, 40.0), ("RECX", 5.0, 40.0)):
                rows.append((gene, health, cluster, n, pct, cp10k))
    return pd.DataFrame(rows, columns=["gene", "health", "cluster", "n_cells", "pct_expressing", "mean_cp10k"])


def _lr():
    return pd.DataFrame({"source_genesymbol": ["VEGFA", "LIGX", "KDR"], "target_genesymbol": ["KDR", "RECX", "VEGFA"],
                         "sources": ["a;b", "a;b", "a;b"], "is_directed": [True, True, True]})


def _ann():
    return pd.DataFrame({"receptor": [True, True]}, index=pd.Index(["KDR", "RECX"], name="genesymbol"))


_CFG = {"min_pct": 10.0, "min_cells": 50, "min_sources": 2, "condition_case": "tumor", "condition_control": "normal"}
_CTL = {"ligand": "VEGFA", "receptor": "KDR", "sender": "RCC", "receiver": "Endothelial", "top_fraction": 0.05}


def test_communication_scores_and_filters():
    w = pathways.communication(lr=_lr(), ann=_ann(), sh=_sh(), cfg=_CFG)
    assert set(zip(w.ligand, w.receptor)) == {("VEGFA", "KDR"), ("LIGX", "RECX")}      # KDR -> VEGFA: receptor as ligand is excluded
    hit = w[(w.ligand == "VEGFA") & (w.sender == "RCC") & (w.receiver == "Endothelial")].iloc[0]
    assert hit["tumor"] == pytest.approx(40.0 * 25.0) and hit["log2_change"] > 0
    # the 50-cell rule: RCC has 10 cells in normal, so it cannot send there
    assert w[(w.sender == "RCC")]["normal"].eq(0).all()


def test_communication_control_is_judged_on_rank_and_direction():
    w = pathways.communication(lr=_lr(), ann=_ann(), sh=_sh(), cfg=_CFG)
    res = pathways.evaluate_communication_control(w, {**_CTL, "top_fraction": 0.5}, "tumor", "normal")
    assert res["present"] and res["rank"] == 1 and res["met"] is True
    # rank 1 of only a handful of combinations is not "top 5 %": the fraction rule is applied, not just the rank
    strict = pathways.evaluate_communication_control(w, _CTL, "tumor", "normal")
    assert strict["rank"] == 1 and strict["rank_fraction"] > 0.05 and strict["met"] is False
    assert pathways.evaluate_communication_control(w, {**_CTL, "ligand": "NOPE"}, "tumor", "normal")["present"] is False
    flat = w.assign(log2_change=-1.0)
    assert pathways.evaluate_communication_control(flat, _CTL, "tumor", "normal")["met"] is False


def test_load_communication_writes_cell_communication_nodes(tmp_path, monkeypatch):
    from ccrcc import graph
    pathways.communication(lr=_lr(), ann=_ann(), sh=_sh(), cfg=_CFG).to_parquet(tmp_path / "communication.parquet", index=False)
    monkeypatch.setattr(pathways, "PROCESSED", tmp_path)
    monkeypatch.setattr(pathways, "_comm_cfg", lambda: _CFG)
    store = graph.GraphStore(tmp_path / "t.sqlite")
    assert pathways._load_communication(store, graph.evidence_id, "2026-12-24") >= 2
    assert store.conn.execute("SELECT count(*) FROM evidence WHERE type='cell_communication'").fetchone()[0] >= 2
