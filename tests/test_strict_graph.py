import json
import numpy as np
from ccrcc import graph
from ccrcc.strict_graph import normalize


def test_nested_round_trip(tmp_path):
    store = graph.GraphStore(tmp_path / "example.sqlite")
    try:
        store.add_node("HGNC:1", "Gene", "TEST", signal=float("nan"))
        store.add_evidence("EV:demo:001", "demo", "study", "2020-05-01",
                           scores=[np.float32("inf"), {"x/y": float("-inf")}, 0, None])
        store.conn.commit()
        assert store.get_node("HGNC:1")["signal"] is None
        row = store.get_evidence(["EV:demo:001"])[0]
        assert row["scores"] == [None, {"x/y": None}, 0, None]
        assert set(row["_missing"]) == {"/scores/0", "/scores/1/x~1y"}
        assert json.loads(json.dumps(row, allow_nan=False)) == row
    finally:
        store.conn.close()


def test_date_separation():
    row = normalize({"pmid": 37523719}, "literature_review")
    assert row["publication_date"] == "2023-07-31" and "date" not in row
    assert "publication_date" not in normalize({"pmid": 0}, "literature_review")


def test_de():
    rec = normalize({"contrast": "inflamed_vs_noninflamed_paired", "method": "paired_t"}, "omics_de")
    assert rec["method"] == "paired_t" and rec["adjustment"] == "Benjamini-Hochberg"
    assert normalize(rec, "omics_de") == rec


def test_legacy_replay_cannot_enable_nonfinite_disk_writes(tmp_path):
    store = graph.GraphStore(tmp_path / "strict.sqlite")
    try:
        store._legacy_registry = True
        payload = store._encode_evidence({"pmcid": float("nan")}, "literature")
        assert json.loads(payload)["pmcid"] is None and "NaN" not in payload
    finally:
        store.conn.close()
