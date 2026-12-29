from ccrcc.integrity import add_expression, expression_origin
from unittest.mock import Mock
import pytest


def test_producer(tmp_path, monkeypatch):
    monkeypatch.setenv("ATLAS_BUILD_COMMIT", "abc")
    path = tmp_path / "input.parquet"
    path.write_bytes(b"sample")
    origin = expression_origin(path)
    store = Mock()
    args = dict(origin=origin, gene="TEST", layer="rna", method="welch_t",
                contrast="a_vs_b", padj=.049999, significant=False)
    add_expression(store, "EV:x", "omics_de", "dataset", None, log2fc=-.000001, **args)
    props = store.add_evidence.call_args.kwargs
    assert props["direction"] == "negative" and props["significance"] == "non_significant"
    assert props["provenance"]["input_hash"] == origin["input_hash"]
    with pytest.raises(ValueError):
        add_expression(store, "EV:x", "omics_de", "dataset", None, log2fc=float("inf"), **args)
    store.add_evidence.assert_called_once()
