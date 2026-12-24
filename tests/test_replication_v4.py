"""B13-M70: the v4 replication component is the share of measuring cohorts that agree in direction with the CPTAC reference, and v3 stays the default."""
import numpy as np
import pandas as pd

from ccrcc import scores


def _cohort(path, rows):
    pd.DataFrame(rows, columns=["gene", "log2fc", "padj"]).to_parquet(path, index=False)


def test_share_of_measuring_cohorts_in_the_direction_of_the_reference(tmp_path, monkeypatch):
    t = pd.DataFrame({"gene": list("ABCD"), "rna_log2fc": [2.0, -2.0, 0.1, 3.0], "rna_sig": [True, True, False, True],
                      "protein_log2fc": [np.nan] * 4, "protein_sig": [False] * 4}).set_index("gene", drop=False)
    _cohort(tmp_path / "layer_tcga.parquet", [("A", 1.0, 0.01), ("B", 1.0, 0.01), ("C", 1.0, 0.01), ("D", 1.0, 0.01)])
    _cohort(tmp_path / "replication_cohort_G1.parquet", [("A", 1.0, 0.01), ("B", -1.0, 0.01), ("C", 1.0, 0.01)])
    _cohort(tmp_path / "replication_cohort_G2.parquet", [("A", 1.0, 0.5), ("B", -1.0, 0.01), ("C", 1.0, 0.01)])
    monkeypatch.setattr(scores, "PROCESSED", tmp_path)
    monkeypatch.setattr(scores, "load", lambda: {"convergence_v4": {"replication": {"cohorts": ["TCGA-KIRC", "G1", "G2"], "padj": 0.05, "min_cohorts_tested": 2}}})
    r = scores.replication_v4(t)
    assert list(r["replication_cohorts_tested"]) == [3, 3, 3, 1]
    assert list(r["replication_cohorts_agree"]) == [2, 2, 0, 1]
    assert np.allclose(r["c_replication"], [2 / 3, 2 / 3, 0.0, 0.0])           # A, B agree in 2 of 3; C has no CPTAC reference; D is measured by one cohort only


def test_v3_is_the_default_variant_of_components_and_compute():
    import inspect

    from ccrcc import integrate
    assert inspect.signature(scores.components).parameters["variant"].default == "v3"
    assert inspect.signature(integrate.compute).parameters["variant"].default == "v3"
