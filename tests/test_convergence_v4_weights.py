"""B13-M70: the v3 weights that convergence v4 must keep are the ones pinned in config.yaml before any v4 ranking was computed."""
import hashlib
import json

from ccrcc.config import load


def v3_weights_sha256(c: dict) -> str:
    w = {"convergence.stream_weights": c["convergence"]["stream_weights"], "convergence.omics_layer_weights": c["convergence"]["omics_layer_weights"], "profiles": c["profiles"]}
    return hashlib.sha256(json.dumps(w, sort_keys=True, separators=(",", ":")).encode("utf-8")).hexdigest()


def test_no_weight_differs_from_the_one_pinned_before_v4_was_computed():
    c = load()
    assert c["convergence_v4"]["v3_weights_sha256"] == v3_weights_sha256(c)


def test_v4_changes_only_the_replication_component_and_names_its_five_cohorts():
    r = load()["convergence_v4"]["replication"]
    assert r["cohorts"] == ["TCGA-KIRC", "GSE53757", "GSE40435", "GSE36895", "GSE105261"] and r["padj"] == 0.05 and r["min_cohorts_tested"] == 2
    assert set(r["cohorts"][1:]) == set(load()["replication_cohorts"]["cohorts"])
