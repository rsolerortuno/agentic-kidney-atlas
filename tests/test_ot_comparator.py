"""B16: the Open Targets comparator of ccRCC. The result needs the data; these tests fix what is written before it: the labels and the columns."""
from ccrcc import ot_comparator as oc


def test_the_overall_score_is_labelled_circular_and_the_two_datatypes_are_components_of_the_genetics_stream():
    assert "circular" in oc.C1 and "known drugs" in oc.C1
    assert "components" in oc.LABEL and "post hoc" in oc.LABEL
    assert (oc.SCORES[oc.C1], oc.SCORES[oc.C2], oc.SCORES[oc.C3]) == ("ot_score", "ot_genetic", "ot_somatic")


def test_describe_counts_the_genes_with_a_record_and_the_distinct_scores():
    assert oc.describe([0, 0, 0.5, 0.5, 0.9]) == {"genes_with_a_record": 3, "distinct_scores": 3, "genes": 5}


# ---------------------------------------------------------------------------------------------------- the comparator on a synthetic table (no data needed)
import json

import numpy as np
import pandas as pd


def _synthetic(monkeypatch, tmp_path, archived="equal"):
    rng = np.random.default_rng(11)
    genes = [f"G{i:03d}" for i in range(300)]
    gold = genes[:15]
    t = pd.DataFrame({"gene": genes})
    t["score_target"] = rng.random(300) + np.r_[np.full(15, 0.6), np.zeros(285)]
    t["c_tractability_predicted"] = rng.random(300)
    t["c_tractability_predicted_no_ligand"] = rng.random(300)
    t["ot_score"] = np.r_[0.8 + 0.2 * rng.random(15), 0.5 * rng.random(285)]                        # the overall score separates the targets (circular)
    t["ot_genetic"] = np.where(rng.random(300) < 0.3, rng.random(300), 0.0)                          # a block of ties at 0
    t["ot_somatic"] = np.where(rng.random(300) < 0.1, rng.random(300), 0.0)
    monkeypatch.setattr(oc.integrate, "compute", lambda: t.copy())
    monkeypatch.setattr(oc.outcomes, "clinical_targets", lambda: pd.DataFrame({"gene": gold}))
    monkeypatch.setattr(oc, "load", lambda: {"profiles": {"target": {"omics_up": 2.0, "tractability_predicted": 0.5}}})
    monkeypatch.setattr(oc, "SUMMARY", tmp_path / "comparator.json")
    arch = tmp_path / "results.json"
    monkeypatch.setattr(oc, "ARCHIVED", arch)
    if archived != "missing":
        real = oc.outcomes.metrics(t, "score_target", set(gold))
        auroc, ci = real["auroc"], real["auroc_ci95"]
        if archived == "other_auroc":
            auroc += 0.001
        if archived == "other_ci":
            ci = [ci[0], ci[1] + 0.001]
        arch.write_text(json.dumps({"outcomes": {"clinical_targets": {"target profile": {"auroc": auroc, "auroc_ci95": ci}}}}), encoding="utf-8")
    return t, gold


def test_the_five_scores_are_measured_with_the_engine_measures_and_described(monkeypatch, tmp_path):
    t, gold = _synthetic(monkeypatch, tmp_path)
    s = oc.run(write=False)
    assert (s["n_gold"], s["universe"]) == (15, 300) and list(s["scores"]) == list(oc.SCORES)
    for label, col in oc.SCORES.items():
        x = s["scores"][label]
        assert x["column"] == col and set(x) >= {"auroc", "auroc_ci95", "recall_at_20", "recall_at_100", "genes_with_a_record", "distinct_scores", "genes"}
        assert x["genes"] == 300 and x["genes_with_a_record"] == int((t[col] > 0).sum()) if col in ("ot_genetic", "ot_somatic") else x["genes"] == 300
        assert x["auroc_ci95"][0] <= x["auroc"] <= x["auroc_ci95"][1]
    assert s["scores"][oc.C1]["auroc"] > 0.95 > s["scores"][oc.C2]["auroc"]                               # the circular overall score wins; the genetic datatype is near chance
    assert s["scores"][oc.C2]["distinct_scores"] < 300 and s["scores"][oc.C2]["genes_with_a_record"] < 150    # many ties at zero


def test_the_score_without_ligand_history_replaces_only_the_predicted_tractability_term(monkeypatch, tmp_path):
    t, gold = _synthetic(monkeypatch, tmp_path)
    seen, ks = {}, []
    real_metrics, real_range = oc.outcomes.metrics, oc.outcomes.tie_range

    def spy_metrics(table, col, g, *a, **k):
        seen[col] = table[col].to_numpy(float).copy()
        return real_metrics(table, col, g, *a, **k)

    def spy_range(scores, g, k):
        ks.append(k)
        return real_range(scores, g, k)

    monkeypatch.setattr(oc.outcomes, "metrics", spy_metrics)
    monkeypatch.setattr(oc.outcomes, "tie_range", spy_range)
    oc.run(write=False)
    expected = t["score_target"] - 0.5 * t["c_tractability_predicted"] + 0.5 * t["c_tractability_predicted_no_ligand"]
    assert np.allclose(seen["score_target_no_ligand"], expected, atol=1e-12)
    assert sorted(set(ks)) == [20, 100] and ks.count(20) == ks.count(100) == 5


def test_the_recomputed_auroc_is_compared_with_the_archived_evaluation(monkeypatch, tmp_path):
    _synthetic(monkeypatch, tmp_path)
    c = oc.run(write=False)["check_against_the_archived_evaluation"]
    assert c["equal"] is True and c["archived_auroc"] == c["recomputed_auroc"] and c["archived_ci95"] == c["recomputed_ci95"]
    _synthetic(monkeypatch, tmp_path, archived="other_auroc")
    assert oc.run(write=False)["check_against_the_archived_evaluation"]["equal"] is False
    _synthetic(monkeypatch, tmp_path, archived="other_ci")
    assert oc.run(write=False)["check_against_the_archived_evaluation"]["equal"] is False
    (tmp_path / "results.json").unlink()
    assert oc.run(write=False)["check_against_the_archived_evaluation"] is None


def test_the_summary_is_written_only_on_request(monkeypatch, tmp_path):
    _synthetic(monkeypatch, tmp_path)
    oc.run(write=False)
    assert not (tmp_path / "comparator.json").exists()
    s = oc.run(write=True)
    raw = (tmp_path / "comparator.json").read_bytes()
    assert raw.endswith(b"}\n") and json.loads(raw)["scores"][oc.C1]["auroc"] == s["scores"][oc.C1]["auroc"]
