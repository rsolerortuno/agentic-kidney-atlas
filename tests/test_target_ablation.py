"""B16: the ablation of the ccRCC target profile. The result needs the data; the reading rule fixed before it is tested here."""
from ccrcc import target_ablation as ta


def test_the_reading_rule_is_the_one_written_before_the_computation():
    assert ta.reading(0.80, 0.87) == "carries the result"
    assert ta.reading(0.87, 0.87) == "not detectable"                           # on the limit is not below it
    assert ta.reading(0.90, 0.87) == "not detectable"


# ---------------------------------------------------------------------------------------------------- the ablation on a synthetic table (no data needed)
import json

import numpy as np
import pandas as pd
import pytest

WEIGHTS = {"omics_up": 2.0, "tumor_intrinsic": 1.0, "tractability_predicted": 1.0}


def _synthetic(monkeypatch, shift: float = 0.0):
    """400 genes, 20 of them 'clinical targets'; only predicted tractability separates them, the other two streams are noise."""
    rng = np.random.default_rng(7)
    genes = [f"G{i:03d}" for i in range(400)]
    gold = genes[:20]
    t = pd.DataFrame({"gene": genes})
    t["c_omics_up"] = rng.random(400)
    t["c_tumor_intrinsic"] = rng.random(400)
    t["c_tractability_predicted"] = np.r_[0.8 + 0.2 * rng.random(20), 0.5 * rng.random(380)]
    t["score_target"] = sum(w * t[f"c_{k}"] for k, w in WEIGHTS.items()) + shift
    monkeypatch.setattr(ta.integrate, "compute", lambda: t.copy())
    monkeypatch.setattr(ta.outcomes, "clinical_targets", lambda: pd.DataFrame({"gene": gold}))
    monkeypatch.setattr(ta, "load", lambda: {"profiles": {"target": dict(WEIGHTS)}})
    return t


def test_only_the_stream_that_separates_the_targets_is_read_as_carrying_the_result(monkeypatch):
    _synthetic(monkeypatch)
    s = ta.run(write=False)
    p = s["profiles"]
    assert (s["n_gold"], s["universe"], s["weights"]) == (20, 400, WEIGHTS) and s["stored_score_equals_the_weighted_sum"] is True and s["max_abs_difference"] < 1e-9
    assert list(p) == ["target profile", "without omics_up", "without tumor_intrinsic", "without tractability_predicted"]
    assert p["target profile"]["auroc"] > 0.75 and p["without tractability_predicted"]["auroc"] < 0.65
    assert s["full_profile_lower_limit"] == p["target profile"]["auroc_ci95"][0] < p["target profile"]["auroc"]
    assert p["without tractability_predicted"]["reading"] == "carries the result"
    assert p["without omics_up"]["reading"] == p["without tumor_intrinsic"]["reading"] == "not detectable"
    assert "reading" not in p["target profile"]
    assert [p[f"without {k}"]["weight"] for k in WEIGHTS] == list(WEIGHTS.values()) and p["target profile"]["weight"] is None
    assert p["target profile"]["recall_at_20"]["gold_found_max"] >= p["without tractability_predicted"]["recall_at_20"]["gold_found_max"]
    assert p["target profile"]["recall_at_100"] != p["target profile"]["recall_at_20"]


def test_the_score_without_a_stream_is_the_stored_score_minus_weight_times_component(monkeypatch):
    t = _synthetic(monkeypatch)
    seen = {}
    real = ta.outcomes.metrics

    def spy(table, col, gold, *a, **k):
        seen[col] = table[col].to_numpy(float).copy()
        return real(table, col, gold, *a, **k)

    monkeypatch.setattr(ta.outcomes, "metrics", spy)
    ta.run(write=False)
    for k, w in WEIGHTS.items():
        assert np.allclose(seen[f"ablate_{k}"], t["score_target"] - w * t[f"c_{k}"], atol=1e-12)
    assert np.allclose(seen["score_target"], t["score_target"])


def test_a_stored_score_that_is_not_the_weighted_sum_stops_the_ablation(monkeypatch):
    _synthetic(monkeypatch, shift=1e-6)
    with pytest.raises(ValueError, match="not the weighted sum"):
        ta.run(write=False)


def test_the_summary_is_written_only_on_request(monkeypatch, tmp_path):
    _synthetic(monkeypatch)
    monkeypatch.setattr(ta, "SUMMARY", tmp_path / "ablation.json")
    ta.run(write=False)
    assert not (tmp_path / "ablation.json").exists()
    s = ta.run(write=True)
    stored = json.loads((tmp_path / "ablation.json").read_text(encoding="utf-8"))
    assert stored["profiles"]["without tractability_predicted"]["reading"] == "carries the result" == s["profiles"]["without tractability_predicted"]["reading"]
    assert (tmp_path / "ablation.json").read_bytes().endswith(b"}\n")


def test_a_difference_between_the_stored_score_and_the_weighted_sum_above_the_tolerance_stops_the_ablation(monkeypatch):
    _synthetic(monkeypatch, shift=1.5e-9)                                        # above 1e-9
    with pytest.raises(ValueError):
        ta.run(write=False)
    _synthetic(monkeypatch, shift=5e-10)                                         # below it: accepted
    assert ta.run(write=False)["max_abs_difference"] < 1e-9


def test_the_recall_is_taken_at_20_and_at_100(monkeypatch):
    _synthetic(monkeypatch)
    ks, real = [], ta.outcomes.tie_range

    def spy(s, g, k):
        ks.append(k)
        return real(s, g, k)

    monkeypatch.setattr(ta.outcomes, "tie_range", spy)
    ta.run(write=False)
    assert sorted(set(ks)) == [20, 100] and ks.count(20) == ks.count(100) == 4
