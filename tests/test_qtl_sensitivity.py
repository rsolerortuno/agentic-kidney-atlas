"""B15: the sensitivity quantities of a Mendelian-randomisation estimate, on instruments whose answers can be computed by hand."""
import numpy as np
import pandas as pd
from scipy import stats

from ccrcc import qtl_sensitivity as Q


def _instruments(by, gene="G", study="S1", bx=0.5, sx=0.05, sy=0.05):
    return pd.DataFrame({"gene": gene, "studyId": study, "beta_exposure": bx, "se_exposure": sx, "beta_outcome": by, "se_outcome": sy})


def test_three_heterogeneous_instruments_inflate_the_standard_error_by_the_square_root_of_q_over_df():
    d = _instruments([0.10, 0.20, 0.30])                       # Wald ratios 0.2, 0.4, 0.6 with standard error 0.1 each
    r = Q.per_estimate(d, n_exp=1000, rng=np.random.default_rng(7), n_outcome=10000)
    assert abs(r["ivw"] - 0.4) < 1e-12 and abs(r["cochran_q"] - 8.0) < 1e-9 and abs(r["het_p"] - np.exp(-4)) < 1e-9      # chi-square with 2 df: p = exp(-Q/2)
    assert abs(r["se_fixed"] - np.sqrt(1 / 300)) < 1e-12 and abs(r["se_random"] - 2 * r["se_fixed"]) < 1e-12                # Q / (k - 1) = 4: the standard error doubles
    assert r["p_random"] > r["p_fixed"] and abs(r["p_random"] - 2 * stats.norm.sf(0.4 / r["se_random"])) < 1e-12
    assert r["steiger_correct_direction"] is True and {"egger_intercept_p", "wmedian_p"} <= set(r)


def test_one_or_two_homogeneous_instruments_keep_the_fixed_effect_error():
    one = Q.per_estimate(_instruments([0.2]), 1000, np.random.default_rng(7), 10000)
    assert one["se_random"] == one["se_fixed"] and "het_p" not in one and "egger_slope" not in one       # Egger and the weighted median need three
    two = Q.per_estimate(_instruments([0.19, 0.21]), 1000, np.random.default_rng(7), 10000)
    assert "het_p" in two and two["se_random"] == two["se_fixed"] and "wmedian" not in two              # Q below its degrees of freedom: no inflation


def test_the_steiger_direction_fails_when_the_outcome_explains_more_variance_than_the_exposure():
    d = _instruments([0.5], bx=0.05, sx=0.05, sy=0.01)         # z of the exposure 1, z of the outcome 50
    assert Q.per_estimate(d, 1000, np.random.default_rng(7), 10000)["steiger_correct_direction"] is False


def test_a_layer_table_recomputes_q_with_random_effects_and_flags_what_heterogeneity_removes(tmp_path, monkeypatch):
    est = pd.DataFrame({"gene": ["GA", "GB", "GC"], "studyId": "S1", "beta": [0.4, 0.5, 0.1], "p": [1e-10, 1e-9, 0.5], "q": [1e-6, 1e-6, 0.5], "n_instruments": [3, 3, 1]})
    ins = pd.concat([_instruments([0.19, 0.20, 0.21], "GA"), _instruments([0.0, 0.2, 0.6], "GB"), _instruments([0.05], "GC")])
    est.to_parquet(tmp_path / "est.parquet")
    ins.to_parquet(tmp_path / "ins.parquet")
    monkeypatch.setattr(Q, "PROCESSED", tmp_path)
    monkeypatch.setattr(Q, "LAYERS", {"t": ("est.parquet", "ins.parquet")})
    t = Q.layer_table("t", pd.Series({"S1": 1000.0}), np.random.default_rng(7))
    by = t.set_index("gene")
    assert by.loc["GA", "q_random"] < 0.05 and by.loc["GB", "q_random"] >= 0.05 and bool(by.loc["GB", "fragile_to_heterogeneity"]) and not bool(by.loc["GA", "fragile_to_heterogeneity"])
    assert not bool(by.loc["GC", "fragile_to_heterogeneity"])
    s = Q.summarise(t)
    assert s["significant_q05"] == 2 and s["with_3plus_instruments"] == 2 and s["heterogeneity_p05"] == 1
    assert s["still_significant_with_random_effects"] == 1 and s["fragile_to_heterogeneity"] == ["GB"]


def test_a_table_that_holds_two_layers_is_filtered_to_the_layer_that_is_asked_for(tmp_path, monkeypatch):
    est = pd.DataFrame({"gene": ["GA", "GB"], "studyId": ["S1", "S2"], "layer": ["colon_tissue", "gut_cell"], "beta": [0.4, 0.4], "p": [1e-9, 1e-9], "q": [1e-6, 1e-6], "n_instruments": [3, 3]})
    ins = pd.concat([_instruments([0.19, 0.20, 0.21], "GA", "S1"), _instruments([0.19, 0.20, 0.21], "GB", "S2")])
    est.to_parquet(tmp_path / "est.parquet")
    ins.to_parquet(tmp_path / "ins.parquet")
    monkeypatch.setattr(Q, "PROCESSED", tmp_path)
    monkeypatch.setattr(Q, "LAYERS", {"colon_tissue": ("est.parquet", "ins.parquet"), "gut_cell": ("est.parquet", "ins.parquet")})
    monkeypatch.setattr(Q, "LAYER_FILTER", {"colon_tissue": "colon_tissue", "gut_cell": "gut_cell"})
    st = pd.Series({"S1": 1000.0, "S2": 1000.0})
    assert Q.layer_table("colon_tissue", st, np.random.default_rng(7)).gene.tolist() == ["GA"]
    assert Q.layer_table("gut_cell", st, np.random.default_rng(7)).gene.tolist() == ["GB"]
