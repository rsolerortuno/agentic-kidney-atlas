"""The measurement of the ccRCC agent arms at k = 20 (scripts/arms_k20_agents_ccrcc.py), tested without any agent run:
the pure functions on small inputs, and the deterministic part against the committed B14 artifact when the local data exist."""
import importlib.util
import json

import pytest

from ccrcc.paths import PROCESSED, ROOT

_spec = importlib.util.spec_from_file_location("arms_k20_agents_ccrcc", ROOT / "scripts" / "arms_k20_agents_ccrcc.py")
arms = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(arms)

HAVE = (PROCESSED / "lists_pool.json").exists()
needs_data = pytest.mark.skipif(not HAVE, reason="needs the processed data of a full local workspace")


def test_targets_come_from_the_findings_else_the_narrative(tmp_path):
    (tmp_path / "narrative.json").write_text(json.dumps({"targets": [{"gene": "A"}, {"gene": "B"}]}), encoding="utf-8")
    assert arms.targets_of(tmp_path) == ["A", "B"]
    (tmp_path / "findings.json").write_text(json.dumps({"targets": [{"gene": "C"}, {"rationale": "no gene"}]}), encoding="utf-8")
    assert arms.targets_of(tmp_path) == ["C"]
    assert arms.targets_of(tmp_path / "missing") == []


def test_the_session_file_with_a_byte_order_mark_is_read(tmp_path):
    assert arms.session_of(tmp_path)["status"] == "no session.json"
    (tmp_path / "session.json").write_bytes(b"\xef\xbb\xbf" + json.dumps(
        {"total_cost_usd": 1.234, "duration_api_ms": 120000, "duration_ms": 180000, "num_turns": 7, "modelUsage": {"m": {"costUSD": 1.234}}}).encode())
    s = arms.session_of(tmp_path)
    assert (s["cost_usd"], s["api_minutes"], s["wall_minutes"], s["turns"], s["models"]) == (1.23, 2.0, 3.0, 7, {"m": 1.23})
    (tmp_path / "session.json").write_text("not json", encoding="utf-8")
    assert arms.session_of(tmp_path)["status"].startswith("unreadable")


def test_verification_reports_the_unsupported_count_and_the_rule(tmp_path):
    assert arms.verification_of(tmp_path)["status"] == "no verification_final.json"
    (tmp_path / "verification_final.json").write_text(json.dumps({"statements": 100, "unsupported": 3, "target_rule": "front_page"}), encoding="utf-8")
    assert arms.verification_of(tmp_path) == {"status": "ok", "statements": 100, "unsupported": 3, "target_rule": "front_page"}


def test_jaccard_ignores_case_and_order_and_the_rule_needs_separated_intervals():
    assert arms.jaccard(["a", "B", "c"], ["C", "b", "d"]) == 0.5
    assert arms.jaccard([], []) == 0.0
    assert arms.detectable({"wilson_95_ci": [0.5, 0.8]}, {"wilson_95_ci": [0.1, 0.4]}) is True
    assert arms.detectable({"wilson_95_ci": [0.3, 0.6]}, {"wilson_95_ci": [0.5, 0.9]}) is False


def test_evaluate_counts_hits_recall_enrichment_and_the_profile_share():
    clin = {f"C{i}" for i in range(10)}
    genes = [f"C{i}" for i in range(4)] + [f"X{i}" for i in range(16)]
    m = arms.evaluate(genes, clin, universe=1000, top500={"C0", "X0", "X1", "Z"})
    assert m["k"] == 20 and m["clinical_hits"]["k"] == 4 and m["clinical_hits"]["rate"] == 0.2
    assert m["clinical_hits"]["wilson_95_ci"] == arms.wilson(4, 20)
    assert m["recall_of_gold"] == 0.4 and m["enrichment_over_base_rate"] == 20.0
    assert m["in_profile_top500"]["k"] == 3 and m["clinical_genes_hit"] == ["C0", "C1", "C2", "C3"]


@needs_data
def test_the_deterministic_lists_agree_with_the_committed_b14_artifact(tmp_path, monkeypatch):
    monkeypatch.setattr(arms, "ROOT", tmp_path)
    res = arms.main([], [], tmp_path / "out.json", "test")
    b14 = json.loads((ROOT / "evals" / "block13" / "b14_k_extension_ccrcc.json").read_text(encoding="utf-8"))
    for name in arms.ARMS:
        assert res["deterministic_k20"][name]["clinical_hits"]["k"] == b14["by_k"][name]["20"]["clinical_hits"]["k"]
    assert res["n_clinical_gold"] == b14["n_clinical_gold"] and res["universe"] == b14["universe"] and res["total_cost_usd"] == 0.0


@needs_data
def test_a_synthetic_run_is_evaluated_against_the_deterministic_lists(tmp_path, monkeypatch):
    from ccrcc import integrate
    t = integrate.compute("v3")
    top = t.sort_values(["score_target", "gene"], ascending=[False, True])["gene"].head(20).tolist()
    for name in ("teamA", "teamB"):
        run = tmp_path / "runs" / name
        run.mkdir(parents=True)
        (run / "findings.json").write_text(json.dumps({"targets": [{"gene": g} for g in top]}), encoding="utf-8")
    monkeypatch.setattr(arms, "ROOT", tmp_path)
    res = arms.main(["teamA", "teamB", "teamC"], [], tmp_path / "out.json", "test")
    assert res["runs"]["teamC"]["status"] == "not run" and res["runs"]["teamA"]["status"] == "evaluated"
    assert res["runs"]["teamA"]["versus_deterministic"]["deterministic_target_profile"]["jaccard"] == 1.0
    assert res["team_pairwise_jaccard"]["mean"] == 1.0


@needs_data
def test_a_team_arm_with_subagents_as_strong_as_the_single_agent_is_reported_apart(tmp_path):
    out = tmp_path / "arms.json"
    res = arms.main([], [], out, "test", team_equal_power=["2026-12-26_v2k20no-such-run"])
    assert res["runs"]["2026-12-26_v2k20no-such-run"] == {"arm": "team_equal_power", "status": "not run"}
    assert "team_mean_clinical_hits" not in res and "team_equal_power_mean_clinical_hits" not in res
