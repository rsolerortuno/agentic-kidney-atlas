"""B13-M70: the recorded ccRCC v3 / v4 comparison says the weights are unchanged and v3 is reproduced."""
import json

from ccrcc.paths import ROOT

R = json.loads((ROOT / "evals" / "block13" / "m70_convergence_v4_ccrcc.json").read_text(encoding="utf-8"))


def test_weights_unchanged_and_v3_reproduced_from_the_published_run():
    assert R["weights"]["unchanged"] is True and R["weights"]["pinned_sha256"] == R["weights"]["current_sha256"]
    assert R["v3_reproduction"]["top100_same_genes_same_order"] is True and R["v3_reproduction"]["top100_max_abs_score_difference"] == 0.0


def test_target_profile_does_not_use_replication_so_it_is_untouched():
    assert R["displacement"]["genes_whose_profile_score_changed"]["target"] == 0
    assert R["benchmark_v3"]["clinical_targets"]["target profile"] == R["benchmark_v4"]["clinical_targets"]["target profile"]
