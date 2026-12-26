"""The front-page rule of the k = 20 benchmark runs (informe_k20.md): ATLAS_TARGET_RULE=front_page makes the final
verification require exactly 20 distinct, named target genes. The published run never sets it."""
import pytest

from ccrcc import verify


def targets(*genes):
    return {"targets": [{"gene": g} for g in genes]}


def test_the_rule_is_off_unless_the_launcher_asks_for_it(monkeypatch):
    monkeypatch.delenv("ATLAS_TARGET_RULE", raising=False)
    assert verify.front_page_rule() is False
    monkeypatch.setenv("ATLAS_TARGET_RULE", "standard")
    assert verify.front_page_rule() is False
    monkeypatch.setenv("ATLAS_TARGET_RULE", "front_page")
    assert verify.front_page_rule() is True


def test_twenty_distinct_genes_pass():
    assert verify.front_page_problems(targets(*[f"G{i}" for i in range(20)])) == []


@pytest.mark.parametrize("genes", [[f"G{i}" for i in range(19)], [f"G{i}" for i in range(21)],
                                   [f"G{i}" for i in range(19)] + ["G0"], [f"G{i}" for i in range(19)] + [""],
                                   [f"G{i}" for i in range(19)] + ["g0"]])
def test_other_front_pages_fail(genes):
    (problem,) = verify.front_page_problems(targets(*genes))
    assert problem["location"] == "targets" and "exactly 20" in problem["front_page_rule"]


def test_a_missing_targets_list_fails():
    assert verify.front_page_problems({})[0]["front_page_rule"].startswith("expected exactly 20")
