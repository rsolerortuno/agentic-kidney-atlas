import pytest
from ccrcc.interpretation import LABELS, describe


@pytest.mark.parametrize("p,category", [(None, "missing"), (0.05, "adjusted_p_at_least"),
                                        (0.001, "adjusted_p_below")])
def test_selection(p, category):
    assert describe(dict(padj=p, log2fc=0.01)).startswith(category)
    assert "selection" in LABELS["not_changed_in"]
    assert "assumptions" in LABELS["causal_estimate_for"]


def test_bad_statistic():
    with pytest.raises(ValueError):
        describe(dict(padj=float("nan"), log2fc=0.5))
