from itertools import permutations
import pytest
from ccrcc.rank_audit import grouped


def test_ties_exact_enumeration():
    for perm in set(permutations((True, True, False, False))):
        y = [True, *perm, False]
        r, = grouped([2, 1, 1, 1, 1, 0], y, [3])
        assert (r["minimum"], r["expected"], r["maximum"]) == (1, 2, 3)
        assert r["grouped_ap"] == pytest.approx((1 + 2 * 3 / 5) / 3)


def test_invalid_scores():
    with pytest.raises(ValueError):
        list(grouped([1, float("nan")], [True, False], [1]))
