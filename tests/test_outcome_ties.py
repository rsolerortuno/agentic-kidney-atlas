"""B13-M70: recall at a cut inside a block of tied genes is a range, and the range contains every possible ordering."""
import itertools

import numpy as np

from ccrcc.outcomes import tie_range


def test_no_tie_at_the_cut_gives_one_value():
    s = np.array([5, 4, 3, 2, 1, 0], float)
    r = tie_range(s, np.array([1, 0, 1, 0, 0, 1], bool), k=3)
    assert not r["tie_straddles_the_cut"] and r["recall_min"] == r["recall_max"] == r["recall_expected"] == round(2 / 3, 4)


def test_tie_block_straddling_the_cut_is_bounded_by_the_best_and_worst_order():
    s = np.array([9, 1, 1, 1, 1, 0], float)               # one gene above, four tied for the two remaining places of the top 3
    g = np.array([0, 1, 1, 0, 0, 1], bool)               # two gold genes inside the tie
    r = tie_range(s, g, k=3)
    assert r["tie_straddles_the_cut"] and (r["tied_genes_at_the_cut"], r["gold_in_the_tie"], r["places_left_for_the_tie"]) == (4, 2, 2)
    assert (r["gold_found_min"], r["gold_found_max"]) == (0, 2)
    assert r["recall_expected"] == round((2 * 2 / 4) / 3, 4)           # hypergeometric mean 1 of 3 gold genes


def test_range_equals_the_brute_force_over_every_order_of_the_tied_genes():
    s = np.array([3, 2, 2, 2, 2, 2, 1, 0], float)
    g = np.array([1, 0, 1, 0, 1, 0, 1, 1], bool)
    k, tied = 3, [1, 2, 3, 4, 5]
    found = []
    for perm in itertools.permutations(tied):
        top = [0] + list(perm[:k - 1])
        found.append(int(g[top].sum()))
    r = tie_range(s, g, k=k)
    assert (r["gold_found_min"], r["gold_found_max"]) == (min(found), max(found))
    assert abs(r["recall_expected"] - np.mean(found) / g.sum()) < 1e-3


def test_scores_that_differ_only_by_the_old_1e9_noise_are_one_tie():
    s = np.array([1 + 1e-10, 1 + 5e-10, 1 + 2e-10, 0.0, 0.0], float)
    assert tie_range(s, np.array([1, 0, 0, 1, 0], bool), k=2)["tied_genes_at_the_cut"] == 3
