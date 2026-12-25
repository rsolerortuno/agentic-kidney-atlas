"""B16: the ablation of the ccRCC target profile. The result needs the data; the reading rule fixed before it is tested here."""
from ccrcc import target_ablation as ta


def test_the_reading_rule_is_the_one_written_before_the_computation():
    assert ta.reading(0.80, 0.87) == "carries the result"
    assert ta.reading(0.87, 0.87) == "not detectable"                           # on the limit is not below it
    assert ta.reading(0.90, 0.87) == "not detectable"
