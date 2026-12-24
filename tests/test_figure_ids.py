"""B15: a report figure's id comes from its content, so rendering the same report twice gives the same file."""
import re

import plotly.graph_objects as go

from ccrcc import report_figures as F


def _fig(y):
    return go.Figure(go.Scatter(x=[1, 2, 3], y=y))


def test_the_id_comes_from_the_content_and_not_from_chance():
    F.reset_ids()
    a = F._html(_fig([1, 2, 3]), 300)
    F.reset_ids()
    b = F._html(_fig([1, 2, 3]), 300)
    F.reset_ids()
    c = F._html(_fig([3, 2, 1]), 300)
    assert a == b and a != c and "plotly-graph-div" in a
    assert not re.search(r"[0-9a-f]{8}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{12}", a)        # no random UUID is left in the figure


def test_the_same_figure_twice_in_one_report_gets_two_ids():
    F.reset_ids()
    both = F._html(_fig([1, 2, 3]), 300) + F._html(_fig([1, 2, 3]), 300)
    ids = re.findall(r'<div id="(fig-[0-9a-f]+(?:-\d+)?)"', both)
    assert len(ids) == 2 and len(set(ids)) == 2 and ids[1].endswith("-2")
