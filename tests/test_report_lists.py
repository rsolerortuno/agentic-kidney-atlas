"""B14: the report tabs built from the ccRCC lists compile, and what they show is the pool that the pre-registered rule took."""
import json
from pathlib import Path

import pytest
from jinja2 import Environment, FileSystemLoader

from ccrcc import render
from ccrcc.paths import PROCESSED

needs_lists = pytest.mark.skipif(not (PROCESSED / "lists_pool.json").exists(), reason="the lists are not built (python -m ccrcc.lists)")


def test_every_report_template_compiles():
    env = Environment(loader=FileSystemLoader(render.ASSETS))
    env.filters.update({"cite": str, "evattr": str, "statement_html": str, "fmt": str})
    names = sorted(p.name for p in render.ASSETS.glob("*.j2"))
    assert {"lists_tabs.html.j2", "discovery_section.html.j2", "replication_section.html.j2", "communication_section.html.j2",
            "mouse_section.html.j2", "v4_section.html.j2", "ties_section.html.j2"} <= set(names)
    for n in names:
        env.get_template(n)


@needs_lists
def test_the_decision_tab_shows_five_genes_per_list_and_they_are_the_pool_of_the_rule():
    from ccrcc.report_lists import lists_view
    v = lists_view()
    pool = json.loads((PROCESSED / "lists_pool.json").read_text(encoding="utf-8"))
    blocks = {b["key"]: b for b in v["decision"]["blocks"]}
    assert list(blocks) == ["first", "known", "repurposing", "genetic"]
    for key, b in blocks.items():
        assert len(b["cards"]) == 5 and [c["gene"] for c in b["cards"]] == [x["gene"] for x in pool[key]]
    assert v["decision"]["n"] == 20 == sum(len(b["cards"]) for b in blocks.values())


@needs_lists
def test_the_list_tabs_have_the_rows_of_the_tables_and_groups_add_up():
    from ccrcc.report_lists import lists_view
    v = lists_view()
    s = v["summary"]["lists"]
    for k in ("first", "known", "repurposing"):
        assert len(v[k]) == s[k]["genes"] == sum(s[k]["groups"].values())
        assert all(set(r["criteria"]) == {c for c, _ in v["criteria"]} for r in v[k])
    assert v["clinical"]["n"] == len(v["clinical"]["rows"]) == s["clinical"]["genes"]
    assert len(v["genetic"]["mr"]) + len(v["genetic"]["somatic"]) == s["genetic"]["genes"]


@needs_lists
def test_the_surface_view_has_one_row_per_decision_gene_and_reports_the_post_hoc_checks():
    from ccrcc.report_lists import lists_view, surface_view
    v = lists_view()
    pairs = [(b["title"], c["gene"]) for b in v["decision"]["blocks"] for c in b["cards"]]
    s = surface_view(pairs)
    assert [(r["list"], r["gene"]) for r in s["rows"]] == pairs
    assert {c["gene"] for c in s["ctrl2"]} == {"ALB", "APOA1", "TNNT2", "MYH7"} and s["ctrl2_enriched"] == sum(bool(c["enriched"]) for c in s["ctrl2"])
    assert {c["gene"] for c in s["ctrl1"]} == {"CA9", "CD70", "ENPP3"}


def test_the_genetics_first_rows_that_are_fragile_to_heterogeneity_are_flagged():
    t = (Path(__file__).resolve().parents[1] / "reports" / "ccrcc_report.html").read_text(encoding="utf-8")
    assert "fragile (q 0.16 with random effects)" in t                                       # TYMP, the recovered positive control
    assert "fragile to heterogeneity between its instruments (q 0.16 with random effects)" in t    # and its decision card


def test_a_genetics_light_that_rests_on_a_fragile_estimate_says_so_without_changing_its_colour():
    from ccrcc.report_lists import flag_fragile
    c = {"genetics": ["red", "germline MR (plasma): OR 0.41 per SD, q 4.7e-05, colocalises; a higher level lowers ccRCC risk"], "safety": ["green", "x"]}
    out = flag_fragile(c, "TYMP", {("TYMP", "plasma"): 0.1588})
    assert out["genetics"][0] == "red" and out["genetics"][1].endswith("fragile to heterogeneity between its instruments (q 0.16 with random effects)") and out["safety"] == c["safety"]
    assert flag_fragile(c, "TYMP", {("TYMP", "immune_cell"): 0.1}) == c and flag_fragile(c, "OTHER", {("TYMP", "plasma"): 0.1}) == c      # another layer or another gene: untouched
    assert flag_fragile({"genetics": ["grey", "no genetic instrument"]}, "TYMP", {("TYMP", "plasma"): 0.1})["genetics"][1] == "no genetic instrument"
    assert c["genetics"][1].endswith("lowers ccRCC risk")                                                                               # the input is not modified
