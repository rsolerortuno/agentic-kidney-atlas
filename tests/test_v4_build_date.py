"""B14: the v4 graph loaders write a fixed build date, so a rebuild on another day gives the same file (checked once by rebuilding and comparing the sha256: evals/block13/m70_kg_hashes_ccrcc.json)."""
import inspect

from ccrcc import geo_cohorts, germline, graph, mouse_phenotype, pathways


def test_no_loader_writes_todays_date():
    for fn in (pathways.load, pathways._load_communication, germline.load, geo_cohorts.load, mouse_phenotype.load):
        src = inspect.getsource(fn)
        assert "today()" not in src, fn.__qualname__
    assert graph.V4_BUILD_DATE == "2026-12-24"
