"""B15: the committed report is what the templates and the data produce (a review found it one render behind a document it embeds)."""
import pytest

from ccrcc.integrate import current_run
from ccrcc.paths import PROCESSED, ROOT

pytestmark = pytest.mark.skipif(not (PROCESSED / "lists_pool.json").exists(), reason="needs the processed data of a full local workspace")


def test_the_committed_report_is_a_fresh_render(tmp_path):
    from ccrcc.render import render
    out = render(current_run() / "findings.json", out=tmp_path / "report.html")
    assert out.read_bytes() == (ROOT / "reports" / "ccrcc_report.html").read_bytes(), "re-render the report (scripts/render.py) and commit it"
