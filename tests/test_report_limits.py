"""B15: limits a reviewer would ask for are in the published report: what colocalising means, and the overlap between the plasma exposure and the outcome."""
from pathlib import Path

REPORT = Path(__file__).resolve().parents[1] / "reports" / "ccrcc_report.html"


def test_the_report_defines_colocalising_and_discloses_the_sample_overlap():
    t = REPORT.read_text(encoding="utf-8")
    assert "coloc H4) of at least 0.8 or a colocalisation CLPP of at least 0.01" in t
    assert "<strong>Sample overlap.</strong>" in t and "both contain UK Biobank participants" in t
    assert "neither measured nor corrected" in t


def test_the_report_shows_the_sensitivity_of_the_layers_to_heterogeneity():
    t = REPORT.read_text(encoding="utf-8")
    assert "Sensitivity to heterogeneity and pleiotropy (added after a review)" in t
    assert "stay at q &lt; 0.05 (APOBR, LRP11)" in t and "its q becomes 0.16" in t
