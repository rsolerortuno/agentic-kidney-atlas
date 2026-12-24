"""B14: record the corrected control 2 of the normal-tissue proteome layer (rule pre-registered in evals/history.md before it was computed)."""
import json
from datetime import date

from ccrcc.report_lists import corrected_control2
from ccrcc.paths import ROOT

r = corrected_control2()
out = {"milestone": "B14", "atlas": "ccrcc", "date": "2026-12-24", "preregistered_in": "evals/history.md, 'B14 pre-registration: a corrected control 2 for the normal-tissue proteome layer'",
       "note": "designed after the original control 2 failed (2 of 4); the original verdict stays 'not met' and this result is not independent confirmation", **r}
(ROOT / "evals" / "block13" / "b14_surface_control2_v2_ccrcc.json").write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8", newline="\n")
print(json.dumps(out))
