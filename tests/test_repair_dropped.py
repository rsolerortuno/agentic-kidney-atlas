"""Block 18 v2, repair of what the checks dropped and flagged (no model call): the plain copy of an annotated number, the hints of the revision file, the steps of the command."""
from pathlib import Path

from ccrcc import semantic
from ccrcc.claim_check import how_to_fix
from ccrcc.paths import ROOT

EV = [{"evidence_id": "EV:treatment_response:7c", "type": "treatment_response", "gene": "INHBA", "source": "ANALYSIS:treatment",
       "arms": {"ustekinumab": {"padj": 1.69e-6}, "placebo (UNIFI)": {"padj": 0.0108}}}]
CLAIMS = [{"evidence_id": "EV:treatment_response:7c", "field": ["arms", "ustekinumab", "padj"], "display": "1.69e-6", "unit": "native"},
          {"evidence_id": "EV:treatment_response:7c", "field": ["arms", "placebo (UNIFI)", "padj"], "display": "0.0108", "unit": "native"}]


def _text(plain: bool) -> str:
    a1, a2 = (semantic.numeric_claim_text(c, EV[0]) for c in CLAIMS)
    return f"INHBA is higher in ustekinumab non-responders (BH padj {'1.69e-6 ' if plain else ''}{a1}) and in UNIFI placebo non-responders (BH padj {'0.0108 ' if plain else ''}{a2})."


def test_the_plain_copy_of_an_annotated_number_is_removed_and_the_annotation_is_still_checked():
    t = _text(plain=True)
    assert semantic.check(t, "INHBA", EV, numeric_claims=CLAIMS)["unmatched_numbers"] == ["1.69e-6", "0.0108"]     # what X6c dropped
    fixed, removed = semantic.strip_adjacent_duplicates(t, "INHBA", EV, CLAIMS)
    assert removed == ["1.69e-6", "0.0108"] and fixed == _text(plain=False)
    r = semantic.check(fixed, "INHBA", EV, numeric_claims=CLAIMS)
    assert r["unmatched_numbers"] == [] and r["numeric_binding_errors"] == []


def test_nothing_else_is_removed():
    t = _text(plain=False)
    assert semantic.strip_adjacent_duplicates(t, "INHBA", EV, CLAIMS) == (t, [])                                      # no plain copy: untouched
    far = t + " The 1.69e-6 is the smaller of the two."
    assert semantic.strip_adjacent_duplicates(far, "INHBA", EV, CLAIMS) == (far, [])                                  # a copy elsewhere in the text is not adjacent: it stays (and still fails)
    assert semantic.check(far, "INHBA", EV, numeric_claims=CLAIMS)["unmatched_numbers"] == ["1.69e-6"]
    assert semantic.strip_adjacent_duplicates(_text(plain=True), "OTHER", EV, CLAIMS)[1] == []                        # an annotation bound to another gene is never trusted
    wrong = [{**CLAIMS[0], "display": "9.99e-6"}]
    assert semantic.strip_adjacent_duplicates("padj 9.99e-6 [x]", "INHBA", EV, wrong)[1] == []                        # an annotation that does not match its record is not built


def test_the_revision_file_tells_the_specialist_what_the_check_saw():
    hints = how_to_fix({"unmatched_numbers": ["0.0108"], "numeric_binding_errors": ["numeric_claims[0]: claim must reference cited evidence for the same gene"],
                        "direction_contradiction": "text says up, the cited literature sentence says down", "not_linked_to_gene": ["EV:a:1"], "uncited_drugs": ["reparixin"]})
    joined = " ".join(hints)
    assert "once, only inside its annotation" in joined and "CXCR1 and CXCR2" in joined and "whose gene is the gene of the finding" in joined
    assert "text says up" in joined and "EV:a:1" in joined and "reparixin" in joined and how_to_fix({}) == []


def test_the_command_has_the_repair_steps_and_the_agents_the_lessons_of_the_dropped_findings():
    cmd = (ROOT / ".claude" / "commands" / "report.md").read_text(encoding="utf-8")
    assert "3c. Repair of the dropped findings" in cmd and "dropped_first_pass.json" in cmd and "Do this loop twice" in cmd and "no background knowledge" in cmd
    assert "duplicates_removed" in cmd
    for a in ("applied-agent", "pathway-agent", "literature-agent"):
        assert "What the checks dropped" in (ROOT / ".claude" / "agents" / f"{a}.md").read_text(encoding="utf-8")
