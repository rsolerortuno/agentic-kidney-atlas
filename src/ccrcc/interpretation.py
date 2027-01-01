"""Preserve measurements and separate adjusted significance from atlas selection."""
import json
from pathlib import Path
import sqlite3
from .strict_graph import digest

LABELS = {"not_changed_in": "did_not_meet_selection_rule_in",
          "causal_estimate_for": "mr_estimate_under_assumptions_for"}


def describe(record):
    q = record.get("padj")
    if q is None or record.get("log2fc") is None:
        return "missing_estimate_or_adjusted_p"
    if type(q) not in (int, float) or not 0 <= q <= 1:
        raise ValueError("Invalid adjusted p")
    if q >= 0.05:
        return "adjusted_p_at_least_0.05"
    return "adjusted_p_below_0.05"


def annotate(source, output):
    before = digest(source)
    output.touch(exist_ok=False)
    src = sqlite3.connect(source.resolve().as_uri() + "?mode=ro&immutable=1", uri=True)
    db = sqlite3.connect(output)
    counts = {}
    try:
        src.backup(db)
        with db:
            db.execute("CREATE TABLE interpretation(claim_id INTEGER PRIMARY KEY REFERENCES claims(id), "
                       "original_predicate TEXT, assessment TEXT NOT NULL)")
            for old, new in LABELS.items():
                for key, raw in src.execute("SELECT c.id,e.props FROM claims c JOIN evidence e "
                                            "ON e.id=c.evidence_id WHERE predicate=?", (old,)):
                    status = (describe(json.loads(raw)) if old == "not_changed_in"
                              else "instrument_assumptions_required_no_intervention_inference")
                    db.execute("INSERT INTO interpretation VALUES (?,?,?)", (key, old, status))
                    counts[status] = counts.get(status, 0) + 1
                db.execute("UPDATE claims SET predicate=? WHERE predicate=?", (new, old))
            if db.execute("PRAGMA foreign_key_check").fetchone():
                raise ValueError("Broken reference")
            for table in ("nodes", "claims", "evidence"):
                query = f"SELECT count(*) FROM {table}"
                if src.execute(query).fetchone() != db.execute(query).fetchone():
                    raise ValueError(table)
            if db.execute("SELECT count(*) FROM interpretation").fetchone()[0] != sum(counts.values()):
                raise ValueError("Incomplete migration")
    finally:
        src.close()
        db.close()
    if digest(source) != before:
        raise ValueError("Source changed")
    return dict(counts=counts, source=before, output=digest(output))


if __name__ == "__main__":
    import sys
    print(json.dumps(annotate(Path(sys.argv[1]), Path(sys.argv[2])), indent=2))
