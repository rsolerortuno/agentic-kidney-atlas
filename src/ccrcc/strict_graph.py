"""Versioned migration. Never write into the archived SQLite file."""
import hashlib
import json
import math
from pathlib import Path
import sqlite3

# Europe PMC MED firstPublicationDate. Availability and ingestion remain separate.
PUBLICATIONS = {"37523719": "2023-07-31", "41971124": "2026-02-27", "42440812": "2026-07-05"}


def clean(value, path="", missing=None):
    if missing is None:
        missing = {}
    if isinstance(value, dict):
        return {k: clean(v, path + "/" + str(k).replace("~", "~0").replace("/", "~1"), missing)
                for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [clean(v, f"{path}/{i}", missing) for i, v in enumerate(value)]
    if hasattr(value, "item") and getattr(value, "ndim", None) == 0:
        value = value.item()
    if isinstance(value, float) and not math.isfinite(value):
        missing[path] = "non_finite"
        return None
    if type(value).__name__ in ("NAType", "NaTType"):
        missing[path] = "missing"
        return None
    return value


def normalize(props, kind=None):
    reasons = {}
    row = clean(props, missing=reasons)
    if reasons:
        row.setdefault("_missing", {}).update(reasons)
    if kind == "omics_de":
        if __package__ == "ucatlas":
            if row.get("contrast"):
                row.setdefault("method", "paired_t" if row["contrast"].endswith("_paired") else "welch_t")
                row.setdefault("unit", "log2")
        else:
            row.setdefault("contrast", "tumor_vs_normal")
        row["effect_unit"] = "log2 fold change"
        row["adjustment"] = "Benjamini-Hochberg"
        row["adjustment_family"] = "cohort and contrast" if __package__ == "ucatlas" else "layer"
        row["schema_version"] = "de-v2"
    if kind == "literature_review" and str(row.get("pmid")) in PUBLICATIONS:
        row.update(publication_date=PUBLICATIONS[str(row["pmid"])],
                   publication_date_source="Europe PMC MED firstPublicationDate")
    return row


def encode(props, kind=None):
    return json.dumps(normalize(props, kind), default=str, allow_nan=False)


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def migrate(source, target):
    before = digest(source)
    target.parent.mkdir(parents=True, exist_ok=True)
    target.touch(exist_ok=False)
    src = sqlite3.connect(source.resolve().as_uri() + "?mode=ro&immutable=1", uri=True)
    db = sqlite3.connect(target)
    counts = {"source_sha256": before}
    try:
        src.backup(db)
        with db:
            for table in ("nodes", "evidence"):
                repaired = total = 0
                for key, kind, raw in src.execute(f"SELECT id,type,props FROM {table}"):
                    total += 1
                    # SQLite json_valid also detects invalid constants in nested lists.
                    if kind not in ("omics_de", "literature_review") and not any(
                            t in raw for t in ("NaN", "Infinity")):
                        continue
                    props = normalize(json.loads(raw), kind)
                    repaired += int(bool(props.get("_missing")))
                    if kind == "omics_de":
                        fields = ("contrast", "method", "unit", "layer", "gene", "log2fc", "padj")
                        if any(props.get(k) is None for k in fields):
                            raise ValueError(key)
                    db.execute(f"UPDATE {table} SET props=? WHERE id=?",
                               (json.dumps(props, allow_nan=False), key))
                counts[table] = total
                counts[table + "_repaired"] = repaired
                if db.execute(f"SELECT count(*) FROM {table} WHERE NOT json_valid(props)").fetchone()[0]:
                    raise ValueError(table)
            db.execute("""CREATE TABLE context_only AS
                SELECT e.id evidence_id,json_extract(e.props,'$.gene') gene,
                (SELECT min(n.id) FROM nodes n WHERE n.type='Gene' AND n.name=json_extract(e.props,'$.gene')
                 HAVING count(*)=1) gene_id
                FROM evidence e WHERE NOT EXISTS (SELECT 1 FROM claims c WHERE c.evidence_id=e.id)""")
            db.execute("CREATE UNIQUE INDEX context_id ON context_only(evidence_id)")
            db.execute("CREATE INDEX context_gene ON context_only(gene_id)")
            counts["context_only"], counts["unique_gene"] = db.execute(
                "SELECT count(*), count(gene_id) FROM context_only").fetchone()
            counts["dated"] = db.execute("""SELECT count(*) FROM evidence WHERE type='literature_review'
                AND json_extract(props,'$.publication_date') IS NOT NULL""").fetchone()[0]
            counts["de"] = db.execute("SELECT count(*) FROM evidence WHERE type='omics_de'").fetchone()[0]
            if db.execute("PRAGMA integrity_check").fetchone()[0] != "ok" or db.execute(
                    "PRAGMA foreign_key_check").fetchone():
                raise ValueError("Broken database")
    finally:
        src.close()
        db.close()
    if digest(source) != before:
        raise ValueError("Source changed")
    counts["target_sha256"] = digest(target)
    return counts


if __name__ == "__main__":
    import sys
    print(json.dumps(migrate(Path(sys.argv[1]), Path(sys.argv[2])), indent=2))
