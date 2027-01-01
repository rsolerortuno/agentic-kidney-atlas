"""Read-only, value-level audit of rebuilt tables. Never export row data."""
import csv
import hashlib
from pathlib import Path
import pyarrow.parquet as pq
import numpy as np


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def compare(left, right):
    if not left.exists():
        return "added", ""
    if not right.exists():
        return "absent", ""
    if sha(left) == sha(right):
        return "identical_bytes", ""
    a, b = pq.ParquetFile(left), pq.ParquetFile(right)
    if a.metadata.num_rows != b.metadata.num_rows:
        return "row_count_changed", f"{a.metadata.num_rows} -> {b.metadata.num_rows}"
    fields = set(a.schema_arrow.names) | set(b.schema_arrow.names)
    changed = []
    approximate = False
    for name in sorted(fields):
        if name not in a.schema_arrow.names or name not in b.schema_arrow.names:
            changed.append(name)
            continue
        x, y = [file.read(columns=[name]).column(0) for file in (a, b)]
        if x.equals(y):
            continue
        if x.type == y.type and str(x.type) in ("double", "float") and x.is_null().equals(y.is_null()):
            if np.allclose(x.to_numpy(), y.to_numpy(), atol=1e-10, rtol=1e-8, equal_nan=True):
                approximate = True
                continue
        changed.append(name)
    if changed:
        return "review_values_or_order", ", ".join(changed)
    return ("within_tolerance" if approximate else "same_columns_and_values"), ""


def report(reference, rebuild, output):
    if reference.resolve() == rebuild.resolve() or not all(p.is_dir() for p in (reference, rebuild)):
        raise ValueError("two distinct input directories required")
    names = {p.relative_to(d) for d in (reference, rebuild) for p in d.rglob("*.parquet")}
    if not names:
        raise ValueError("empty inventory")
    with output.open("x", encoding="utf-8-sig", newline="") as f:
        w = csv.writer(f)
        w.writerow(["table", "comparison", "detail"])
        for name in sorted(names):
            w.writerow([name.as_posix(), *compare(reference/name, rebuild/name)])


if __name__ == "__main__":
    import sys
    report(*map(Path, sys.argv[1:]))
