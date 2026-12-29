"""Shared guards for read-only MCP tools and signed expression evidence."""
from __future__ import annotations

import functools
import inspect
import json
import math
import os
import re
from datetime import datetime, timezone


def expression(record, *, gene, layer, contrast, provenance):
    """Adapt one canonical legacy DE record, preserving the original field precision."""
    if record.get("type") not in ("omics_de", "expression_meta"):
        raise ValueError("measured expression evidence required")
    for field, expected in (("gene", gene), ("layer", layer), ("contrast", contrast)):
        if not isinstance(expected, str) or not expected.strip() or record.get(field) != expected:
            raise ValueError(f"unresolved or mismatched {field}")
    if not record.get("evidence_id") or not record.get("source"):
        raise ValueError("missing evidence identity")
    if record.get("unit", "log2") not in ("log2", "log2FC"):
        raise ValueError("expected log2 fold change")
    if not all(provenance.get(k) for k in ("commit", "dataset_version", "input_hash", "method")):
        raise ValueError("incomplete provenance")
    value, q = record.get("log2fc"), record.get("padj")
    for x in (value, q):
        if x is not None and (type(x) not in (int, float) or not math.isfinite(x)):
            raise ValueError("non-finite or invalid measurement")
    if q is not None and not 0 <= q <= 1:
        raise ValueError("invalid adjusted probability")
    state = record.get("measurement_status", "measured" if value is not None else "missing")
    if state not in {"measured", "missing", "not_measured", "failed"} or (state == "measured") != (value is not None):
        raise ValueError("inconsistent measurement state")
    sign = "unknown" if value is None else "positive" if value > 0 else "negative" if value < 0 else "zero"
    if record.get("direction", sign) != sign:
        raise ValueError("direction disagrees with effect")
    significant = record.get("significant", q < .05 if q is not None else None)
    if significant is not None and type(significant) is not bool:
        raise ValueError("invalid significance flag")
    return {**record, "direction": sign, "measurement_status": state, "unit": "log2",
            "provenance": dict(provenance), "significance": "unknown" if value is None or significant is None
            else "significant" if significant else "non_significant"}


def render_expression(record, **context):
    row = expression(record, **context)
    label = f"{row['gene']} {row['layer']} ({row['contrast']})"
    if row["direction"] == "unknown":
        return f"{label}: {row['measurement_status']}."
    return f"{label}: {row['direction']} log2FC={row['log2fc']} ({row['significance']})."


def _ids(obj):
    if isinstance(obj, dict):
        for k, v in obj.items():
            if k.startswith("evidence_id") and isinstance(v, str) and re.fullmatch(r"EV:[\w:-]+", v):
                yield v
            else:
                yield from _ids(v)
    elif isinstance(obj, list):
        for v in obj:
            yield from _ids(v)


def guard(fn, resolve=None):
    signature = inspect.signature(fn)

    @functools.wraps(fn)
    def checked(*args, **kwargs):
        trace = os.getenv("ATLAS_INTEGRITY_LOG")
        bound = signature.bind(*args, **kwargs)
        bound.apply_defaults()
        params = bound.arguments
        event = {"time": datetime.now(timezone.utc).isoformat(), "tool": fn.__name__,
                 "data_version": os.getenv("ATLAS_DATA_VERSION"), "status": "error"}
        try:
            for field in ("limit", "n", "min_cohorts"):
                if field in params and (type(params[field]) is not int or params[field] < 1):
                    raise ValueError(f"{field} must be a positive integer")
            for key in ("gene", "entity"):
                if key in params and params[key] is not None and not params[key].strip():
                    raise ValueError(f"empty {key}")
            if "direction" in params:
                raw = params["direction"]
                d = raw.strip().lower()
                allowed = {"up", "down"}
                if fn.__name__ == "top_genes" and "layer" in params:
                    allowed.add("both")
                if d not in allowed:
                    raise ValueError("invalid direction")
                event["requested_direction"] = raw
                params["direction"] = d
            if "tissue" in params and params["tissue"] not in ("tumor", "normal", "interface"):
                raise ValueError("invalid tissue")
            if fn.__name__ == "mr_gut_hits" and params["layer"] not in ("colon_tissue", "gut_cell"):
                raise ValueError("invalid gut layer")
            if fn.__name__ in ("get_de_results", "top_genes") and params.get("layer") is not None:
                if params["layer"] not in ("protein", "rna", "phospho"):
                    raise ValueError("invalid layer")
                event["layer"] = params["layer"]
            event["parameters"] = {k: v for k, v in params.items() if k in
                                   ("n", "limit", "direction", "min_cohorts", "tissue")}
            result = fn(*bound.args, **bound.kwargs)
            if resolve and not os.getenv("ATLAS_BLINDING_MAP") and fn.__name__ in {"get_de_results", "meta_analysis", "celltype_expression"}:
                g = resolve(params["gene"])
                rows = result if isinstance(result, list) else [result]
                for row in rows:
                    if row.get("gene") != g:
                        raise ValueError("response entity mismatch")
                    for key in ("layer", "tissue"):
                        if params.get(key) and key in row and params[key] != row[key]:
                            raise ValueError("response context mismatch")
                if not os.getenv("ATLAS_BLINDING_MAP") and trace:
                    for k, symbol in (("requested_gene", params["gene"]), ("resolved_gene", g)):
                        if isinstance(symbol, str) and re.fullmatch(r"[a-zA-Z0-9.-]{1,24}", symbol):
                            event[k] = symbol
            event["status"] = "success"
            return result
        finally:
            if trace:
                if event["status"] == "success" and not os.getenv("ATLAS_BLINDING_MAP"):
                    event["evidence_ids"] = sorted(set(_ids(result)))
                with open(trace, "a", encoding="utf8") as stream:
                    stream.write(json.dumps(event) + "\n")

    return checked


def adapt_legacy(record, *, gene, layer, contrast, provenance):
    """Require caller-supplied source metadata for legacy rows missing contrast."""
    copy = dict(record)
    unit = copy.get("unit")
    native = {"rna": "log2 FPKM", "protein": "TMT log2 ratio",
              "phospho": "TMT log2 ratio (gene-level)"}
    if unit and unit == native.get(layer):
        copy["native_unit"] = unit
        copy["unit"] = "log2"
    if "contrast" not in copy:
        if provenance.get("source_contrast") != contrast or provenance.get("source") != copy.get("source"):
            raise ValueError("unverified legacy contrast")
        copy["contrast"] = contrast
    return expression(copy, gene=gene, layer=layer, contrast=contrast, provenance=provenance)



def expression_origin(path):
    """Identify the exact processed input once per build. Commit is the graph builder revision."""
    import hashlib
    import subprocess
    from pathlib import Path

    revision = os.getenv("ATLAS_BUILD_COMMIT") or subprocess.check_output(
        ["git", "rev-parse", "HEAD"], cwd=Path(__file__).parent, text=True
    ).strip()
    with path.open("rb") as stream:
        digest = "sha256:" + hashlib.file_digest(stream, "sha256").hexdigest()
    return dict(commit=revision, dataset_version=digest, input_hash=digest, input_file=path.name)


def add_expression(store, ev_id, kind, source, date, *, origin, contrast, method, **props):
    """Validate before insertion, keeping identity in the graph's dedicated columns."""
    record = dict(props, evidence_id=ev_id, type=kind, source=source, contrast=contrast, method=method)
    row = adapt_legacy(record, gene=props["gene"], layer=props["layer"], contrast=contrast,
                       provenance=dict(origin, method=method))
    for key in ("evidence_id", "type", "source"):
        del row[key]
    return store.add_evidence(ev_id, kind, source, date, **row)
