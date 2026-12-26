"""Helpers shared by the MCP servers."""
from __future__ import annotations

import functools
import inspect
import math
import os
import threading
from functools import lru_cache

from mcp.server.fastmcp import FastMCP

from ..graph import GraphStore
from ..literature_entities import resolve_gene


@lru_cache(maxsize=1)
def store() -> GraphStore:
    return GraphStore()


def canonical_gene(symbol: str) -> str:
    """Accept approved, previous or dataset-era symbols (e.g. NDUFA4L2 -> COXFA4L2); with a blinding map active, opaque ids decode first."""
    if os.environ.get("ATLAS_BLINDING_MAP"):
        from ..blinding import decode_gene_if_active
        decoded = decode_gene_if_active(symbol)
        if decoded:
            return decoded
    return resolve_gene(symbol) or symbol.strip().upper()


def existing(ev_id: str) -> str | None:
    """Return the evidence id only if it exists in the graph (agents may only cite existing ids)."""
    return ev_id if store().check_evidence_ids([ev_id])["valid"] else None


def clean(obj):
    """Make values JSON-safe (NaN -> None, numpy scalars -> Python)."""
    if isinstance(obj, dict):
        return {k: clean(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [clean(v) for v in obj]
    if hasattr(obj, "item"):
        obj = obj.item()
    if isinstance(obj, float) and math.isnan(obj):
        return None
    return obj


def applied_record(gene: str, ev_type: str, missing: str) -> dict:
    """The evidence record of one gene for a result loaded by kg_applied.py (treatment, subtype, ADC, immune,
    cell replication, confirmatory cohort). The record itself is returned with its evidence_id: cite that id."""
    g = canonical_gene(gene)
    from ..graph import evidence_id
    eid = evidence_id(ev_type, g)
    rec = store().get_evidence([eid])
    if not rec:
        return {"gene": g, "message": missing}
    out = {k: v for k, v in rec[0].items() if k not in ("source", "retrieved", "date", "type")}
    return clean({**out, "evidence_id": eid})


# ---- the audits of the tool replies -------------------------------------------------------------------------------------------------
# Fault injection (src/ccrcc/fault_injection.py, ATLAS_FAULT_SPEC) and epistemic blinding (src/ccrcc/blinding.py, ATLAS_BLINDING_MAP) are
# applied where every reply leaves the server, not inside clean(): a reply built without clean() (a message for a gene that is not measured,
# an error, a ranking read from a file) would otherwise leave a real gene symbol in front of a blinded specialist. Off by default: with neither
# variable set the wrapper returns exactly what the tool returned.
_audit_state = threading.local()


def _audits_on() -> bool:
    return bool(os.environ.get("ATLAS_FAULT_SPEC") or os.environ.get("ATLAS_BLINDING_MAP"))


def apply_audits(reply):
    """Fault injection first, then blinding, on one reply."""
    out = clean(reply)
    if os.environ.get("ATLAS_FAULT_SPEC"):
        from ..fault_injection import inject_fault_if_active
        out = inject_fault_if_active(out)
    if os.environ.get("ATLAS_BLINDING_MAP"):
        from ..blinding import blind_if_active
        out = blind_if_active(out)
    return out


def audited(fn):
    """Wrap one tool so that its reply passes through the audits when they are on. A tool that calls another tool is audited once, at the
    outermost call."""
    if inspect.iscoroutinefunction(fn):
        raise TypeError(f"{fn.__name__}: the audits wrap synchronous tools only")

    @functools.wraps(fn)
    def wrapper(*args, **kwargs):
        if not _audits_on():
            return fn(*args, **kwargs)
        depth = getattr(_audit_state, "depth", 0)
        _audit_state.depth = depth + 1
        try:
            reply = fn(*args, **kwargs)
        finally:
            _audit_state.depth = depth
        return apply_audits(reply) if depth == 0 else reply

    return wrapper


class AuditedServer(FastMCP):
    """A FastMCP server whose every tool is wrapped by `audited`, so that no tool added later can skip the audits."""

    def tool(self, *args, **kwargs):
        register = super().tool(*args, **kwargs)

        def decorator(fn):
            wrapped = audited(fn)
            register(wrapped)
            return wrapped

        return decorator
