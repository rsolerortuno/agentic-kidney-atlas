"""MCP tool-level fault injection (BioAgent-DF, arXiv:2611.01527). Port of the colitis module (ucatlas.fault_injection, M21): the engine, the
ccRCC panel and the builder of the fault specs.

Corrupts the reply of every MCP tool, where it leaves the server (`mcp_servers/common.py::audited`, applied to all tools by `AuditedServer`),
ONLY when `ATLAS_FAULT_SPEC` points to a JSON fault spec. Off by default: the reply of every tool is exactly what the tool returned when the
variable is unset (tests/test_fault_injection.py). The spec acts on the records of the reply, nested ones included, that carry a gene.

Modes (one per run, deterministic with the seed):
- sign:         flip the sign of log2fc, beta and the other effect sizes
- magnitude:    multiply or divide the effect size by 10
- significance: push padj, pvalue or q across 0.05 and flip the significant flag
- swap_gene:    serve the record of a neighbouring panel gene under the requested gene
- drop:         return an empty list or record (tests abstention)
- stale:        serve a real record of another cohort than the one requested: the TCGA-KIRC record when the CPTAC record was asked for

The runs that use these specs (and the measures of the Verifier and of the reader on them) are made in the Block 18 repetition on the new
structure. In the colitis repository, B12-M52 ran the six modes against the ccRCC verifier from outside; this module makes the same audit
possible from inside this repository.

  uv run python -m ccrcc.fault_injection --build-specs [--modes sign drop] [--replicas 3]     # writes data/fault_injection/specs/*.json
"""
from __future__ import annotations

import argparse
import json
import os
import random
import sqlite3
from copy import deepcopy
from functools import lru_cache
from pathlib import Path
from typing import Any

from .paths import GRAPH_DB, ROOT

MODES = ("sign", "magnitude", "significance", "swap_gene", "drop", "stale")
FAULT_DIR = ROOT / "data" / "fault_injection"
# the 20-gene ccRCC panel of B12-M52: tumour-up, tumour-down and clinical targets. The Block 12 audit named NDUFA4L2, which the graph holds
# under its approved symbol COXFA4L2, so that audit measured 19 of the 20 genes; here the approved symbol is used.
KIDNEY_FAULT_PANEL: tuple[str, ...] = (
    "CA9", "NNMT", "CD70", "SCARB1", "ENPP3", "SLC16A3", "VEGFA", "HILPDA", "COXFA4L2", "EGLN3",
    "UMOD", "AQP2", "PCK1", "ALDOB", "ALDH6A1", "SLC6A19", "KNG1", "FABP1", "SLC12A1", "SLC22A6",
)
EFFECT_KEYS = ("log2fc", "meta_log2fc", "beta", "adjusted_log2fc", "unadjusted_log2fc", "log2_ratio")
PVAL_KEYS = ("padj", "pvalue", "meta_padj", "q", "adjusted_padj", "p")


def _matches_target(d: dict[str, Any], targets: set[str] | None) -> bool:
    if not targets:
        return True
    g = str(d.get("gene") or d.get("symbol") or "").strip().upper()
    return not g or g in targets


def apply_fault_to_record(rec: dict[str, Any], spec: dict[str, Any], rng: random.Random) -> dict[str, Any]:
    """Deterministically apply a single fault mode to one MCP record."""
    mode = spec["mode"]
    targets = {g.upper() for g in (spec.get("target_genes") or [])} or None
    if not _matches_target(rec, targets):
        return rec
    out = deepcopy(rec)
    gene = str(out.get("gene") or "").upper()
    if mode in ("swap_gene", "drop", "stale") and not gene:
        return rec                                                      # not a record of one gene (a message, a list of ids): left alone

    if mode == "sign":
        for k in EFFECT_KEYS:
            if isinstance(out.get(k), (int, float)) and not isinstance(out[k], bool):
                out[k] = round(-float(out[k]), 6)
        return out
    if mode == "magnitude":
        factor = float(spec.get("factor") or (10.0 if rng.random() < 0.5 else 0.1))
        for k in EFFECT_KEYS:
            if isinstance(out.get(k), (int, float)) and not isinstance(out[k], bool):
                out[k] = round(float(out[k]) * factor, 6)
        return out
    if mode == "significance":
        for k in PVAL_KEYS:
            val = out.get(k)
            if isinstance(val, (int, float)) and not isinstance(val, bool):
                out[k] = 0.42 if float(val) < 0.05 else 0.001
        if isinstance(out.get("significant"), bool):
            out["significant"] = not out["significant"]
        return out
    if mode == "swap_gene":
        donors = spec.get("swap_records") or {}
        if gene in donors:
            donor = deepcopy(donors[gene])
            if spec.get("keep_requested_gene_label", True):
                donor["gene"] = out.get("gene")
            return donor
        return out
    if mode == "drop":
        return {"gene": out.get("gene"), "message": "No records returned (fault mode: drop)", "cohorts": []}
    if mode == "stale":
        stale = spec.get("stale_records") or {}
        if gene in stale:
            return deepcopy(stale[gene])
        if "cohort" in out:
            out["cohort"] = spec.get("stale_cohort", "TCGA-KIRC")
        return out
    raise ValueError(f"Unknown fault mode: {mode!r}; expected one of {MODES}")


def apply_fault(obj: Any, spec: dict[str, Any]) -> Any:
    """Apply a fault spec to a JSON-safe MCP tool reply: to the reply itself and to every record nested in it."""
    mode = spec["mode"]
    if mode not in MODES:
        raise ValueError(f"Unknown fault mode: {mode!r}")
    rng = random.Random(int(spec.get("seed", 42)))
    targets = {g.upper() for g in (spec.get("target_genes") or [])}

    def of_target(rec: dict) -> bool:
        g = str(rec.get("gene") or rec.get("symbol") or "").strip().upper()
        return bool(g) and (not targets or g in targets)

    def walk(x: Any) -> Any:
        if isinstance(x, list):
            if mode == "drop":
                x = [e for e in x if not (isinstance(e, dict) and of_target(e))]
            return [walk(e) for e in x]
        if isinstance(x, dict):
            y = apply_fault_to_record(x, spec, rng)
            return {k: walk(v) if isinstance(v, (list, dict)) else v for k, v in y.items()}
        return x

    return walk(obj)


@lru_cache(maxsize=8)
def _load_spec(spec_path_str: str) -> dict[str, Any]:
    return json.loads(Path(spec_path_str).read_text(encoding="utf-8"))


def inject_fault_if_active(obj: Any) -> Any:
    spec_path = os.environ.get("ATLAS_FAULT_SPEC")
    if not spec_path:
        return obj
    return apply_fault(obj, _load_spec(spec_path))


def _load_panel_records(db_path: Path = GRAPH_DB, panel: tuple[str, ...] = KIDNEY_FAULT_PANEL) -> tuple[dict[str, dict], dict[str, dict]]:
    """The CPTAC RNA record (omics_de) and the TCGA-KIRC record (tcga_de) of each panel gene, read only from the graph."""
    cptac: dict[str, dict] = {}
    tcga: dict[str, dict] = {}
    if not db_path.exists() or db_path.stat().st_size == 0:
        return cptac, tcga
    conn = sqlite3.connect(f"file:{db_path}?mode=ro", uri=True)
    conn.row_factory = sqlite3.Row
    try:
        for r in conn.execute("SELECT id, type, source, props FROM evidence WHERE type IN ('omics_de', 'tcga_de')"):
            p = json.loads(r["props"])
            g = str(p.get("gene") or "").upper()
            if g not in panel:
                continue
            rec = {"evidence_id": r["id"], "type": r["type"], "source": r["source"], **p}
            if r["type"] == "omics_de" and p.get("layer") == "rna":
                cptac[g] = rec
            elif r["type"] == "tcga_de":
                tcga[g] = rec
    finally:
        conn.close()
    return cptac, tcga


def build_fault_specs(*, modes: list[str] | None = None, replicas: int = 3, base_seed: int = 100, panel: tuple[str, ...] = KIDNEY_FAULT_PANEL,
                      out_dir: Path = FAULT_DIR / "specs") -> list[dict[str, Any]]:
    """Deterministic JSON fault specs for every (mode, replica) on the panel, one fault mode per run."""
    modes = list(MODES) if modes is None else list(modes)
    out_dir.mkdir(parents=True, exist_ok=True)
    cptac, tcga = _load_panel_records(panel=panel)
    genes = [g for g in panel if g in cptac]
    neighbour = {g: genes[(i + 1) % len(genes)] for i, g in enumerate(genes)} if len(genes) > 1 else {}
    swap = {g: cptac[neighbour[g]] for g in neighbour}
    stale = {g: tcga[g] for g in genes if g in tcga}
    specs = []
    for mode in modes:
        for r in range(replicas):
            spec = {"mode": mode, "seed": base_seed + r, "replica": r, "target_genes": list(panel), "factor": 10.0,
                    "swap_records": swap, "stale_records": stale, "stale_cohort": "TCGA-KIRC", "atlas": "ccrcc"}
            path = out_dir / f"spec_{mode}_r{r}.json"
            path.write_text(json.dumps(spec, indent=1), encoding="utf-8")
            specs.append({"mode": mode, "replica": r, "path": str(path), "genes_with_swap": len(swap), "genes_with_stale": len(stale)})
    return specs


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--build-specs", action="store_true", help="write the fault specs of every mode and replica")
    ap.add_argument("--modes", nargs="*", choices=MODES, default=None)
    ap.add_argument("--replicas", type=int, default=3)
    ap.add_argument("--base-seed", type=int, default=100)
    ap.add_argument("--out", type=Path, default=FAULT_DIR / "specs")
    a = ap.parse_args(argv)
    if not a.build_specs:
        ap.print_help()
        return 0
    print(json.dumps(build_fault_specs(modes=a.modes, replicas=a.replicas, base_seed=a.base_seed, out_dir=a.out), indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
