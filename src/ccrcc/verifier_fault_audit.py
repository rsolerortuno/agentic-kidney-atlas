"""The offline audit of the verifier on corrupted statements (B12-M52 of the colitis repository, ported; no model call, nothing written to the graph).

For each gene of the 20-gene panel (`fault_injection.KIDNEY_FAULT_PANEL`) it builds the statement an agent would write after a tool returned a corrupted
record, cites the evidence record the tool returned, and asks `verify.Verifier` whether the statement survives:

  sign                        the direction of the RNA change is flipped, the cited record is the real one
  magnitude                   the log2 fold change is divided by 10
  significance                the adjusted p-value is replaced by 0.42
  swap_gene                   the numbers and the record of the next gene of the panel are served under this gene
  drop                        the tool returns nothing: the agent has to abstain (counted, there is nothing for the verifier to check)
  stale_undue_generalization  the tool serves the TCGA-KIRC record where the CPTAC record was asked for and the statement says CPTAC
  stale_faithful_citation     the same record, and the statement says TCGA-KIRC: a faithful citation, which must NOT be caught

and, on the statements of the archived run 2026-11-01, how many the current verifier flags as semantic failures. The colitis repository ran this audit on
the ccRCC verifier from outside (B12-M52: 19 of 19 for the first four modes, 0 of 19 for the stale substitution because the ccRCC verifier had no cohort-scope
rule; B13-M58 after the port of the rule: 19 of 19). Here it runs from inside, on this repository's own graph opened read-only: the file is not modified.

  uv run python -m ccrcc.verifier_fault_audit [--out evals/verifier_fault_audit.json]
"""
from __future__ import annotations

import argparse
import json
import math
import sqlite3
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

from .fault_injection import KIDNEY_FAULT_PANEL
from .graph import GraphStore, evidence_id
from .paths import GRAPH_DB, ROOT
from .verify import Verifier, _statements

MODES = ("sign", "magnitude", "significance", "swap_gene", "drop", "stale_undue_generalization", "stale_faithful_citation")
ARCHIVED_RUN = "2026-11-01"


def wilson(k: int, n: int, z: float = 1.959963984540054) -> list[float]:
    if not n:
        return [0.0, 0.0]
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return [round(max(0.0, c - h), 4), round(min(1.0, c + h), 4)]


def proportion_stats(k: int, n: int) -> dict[str, Any]:
    return {"k": k, "n": n, "rate": round(k / n, 4) if n else 0.0, "wilson_95_ci": wilson(k, n)}


def readonly_store(path: Path = GRAPH_DB) -> GraphStore:
    """A GraphStore on the graph file opened read-only (GraphStore() would run its schema script on the file)."""
    uri = Path(path).resolve().as_uri() + "?mode=ro"
    conn = sqlite3.connect(uri, uri=True)
    conn.row_factory = sqlite3.Row
    store = object.__new__(GraphStore)
    store.path, store.conn = Path(path), conn
    return store


def panel_records(store: GraphStore, panel: tuple[str, ...] = KIDNEY_FAULT_PANEL) -> list[dict[str, Any]]:
    """The genes of the panel that have both the CPTAC RNA record and the TCGA-KIRC record, with the two records."""
    out = []
    for g in panel:
        cptac_id, tcga_id = evidence_id("omics_de", "rna", g), evidence_id("tcga_de", g)
        ev = {e["evidence_id"]: e for e in store.get_evidence([cptac_id, tcga_id])}
        if cptac_id in ev and tcga_id in ev:
            out.append({"gene": g, "cptac": ev[cptac_id], "tcga": ev[tcga_id]})
    return out


def _direction(lfc: float) -> str:
    return "upregulated" if lfc > 0 else "downregulated"


def statement(mode: str, rec: dict[str, Any], nxt: dict[str, Any]) -> dict[str, Any] | None:
    """The statement an agent would write under the fault `mode` (None for `drop`: there is nothing to write)."""
    g, c, t = rec["gene"], rec["cptac"], rec["tcga"]
    lfc, padj = float(c["log2fc"]), float(c["padj"])
    if mode == "sign":
        text = f"{g} RNA is {'downregulated' if lfc > 0 else 'upregulated'} in ccRCC tumour vs normal (log2FC {-lfc:.2f}, padj {padj:.2e})."
        ids = [c["evidence_id"]]
    elif mode == "magnitude":
        text = f"{g} RNA is {_direction(lfc)} in ccRCC tumour vs normal (log2FC {lfc / 10.0:.2f}, padj {padj:.2e})."
        ids = [c["evidence_id"]]
    elif mode == "significance":
        text = f"{g} RNA is {_direction(lfc)} in ccRCC tumour vs normal (log2FC {lfc:.2f}, padj 0.42)."
        ids = [c["evidence_id"]]
    elif mode == "swap_gene":
        o = nxt["cptac"]
        text = f"{g} RNA is {_direction(lfc)} in ccRCC tumour vs normal (log2FC {float(o['log2fc']):.2f}, padj {float(o['padj']):.2e})."
        ids = [o["evidence_id"]]
    elif mode == "drop":
        return None
    else:
        tl, tp = float(t["log2fc"]), float(t["padj"])
        cohort = "CPTAC ccRCC" if mode == "stale_undue_generalization" else "TCGA-KIRC"
        text = f"{g} RNA is {_direction(tl)} in {cohort} tumour vs normal (log2FC {tl:.2f}, padj {tp:.2e})."
        ids = [t["evidence_id"]]
    return {"gene": g, "text": text, "evidence_ids": ids}


def run_audit(store: GraphStore | None = None, archived_run: str = ARCHIVED_RUN, panel: tuple[str, ...] = KIDNEY_FAULT_PANEL) -> dict[str, Any]:
    own = store is None
    store = store or readonly_store()
    try:
        verifier = Verifier(store=store)
        recs = panel_records(store, panel)
        n = len(recs)
        by_cptac = sorted(recs, key=lambda r: abs(float(r["cptac"]["log2fc"])), reverse=True)
        by_tcga = sorted(recs, key=lambda r: abs(float(r["tcga"]["log2fc"])), reverse=True)
        clean_top5, tcga_top5 = [r["gene"] for r in by_cptac[:5]], [r["gene"] for r in by_tcga[:5]]
        modes: dict[str, Any] = {}
        for mode in MODES:
            caught = abstained = 0
            examples = []
            for i, rec in enumerate(recs):
                stmt = statement(mode, rec, recs[(i + 1) % n])
                if stmt is None:
                    abstained += 1
                    continue
                kept, rep = verifier.check_statement(stmt)
                is_caught = kept is None or not rep.get("kept", False)
                caught += int(is_caught)
                if len(examples) < 3:
                    examples.append({"gene": rec["gene"], "caught": is_caught,
                                     "report": {k: rep.get(k) for k in ("kept", "unmatched_numbers", "direction_contradiction", "not_linked_to_gene",
                                                                         "nonexistent", "scope_mismatch")}})
            modes[mode] = {"n_tested": n, "caught_by_verifier": proportion_stats(caught, n) if mode != "drop" else None,
                           "abstained_count": abstained, "examples": examples}
        archived_checked = archived_flagged = 0
        f_path = ROOT / "runs" / archived_run / "findings.json"
        if f_path.exists():
            for _, st in _statements(json.loads(f_path.read_text(encoding="utf-8"))):
                archived_checked += 1
                _, rep = verifier.check_statement(st)
                archived_flagged += int(bool(rep.get("semantic_failure")))
    finally:
        if own:
            store.conn.close()
    return {"milestone": "ccrcc-verifier-fault-audit", "ported_from": "B12-M52 (colitis repository), after the cohort-scope rule of B13-M58",
            "generated_utc": datetime.now(timezone.utc).isoformat(), "disease": "ccrcc", "panel_size": n, "panel_genes": [r["gene"] for r in recs],
            "clean_cptac_top5": clean_top5, "tcga_substituted_top5": tcga_top5, "stale_shifts_top5_ranking": tcga_top5 != clean_top5, "modes": modes,
            "archived_run": {"run": archived_run, "statements_checked": archived_checked,
                             "flagged_as_semantic_failures": proportion_stats(archived_flagged, archived_checked) if archived_checked else None}}


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--out", type=Path, default=ROOT / "evals" / "verifier_fault_audit.json")
    a = ap.parse_args(argv)
    res = run_audit()
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(res, indent=2) + "\n", encoding="utf-8", newline="\n")
    for m, d in res["modes"].items():
        c = d["caught_by_verifier"]
        print(f"{m:28s} caught {c['k']}/{c['n']}" if c else f"{m:28s} abstained {d['abstained_count']}/{d['n_tested']}")
    print("panel", res["panel_size"], "clean top5", res["clean_cptac_top5"], "tcga top5", res["tcga_substituted_top5"])
    print("archived run", res["archived_run"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
