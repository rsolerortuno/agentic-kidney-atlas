"""The orchestrator's decision: five targets to test first from each list of targets with no therapy in ccRCC (port of the colitis module, 2026-12-26).

The atlas answers "which new targets should be tested first?". Four lists hold targets that no drug treats in ccRCC (lists.py, B14): the
first-in-class shortlist, well known in ccRCC with no drug, repurposing (an inhibitor exists for another disease, never tried in ccRCC) and
genetics first (inherited risk, germline Mendelian randomisation). Each list sorts its genes into groups A, B and C by how stable they are under
six ways of scoring (genetics: by tier). The data side was fixed before any run (evals/history.md, B14 pre-registration): five genes per list by
stability and then points (data/processed/lists_pool.json), shown in the decision tab. The orchestrator chooses five genes from group A of each
list instead and explains each choice with fixed criteria (direction, cell, drug route, safety, first experiment); a reviewer subagent then gives
a cited verdict per candidate (expert_review.py).

The rule, checked by verify.py final when a target carries a `list`:
- exactly PER_LIST genes per list (fewer only when the pool is smaller, or with an explicit abstention), each from the list's pool (group A;
  group B only when group A has fewer than PER_LIST genes, marked);
- no gene twice; each choice cites evidence.
There is no exclusion of genes with a drug: the lists already leave out the genes in a ccRCC trial, and the repurposing list is about drugs.

The pool and a dossier per gene (lights, values, cell, drugs, proposed experiment, evidence ids) are written to RUN/decision_pool.json for the
specialists and the orchestrator:  uv run python -m ccrcc.decision <RUN date>
Nothing here is estimated: every value is read from the tables that lists.py wrote.
"""
from __future__ import annotations

import json
from pathlib import Path

from .graph import evidence_id
from .lists import PER_LIST, SCHEMES, TOP
from .paths import PROCESSED
from .report_lists import TITLES, _genetic, _list_rows

LISTS = [(key, title) for key, title in TITLES.items()]          # first, known, repurposing, genetic
TITLE = dict(LISTS)
CRITERIA = ["direction", "cell", "drug route", "safety", "first experiment"]

ABSTENTION_STATUS = "insufficient_evidence"
MIN_ABSTENTION_REASON_LEN = 10

RULE_TEXT = (f"The orchestrator chooses up to {PER_LIST} genes from group A of each list of targets with no therapy in ccRCC "
             f"(first-in-class, well known with no drug, repurposing, genetics first): group A holds the genes that stay among the "
             f"list's first {TOP} under every way of scoring (genetics: tier A, filled from tier B, one gene per genomic window). "
             f"When evidence is insufficient to fill a slot, the orchestrator may record an explicit '{ABSTENTION_STATUS}' abstention "
             f"with a documented reason. Each choice is explained by its direction, cell, drug route, safety and first experiment, "
             f"and an LLM-assisted reviewer gives a verdict on each, with PubMed citations for every fact it adds.")


LC_KEYS = ("light", "verdict", "papers_about_gene", "functional", "pathogenic", "protective", "by_kind", "key_papers")


def _classified(gene: str) -> dict | None:
    """What the classified literature says about the gene (shortlist_literature, B18 v2 L1), or None when the registry does not hold it."""
    from .shortlist_literature import classified_of
    return classified_of(gene)


def _dossier(key: str, r: dict, from_group_b: bool) -> dict:
    d = {"gene": r["gene"], "list": key, "group": r["group"], "from_group_b": from_group_b, "evidence_ids": list(r["evidence_ids"])}
    d.update({"direction": "inhibit (rises in the tumour)" if r["log2fc"] > 0 else "restore (falls in the tumour)",
              "stability": f"in the top {TOP} in {r['stability']} of {len(SCHEMES)} scorings", "cell_family": r["lineage"], "track": r["track"],
              "rna_log2fc": r["log2fc"], "ccrcc_papers": r["papers"], "points": r["score"],
              "lights": {k: {"light": v[0], "detail": v[1]} for k, v in r["criteria"].items()},
              "proposed_experiment": r["experiment"], "drugs": r["drugs"] or None, "drug_stage": r["stage"]})
    lc = _classified(r["gene"])
    if lc:       # the table of what the papers say, next to the count light of the lists, which it does not replace; its record is citable once load() has put it in the working graph
        d["literature_classified"] = {k: lc[k] for k in LC_KEYS}
        d["evidence_ids"].append(evidence_id(lc["evidence_type"], r["gene"]))
    return d


def _genetic_dossier(r: dict, from_group_b: bool) -> dict:
    return {"gene": r["gene"], "list": "genetic", "group": r["tier"], "from_group_b": from_group_b, "evidence_ids": list(r["evidence_ids"]),
            "direction": r["direction"], "layer": r["layer"], "odds_ratio_per_sd": r["or"], "q": r["q"], "colocalises": r["colocalises"],
            "tumour_replicated_increase": r["replicated"], "genomic_window": r["window"], "fragile_to_heterogeneity_q": r["fragile_q"],
            "note": "germline evidence about the cause of the tumour, not about the target in an established tumour: no experiment is proposed"}


def pool() -> dict[str, list[dict]]:
    """list key -> its pool, in the list's own order, each gene with its dossier. Empty lists when the tables were not built."""
    out: dict[str, list[dict]] = {}
    if not (PROCESSED / "lists_pool.json").exists():
        return {k: [] for k, _ in LISTS}
    chosen = json.loads((PROCESSED / "lists_pool.json").read_text(encoding="utf-8"))
    for key, _title in LISTS:
        if key == "genetic":
            # one gene per genomic window is part of the list's own rule: the pool is the five genes it kept, in its order
            mr = {r["gene"]: r for r in _genetic()["mr"]}
            out[key] = [_genetic_dossier(mr[c["gene"]], False) for c in chosen[key] if c["gene"] in mr]
            continue
        rows = _list_rows(key)
        a = [r for r in rows if r["group"] == "A"]
        take = [(r, False) for r in a] if len(a) >= PER_LIST else [(r, False) for r in a] + [(r, True) for r in rows if r["group"] == "B"][:PER_LIST - len(a)]
        out[key] = [_dossier(key, r, b) for r, b in take]
    return out


def check(findings: dict) -> dict:
    """Check nominations and explicit abstentions against the decision rule."""
    P = pool()
    allowed = {k: {g["gene"] for g in rows} for k, rows in P.items()}
    targets = findings.get("targets", [])
    abstentions = findings.get("abstentions", [])
    problems: list[str] = []
    seen: set[str] = set()
    per = {k: 0 for k in allowed}
    abstained_per = {k: 0 for k in allowed}
    valid_targets = 0
    for t in targets:
        g, k = t.get("gene"), t.get("list")
        if k not in allowed:
            problems.append(f"{g}: list {k!r} is not one of {sorted(allowed)}")
            continue
        per[k] += 1
        item_ok = True
        if g not in allowed[k]:
            problems.append(f"{g}: not in the pool of {k}")
            item_ok = False
        if g in seen:
            problems.append(f"{g}: chosen twice")
            item_ok = False
        seen.add(g)
        if not t.get("evidence_ids"):
            problems.append(f"{g}: cites no evidence")
            item_ok = False
        valid_targets += item_ok

    if not isinstance(abstentions, list):
        problems.append("abstentions must be a list")
        abstentions = []
    for i, ab in enumerate(abstentions):
        if not isinstance(ab, dict):
            problems.append(f"abstentions[{i}]: must be an object")
            continue
        k = ab.get("list")
        if k not in allowed:
            problems.append(f"abstentions[{i}]: list {k!r} is not one of {sorted(allowed)}")
            continue
        if ab.get("status") != ABSTENTION_STATUS:
            problems.append(f"abstentions[{i}] ({k}): status must be {ABSTENTION_STATUS!r}, got {ab.get('status')!r}")
            continue
        reason = ab.get("reason")
        if not isinstance(reason, str) or len(reason.strip()) < MIN_ABSTENTION_REASON_LEN:
            problems.append(f"abstentions[{i}] ({k}): reason is missing or too short (min {MIN_ABSTENTION_REASON_LEN} chars)")
            continue
        slots = ab.get("slots", 1)
        if not isinstance(slots, int) or isinstance(slots, bool) or slots < 1:
            problems.append(f"abstentions[{i}] ({k}): slots must be a positive integer, got {slots!r}")
            continue
        abstained_per[k] += slots

    slots_total = 0
    for k, n in per.items():
        if not allowed[k]:
            continue
        req = min(PER_LIST, len(allowed[k]))
        slots_total += req
        if n > req:
            problems.append(f"{k}: {n} genes chosen, maximum {req} allowed")
        elif n + abstained_per[k] != req:
            problems.append(f"{k}: {n} genes chosen + {abstained_per[k]} abstained = {n + abstained_per[k]}, {req} slots required")

    abstained_slots = sum(abstained_per.values())
    non_abstained = max(slots_total - abstained_slots, 0)
    return {"rule": RULE_TEXT, "chosen": len(targets), "per_list": per, "abstained_slots": abstained_slots, "abstained_per_list": abstained_per,
            "slots_total": slots_total, "abstention_rate": round(abstained_slots / slots_total, 4) if slots_total else 0.0,
            "conditional_coverage": round(valid_targets / non_abstained, 4) if non_abstained > 0 else None, "problems": problems}


def write(run_dir: Path, load_literature: bool = False) -> Path:
    """RUN/decision_pool.json. `load_literature`: first write the registry of the classified literature into the working graph (the launcher restores the graph file after a run),
    so that the evidence ids of the dossiers resolve; the command line does it, a test does not."""
    if load_literature:
        from .shortlist_literature import load
        load()
    P = pool()
    out = Path(run_dir) / "decision_pool.json"
    out.write_text(json.dumps({"rule": RULE_TEXT, "per_list": PER_LIST, "criteria": CRITERIA,
                               "lists": [{"key": k, "title": t, "pool": P.get(k, [])} for k, t in LISTS]}, indent=1, ensure_ascii=False), encoding="utf-8")
    return out


def has_decision(findings: dict) -> bool:
    """Does this run carry an orchestrator's decision? The published run does not: its targets have no list."""
    return any(t.get("list") for t in findings.get("targets", []))


def view(findings: dict, verdicts: dict | None = None) -> dict | None:
    """The decision for the report: per list, the chosen genes with their dossier and the reviewer's verdict, explicit abstentions and the pool
    genes not chosen; None for a run without a decision."""
    if not has_decision(findings):
        return None
    P = pool()
    verdicts = verdicts or {}
    chosen = {t["gene"] for t in findings.get("targets", []) if t.get("list")}
    abstentions = findings.get("abstentions", []) if isinstance(findings.get("abstentions"), list) else []
    blocks, abstained = [], 0
    for k, title in LISTS:
        rows = P.get(k, [])
        dos = {r["gene"]: r for r in rows}
        ab_k = [a for a in abstentions if isinstance(a, dict) and a.get("list") == k]
        abstained += sum(a.get("slots", 1) for a in ab_k if isinstance(a.get("slots", 1), int))
        blocks.append({"key": k, "title": title, "abstentions": ab_k, "not_chosen": [r for r in rows if r["gene"] not in chosen],
                       "cards": [{**t, "dossier": dos.get(t["gene"], {}), "verdict": verdicts.get(t["gene"])}
                                 for t in findings.get("targets", []) if t.get("list") == k]})
    slots_total = sum(min(PER_LIST, len(v)) for v in P.values() if v)
    return {"rule": RULE_TEXT, "blocks": blocks, "n": len(chosen), "abstained": abstained,
            "abstention_rate": round(abstained / slots_total, 4) if slots_total else 0.0, "pool": sum(len(v) for v in P.values())}


if __name__ == "__main__":
    import sys

    from .integrate import current_run, run_dir
    d = run_dir(sys.argv[1]) if len(sys.argv) > 1 else current_run()
    p = write(d, load_literature=True)
    r = json.loads(p.read_text(encoding="utf-8"))
    print(f"{p}: " + ", ".join(f"{L['key']} {len(L['pool'])}" for L in r["lists"]))
