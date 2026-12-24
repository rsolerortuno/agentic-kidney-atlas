"""B14: the data behind the ccRCC list tabs (first-in-class, known, repurposing, genetics first, in clinical validation), the decision pool and the surface and safety tab.

Everything is read from the tables that `ccrcc.lists` wrote and from the tracked summary; nothing is estimated here. A row cites an evidence record only if the caller finds it in the graph.
"""
from __future__ import annotations

import json
import re

import numpy as np
import pandas as pd

from .graph import evidence_id
from .lists import LABELS, SUMMARY
from .paths import PROCESSED

TITLES = {"first": "First-in-class shortlist", "known": "Well known in ccRCC, no drug yet", "repurposing": "Repurposing", "genetic": "Genetics first"}


def flag_fragile(criteria: dict, gene: str, fragile: dict) -> dict:
    """B15: the text of a genetics light that rests on an estimate that the sensitivity analysis flagged as fragile to heterogeneity says so (the colour and the points do not change)."""
    g = criteria.get("genetics")
    m = re.search(r"germline MR \(([a-z_]+)\)", g[1]) if g else None
    if m and fragile.get((gene, m.group(1))) is not None:
        criteria = {**criteria, "genetics": [g[0], f"{g[1]}; fragile to heterogeneity between its instruments (q {fragile[(gene, m.group(1))]:.2f} with random effects)"]}
    return criteria


def _list_rows(key: str) -> list[dict]:
    t = pd.read_parquet(PROCESSED / f"lists_{key}.parquet")
    frag = _fragile()
    return [{"rank": int(r.rank), "group": r.group, "stability": int(r.stability), "best_rank": int(r.best_rank), "worst_rank": int(r.worst_rank), "gene": r.gene, "lineage": r.cell_family,
             "track": r.track, "log2fc": round(float(r.rna_log2fc), 2), "papers": int(r.ccrcc_papers), "criteria": flag_fragile(json.loads(r.criteria), r.gene, frag), "experiment": r.experiment,
             "drugs": r.drugs, "stage": r.drug_stage if isinstance(r.drug_stage, str) else None, "score": int(r.score),
             "evidence_ids": [evidence_id("discovery", r.gene)]} for r in t.itertuples()]


def _clinical() -> dict:
    t = pd.read_parquet(PROCESSED / "lists_clinical.parquet")
    rows = [{"gene": r.gene, "trials": int(r.trials), "drugs": int(r.drugs), "approved": bool(r.approved), "first_trial": (r.first_trial or "")[:4], "date_incomplete": bool(r.date_incomplete),
             "rna_log2fc": round(float(r.rna_log2fc), 2), "protein_log2fc": None if pd.isna(r.protein_log2fc) else round(float(r.protein_log2fc), 2),
             "rank_convergence": int(r.rank_convergence) if pd.notna(r.rank_convergence) else None,
             "rank_data_only": int(r.rank_data_only) if pd.notna(r.rank_data_only) else None, "omics_up": bool(r.omics_up),
             "evidence_ids": [evidence_id("tcga_de", r.gene), evidence_id("omics_de", "rna", r.gene)]} for r in t.itertuples()]
    ap = t[t.approved]
    return {"rows": rows, "n": len(rows), "approved": int(len(ap)), "with_omics_increase": int(t.omics_up.sum()),
            "approved_median_rank": float(ap.rank_convergence.median()) if len(ap) else None, "approved_median_rank_data_only": float(ap.rank_data_only.median()) if len(ap) else None,
            "all_median_rank": float(t.rank_convergence.median()), "all_median_rank_data_only": float(t.rank_data_only.median())}


def _fragile() -> dict[tuple[str, str], float | None]:
    """(gene, layer) -> the q of the estimate with a random-effects standard error, for the estimates that are fragile to heterogeneity (B15, qtl_sensitivity.py); empty when it was not run."""
    out: dict = {}
    for f in sorted(PROCESSED.glob("mr_sensitivity_b15_*.parquet")):
        s = pd.read_parquet(f)
        for x in s[s["fragile_to_heterogeneity"].fillna(False).astype(bool)].itertuples():
            out[(x.gene, x.layer)] = float(x.q_random)
    return out


def _genetic() -> dict:
    t = pd.read_parquet(PROCESSED / "lists_genetic.parquet")
    frag = _fragile()
    rows = []
    for r in t.itertuples():
        ids = [evidence_id("germline_etiology_mr", r.gene, r.layer)] if r.kind == "germline MR" else [evidence_id("somatic_recurrence", r.gene)]
        rows.append({"gene": r.gene, "kind": r.kind, "tier": r.tier, "layer": r.layer.replace("_", " "), "or": None if pd.isna(r.or_per_sd) else round(float(r.or_per_sd), 3), "q": float(r.q),
                     "colocalises": None if r.colocalises is None or pd.isna(r.colocalises) else bool(r.colocalises), "direction": r.direction,
                     "replicated": None if r.tumour_replicated_increase is None or pd.isna(r.tumour_replicated_increase) else bool(r.tumour_replicated_increase),
                     "window": r.window if isinstance(r.window, str) else None, "evidence_ids": ids,
                     "fragile_q": frag.get((r.gene, r.layer))})
    return {"rows": rows, "mr": [r for r in rows if r["kind"] == "germline MR"], "somatic": [r for r in rows if r["kind"] == "somatic driver"],
            "tiers": {g: sum(r["tier"] == g and r["kind"] == "germline MR" for r in rows) for g in "ABC"}}


def lists_view() -> dict:
    summary = json.loads(SUMMARY.read_text(encoding="utf-8"))
    out = {"summary": summary, "criteria": LABELS, "first": _list_rows("first"), "known": _list_rows("known"), "repurposing": _list_rows("repurposing"), "clinical": _clinical(), "genetic": _genetic(),
           "cal": summary["calibration"]}
    by = {k: {r["gene"]: r for r in out[k]} for k in ("first", "known", "repurposing")}
    pool = json.loads((PROCESSED / "lists_pool.json").read_text(encoding="utf-8"))
    blocks, n = [], 0
    for key, title in TITLES.items():
        chosen = pool[key]
        cards = []
        for c in chosen:
            if key == "genetic":
                g = next(r for r in out["genetic"]["mr"] if r["gene"] == c["gene"])
                cards.append({"gene": g["gene"], "group": g["tier"], "from_group_b": False, "genetic": g, "evidence_ids": g["evidence_ids"]})
            else:
                r = by[key][c["gene"]]
                cards.append({"gene": r["gene"], "group": r["group"], "from_group_b": c["from_group_b"], "row": r, "evidence_ids": r["evidence_ids"]})
        n += len(cards)
        names = {x["gene"] for x in chosen}
        rest = [r for r in (out[key] if key != "genetic" else out["genetic"]["mr"]) if r["gene"] not in names and (r.get("group") == "A" or r.get("tier") == "A")]
        blocks.append({"key": key, "title": title, "cards": cards, "not_chosen": rest[:8]})
    out["decision"] = {"blocks": blocks, "n": n, "pool": sum(len(out[k]) for k in ("first", "known", "repurposing")) + len(out["genetic"]["mr"]), "per_list": summary["per_list"]}
    return out


def surface_view(pairs: list[tuple[str, str]]) -> dict:
    ads = pd.read_parquet(PROCESSED / "adc_suitability.parquet").set_index("gene")
    npro = pd.read_parquet(PROCESSED / "normal_proteome.parquet").drop_duplicates("gene").set_index("gene")
    disc = pd.read_parquet(PROCESSED / "discovery_candidates.parquet").set_index("gene")
    surf = pd.read_parquet(PROCESSED / "surfaceome.parquet")
    rows = []
    for lst, g in pairs:
        call = ads.at[g, "surface_call"] if g in ads.index else (disc.at[g, "surface_call"] if g in disc.index else None)
        p = npro.loc[g] if g in npro.index else None
        rows.append({"list": lst, "gene": g, "call": call, "organs": None if p is None else int(p["vital_protein_detected"]),
                     "ts": None if p is None or pd.isna(p["vital_protein_ts_max"]) else round(float(p["vital_protein_ts_max"]), 2), "tissue": None if p is None else p["vital_protein_ts_tissue"],
                     "enriched": None if p is None or pd.isna(p["vital_protein_enriched"]) else bool(p["vital_protein_enriched"]),
                     "rna": None if g not in disc.index or pd.isna(disc.at[g, "vital_max_ntpm"]) else round(float(disc.at[g, "vital_max_ntpm"]), 1),
                     "rna_tissue": None if g not in disc.index else disc.at[g, "vital_max_tissue"],
                     "evidence_ids": ([evidence_id("adc_profile", g)] if g in ads.index else []) + ([evidence_id("discovery", g)] if g in disc.index else [])})
    ctrl2 = []
    for g in ("ALB", "APOA1", "TNNT2", "MYH7"):
        p = npro.loc[g] if g in npro.index else None
        ctrl2.append({"gene": g, "ts": None if p is None else round(float(p["vital_protein_ts_max"]), 2), "tissue": None if p is None else p["vital_protein_ts_tissue"],
                      "enriched": None if p is None else bool(p["vital_protein_enriched"])})
    ctrl1 = [{"gene": g, "call": ads.at[g, "surface_call"] if g in ads.index else None} for g in ("CA9", "CD70", "ENPP3")]
    calls = ads.surface_call.value_counts().to_dict()
    ctrl2v2 = corrected_control2()
    return {"rows": rows, "n_surfaceome": int(len(surf)), "adc_candidates": int(len(ads)), "adc_calls": {k: int(v) for k, v in calls.items()}, "proteome_genes": int(len(npro)),
            "proteome_enriched": int(npro.vital_protein_enriched.fillna(False).astype(bool).sum()), "organs": int(npro.vital_protein_detected.max()), "ctrl1": ctrl1, "ctrl2": ctrl2, "ctrl2v2": ctrl2v2,
            "ctrl2_enriched": sum(bool(c["enriched"]) for c in ctrl2)}


CORRECTED_CONTROL2 = ("CPS1", "CYP2E1", "SFTPB", "TNNT2")      # liver, liver, lung, heart: pre-registered in evals/history.md (B14) before it was computed


def corrected_control2(required: int = 3) -> dict:
    """B14: a corrected control 2, designed after the original failed (plasma proteins as liver controls): at least `required` of four tissue-restricted, non-plasma proteins are tissue-enriched."""
    d = pd.read_parquet(PROCESSED / "normal_proteome.parquet").drop_duplicates("gene").set_index("gene")
    items = []
    for g in CORRECTED_CONTROL2:
        p = d.loc[g] if g in d.index else None
        items.append({"gene": g, "ts_max": None if p is None else round(float(p["vital_protein_ts_max"]), 2), "tissue": None if p is None else p["vital_protein_ts_tissue"],
                      "enriched": bool(p["vital_protein_enriched"]) if p is not None else False})
    n = sum(i["enriched"] for i in items)
    return {"items": items, "enriched": n, "required": required, "met": n >= required}
