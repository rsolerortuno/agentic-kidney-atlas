"""B13-M67: independent tumour-versus-normal replication cohorts for ccRCC (GEO).

The ccRCC atlas replicated only in TCGA-KIRC; the colitis atlas replicates in ten cohorts. This module adds independent public ccRCC cohorts
and analyses them with the SAME differential method as the CPTAC layer (`omics.differential`: paired t test with at least 10 matched pairs,
otherwise Welch's t test; Benjamini-Hochberg within a cohort), then re-keys the genes on current HGNC symbols like every other ccRCC layer.

Rules fixed before any cohort was downloaded (evals/history.md, B13-M67):
- samples are classified from the GEO sample annotation (config.yaml: replication_cohorts), never from the expression values;
- probe -> gene: the HGNC symbol of the platform annotation; probes that map to more than one symbol are dropped as ambiguous; when several probes
  map to one gene the one with the highest mean expression in the cohort is kept;
- a matrix on a linear scale (maximum above `log2_if_max_above`) gets log2(x + 1); this decision uses the scale of the matrix, not a result;
- positive control: CA9 and NDUFA4L2 higher in tumour, BH-adjusted p < alpha, in EVERY accepted cohort; a failing cohort is reported, not removed.
Outputs: data/processed/replication_cohort_<GSE>.parquet, replication_multi.parquet and evals/block13/m67_replication_ccrcc.json.
"""
from __future__ import annotations

import gzip
import io
import json
import re
from datetime import date

import numpy as np
import pandas as pd

from . import config as _config
from .omics import differential, load_hgnc, to_hgnc
from .paths import PROCESSED, RAW, ROOT

SUMMARY = ROOT / "evals" / "block13" / "m67_replication_ccrcc.json"
PREREGISTERED = "evals/history.md (this repository), commit 89caf04, before any cohort was downloaded or analysed"


def _cfg() -> dict:
    return _config.load()["replication_cohorts"]


def read_series_matrix(path) -> tuple[pd.DataFrame, dict]:
    """Expression table (probes x samples) and the sample annotation of a GEO series matrix."""
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as f:
        lines = f.read().split("\n")
    meta: dict[str, list[list[str]]] = {}
    for line in lines:
        if line.startswith("!Sample_"):
            k, *v = line.split("\t")
            meta.setdefault(k, []).append([x.strip('"') for x in v])
    b = next(i for i, l in enumerate(lines) if l.startswith("!series_matrix_table_begin"))
    e = next(i for i, l in enumerate(lines) if l.startswith("!series_matrix_table_end"))
    x = pd.read_csv(io.StringIO("\n".join(lines[b + 1:e])), sep="\t", index_col=0, na_values=["null", "NA", ""])
    x.columns = [c.strip('"') for c in x.columns]
    x.index = x.index.astype(str).str.strip('"')
    return x, meta


def read_platform(path) -> pd.DataFrame:
    rows, on = [], False
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith("!platform_table_begin"):
                on = True
                continue
            if line.startswith("!platform_table_end"):
                break
            if on:
                rows.append(line)
    return pd.read_csv(io.StringIO("".join(rows)), sep="\t", dtype=str, low_memory=False)


def classify(meta: dict, spec: dict, columns: list[str]) -> pd.DataFrame:
    """One row per sample: group (tumour / normal / excluded), pair key. Only the sample annotation is used."""
    ch = [[v.strip() for v in row] for row in meta.get("!Sample_characteristics_ch1", [])]
    titles = meta.get("!Sample_title", [[""] * len(columns)])[0]
    rows = []
    for i, gsm in enumerate(columns):
        tags = {row[i] for row in ch if i < len(row)}
        g = "tumour" if tags & set(spec["tumour"]) else "normal" if tags & set(spec["normal"]) else "excluded"
        key = None
        pk = spec.get("pair_key")
        if pk:
            pool = [titles[i]] if pk["source"] == "title" else sorted(tags)
            for text in pool:
                m = re.search(pk["regex"], text)
                if m:
                    key = m.group(1)
                    break
        rows.append({"sample": gsm, "group": g, "pair_key": key})
    return pd.DataFrame(rows)


def to_genes(x: pd.DataFrame, annot: pd.DataFrame) -> tuple[pd.DataFrame, dict]:
    """Probes -> gene symbols: ambiguous (multi-symbol) and unannotated probes dropped; the probe with the highest mean kept per gene."""
    col = "Gene symbol" if "Gene symbol" in annot.columns else "Symbol"
    sym = annot.set_index("ID")[col].reindex(x.index)
    ok = sym.notna() & (sym.str.strip() != "") & ~sym.fillna("").str.contains("///", regex=False)
    d = x[ok.to_numpy()].copy()
    d["_gene"] = sym[ok].str.strip().to_numpy()
    d["_mean"] = d.drop(columns="_gene").mean(axis=1)
    d = d.sort_values("_mean", ascending=False).drop_duplicates("_gene").drop(columns="_mean").set_index("_gene")
    info = {"probes": int(len(x)), "unannotated": int((sym.isna() | (sym.fillna("").str.strip() == "")).sum()),
            "multi_symbol_dropped": int(sym.fillna("").str.contains("///", regex=False).sum()), "genes": int(len(d))}
    return d, info


def build_groups(g: pd.DataFrame, cls: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame, dict]:
    """tumour and normal frames. With a pair key both groups use the key as column name (replicates of one patient are averaged), so that
    omics.differential pairs them; without one the columns stay unique and the test is unpaired."""
    t, n = cls[cls.group == "tumour"], cls[cls.group == "normal"]
    if cls["pair_key"].notna().any():
        def collapse(rows):
            sub = g[rows["sample"].tolist()]
            sub.columns = rows["pair_key"].tolist()
            return sub.T.groupby(level=0).mean().T
        return collapse(t.dropna(subset=["pair_key"])), collapse(n.dropna(subset=["pair_key"])), {"paired_by": "pair_key"}
    tt, nn = g[t["sample"].tolist()].copy(), g[n["sample"].tolist()].copy()
    tt.columns, nn.columns = [f"T|{c}" for c in tt.columns], [f"N|{c}" for c in nn.columns]
    return tt, nn, {"paired_by": None}


def analyse(name: str, spec: dict, c: dict) -> tuple[pd.DataFrame, dict]:
    x, meta = read_series_matrix(RAW / spec["matrix"])
    scale = {"min": round(float(np.nanmin(x.to_numpy(float))), 2), "max": round(float(np.nanmax(x.to_numpy(float))), 2)}
    log2 = scale["max"] > c["log2_if_max_above"]
    if log2:
        x = np.log2(x.clip(lower=0) + 1)
    cls = classify(meta, spec, list(x.columns))
    g, probe_info = to_genes(x, read_platform(RAW / spec["annotation"]))
    t, n, how = build_groups(g, cls)
    de = differential(t, n)
    de = to_hgnc(de, "gene", rank_by="n_pairs")
    counts = cls["group"].value_counts().to_dict()
    info = {"samples": int(len(cls)), "tumour": int(counts.get("tumour", 0)), "normal": int(counts.get("normal", 0)),
            "excluded": int(counts.get("excluded", 0)), "matched_pairs": int(len(t.columns.intersection(n.columns))),
            "test": "paired t" if len(t.columns.intersection(n.columns)) >= 10 else "Welch t", **how,
            "log2_transformed": bool(log2), "scale_before": scale, **probe_info, "genes_tested": int(len(de)),
            "significant_padj_005": int((de["padj"] < c["alpha"]).sum())}
    return de, info


def resolve_symbols(genes: list[str]) -> dict[str, dict]:
    """Current HGNC symbol of each control gene. The layers are keyed on current symbols, so a control registered under a former symbol
    (NDUFA4L2, now COXFA4L2) is the same gene and is evaluated under its current one; this is a resolution, not a change of control."""
    from .omics import build_symbol_map
    m = build_symbol_map(genes, load_hgnc()).set_index("dataset_symbol")
    return {g: {"current": (m.at[g, "symbol"] if isinstance(m.at[g, "symbol"], str) else g), "mapping": m.at[g, "mapping"], "hgnc_id": m.at[g, "hgnc_id"]}
            for g in genes}


def evaluate_controls(per_cohort: dict[str, pd.DataFrame], genes: list[str], alpha: float, resolve: dict | None = None) -> dict:
    items = {}
    for gene in genes:
        current = (resolve or {}).get(gene, {}).get("current", gene)
        row = {}
        for name, de in per_cohort.items():
            r = de[de["gene"] == current]
            if r.empty:
                row[name] = {"present": False, "met": False}
                continue
            r = r.iloc[0]
            row[name] = {"present": True, "log2fc": round(float(r["log2fc"]), 3), "padj": float(f"{r['padj']:.3g}"),
                         "met": bool(r["log2fc"] > 0 and r["padj"] < alpha)}
        failing = [n for n, v in row.items() if not v["met"]]
        items[gene] = {"evaluated_as": current, "former_symbol": current != gene, "per_cohort": row,
                       "met": not failing, "failing_cohorts": failing}
    out = {"items": items, "all_met": all(v["met"] for v in items.values())}
    out["cohorts_where_every_control_holds"] = [n for n in per_cohort if all(items[g]["per_cohort"][n]["met"] for g in items)]
    return out


def combine(per_cohort: dict[str, pd.DataFrame], alpha: float) -> pd.DataFrame:
    """Per gene: cohorts tested and how many changed significantly in each direction, plus the discovery (CPTAC RNA) direction."""
    long = pd.concat([d.assign(cohort=n)[["gene", "cohort", "log2fc", "padj"]] for n, d in per_cohort.items()], ignore_index=True)
    long["up"] = (long["log2fc"] > 0) & (long["padj"] < alpha)
    long["down"] = (long["log2fc"] < 0) & (long["padj"] < alpha)
    g = long.groupby("gene").agg(cohorts_tested=("cohort", "nunique"), cohorts_up_sig=("up", "sum"), cohorts_down_sig=("down", "sum"),
                                 mean_log2fc=("log2fc", "mean")).reset_index()
    de = PROCESSED / "de_results.parquet"
    if de.exists():
        d = pd.read_parquet(de)
        d = d[d["layer"] == "rna"] if "layer" in d.columns else d
        sym = "hgnc_symbol" if "hgnc_symbol" in d.columns else "gene"
        disc = d.dropna(subset=[sym]).drop_duplicates(sym).set_index(sym)["log2fc"]
        g["discovery_log2fc"] = g["gene"].map(disc)
        same = np.sign(g["discovery_log2fc"])
        g["same_direction_sig_as_discovery"] = np.where(same > 0, g["cohorts_up_sig"], np.where(same < 0, g["cohorts_down_sig"], 0)).astype(int)
    return g.sort_values(["cohorts_up_sig", "mean_log2fc"], ascending=False).reset_index(drop=True)


def run(write: bool = True) -> dict:
    c = _cfg()
    per, info = {}, {}
    for name, spec in c["cohorts"].items():
        de, info[name] = analyse(name, spec, c)
        per[name] = de
        if write:
            de.to_parquet(PROCESSED / f"replication_cohort_{name}.parquet", index=False)
    ctl = evaluate_controls(per, c["controls"], c["alpha"], resolve_symbols(c["controls"]))
    multi = combine(per, c["alpha"])
    summary = {"milestone": "B13-M67", "date": date.today().isoformat(), "atlas": "ccrcc", "preregistered_in": PREREGISTERED,
               "method": "omics.differential (paired t with >= 10 matched pairs, otherwise Welch) + BH within cohort; HGNC re-keying as in the other layers",
               "accepted_cohorts": info, "n_accepted": len(info), "min_cohorts": c["min_cohorts"], "requirement_met": len(info) >= c["min_cohorts"],
               "discarded": {"GSE167573": "TFE3-translocation RCC, a different tumour type, not ccRCC",
                             "E-MTAB-1980": "101 ccRCC samples with no normal tissue (no tumour-versus-normal contrast); possible overlap with GSE40435",
                             "ICGC ccRCC": "access and portal status not confirmed"},
               "positive_control": {"genes": c["controls"], "rule": "log2FC > 0 and BH-adjusted p < %s in every accepted cohort; a failing cohort is reported, not removed" % c["alpha"], **ctl},
               "genes_in_at_least_3_cohorts": int((multi["cohorts_tested"] >= 3).sum()),
               "independence": "accession, institution and platform differ; overlap of patients between public cohorts cannot be excluded from the metadata"}
    if write:
        multi.to_parquet(PROCESSED / "replication_multi.parquet", index=False)
        SUMMARY.parent.mkdir(parents=True, exist_ok=True)
        SUMMARY.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    return summary


def load(store=None) -> int:
    """One `replication_cohorts` record per gene, written only at B13-M70 (the graph is frozen until then): in how many of the independent GEO cohorts the gene was
    tested and changed significantly in each direction, and the per-cohort log2FC and BH p."""
    from datetime import date as _date

    from .graph import GraphStore, evidence_id
    store = store or GraphStore()
    per = {}
    for name in _cfg()["cohorts"]:
        f = PROCESSED / f"replication_cohort_{name}.parquet"
        if f.exists():
            per[name] = pd.read_parquet(f, columns=["gene", "log2fc", "padj"]).drop_duplicates("gene").set_index("gene")
    n = 0
    with store.batch():
        store.add_node("DATASET:REPLICATION_COHORTS_CCRCC", "Dataset", "Independent ccRCC tumour-versus-normal cohorts: " + ", ".join(per))
        for r in pd.read_parquet(PROCESSED / "replication_multi.parquet").itertuples():
            node = store.resolve(r.gene)
            if not node or node["type"] != "Gene":
                continue
            rec = {"gene": r.gene, "cohorts_tested": int(r.cohorts_tested), "cohorts_up_significant": int(r.cohorts_up_sig), "cohorts_down_significant": int(r.cohorts_down_sig),
                   "mean_log2fc": round(float(r.mean_log2fc), 3), "per_cohort": {c: {"log2fc": round(float(d.at[r.gene, "log2fc"]), 3), "padj": float(f"{d.at[r.gene, 'padj']:.3g}")}
                                                                                  for c, d in per.items() if r.gene in d.index},
                   "discovery_log2fc_cptac": None if pd.isna(getattr(r, "discovery_log2fc", np.nan)) else round(float(r.discovery_log2fc), 3),
                   "same_direction_significant_as_discovery": int(getattr(r, "same_direction_sig_as_discovery", 0)),
                   "limit": "GSE105261 (9 against 8) has no gene at BH p < 0.05; the pre-registered control CA9 / NDUFA4L2 failed there and in no other cohort"}
            ev = store.add_evidence(evidence_id("replication_cohorts", r.gene), "replication_cohorts", "DATASET:REPLICATION_COHORTS_CCRCC", _date.today().isoformat(), **rec)
            store.add_claim(node["id"], "replicated_in_cohorts", "DATASET:REPLICATION_COHORTS_CCRCC", ev)
            n += 1
    return n


if __name__ == "__main__":
    print(json.dumps(run(), indent=1))
