"""B13-M65: the germline AETIOLOGY slot of ccRCC (which protein or transcript causes the risk of developing ccRCC).

Runs every layer of `config.yaml: qtl_mr` with the common engine (ccrcc.qtl_mr, byte-identical to the colitis one) and judges the
controls fixed in evals/history.md before any estimate existed. A layer whose Open Targets credible-set extract has not been built
is reported as `extract_missing`; it is never skipped silently and never filled in.

This slot is separate from the somatic therapeutic-target slot, whose classification for germline MR stays not_applicable_construct:
nothing here feeds the target convergence score. Output: data/processed/germline_mr_<layer>.parquet and the tracked summary
evals/block13/m65_germline_ccrcc.json. `load()` writes the evidence into kg.sqlite; it is run only at B13-M70.
"""
from __future__ import annotations

import hashlib
import json
from datetime import date
from pathlib import Path

import numpy as np
import pandas as pd

from . import qtl_controls, qtl_mr
from .paths import PROCESSED, RAW, ROOT

SUMMARY = ROOT / "evals" / "block13" / "m65_germline_ccrcc.json"
PREREGISTERED = "evals/history.md (this repository), commit fd1395c, before any estimate existed"


def negative_genes(panels: list[dict]) -> dict:
    """Genes without a documented drug in the Block 12 panels (private files). Only counts and a hash leave this function."""
    genes, found = [], 0
    for p in panels:
        path = Path(p["path"])
        try:
            with open(path if path.is_absolute() else ROOT / path, encoding="utf-8") as fh:
                d = json.load(fh)      # relative paths start at the repository root
        except OSError:
            continue
        found += 1
        rows = next((v for v in d.values() if isinstance(v, list) and v and isinstance(v[0], dict) and "real_gene" in v[0]), [])
        genes += [r["real_gene"] for r in rows if not r.get("has_documented_drug")]
    genes = sorted(set(genes))
    return {"genes": genes, "panel_files_found": found, "n": len(genes),
            "sha256_of_sorted_list": hashlib.sha256("\n".join(genes).encode()).hexdigest()}


def _outcome_sample(c: dict) -> dict:
    """Sample sizes of the outcome, read from the GWAS file itself: the Open Targets study table reports 0 cases for this study and the
    GWAS Catalog entry gives only the total. The file carries n_samples and n_cases per variant (variants covered by fewer studies have
    less), so the totals of the meta-analysis are the maxima of the two columns."""
    n = cases = variants = full = 0
    for ch in pd.read_csv(RAW / c["outcome"]["file"], sep="\t", usecols=["n_samples", "n_cases"], chunksize=2_000_000, na_values=["NA"]):
        variants += len(ch)
        n, cases = max(n, ch["n_samples"].max()), max(cases, ch["n_cases"].max())
        full += int((ch["n_samples"] == c["outcome"]["n_total"]).sum())
    return {"n_total": int(n), "n_cases": int(cases), "n_controls": int(n - cases), "variants": variants,
            "variants_with_the_full_sample": full,
            "source": "maximum of the per-variant n_samples and n_cases columns of the GWAS file (the study table and the catalog do not give the split)"}


def layer_controls(tables: dict[str, pd.DataFrame], ctl: dict) -> dict:
    """The structural controls of the new layers, fixed in evals/history.md before any estimate existed.
    K1 reports the published genes in every new layer without a threshold; K2 compares an expression layer with the plasma layer; K3 compares a
    splicing layer with the tissue eQTL layer. A control that cannot be judged says so (`testable` false) and is never counted as met."""
    plasma, eqtl = tables.get("plasma"), tables.get("kidney_tissue_eqtl")
    out: dict = {"K1_published_genes_reported_without_threshold": {}, "K2_sign_agreement_with_plasma": {}, "K3_splicing_overlaps_expression": {}}
    for name, t in tables.items():
        if name != "plasma":
            out["K1_published_genes_reported_without_threshold"][name] = qtl_mr.evaluate_positive(t, ctl["positive"], ctl["alpha"])["items"]
    for name in ("kidney_tissue_eqtl", "immune_cell"):
        if name in tables and plasma is not None:
            out["K2_sign_agreement_with_plasma"][name] = qtl_controls.sign_agreement_control(tables[name], plasma, ctl["alpha"], 10)
    for name in ("kidney_tissue_sqtl", "kidney_tissue_tuqtl"):
        if name in tables and eqtl is not None:
            out["K3_splicing_overlaps_expression"][name] = qtl_controls.overlap_control(tables[name], eqtl, ctl["alpha"], 5)
    judged = [v for grp in ("K2_sign_agreement_with_plasma", "K3_splicing_overlaps_expression") for v in out[grp].values() if v.get("testable")]
    out["judged"] = len(judged)
    out["not_testable"] = [f"{grp}:{n}" for grp in ("K2_sign_agreement_with_plasma", "K3_splicing_overlaps_expression") for n, v in out[grp].items() if not v.get("testable")]
    out["every_judged_control_met"] = all(v["met"] for v in judged) if judged else None
    return out


def power_context(c: dict, outcome: dict) -> dict:
    """The asymmetry between the two atlases, next to the result and not in a footnote. Colitis figures are those of the colitis atlas
    (qtl_mr regression record, evals/block13/m64_qtl_regression_colitis.json, and the Open Targets study table)."""
    st = pd.read_parquet(RAW / "extra" / "ot_study.parquet", columns=["studyId", "nSamples", "nCases", "nControls"])
    uc = st[st["studyId"] == "GCST004133"]
    uc_n = None if uc.empty else {k: (None if pd.isna(uc.iloc[0][k]) or uc.iloc[0][k] == 0 else int(uc.iloc[0][k])) for k in ("nSamples", "nCases", "nControls")}
    kidney = {n: int(len(qtl_mr.select_studies(c["layers"][n]["select"]))) for n in c["layers"] if n.startswith("kidney_tissue")}
    return {
        "outcome_cases": {"ccrcc": outcome["n_cases"], "colitis_de_lange_2017": uc_n,
                          "paper_of_the_positive_controls": 29020,
                          "note": "the positive controls come from an all-RCC GWAS (29,020 cases); this layer uses the ccRCC subtype (14,627 cases), about half"},
        "plasma_proteins_tested": {"ccrcc": None, "colitis": 1693,
                                   "note": "same UKB-PPP extract and the same engine; the number of proteins with an instrument in the outcome differs by outcome coverage"},
        "tissue_donors": {"kidney_cortex_gtex_v10": 106, "colon_gtex_v10": 497, "colon_cedar": 286},
        "gene_level_studies_in_the_tissue_layer": {"ccrcc_kidney_cortex_eqtl_sqtl_tuqtl": kidney,
                                                   "colitis_colon_eqtl_sqtl_tuqtl": {"eqtl": 14534, "sqtl": 31891, "tuqtl": 16313}},
        "reading": "the tissue layers of ccRCC are under-powered relative to colitis (about 17 to 1 in gene-level eQTL studies), so fewer instruments and "
                   "less significance are expected and must not be read as absence of causal genes"}


def run(write: bool = True, layers: list[str] | None = None) -> dict:
    c = qtl_mr.cfg()
    ctl = c["controls"]
    names = layers or list(c["layers"])
    outcome = {"name": c["outcome"]["name"], "md5": c["outcome"]["md5"], **_outcome_sample(c)}
    out, tables = {}, {}
    for name in names:
        r = qtl_mr.run_layer(name, c)
        if r["status"] != "ok":
            out[name] = {"status": r["status"], "extract": r["extract"],
                         "studies_that_would_be_used": int(len(qtl_mr.select_studies(c["layers"][name]["select"])))}
            continue
        t = r["genes"]
        tables[name] = t
        sig = t[t["q"] < c["q_coloc"]]
        entry = {"status": "ok", "exposure_kind": c["layers"][name]["exposure_kind"], "studies_selected": r["studies_selected"],
                 "credible_sets": r["credible_sets"], "instruments_used": int(len(r["instruments"])), "genes_tested": r["genes_tested"],
                 "significant_q05": int(len(sig)), "colocalising": int(t.get("colocalises", pd.Series(dtype=object)).fillna(False).astype(bool).sum()),
                 "lambda_inflation": None if qtl_mr.inflation(t) is None else round(qtl_mr.inflation(t), 3),
                 "top": [{"gene": x.gene, "or_per_sd": round(float(x.or_per_sd), 3), "p": float(f"{x.p:.3g}"), "q": float(f"{x.q:.3g}"),
                          "n_instruments": int(x.n_instruments),
                          "colocalises": None if getattr(x, "colocalises", None) is None or pd.isna(getattr(x, "colocalises", None)) else bool(x.colocalises)}
                         for x in t.head(15).itertuples()]}
        out[name] = entry
        if write:
            t.to_parquet(PROCESSED / f"germline_mr_{name}.parquet", index=False)
            r["instruments"].to_parquet(PROCESSED / f"germline_mr_{name}_instruments.parquet", index=False)
    summary = {"milestone": "B13-M65", "date": date.today().isoformat(), "atlas": "ccrcc", "preregistered_in": PREREGISTERED,
               "slot": "germline aetiology (risk of developing ccRCC); NOT the somatic therapeutic-target slot",
               "engine_sha256": hashlib.sha256((ROOT / "src" / "ccrcc" / "qtl_mr.py").read_bytes().replace(b"\r\n", b"\n")).hexdigest(),     # the same on every checkout, whatever its line endings
               "outcome": outcome, "layers": out}
    summary["power_vs_colitis"] = power_context(c, outcome)
    if len(tables) > 1:
        summary["controls_new_layers"] = layer_controls(tables, ctl)
    if "plasma" in tables:
        t = tables["plasma"]
        summary["power_vs_colitis"]["plasma_proteins_tested"]["ccrcc"] = int(len(t))
        pos = qtl_mr.evaluate_positive(t, ctl["positive"], ctl["alpha"])
        neg = negative_genes(ctl["negative_panels"])
        negres = qtl_mr.evaluate_negative(t, neg["genes"], ctl["alpha"]) if neg["n"] else {"unavailable": "private panel files not found"}
        summary["controls"] = {
            "positive": {**pos, "required": ctl["positive_min"], "met": pos["recovered"] >= ctl["positive_min"]},
            "negative": {**negres, "panel_genes": neg["n"], "panel_files_found": neg["panel_files_found"],
                         "panel_sha256": neg["sha256_of_sorted_list"]}}
    if write:
        SUMMARY.parent.mkdir(parents=True, exist_ok=True)
        SUMMARY.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    return summary


def load(store=None) -> int:
    """One `germline_etiology_mr` evidence record per gene and layer. Its own predicate keeps it apart from target evidence."""
    from .graph import V4_BUILD_DATE, GraphStore, evidence_id
    store = store or GraphStore()
    today = V4_BUILD_DATE
    n = 0
    with store.batch():
        store.add_node("DATASET:MR_GERMLINE_ETIOLOGY_CCRCC", "Dataset",
                       "Mendelian randomisation, germline aetiology of ccRCC (GCST90320058; Open Targets 26.09 exposures)")
        for f in sorted(PROCESSED.glob("germline_mr_*.parquet")):
            if f.stem.endswith("_instruments"):
                continue
            for x in pd.read_parquet(f).itertuples():
                node = store.resolve(x.gene)
                if not node or node["type"] != "Gene":
                    continue
                rec = {"gene": x.gene, "slot": "germline aetiology (risk of developing ccRCC), not a somatic target", "layer": x.layer,
                       "exposure": x.exposure_kind + ", per SD", "tissue_or_cell": getattr(x, "label", None), "outcome": "clear cell renal cell carcinoma",
                       "method": x.method, "n_instruments": int(x.n_instruments), "beta": round(float(x.beta), 4), "se": round(float(x.se), 4),
                       "odds_ratio_per_sd": round(float(x.or_per_sd), 3), "p": float(f"{x.p:.3g}"), "q": float(f"{x.q:.3g}"),
                       "significant": bool(x.q < 0.05), "study": x.studyId,
                       "direction": "higher exposure raises ccRCC risk" if x.beta > 0 else "higher exposure lowers ccRCC risk"}
                if hasattr(x, "colocalises") and x.colocalises is not None and not pd.isna(x.colocalises):
                    rec["colocalises_with_kidney_cancer_gwas"] = bool(x.colocalises)
                ev = store.add_evidence(evidence_id("germline_etiology_mr", x.gene, x.layer), "germline_etiology_mr",
                                        "DATASET:MR_GERMLINE_ETIOLOGY_CCRCC", today, **rec)
                store.add_claim(node["id"], "germline_risk_estimate_for", "DATASET:MR_GERMLINE_ETIOLOGY_CCRCC", ev)
                n += 1
    return n


if __name__ == "__main__":
    s = run()
    print(json.dumps({k: s[k] for k in ("outcome", "layers", "controls") if k in s}, indent=1))
