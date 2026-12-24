"""B13-M71: the data behind the report tabs that Block 13 adds to the ccRCC atlas (pathways and TFs; cell communication; germline aetiology; replication cohorts; mouse kidney phenotype;
convergence v4 and tie-corrected recall) and the parity document as HTML.

Everything shown is read from the tracked artifacts (`evals/block13/*.json`) or from the tables they came from; a table row cites an evidence record only if that record is in the graph
(the caller filters the ids). Nothing here changes a ranking or a score.
"""
from __future__ import annotations

import html
import json
import re

import pandas as pd

from .graph import evidence_id
from .paths import PROCESSED, RAW, ROOT

LAYER_LABEL = {"plasma": "Plasma pQTL (UKB-PPP)", "kidney_tissue_eqtl": "Kidney cortex eQTL", "kidney_tissue_sqtl": "Kidney cortex sQTL", "kidney_tissue_tuqtl": "Kidney cortex tuQTL",
               "immune_cell": "Circulating immune-cell eQTL"}


def _json(rel: str) -> dict:
    return json.loads((ROOT / rel).read_text(encoding="utf-8"))


def pathways_view() -> dict:
    m = _json("evals/block13/m61_pathways_ccrcc.json")
    pw = [{**p, "evidence_ids": [evidence_id("pathway_activity", p["source"])]} for p in m["pathways"]]
    tf = lambda rows: [{**p, "evidence_ids": [evidence_id("tf_activity", p["source"])]} for p in rows[:10]]
    return {"m": m, "pathways": pw, "tf_up": tf(m["tf_top_up"]), "tf_down": tf(m["tf_top_down"]), "controls": m["controls"]}


def communication_view() -> dict:
    m = _json("evals/block13/m62_communication_ccrcc.json")
    rows = [{**r, "evidence_ids": [evidence_id("communication", r["ligand"], r["receptor"], r["sender"], r["receiver"])]} for r in m["top_by_tumour_score"][:15]]
    v2 = _json("evals/block13/b14_communication_v2_ccrcc.json")
    return {"m": m, "rows": rows, "v2": v2}


def germline_view() -> dict:
    s = _json("evals/block13/m65_germline_ccrcc.json")
    loci = _json("evals/block13/m65_loci_context_ccrcc.json")
    layers, rows = [], []
    for name, l in s["layers"].items():
        layers.append({"name": name, "label": LAYER_LABEL.get(name, name), **{k: v for k, v in l.items() if k != "top"}, "loci": loci["layers"][name]})
        t = pd.read_parquet(PROCESSED / f"germline_mr_{name}.parquet")
        col = t[(t["q"] < 0.05) & (t["colocalises"] == True)].sort_values("q")      # noqa: E712 - NaN-safe comparison on an object column
        for x in col.head(6).itertuples():
            rows.append({"layer": name, "label": LAYER_LABEL.get(name, name), "gene": x.gene, "or": round(float(x.or_per_sd), 3), "q": float(f"{x.q:.2g}"), "n": int(x.n_instruments),
                         "trait": x.coloc_trait, "h4": None if pd.isna(x.coloc_h4) else round(float(x.coloc_h4), 3),
                         "evidence_ids": [evidence_id("germline_etiology_mr", x.gene, name)]})
    try:       # the largest sample of the plasma exposure (UKB-PPP, UK Biobank participants), to bound its overlap with the outcome meta-analysis, which also contains UK Biobank
        st = pd.read_parquet(RAW / "extra" / "ot_study.parquet", columns=["studyId", "nSamples"])
        ukb = int(st.loc[st["studyId"].str.startswith("UKB_PPP_EUR"), "nSamples"].max())
    except (OSError, ValueError, KeyError):
        ukb = None
    p3, sens = "evals/block13/b15_mr_sensitivity_ccrcc.json", None            # B15: sensitivity of every layer to heterogeneity and pleiotropy, added after a review
    if (ROOT / p3).exists():
        m3 = _json(p3)
        sens = {"rows": [{"label": LAYER_LABEL.get(n, n), **v} for n, v in m3["layers"].items() if "genes_tested" in v], "plasma": m3["layers"].get("plasma"), "controls": m3["positive_controls"]}
    p2 = "evals/block13/b15_plasma_second_outcome_ccrcc.json"                                   # B15: the same plasma layer against all renal cell carcinoma, beside the original verdict
    return {"s": s, "layers": layers, "rows": rows, "loci": loci, "plasma_controls": s["controls"], "k": s["controls_new_layers"], "power": s["power_vs_colitis"], "outcome": s["outcome"],
            "second_outcome": _json(p2) if (ROOT / p2).exists() else None, "plasma_exposure_n": ukb, "sensitivity": sens}


def replication_view() -> dict:
    m = _json("evals/block13/m67_replication_ccrcc.json")
    pc = m["positive_control"]["items"]
    rows = []
    for name, c in m["accepted_cohorts"].items():
        per = {g: pc[g]["per_cohort"].get(name) for g in pc}
        rows.append({"cohort": name, **{k: c.get(k) for k in ("samples", "tumour", "normal", "matched_pairs", "test", "genes_tested", "significant_padj_005")}, "control": per})
    fails = [r for r in rows if not all((c or {}).get("met") for c in r["control"].values())]
    return {"m": m, "rows": rows, "genes": list(pc), "evaluated_as": {g: pc[g]["evaluated_as"] for g in pc}, "fails": fails, "passes": len(rows) - len(fails)}


def mouse_view(top_genes: list[str]) -> dict:
    m = _json("evals/block13/m68_mouse_ccrcc.json")
    t = pd.read_parquet(PROCESSED / "mouse_kidney.parquet").set_index("gene")
    rows = []
    for g in top_genes:
        if g in t.index:
            r = t.loc[g]
            rows.append({"gene": g, "genotypes": int(r["kidney_genotypes"]), "neoplasia": int(r["kidney_neoplasia_genotypes"]), "terms": r["top_terms"], "evidence_ids": [evidence_id("mouse_kidney", g)]})
    return {"m": m, "rows": rows, "n_genes": len(top_genes)}


def v4_view() -> dict:
    v = _json("evals/block13/m70_convergence_v4_ccrcc.json")
    ties = _json("evals/block13/m70_recall_ties_ccrcc.json")
    bench = []
    for label in ("convergence v3 (incl. literature + drugs)", "convergence v3 without literature/tractability", "biomarker profile", "target profile"):
        a, b = v["benchmark_v3"]["clinical_targets"][label], v["benchmark_v4"]["clinical_targets"][label]
        n = a["n_gold"]
        bench.append({"label": label.replace("convergence v3", "convergence"), "auroc": (a["auroc"], b["auroc"]), "found": (round(a["recall_at_100"] * n), round(b["recall_at_100"] * n)), "n": n,
                      "median": (a["median_rank"], b["median_rank"])})
    hold = v["benchmark_v3"]["temporal_holdout"]["convergence v3 (incl. literature + drugs)"], v["benchmark_v4"]["temporal_holdout"]["convergence v3 (incl. literature + drugs)"]
    tie_rows = []
    for label, r in ties["clinical_targets_k100"].items():
        if r["tie_straddles_the_cut"] or label in ("convergence v3 without literature/tractability",):
            p = r["published_single_draw"]
            tie_rows.append({"label": label, "published": f"{p['found']} of {p['n_gold']}", "tied": r["tied_genes_at_the_cut"], "gold_in_tie": r["gold_in_the_tie"], "straddles": r["tie_straddles_the_cut"],
                             "range": f"{r['gold_found_min']} to {r['gold_found_max']}", "expected": round(r["recall_expected"] * r["n_gold"], 1),
                             "interval": f"{round(r['recall_p025'] * r['n_gold'])} to {round(r['recall_p975'] * r['n_gold'])}"})
    rows = [{**r, "evidence_ids": [evidence_id("convergence_v4", r["gene"])]} for r in v["top100_v4"][:25]]
    return {"v": v, "bench": bench, "holdout": hold, "ties": tie_rows, "rows": rows, "pre": v["preregistered_in"], "published_date": ties["published_file_last_commit_date"]}


# ---- the parity document as HTML --------------------------------------------------------------------------------------------------------------------
def _inline(text: str) -> str:
    t = html.escape(text, quote=False)
    t = re.sub(r"`([^`]+)`", r"<code>\1</code>", t)
    t = re.sub(r"\*\*([^*]+)\*\*", r"<strong>\1</strong>", t)
    t = re.sub(r"(?<![\w*])\*([^*\n]+)\*(?![\w*])", r"<em>\1</em>", t)
    return t


def markdown_to_html(md: str) -> str:
    """The small subset the parity document uses: headings, paragraphs, pipe tables, bold, italic and code. Text is escaped."""
    out, para, lines, i = [], [], md.split("\n"), 0

    def flush():
        if para:
            out.append("<p>" + _inline(" ".join(para)) + "</p>")
            para.clear()

    while i < len(lines):
        ln = lines[i]
        if ln.startswith("|"):
            flush()
            block = []
            while i < len(lines) and lines[i].startswith("|"):
                block.append(lines[i])
                i += 1
            cells = lambda r: [c.strip() for c in r.strip().strip("|").split("|")]
            head, body = cells(block[0]), [cells(r) for r in block[2:]]
            out.append('<div class="tw"><table><thead><tr>' + "".join(f"<th>{_inline(c)}</th>" for c in head) + "</tr></thead><tbody>"
                       + "".join("<tr>" + "".join(f"<td>{_inline(c)}</td>" for c in r) + "</tr>" for r in body) + "</tbody></table></div>")
            continue
        m = re.match(r"^(#{1,3}) (.*)", ln)
        if m:
            flush()
            level = min(len(m.group(1)) + 1, 4)
            out.append(f"<h{level}>{_inline(m.group(2))}</h{level}>")
        elif ln.strip():
            para.append(ln.strip())
        else:
            flush()
        i += 1
    flush()
    return "\n".join(out)


def parity_html() -> str:
    md = (ROOT / "docs" / "universal-core-parity.md").read_text(encoding="utf-8")
    md = md.split("\n", 1)[1]                 # the first heading is replaced by the panel's own title
    return markdown_to_html(md)
