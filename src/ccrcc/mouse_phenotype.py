"""B13-M68: mouse kidney phenotype for ccRCC (MGI).

Port of the colitis module (ucatlas.mouse_models) with its rules intact: only genotypes that alter ONE gene are used (exactly one marker with a
human ortholog; Cre and reporter transgenes have none, so conditional knockouts count and double mutants do not), so a phenotype can be attributed
to that gene. The disease-specific part, the Mammalian Phenotype terms, is in config.yaml (`mouse_phenotype`) and was fixed before any genotype was
read (evals/history.md). The vocabulary has no hierarchy here, so terms are chosen by NAME: kidney terms and, within them, kidney-neoplasia terms.

Meaning and limit: a kidney phenotype of a mouse knockout is biology and safety evidence for the gene; it is not evidence that the gene is a ccRCC
target. Most alleles are loss of function, so a kidney-tumour term says that the gene restrains kidney tumours when lost.
Outputs: data/processed/mouse_kidney.parquet and the tracked summary evals/block13/m68_mouse_ccrcc.json. `load()` writes the graph records and
is run only at B13-M70 (the graph is frozen until then).
"""
from __future__ import annotations

import gzip
import io
import json
import re
from datetime import date

import pandas as pd

from . import config as _config
from .paths import PROCESSED, RAW, ROOT

SUMMARY = ROOT / "evals" / "block13" / "m68_mouse_ccrcc.json"
PREREGISTERED = "evals/history.md (this repository), commit 10f7828, before any MGI genotype was read"


def _cfg() -> dict:
    return _config.load()["mouse_phenotype"]


def _text(path) -> str:
    with open(path, "rb") as fh:
        b = fh.read()
    return (gzip.decompress(b) if b[:2] == b"\x1f\x8b" else b).decode("utf-8", errors="replace")


def term_sets(vocab: pd.Series, c: dict) -> tuple[set[str], set[str]]:
    """Kidney terms and kidney-neoplasia terms, chosen by term name with the rules of config.yaml."""
    kidney = vocab[vocab.str.contains(c["kidney_term_regex"], case=False, regex=True) & ~vocab.str.contains(c["exclude_term_regex"], case=False, regex=True)]
    neo = kidney[kidney.str.contains(c["neoplasia_term_regex"], case=False, regex=True)]
    return set(kidney.index), set(neo.index)


def single_gene_genotypes(g: pd.DataFrame, human: pd.Series) -> pd.DataFrame:
    g = g[g.markers.notna()]
    mapped = g.markers.str.split(r"[|,]").map(lambda ms: sorted({human[m] for m in ms if m in human.index}))
    keep = mapped.map(len) == 1
    out = g[keep].copy()
    out["gene"] = mapped[keep].str[0]
    return out


def run(write: bool = True, c: dict | None = None) -> dict:
    c = c or _cfg()
    d = RAW / c["inputs_dir"]
    cols = ["genotype", "alleles", "background", "mp", "pmids", "markers", "allele_ids"]
    g = pd.read_csv(io.StringIO(_text(d / "mgi_phenogenomp.rpt")), sep="\t", header=None, names=cols, usecols=range(7), dtype=str)
    h = pd.read_csv(io.StringIO(_text(d / "mgi_hmd_human.rpt")), sep="\t", header=None, usecols=[0, 2, 3], names=["human", "mouse", "mgi"], dtype=str)
    voc = pd.read_csv(io.StringIO(_text(d / "mgi_voc_mp.rpt")), sep="\t", header=None, usecols=[0, 1], names=["mp", "name"], dtype=str).dropna().set_index("mp")["name"]
    human = h.dropna().drop_duplicates("mgi").set_index("mgi")["human"]
    kidney, neo = term_sets(voc, c)
    g = single_gene_genotypes(g, human)
    universe = set(h.human.dropna())
    rel = g[g.mp.isin(kidney)]
    rows = []
    for gene, x in rel.groupby("gene"):
        isneo = x.mp.isin(neo)
        names = x.mp.map(voc).value_counts().head(c["top_terms"])
        rows.append({"gene": gene, "kidney_genotypes": int(x.genotype.nunique()), "kidney_neoplasia_genotypes": int(x[isneo].genotype.nunique()),
                     "top_terms": "; ".join(f"{n} ({k})" for n, k in names.items()),
                     "pmids": ";".join(sorted({p for v in x.pmids.dropna() for p in str(v).split("|") if p})[:10]),
                     "alleles": ";".join(sorted(set(x.alleles.dropna()))[:6])})
    out = pd.DataFrame(rows).sort_values("gene").reset_index(drop=True)
    hit = set(out.gene)
    ctl = {}
    for gene in c["controls"]:
        r = out[out.gene == gene]
        ctl[gene] = {"has_a_kidney_phenotype": not r.empty, "kidney_genotypes": 0 if r.empty else int(r.iloc[0].kidney_genotypes),
                     "kidney_neoplasia_genotypes": 0 if r.empty else int(r.iloc[0].kidney_neoplasia_genotypes),
                     "top_terms": None if r.empty else r.iloc[0].top_terms, "in_mgi_orthologs": gene in universe}
    summary = {"milestone": "B13-M68", "date": date.today().isoformat(), "atlas": "ccrcc", "preregistered_in": PREREGISTERED,
               "term_rule": {"kidney": c["kidney_term_regex"], "excluded": c["exclude_term_regex"], "neoplasia_within_kidney": c["neoplasia_term_regex"]},
               "terms_selected": {"kidney": len(kidney), "kidney_neoplasia": len(neo), "kidney_neoplasia_names": sorted(voc[list(neo)].tolist())},
               "single_gene_genotypes": int(g.genotype.nunique()), "genes_with_a_human_ortholog": len(universe),
               "genes_with_a_kidney_phenotype": len(hit), "background_rate": round(len(hit) / len(universe), 4),
               "genes_with_kidney_neoplasia_phenotype": int((out.kidney_neoplasia_genotypes > 0).sum()),
               "positive_control": {"genes": ctl, "met": all(v["has_a_kidney_phenotype"] for v in ctl.values())},
               "meaning": "biology and safety evidence about the gene's role in kidney structure and function in the mouse; not evidence that it is a ccRCC target"}
    if write:
        out.to_parquet(PROCESSED / "mouse_kidney.parquet", index=False)
        SUMMARY.parent.mkdir(parents=True, exist_ok=True)
        SUMMARY.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    return summary


def load(store=None) -> int:
    from .graph import V4_BUILD_DATE, GraphStore, evidence_id
    store = store or GraphStore()
    d = pd.read_parquet(PROCESSED / "mouse_kidney.parquet")
    n = 0
    with store.batch():
        store.add_node("DATASET:MGI_KIDNEY", "Dataset", "MGI mouse genotype-phenotype annotations (kidney terms)")
        for r in d.itertuples():
            node = store.resolve(r.gene)
            if not node or node["type"] != "Gene":
                continue
            rec = {"gene": r.gene, "database": "MGI", "kidney_genotypes": r.kidney_genotypes, "kidney_neoplasia_genotypes": r.kidney_neoplasia_genotypes,
                   "top_terms": r.top_terms, "pmids": r.pmids.split(";") if r.pmids else [], "alleles": r.alleles.split(";") if r.alleles else [],
                   "meaning": "kidney phenotype of single-gene mouse models; not evidence that the gene is a ccRCC target"}
            ev = store.add_evidence(evidence_id("mouse_kidney", r.gene), "mouse_kidney", "DATASET:MGI_KIDNEY", V4_BUILD_DATE, **rec)
            store.add_claim(node["id"], "mouse_phenotype_in", "DATASET:MGI_KIDNEY", ev)
            n += 1
    return n


if __name__ == "__main__":
    print(json.dumps(run(), indent=1))
