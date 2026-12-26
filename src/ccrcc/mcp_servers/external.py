"""external-mcp: Open Targets, STRING and UniProt (disk-cached), with graph evidence ids when available."""
from __future__ import annotations

import pandas as pd
from mcp.server.fastmcp import FastMCP

from .. import external as ext
from ..config import load
from ..graph import evidence_id
from ..paths import AGENT_CACHE, PROCESSED, RAW
from .common import canonical_gene, clean, existing, store

mcp = FastMCP("external-mcp")
ext.WRITE_ROOT = AGENT_CACHE   # agent lookups never write into the frozen input tree (data/cache)


def _ensembl(symbol: str) -> str | None:
    hg = pd.read_csv(RAW / "hgnc_complete_set.txt", sep="\t", usecols=["symbol", "ensembl_gene_id"], dtype=str)
    m = hg[hg["symbol"] == symbol]["ensembl_gene_id"].dropna()
    return m.iloc[0] if len(m) else None


@mcp.tool()
def open_targets_association(gene: str) -> dict:
    """Open Targets Platform overall association score between a gene and clear cell renal carcinoma
    (MONDO_0005005), its rank among associated targets, and the evidence_id."""
    g = canonical_gene(gene)
    ot = pd.read_parquet(PROCESSED / "external_ot_associations.parquet").reset_index(drop=True)
    sub = ot[ot["symbol"] == g]
    if sub.empty:
        return {"gene": g, "message": f"not among the top {len(ot)} Open Targets associations for ccRCC"}
    r = sub.iloc[0]
    return clean({"gene": g, "score": round(r["score"], 4), "rank": int(sub.index[0]) + 1, "of": len(ot),
                  "evidence_id": existing(evidence_id("open_targets_assoc", r["ensembl"]))})


@mcp.tool()
def open_targets_target(gene: str) -> dict:
    """Open Targets target profile: tractability (small molecule, antibody, PROTAC), known drugs with
    maximum clinical stage, and Reactome pathways. Includes evidence ids for each drug/tractability record."""
    g = canonical_gene(gene)
    ens = _ensembl(g)
    if not ens:
        return {"gene": g, "message": "no Ensembl id"}
    t = ext.ot_target(ens)
    if not t:
        return {"gene": g, "message": "not in Open Targets"}
    t["tractability_evidence_id"] = existing(evidence_id("open_targets_tract", g))
    for d in t["drugs"]:
        d["evidence_id"] = existing(evidence_id("open_targets_drug", d["chembl"], g))
    t["pathways"] = t["pathways"][:15]
    return clean(t)


@mcp.tool()
def string_interactions(gene: str, limit: int = 10) -> list[dict]:
    """High-confidence (score >= 0.7) STRING protein interaction partners for a gene."""
    g = canonical_gene(gene)
    out = ext.string_partners(g, limit=limit)
    for p in out:
        p["evidence_id"] = existing(evidence_id("string", *sorted([g, p["partner"]])))
    return clean(out)


@mcp.tool()
def uniprot_entry(gene: str) -> dict:
    """UniProtKB/Swiss-Prot entry for the human gene: accession, protein name, function, subcellular location."""
    g = canonical_gene(gene)
    u = ext.uniprot(g)
    if not u:
        return {"gene": g, "message": "no reviewed UniProt entry"}
    u["evidence_id"] = existing(evidence_id("uniprot", u["accession"]))
    return clean(u)


@mcp.tool()
def disease_top_targets(n: int = 25) -> list[dict]:
    """Top Open Targets associated targets for ccRCC (MONDO_0005005), with scores."""
    ot = pd.read_parquet(PROCESSED / "external_ot_associations.parquet").head(min(n, 200))
    return clean([{"gene": r.symbol, "score": round(r.score, 4),
                   "evidence_id": existing(evidence_id("open_targets_assoc", r.ensembl))} for r in ot.itertuples()])


# exposure name -> layer of the germline_etiology_mr records (one record per gene and layer, loaded by germline.py)
MR_LAYERS = {"plasma_protein": "plasma", "kidney_tissue_expression": "kidney_tissue_eqtl",
             "kidney_splicing": "kidney_tissue_sqtl", "kidney_transcript_usage": "kidney_tissue_tuqtl",
             "immune_cell_expression": "immune_cell"}


@mcp.tool()
def mendelian_randomization(gene: str) -> dict:
    """Germline Mendelian randomisation of a gene's level on the risk of DEVELOPING ccRCC (outcome GWAS GCST90320058,
    Purdue 2024). It is a separate slot from the tumour: inherited aetiology, not the state of an established,
    VHL-inactivated tumour, and it does not feed the target ranking. Five exposures, each with its own evidence_id and
    each possibly not tested for a gene: plasma_protein (UKB-PPP cis-pQTL), kidney_tissue_expression (kidney-cortex eQTL),
    kidney_splicing (sQTL), kidney_transcript_usage (tuQTL) and immune_cell_expression (circulating immune cells, the
    strongest cell state; not the tumour microenvironment). Each block gives the estimate (log odds of ccRCC per SD of
    the exposure), odds ratio per SD, p, BH q over the genes tested in that layer, the number of instruments, the
    direction and whether the signal colocalises with the kidney cancer GWAS. beta > 0: genetically higher exposure
    raises ccRCC risk. The plasma positive control was not met and a significant estimate without colocalisation may come
    from a neighbouring causal variant: read every result as a lead. Cite the evidence_id."""
    g = canonical_gene(gene)
    out = {"gene": g}
    for name, layer in MR_LAYERS.items():
        eid = evidence_id("germline_etiology_mr", g, layer)
        rec = store().get_evidence([eid])
        out[name] = ({**{k: v for k, v in rec[0].items() if k not in ("source", "retrieved", "date", "type")},
                      "evidence_id": eid} if rec else {"message": "not tested: no instrument for this gene in this exposure"})
    return clean(out)


@mcp.tool()
def mr_hits(layer: str = "plasma", n: int = 25) -> list[dict]:
    """Genes with the strongest germline Mendelian-randomisation evidence for the risk of developing ccRCC in one layer
    (layer: plasma, kidney_tissue_eqtl, kidney_tissue_sqtl, kidney_tissue_tuqtl or immune_cell), ordered by p: odds ratio
    per SD, p, BH q, instruments, direction and colocalisation. Each row carries its evidence_id. Leads, not target
    evidence (see mendelian_randomization)."""
    if layer not in MR_LAYERS.values():
        return clean([{"message": f"layer must be one of {sorted(MR_LAYERS.values())}"}])
    d = pd.read_parquet(PROCESSED / f"germline_mr_{layer}.parquet").sort_values("p").head(max(1, min(n, 100)))
    return clean([{"gene": x.gene, "odds_ratio_per_sd": round(x.or_per_sd, 3), "p": float(f"{x.p:.3g}"), "q": float(f"{x.q:.3g}"),
                   "n_instruments": int(x.n_instruments),
                   "direction": "higher exposure raises ccRCC risk" if x.beta > 0 else "higher exposure lowers ccRCC risk",
                   "colocalises_with_kidney_cancer_gwas": None if pd.isna(x.colocalises) else bool(x.colocalises),
                   "evidence_id": existing(evidence_id("germline_etiology_mr", x.gene, layer))} for x in d.itertuples()])


@mcp.tool()
def mouse_phenotype(gene: str) -> dict:
    """Mouse models (MGI): single-gene genotypes (conditional knockouts included) with a kidney phenotype, and among them kidney tumour
    terms. This is biology and safety evidence about the gene's role in the kidney in the mouse, not evidence that it is a ccRCC target; most
    alleles are loss of function. Cite the evidence_id. No evidence_id means the record is not in the graph (the layer was built but is not
    loaded until the graph is rebuilt), and then the numbers cannot be cited."""
    g = canonical_gene(gene)
    eid = existing(evidence_id("mouse_kidney", g))
    path = PROCESSED / "mouse_kidney.parquet"
    if not path.exists():
        return {"gene": g, "message": "the mouse kidney-phenotype layer has not been built"}
    d = pd.read_parquet(path)
    r = d[d["gene"] == g]
    if r.empty:
        return {"gene": g, "message": "no kidney phenotype recorded in MGI for a single-gene mouse model, which includes genes never tested in the kidney",
                "evidence_id": None}
    r = r.iloc[0]
    out = {"gene": g, "kidney_genotypes": int(r["kidney_genotypes"]), "kidney_neoplasia_genotypes": int(r["kidney_neoplasia_genotypes"]),
           "top_terms": r["top_terms"], "evidence_id": eid}
    if eid is None:
        out["citable"] = False
        out["message"] = "built but not yet loaded into the graph (frozen until the rebuild), so this record has no evidence_id and cannot be cited"
    return clean(out)


if __name__ == "__main__":
    load()
    mcp.run()
