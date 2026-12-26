"""pathway-mcp: pathway and transcription-factor activity in ccRCC (tumour against normal, CPTAC and TCGA-KIRC) and
ligand-receptor communication between cell groups (single cell, tumour against adjacent normal). Every record carries the
evidence_id to cite. Port of the colitis server (ucatlas.mcp_servers.pathway), reading the records that pathways.py loaded
into the v4 graph; with two cohorts, "replicated" means the same direction in both."""
from __future__ import annotations

from functools import lru_cache

import pandas as pd
from mcp.server.fastmcp import FastMCP

from ..graph import evidence_id
from ..paths import PROCESSED
from .common import canonical_gene, clean, store

mcp = FastMCP("pathway-mcp")


def _rec(ev_id: str) -> dict | None:
    r = store().get_evidence([ev_id])
    if not r:
        return None
    return clean({**{k: v for k, v in r[0].items() if k not in ("source", "retrieved", "date", "type")}, "evidence_id": ev_id})


@mcp.tool()
def pathway_activity(pathway: str | None = None) -> list[dict]:
    """PROGENy pathway activity (Androgen, EGFR, Estrogen, Hypoxia, JAK-STAT, MAPK, NFkB, PI3K, TGFb, TNFa, Trail, VEGF,
    WNT, p53), tumour vs normal in each of two cohorts (CPTAC and TCGA-KIRC: t and BH padj) and the number of cohorts with
    a significant increase or decrease. With two cohorts the strongest statement is "more active in both". It is inferred
    from expression, not measured. Without an argument, all 14 pathways."""
    d = pd.read_parquet(PROCESSED / "pathway_activity.parquet")
    names = [pathway] if pathway else sorted(d["source"].unique())
    return [r for n in names if (r := _rec(evidence_id("pathway_activity", n)))]


@lru_cache(maxsize=1)
def _tf() -> pd.DataFrame:
    d = pd.read_parquet(PROCESSED / "tf_activity.parquet")
    mean_t = d.groupby("source")["t"].mean().rename("mean_t")
    return d.drop_duplicates("source")[["source", "cohorts_up", "cohorts_down"]].merge(mean_t, on="source")


@mcp.tool()
def tf_activity(tf: str) -> dict:
    """Transcription-factor activity (CollecTRI regulons, decoupler ulm) of one TF, tumour vs normal in CPTAC and
    TCGA-KIRC. Activity is inferred from the TF's target genes, not from its own mRNA."""
    g = canonical_gene(tf)
    return _rec(evidence_id("tf_activity", g)) or clean({"tf": g, "message": "no CollecTRI regulon for this TF"})


@mcp.tool()
def top_tfs(direction: str = "up", n: int = 20) -> list[dict]:
    """TFs whose inferred activity changes in the most cohorts (then by mean t), up or down in the tumour."""
    d = _tf()
    up = direction == "up"
    d = d.sort_values(["cohorts_up" if up else "cohorts_down", "mean_t"], ascending=[False, not up]).head(n)
    return [r for s in d["source"] if (r := _rec(evidence_id("tf_activity", s)))]


@lru_cache(maxsize=1)
def _comm() -> pd.DataFrame:
    return pd.read_parquet(PROCESSED / "communication.parquet")


@mcp.tool()
def communication(gene: str, n: int = 10) -> list[dict]:
    """Ligand-receptor pairs that involve a gene (as ligand or receptor subunit) between the cell groups of the ccRCC single
    cell data: sender and receiver groups, score (ligand pseudobulk CPM/100 in the sender x receptor in the receiver) in
    tumour and in adjacent normal, and log2 change. A score is co-expression, not proof of signalling. This layer failed its
    pre-registered control (the known pair VEGFA to KDR, from tumour to endothelial cells, was not among the top pairs):
    read it as unvalidated, report circuits as hypotheses and do not quote the control's numbers."""
    g = canonical_gene(gene)
    c = _comm()
    hit = c[c["ligand"].str.split("_").map(lambda x: g in x) | c["receptor"].str.split("_").map(lambda x: g in x)]
    out = []
    for r in hit.itertuples():
        rec = _rec(evidence_id("communication", r.ligand, r.receptor, r.sender, r.receiver))
        if rec:
            out.append(rec)
            if len(out) >= n:
                break
    return out or clean([{"gene": g, "message": "no ligand-receptor pair with this gene above the expression thresholds"}])


if __name__ == "__main__":
    mcp.run()
