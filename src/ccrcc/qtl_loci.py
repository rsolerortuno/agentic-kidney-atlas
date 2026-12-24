"""B13 post-hoc context for the QTL Mendelian-randomisation layers: how many genomic windows do the significant or colocalising genes stand for?

Genes in one locus share their variants, so a count of genes overstates the number of independent findings (a colocalising gene is not proof that it is the causal gene of its locus).
This is descriptive and was NOT pre-registered; it is written to its own file and never mixed with the pre-registered results. Variant ids are the Open Targets ones
(chromosome_position_ref_alt, GRCh38). Byte-identical in both atlases.
"""
from __future__ import annotations

import re

import pandas as pd

WINDOW_BP = 1_000_000
_VARIANT = re.compile(r"^([0-9XYM]+)_(\d+)_")


def _chrom_key(c: str) -> tuple[int, str]:
    return (int(c), "") if c.isdigit() else (99, c)


def chain_windows(table: pd.DataFrame, window_bp: int = WINDOW_BP) -> list[dict]:
    """Chain the lead variants of the genes of `table` (columns gene, lead_instrument) into windows: a variant joins the previous window when it is on the same chromosome and
    less than `window_bp` from the previous variant. Genes without a parsable lead variant are left out and counted by the caller."""
    rows = []
    for g, v in zip(table["gene"], table["lead_instrument"]):
        m = _VARIANT.match(str(v))
        if m:
            rows.append((_chrom_key(m.group(1)), m.group(1), int(m.group(2)), g))
    rows.sort()
    out: list[dict] = []
    for key, chrom, pos, gene in rows:
        if out and out[-1]["chrom"] == chrom and pos - out[-1]["end"] < window_bp:
            out[-1]["end"] = pos
            out[-1]["genes"].append(gene)
        else:
            out.append({"chrom": chrom, "start": pos, "end": pos, "genes": [gene]})
    return out


def _label(w: dict) -> str:
    return f"chr{w['chrom']}:{w['start'] / 1e6:.2f}-{w['end'] / 1e6:.2f} Mb"


def layer_context(table: pd.DataFrame, q_thr: float = 0.05, top: int = 3) -> dict:
    sig = table[table["q"] < q_thr]
    col = sig[sig["colocalises"].fillna(False).astype(bool)] if "colocalises" in sig else sig.iloc[0:0]
    out = {"genes_tested": int(len(table)), "significant_q05": int(len(sig)), "colocalising": int(len(col))}
    for name, sub in (("significant", sig), ("colocalising", col)):
        w = chain_windows(sub)
        out[f"{name}_windows_1mb"] = len(w)
        out[f"{name}_without_parsable_variant"] = int(len(sub) - sum(len(x["genes"]) for x in w))
        out[f"{name}_largest_windows"] = [{"window": _label(x), "n_genes": len(x["genes"]), "genes": sorted(x["genes"])[:12]}
                                          for x in sorted(w, key=lambda x: -len(x["genes"]))[:top] if len(x["genes"]) > 1]
    return out
