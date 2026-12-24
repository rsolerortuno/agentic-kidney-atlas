"""B14: the ccRCC target lists, with the nine lights and the stability groups of the colitis report.

The rules were written and committed before any list was computed (evals/history.md, "B14 pre-registration: the ccRCC target lists"). Everything comes from tables that already exist in data/processed;
nothing is re-estimated and no weight changes. Output: data/processed/lists_*.parquet and the tracked summary evals/block13/b14_lists_ccrcc.json.
"""
from __future__ import annotations

import json
from datetime import date

import numpy as np
import pandas as pd

from .paths import PROCESSED, ROOT

SUMMARY = ROOT / "evals" / "block13" / "b14_lists_ccrcc.json"
CRITERIA = ["reproducible", "protein", "tissue", "cell", "genetics", "druggable", "safety", "literature", "mouse"]
LABELS = [("reproducible", "Reproducible"), ("protein", "Protein"), ("tissue", "Tissue change"), ("cell", "Cell source"), ("genetics", "Causal genetics"), ("druggable", "Druggable"),
          ("safety", "Safety"), ("literature", "ccRCC literature"), ("mouse", "Mouse kidney")]
ORDER = {"green": 2, "amber": 1, "grey": 0, "red": -1}
SCHEMES = {"base": {}, "without protein": {"drop": ("protein",)}, "without literature": {"drop": ("literature",)}, "without protein and literature": {"drop": ("protein", "literature")},
           "red lights cost 2": {"red": -2}, "unmeasured protein as amber": {"grey_protein": 1}}
TOP = 10
PER_LIST = 5                      # k = 20 over the four lists
SAFE_NTPM, SAFE_NTPM_AMBER = 50.0, 150.0
SOMATIC_MIN_FREQ = 0.05
SPLICING_LAYERS = ("kidney_tissue_sqtl", "kidney_tissue_tuqtl")     # B15: a sentence in the genetics light, never its colour
STAGE_GREEN = {"APPROVAL", "PHASE_4"}
STAGE_AMBER = {"PHASE_3", "PHASE_2_3", "PHASE_2"}

# dominant single-cell group -> (cell system, what to read out)
SYSTEMS = {
    "RCC": ("ccRCC tumour cells (VHL-null 786-O and A498, VHL-wild-type Caki-1)", "proliferation in 3D spheroids, HIF-target expression, survival under hypoxia"),
    "Endothelial": ("primary endothelial cells (HUVEC and tumour-derived endothelium)", "tube formation, migration and sprouting with and without VEGF"),
    "Fibroblast": ("cancer-associated fibroblasts co-cultured with ccRCC cells", "matrix remodelling, cytokine release and tumour-cell growth in the co-culture"),
    "Macrophage": ("monocyte-derived macrophages polarised in tumour-conditioned medium", "polarisation markers, phagocytosis, cytokine release and T-cell suppression"),
    "cDC": ("monocyte-derived dendritic cells", "antigen presentation and T-cell priming"),
    "CD8_T": ("CD8 T cells from tumour-infiltrating lymphocytes or blood, co-cultured with ccRCC cells", "exhaustion markers, cytokine release and tumour-cell killing"),
    "NK": ("NK cells co-cultured with ccRCC cells", "degranulation and tumour-cell killing"),
}


# ---- lights ---------------------------------------------------------------------------------------------------------------------------------------------------
def _num(x):
    return None if x is None or (isinstance(x, float) and np.isnan(x)) else x


def l_reproducible(x: dict) -> tuple[str, str]:
    m, k = int(_num(x.get("cohorts_tested")) or 0), int(_num(x.get("same_direction_sig_as_discovery")) or 0)
    if _num(x.get("tcga_padj")) is not None:
        m += 1
        k += int(x["tcga_padj"] < 0.05 and np.sign(x["tcga_log2fc"]) == np.sign(x["rna_log2fc"]))
    if m < 3:
        return "grey", f"measured in {m} of the 5 cohorts (TCGA-KIRC and four GEO cohorts)"
    light = "green" if k >= 4 and m >= 4 else "amber" if k == 3 else "red"
    return light, f"significant in the direction of the discovery cohort in {k} of the {m} cohorts that measure it"


def l_protein(x: dict) -> tuple[str, str]:
    lfc = _num(x.get("protein_log2fc"))
    if lfc is None:
        return "grey", "protein not quantified in the discovery cohort"
    up = bool(x.get("protein_sig")) and lfc > 0
    conf = _num(x.get("conf_replicates"))
    if not up:
        return "red", f"protein measured, log2FC {lfc:.2f}, not a significant increase"
    if conf is None:
        return "amber", f"protein increase in discovery (log2FC {lfc:.2f}); not measured in the confirmatory cohort"
    return ("green", f"protein increase in discovery (log2FC {lfc:.2f}) and in the confirmatory cohort") if bool(conf) else ("red", f"protein increase in discovery (log2FC {lfc:.2f}) that the confirmatory cohort does not replicate")


def l_tissue(x: dict) -> tuple[str, str]:
    robust, lfc = bool(x.get("purity_robust")), _num(x.get("rna_lfc_at_purity1"))
    if x.get("track") == "immune":
        if robust and lfc is not None and lfc >= 1:
            return "green", f"immune-track gene that also rises at 100 % tumour purity (log2FC {lfc:.2f})"
        return "amber", "immune-cell gene: its rise is immune infiltration by design; judge it on the cell light"
    if bool(x.get("infiltration_driven")):
        return "red", "the rise follows immune infiltration, not the tumour cells"
    if robust and lfc is not None and lfc >= 1:
        return "green", f"purity-robust: log2FC {lfc:.2f} at 100 % tumour purity"
    if lfc is None and not robust:
        return "grey", "no purity estimate"
    return "amber", "not purity-robust or a weak change at 100 % purity: may be stromal or immune signal"


def l_cell(x: dict) -> tuple[str, str]:
    share, grp = _num(x.get("source_share")), x.get("source_group")
    if share is None or not isinstance(grp, str):
        return "grey", "no single-cell data"
    agree = _num(x.get("agree_top"))
    txt = f"{share:.0%} of the gene's tumour single-cell RNA is in {grp} (Li 2022)"
    if share >= 0.5 and agree is not None and bool(agree):
        return "green", txt + "; the same group dominates in Zhang 2021"
    if share < 0.3:
        return "red", txt
    return "amber", txt + ("; a different group dominates in Zhang 2021" if agree is not None and not bool(agree) else "; not confirmed in Zhang 2021")


def _splicing_note(x: dict) -> str:
    """B15: a splicing estimate at q < 0.05 is written in the text of the light, never in its colour (the sign of a splicing exposure does not say whether inhibiting the gene helps)."""
    q = _num(x.get("spl_q"))
    if q is None or q >= 0.05:
        return ""
    co = "colocalises" if bool(_num(x.get("spl_coloc"))) else "no colocalisation"
    return (f"splicing estimate ({x['spl_layer']}): OR {x['spl_or']:.2f} per SD, q {q:.1e}, {co}; the direction of a splicing exposure is not read as inhibition, "
            "so it does not set the colour")


def mr_direction(layer: str, odds: float) -> str:
    """The direction of an MR estimate; a splicing exposure has none that can be read as inhibition (B15)."""
    if layer in SPLICING_LAYERS:
        return "splicing estimate: direction not interpretable"
    return "a higher level raises ccRCC risk" if odds > 1 else "a higher level lowers ccRCC risk"


def l_genetics(x: dict) -> tuple[str, str]:
    found = []                                                     # (light, detail)
    q = _num(x.get("mr_q"))
    if q is not None and x.get("mr_layer") not in SPLICING_LAYERS:  # B15: a splicing layer never sets the colour
        if q < 0.05 and bool(x.get("mr_coloc")):
            up = x["mr_or"] > 1
            found.append(("green" if up else "red", f"germline MR ({x['mr_layer']}): OR {x['mr_or']:.2f} per SD, q {q:.1e}, colocalises; "
                          + ("a higher level raises ccRCC risk" if up else "a higher level lowers ccRCC risk")))
        elif q < 0.05:
            found.append(("amber", f"germline MR ({x['mr_layer']}): q {q:.1e}, no colocalisation"))
        else:
            found.append(("amber", f"germline MR tested without effect in {x.get('mr_tested') or 'the layers read'} (scores 0)"))
    og = _num(x.get("ot_genetic"))
    if og is not None and og > 0:
        found.append(("green" if og >= 0.5 else "amber", f"Open Targets germline association {og:.2f}"))
    mp, mf = _num(x.get("mut_padj")), _num(x.get("mut_freq"))
    if mp is not None and mp < 0.05 and mf is not None and mf >= SOMATIC_MIN_FREQ:
        found.append(("green", f"recurrent somatic mutation in {mf:.0%} of tumours (q {mp:.1e})"))
    note = _splicing_note(x)
    for want in ("green", "red", "amber"):
        hit = [d for light, d in found if light == want]
        if hit:
            return want, "; ".join(hit + ([note] if note else []))
    return "grey", "no genetic instrument (plasma, kidney tissue, immune cells), no Open Targets association and no recurrent mutation" + (f"; {note}" if note else "")


def l_druggable(x: dict) -> tuple[str, str]:
    core = bool(x.get("druggable_core"))
    route = x.get("surface_call") in ("surface", "secreted")
    chem = x.get("chemical_matter") not in (None, "none")
    parts = [f"tractable by {x.get('modalities') or 'no predicted modality'}", f"product {x.get('surface_call')}", f"chemical matter: {x.get('chemical_matter')}"]
    light = "green" if core and (route or chem) else "amber" if core or route or chem else "red"
    return light, "; ".join(parts)


def l_inhibitor(x: dict) -> tuple[str, str]:
    s = x.get("max_drug_stage")
    light = "green" if s in STAGE_GREEN else "amber" if s in STAGE_AMBER else "red"
    return light, f"drug stage {s} ({x.get('clinical_drugs')}); not tried in ccRCC"


def l_safety(x: dict) -> tuple[str, str]:
    v = _num(x.get("vital_max_ntpm"))
    enr = bool(_num(x.get("vital_protein_enriched")) or False)
    if v is None:
        return "grey", "no vital-organ expression data"
    where = f"{v:.0f} nTPM in {x.get('vital_max_tissue')}" + ("; protein tissue-enriched in a vital organ" if enr else "")
    if v > SAFE_NTPM_AMBER or (enr and v > SAFE_NTPM):
        return "red", where
    if v <= SAFE_NTPM and not enr:
        return "green", where
    return "amber", where


def l_literature(x: dict) -> tuple[str, str]:
    n, papers = int(_num(x.get("n_literature")) or 0), int(_num(x.get("ccrcc_papers")) or 0)
    if n > 0:
        return "green", f"{n} verbatim-validated ccRCC relations; {papers} ccRCC papers"
    return ("amber", f"{papers} ccRCC papers, no validated relation") if papers > 0 else ("grey", "no ccRCC paper")


def l_mouse(x: dict) -> tuple[str, str]:
    g, n = _num(x.get("kidney_genotypes")), _num(x.get("kidney_neoplasia_genotypes"))
    if not g:
        return "grey", "no kidney phenotype in single-gene mouse models"
    return ("amber", f"{int(n)} kidney-neoplasia genotype(s) of {int(g)}") if n else ("green", f"{int(g)} kidney-phenotype genotype(s), no neoplasia")


LIGHTS = {"reproducible": l_reproducible, "protein": l_protein, "tissue": l_tissue, "cell": l_cell, "genetics": l_genetics, "druggable": l_druggable, "safety": l_safety,
          "literature": l_literature, "mouse": l_mouse}


def lights(x: dict, repurposing: bool = False) -> dict[str, tuple[str, str]]:
    out = {k: f(x) for k, f in LIGHTS.items()}
    if repurposing:
        out["druggable"] = l_inhibitor(x)
    return out


def points(c: dict, drop: tuple = (), red: int = -1, grey_protein: int = 0) -> int:
    pts = 0
    for k in CRITERIA[:-1]:                                        # the mouse light is not scored
        if k in drop:
            continue
        v = c[k][0]
        if k == "genetics" and v == "amber":
            continue                                               # a null genetic test scores 0
        if k == "protein" and v == "grey":
            pts += grey_protein
            continue
        pts += red if v == "red" else ORDER[v]
    return pts


def rank(rows: list[dict]) -> pd.DataFrame:
    out = pd.DataFrame(rows)
    crit = [json.loads(c) for c in out.criteria]
    ranks = {}
    for name, kw in SCHEMES.items():
        ranks[name] = pd.Series([points(c, **kw) for c in crit]).rank(ascending=False, method="min")     # ties share the better position
    R = pd.DataFrame(ranks)
    out["stability"] = (R <= TOP).sum(axis=1).astype(int)
    out["best_rank"], out["worst_rank"] = R.min(axis=1).astype(int), R.max(axis=1).astype(int)
    out["group"] = np.where(out.stability == len(SCHEMES), "A", np.where(out.stability > 0, "B", "C"))
    out = out.sort_values(["stability", "score", "greens", "rna_log2fc"], ascending=False).reset_index(drop=True)
    out["rank"] = np.arange(1, len(out) + 1)
    return out


def experiment(x: dict, repurposing: bool = False) -> str:
    grp = x.get("source_group")
    name, read = SYSTEMS.get(grp, ("the cell type that makes the gene", "the read-outs of its function"))
    share = _num(x.get("source_share"))
    where = f"{name}, {share:.0%} of its RNA are in {grp}" if share is not None and grp in SYSTEMS else name
    route = "an antibody" if x.get("surface_call") in ("surface", "secreted") else "a small-molecule probe or knock-down"
    if repurposing:
        names = [n.strip().title() for n in str(x.get("clinical_drugs") or "").split(";") if n.strip()]
        drug = ", ".join(names[:3]) + (f" and {len(names) - 3} more" if len(names) > 3 else "") if names else "the existing drug"
        return (f"Test {drug} in the cell system that makes the gene [{where}]; read-outs: {read}. Then in patient-derived tumour slices, "
                "and compare its dose with the one used in its approved or trial indication.")
    return f"Block the gene with {route} in the cell system that makes it [{where}]; read-outs: {read}. Confirm in patient-derived tumour slices."


# ---- inputs ---------------------------------------------------------------------------------------------------------------------------------------------------
def best_mr(which: str = "all") -> pd.DataFrame:
    """One row per gene: the strongest germline MR estimate (colocalising and significant first, then smallest q).

    which = "all": the five aetiology layers (the genetics-first list, whose rule of B14 is unchanged); "directional": without the two splicing layers (the colour of the
    genetics light, B15); "splicing": only the two splicing layers (the sentence in the light). `mr_tested` lists the layers in which the gene was tested, in that selection."""
    frames = []
    for f in sorted(PROCESSED.glob("germline_mr_*.parquet")):
        if f.stem.endswith("_instruments"):
            continue
        t = pd.read_parquet(f, columns=["gene", "or_per_sd", "q", "colocalises", "layer", "lead_instrument"])
        t["colocalises"] = t["colocalises"].fillna(False).astype(bool)
        frames.append(t)
    cols = ["mr_or", "mr_q", "mr_coloc", "mr_layer", "mr_lead", "mr_tested"]
    if which not in ("all", "directional", "splicing"):
        raise ValueError(f"which must be all, directional or splicing, not {which!r}")
    if not frames:
        return pd.DataFrame(columns=["gene"] + cols).set_index("gene")
    t = pd.concat(frames)
    if which == "directional":
        t = t[~t.layer.isin(SPLICING_LAYERS)]
    elif which == "splicing":
        t = t[t.layer.isin(SPLICING_LAYERS)]
    tested = t.groupby("gene").layer.agg(lambda s: ", ".join(sorted(set(s)))).rename("mr_tested")
    t["sig_coloc"] = (t.q < 0.05) & t.colocalises
    t["sig"] = t.q < 0.05
    t = t.sort_values(["sig_coloc", "sig", "q"], ascending=[False, False, True]).drop_duplicates("gene").merge(tested, left_on="gene", right_index=True)
    return t.rename(columns={"or_per_sd": "mr_or", "q": "mr_q", "colocalises": "mr_coloc", "layer": "mr_layer", "lead_instrument": "mr_lead"}).set_index("gene")[cols]


def inputs() -> tuple[pd.DataFrame, pd.DataFrame]:
    """The candidate table with every column a light reads, and the convergence table (ranks)."""
    from . import integrate
    conv = integrate.compute("v3")
    from .config import load
    sw = load()["convergence"]["stream_weights"]
    conv["score_data_only"] = conv["score"] - conv["c_literature"] * sw["literature"] - conv["c_tractability"] * sw["tractability"]
    conv["rank_convergence"] = conv["score"].rank(ascending=False, method="first").astype(int)
    conv["rank_data_only"] = conv["score_data_only"].rank(ascending=False, method="first").astype(int)
    d = pd.read_parquet(PROCESSED / "discovery_candidates.parquet")
    rep = pd.read_parquet(PROCESSED / "replication_multi.parquet")[["gene", "cohorts_tested", "same_direction_sig_as_discovery"]]
    cp = pd.read_parquet(PROCESSED / "confirmatory_protein.parquet")[["gene", "replicates"]].rename(columns={"replicates": "conf_replicates"})
    sc = pd.read_parquet(PROCESSED / "sc_replication.parquet")[["gene", "agree_top"]]
    mut = pd.read_parquet(PROCESSED / "layer_mutations.parquet")[["gene", "padj", "freq"]].rename(columns={"padj": "mut_padj", "freq": "mut_freq"})
    mouse = pd.read_parquet(PROCESSED / "mouse_kidney.parquet")[["gene", "kidney_genotypes", "kidney_neoplasia_genotypes"]]
    for t in (rep, cp, sc, mut, mouse):
        d = d.merge(t.drop_duplicates("gene"), on="gene", how="left")
    d = d.merge(best_mr("directional").reset_index(), on="gene", how="left")                 # the colour of the genetics light: no splicing layer (B15)
    spl = best_mr("splicing").rename(columns={"mr_or": "spl_or", "mr_q": "spl_q", "mr_coloc": "spl_coloc", "mr_layer": "spl_layer"}).reset_index()
    d = d.merge(spl[["gene", "spl_or", "spl_q", "spl_coloc", "spl_layer"]], on="gene", how="left")     # the sentence about splicing
    d = d.merge(conv[["gene", "n_literature", "rank_convergence", "rank_data_only"]], on="gene", how="left")
    return d, conv


def _row(x: pd.Series, repurposing: bool = False) -> dict:
    c = lights(x.to_dict(), repurposing)
    pts = points(c)
    return {"gene": x["gene"], "track": x["track"], "cell_family": x.get("source_group"), "rna_log2fc": float(x["rna_log2fc"]), "protein_log2fc": _num(x.get("protein_log2fc")),
            "ccrcc_papers": int(x["ccrcc_papers"]), "status": x["status"], "rank_convergence": _num(x.get("rank_convergence")), "drugs": x.get("clinical_drugs") or "", "drug_stage": _num(x.get("max_drug_stage")),
            "criteria": json.dumps({k: list(v) for k, v in c.items()}), "score": pts, "greens": sum(v[0] == "green" for v in c.values()), "experiment": experiment(x.to_dict(), repurposing)}


def lists(d: pd.DataFrame, conv: pd.DataFrame) -> dict[str, pd.DataFrame]:
    from .outcomes import clinical_targets
    clin = clinical_targets()
    in_trial = set(clin["gene"])
    top100 = set(conv.sort_values("score", ascending=False).head(100)["gene"])
    out = {}
    first = d[d.status == "first-in-class opportunity"]
    out["first"] = rank([_row(x) for _, x in first.iterrows()])
    known = d[(d.status == "under-studied vs. established") & d.gene.isin(top100) & d.druggable_core]
    out["known"] = rank([_row(x) for _, x in known.iterrows()])
    rep = d[(d.status == "has clinical drug (repurposing)") & ~d.gene.isin(in_trial)]
    out["repurposing"] = rank([_row(x, repurposing=True) for _, x in rep.iterrows()])
    out["clinical"] = clinical_table(clin, d, conv)
    out["genetic"] = genetic_table(d)
    return out


def clinical_table(clin: pd.DataFrame, d: pd.DataFrame, conv: pd.DataFrame) -> pd.DataFrame:
    c = clin.merge(conv[["gene", "score", "rank_convergence", "rank_data_only", "rna_log2fc", "rna_sig", "protein_log2fc", "protein_sig"]], on="gene", how="left")
    c["omics_up"] = (c.rna_sig.fillna(False) & (c.rna_log2fc > 0)) | (c.protein_sig.fillna(False) & (c.protein_log2fc > 0))
    c["first_trial"] = c["first_trial"].astype(str)
    return c.sort_values("score", ascending=False).reset_index(drop=True)


def genetic_table(d: pd.DataFrame) -> pd.DataFrame:
    """Genes with a colocalising germline MR estimate (aetiology slot, never a target claim) and, as context, the somatic drivers."""
    mr = best_mr().reset_index()
    mr = mr[(mr.mr_q < 0.05)]
    from .qtl_loci import chain_windows
    window = {}
    for w in chain_windows(mr.rename(columns={"mr_lead": "lead_instrument"})):
        for g in w["genes"]:
            window[g] = f"chr{w['chrom']}:{w['start'] / 1e6:.2f}-{w['end'] / 1e6:.2f} Mb"
    rows = []
    rep = pd.read_parquet(PROCESSED / "replication_multi.parquet").set_index("gene")
    mut = pd.read_parquet(PROCESSED / "layer_mutations.parquet").set_index("gene")
    disc = d.set_index("gene")
    for x in mr.itertuples():
        up_rep = x.gene in disc.index and bool(disc.at[x.gene, "replicated"]) and disc.at[x.gene, "rna_log2fc"] > 0
        tier = ("A" if x.mr_coloc and up_rep else "B" if x.mr_coloc else "C")
        rows.append({"gene": x.gene, "kind": "germline MR", "tier": tier, "layer": x.mr_layer, "or_per_sd": float(x.mr_or), "q": float(x.mr_q), "colocalises": bool(x.mr_coloc),
                     "direction": mr_direction(x.mr_layer, x.mr_or), "tumour_replicated_increase": bool(up_rep),
                     "window": window.get(x.gene)})
    drivers = mut[(mut.padj < 0.05) & (mut.freq >= SOMATIC_MIN_FREQ)].sort_values("freq", ascending=False)
    for g, r in drivers.iterrows():
        rows.append({"gene": g, "kind": "somatic driver", "tier": "C", "layer": "CPTAC + TCGA-KIRC", "or_per_sd": None, "q": float(r.padj), "colocalises": None, "direction": f"mutated in {r.freq:.0%} of tumours", "tumour_replicated_increase": None, "window": None})
    return order_genetic(pd.DataFrame(rows))


def order_genetic(t: pd.DataFrame) -> pd.DataFrame:
    """Tier, kind, then q. Genes of one locus share their instrument, so they can tie on tier and q (PMF1 and its read-through PMF1-BGLAP do): a plain symbol then goes before a
    hyphenated one and the rest is alphabetical, so that the representative of a window is not a read-through transcript and the order does not depend on chance (B15)."""
    return t.assign(_hyphen=t["gene"].str.contains("-")).sort_values(["tier", "kind", "q", "_hyphen", "gene"], kind="stable").drop(columns="_hyphen").reset_index(drop=True)


def calibration(d: pd.DataFrame, ls: dict[str, pd.DataFrame]) -> dict:
    """The same lights on the ccRCC clinical targets that are in the candidate table: share of green lights, first-in-class genes against clinical targets."""
    from .outcomes import clinical_targets
    clin = d[d.gene.isin(set(clinical_targets()["gene"]))]
    rows = [_row(x) for _, x in clin.iterrows()]
    crit = [json.loads(r["criteria"]) for r in rows]
    first = [json.loads(c) for c in ls["first"].criteria]
    share = lambda cs: {k: round(float(np.mean([c[k][0] == "green" for c in cs])), 3) if cs else None for k in CRITERIA}
    return {"clinical_targets_in_the_table": [{"gene": r["gene"], "score": r["score"]} for r in sorted(rows, key=lambda r: -r["score"])],
            "green_share_first_in_class": share(first), "green_share_clinical_targets": share(crit),
            "median_points_first_in_class": float(np.median(ls["first"].score)) if len(ls["first"]) else None,
            "median_points_clinical_targets": float(np.median([r["score"] for r in rows])) if rows else None}


def decision_pool(ls: dict[str, pd.DataFrame]) -> dict[str, list[dict]]:
    """Five genes per list from group A, filled from group B, chosen by the rule (stability, then score); not by a language model."""
    pool = {}
    for key in ("first", "known", "repurposing"):
        t = ls[key]
        chosen = t[t.group == "A"].head(PER_LIST)
        if len(chosen) < PER_LIST:
            chosen = pd.concat([chosen, t[t.group == "B"].head(PER_LIST - len(chosen))])
        pool[key] = [{"gene": r.gene, "group": r.group, "from_group_b": r.group == "B"} for r in chosen.itertuples()]
    g = ls["genetic"]
    gm = g[g.kind == "germline MR"]
    chosen, seen = [], set()
    for r in gm.itertuples():                                      # one gene per 1 Mb window: genes of one locus are not independent findings
        if r.window in seen:
            continue
        seen.add(r.window)
        chosen.append({"gene": r.gene, "group": r.tier, "from_group_b": False})
        if len(chosen) == PER_LIST:
            break
    pool["genetic"] = chosen
    return pool


def build(write: bool = True) -> dict:
    d, conv = inputs()
    ls = lists(d, conv)
    pool = decision_pool(ls)
    summary = {"milestone": "B14", "date": date.today().isoformat(), "atlas": "ccrcc", "preregistered_in": "evals/history.md, commit 469369c, before any list was computed",
               "pool": int(len(d)), "per_list": PER_LIST, "decision_pool_size": sum(len(v) for v in pool.values()), "lists": {}}
    for k, t in ls.items():
        e = {"genes": int(len(t))}
        if "group" in t:
            e["groups"] = {g: int((t.group == g).sum()) for g in "ABC"}
            crit = [json.loads(c) for c in t.criteria]
            e["lights"] = {c: {l: int(sum(x[c][0] == l for x in crit)) for l in ("green", "amber", "red", "grey")} for c in CRITERIA}
        if k == "clinical":
            e["approved"] = int(t.approved.sum()); e["with_omics_increase"] = int(t.omics_up.sum())
        if k == "genetic":
            e["tiers"] = {g: int((t.tier == g).sum()) for g in "ABC"}; e["germline_mr"] = int((t.kind == "germline MR").sum()); e["somatic_drivers"] = int((t.kind == "somatic driver").sum())
        summary["lists"][k] = e
    summary["decision_pool"] = {k: [x["gene"] for x in v] for k, v in pool.items()}
    summary["calibration"] = calibration(d, ls)
    if write:
        for k, t in ls.items():
            t.to_parquet(PROCESSED / f"lists_{k}.parquet", index=False)
        (PROCESSED / "lists_pool.json").write_text(json.dumps(pool, indent=1), encoding="utf-8")
        SUMMARY.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8", newline="\n")
    return summary


if __name__ == "__main__":
    print(json.dumps(build(), indent=1))
