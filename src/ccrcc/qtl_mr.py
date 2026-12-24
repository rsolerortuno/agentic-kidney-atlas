"""B13-M64/M65: one Mendelian-randomisation engine for plasma pQTL and tissue / cell eQTL, sQTL and tuQTL.

Generalises ucatlas.mr (plasma pQTL, UC) and ucatlas.mr_colon (gut eQTL, UC) so that the colitis and ccRCC atlases run the
same code. This file is byte-identical in both repositories; everything that is specific to a disease (outcome GWAS, layers,
controls) lives in config.yaml under `qtl_mr`. The v3 modules are untouched and this engine reproduces their estimates
(tests/test_qtl_mr.py, regression run recorded in evals/block13/).

Design, as in mr.py: Open Targets 26.09 fine-mapped cis credible sets (lead variant, p < 5e-8, MHC and palindromic variants
out; a tag of the same 95 % credible set when the lead is not in the outcome GWAS), Wald ratio or fixed-effect IVW, first-order
standard error, effects per SD of the exposure.  Layers differ only in which studies they select and how a gene is summarised:
  protein  one study per gene (most instruments, then strongest); Benjamini-Hochberg across genes
  tissue   as protein (a gene measured in several studies keeps the one with the most instruments)
  cell     strongest cell type with a Bonferroni factor for the number of cell types tested, then Benjamini-Hochberg
The exposure kind (eQTL, sQTL, tuQTL, pQTL, single-cell) is a property of the selected studies, not of the code.
"""
from __future__ import annotations

import gzip
import io
import json
import re
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

from . import config as _config
from .paths import PROCESSED, RAW, ROOT

COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}
COLS = ["studyLocusId", "studyId", "variantId", "chromosome", "position", "beta", "zScore", "pValueMantissa",
        "pValueExponent", "isTransQtl", "locus"]
COLOC_Q = """query($id:String!){ credibleSet(studyLocusId:$id){ colocalisation(studyTypes:[gwas], page:{index:0,size:500}){
  rows{ h4 clpp colocalisationMethod otherStudyLocus{ studyLocusId study{ id traitFromSource diseases{ id name } } } } } } }"""


def cfg() -> dict:
    return _config.load()["qtl_mr"]


# ---------------------------------------------------------------- studies
def _hgnc_ensembl() -> dict[str, str]:
    hg = pd.read_csv(RAW / "hgnc_complete_set.txt", sep="\t", usecols=["symbol", "ensembl_gene_id"], dtype=str).dropna()
    return dict(zip(hg["ensembl_gene_id"], hg["symbol"]))


def select_studies(selectors: list[dict], st: pd.DataFrame | None = None, symbols: dict | None = None) -> pd.DataFrame:
    """Studies of the Open Targets study table that match any selector. A selector may give `project`, `study_type`,
    `biosample` (list of UBERON ids), `id_prefix` and either `biosample_names` (id -> readable name) or `label_regex`
    (a group of the study id, used for cell types)."""
    if st is None:
        st = pd.read_parquet(RAW / "extra" / "ot_study.parquet", columns=["studyId", "projectId", "studyType", "biosampleId", "geneId", "nSamples"])
    symbols = _hgnc_ensembl() if symbols is None else symbols
    parts = []
    for sel in selectors:
        m = pd.Series(True, index=st.index)
        if "project" in sel:
            m &= st["projectId"] == sel["project"]
        if "study_type" in sel:
            m &= st["studyType"] == sel["study_type"]
        if "biosample" in sel:
            m &= st["biosampleId"].isin(sel["biosample"])
        if "id_prefix" in sel:
            m &= st["studyId"].str.startswith(sel["id_prefix"])
        s = st[m].copy()
        if "label_regex" in sel:
            s["label"] = s["studyId"].str.extract(sel["label_regex"], expand=False)
        else:
            names = sel.get("biosample_names", {})
            s["label"] = s["projectId"].str.replace("-v10", "", regex=False) + " " + s["biosampleId"].map(names).astype(object).fillna("")
            s["label"] = s["label"].str.strip()
        parts.append(s)
    s = pd.concat(parts, ignore_index=True).drop_duplicates("studyId")
    s["gene"] = s["geneId"].map(symbols)
    return s.dropna(subset=["gene"]).reset_index(drop=True)


# ---------------------------------------------------------------- credible-set extract (streamed once)
def _parts(ot: str, dataset: str) -> list[str]:
    import requests
    html = requests.get(f"{ot}/{dataset}/", timeout=60).text
    return sorted(set(re.findall(r'href="(part-[^"]+\.parquet)"', html)))


def filter_part_bytes(data: bytes, ids, p_instrument: float) -> pd.DataFrame:
    """Keep the credible sets of the wanted studies with p < p_instrument; the locus column is reduced to the 95 % credible set."""
    import pyarrow as pa
    import pyarrow.compute as pc
    import pyarrow.parquet as pq
    tab = pq.read_table(io.BytesIO(data), columns=COLS)
    tab = tab.filter(pc.is_in(tab["studyId"], value_set=pa.array(sorted(ids))))
    t = tab.to_pandas()
    t = t[t["pValueMantissa"].astype(float) * 10.0 ** t["pValueExponent"].astype(float) < p_instrument]
    t["locus"] = t["locus"].map(lambda xs: json.dumps(
        [[x["variantId"], round(float(x["posteriorProbability"] or 0), 4), x["beta"]]
         for x in (xs if xs is not None else []) if x["is95CredibleSet"] and x["beta"] is not None]))
    return t


def download_extracts(layers: list[str] | None = None, workers: int = 3, c: dict | None = None) -> dict:
    """One pass over the Open Targets credible_set parts, writing every missing extract of the requested layers (resumable,
    parts cached). Extracts that already exist are not recomputed. Manifest entries (URL, UTC date, sha256, bytes) go to
    data/raw/manifest.json."""
    import hashlib
    import requests
    from concurrent.futures import ThreadPoolExecutor
    c = c or cfg()
    layers = layers or list(c["layers"])
    want: dict[str, set[str]] = {}
    for name in layers:
        spec = c["layers"][name]
        out = RAW / spec["extract"]
        if not out.exists():
            want.setdefault(spec["extract"], set()).update(select_studies(spec["select"])["studyId"])
    if not want:
        return {"extracts_written": 0}
    ids_all = set().union(*want.values())
    parts = _parts(c["open_targets"], "credible_set")
    cache = RAW / "extra" / "_qtl_mr_parts"
    cache.mkdir(parents=True, exist_ok=True)

    def one(name: str) -> pd.DataFrame:
        f = cache / name
        if f.exists():
            return pd.read_parquet(f)
        r = requests.get(f"{c['open_targets']}/credible_set/{name}", timeout=900)
        r.raise_for_status()
        t = filter_part_bytes(r.content, ids_all, c["p_instrument"])
        t.to_parquet(f, index=False)
        return t

    with ThreadPoolExecutor(workers) as ex:
        keep = list(ex.map(one, parts))
    allrows = pd.concat(keep, ignore_index=True)
    mpath = RAW / "manifest.json"
    manifest = json.loads(mpath.read_text(encoding="utf-8"))
    for rel, ids in want.items():
        out = RAW / rel
        d = allrows[allrows["studyId"].isin(ids)].sort_values("studyLocusId").reset_index(drop=True)
        d.to_parquet(out, index=False)
        manifest[rel] = {"url": f"{c['open_targets']}/credible_set/ ({len(parts)} parts, filtered to {len(ids)} studies, p < {c['p_instrument']})",
                         "retrieved_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
                         "sha256": hashlib.sha256(out.read_bytes()).hexdigest(), "bytes": out.stat().st_size}
    mpath.write_text(json.dumps(manifest, indent=1, sort_keys=True), encoding="utf-8")
    import shutil
    shutil.rmtree(cache, ignore_errors=True)
    return {"extracts_written": len(want), "parts": len(parts), "rows": int(len(allrows))}


# ---------------------------------------------------------------- outcome GWAS
def _palindromic(a: str, b: str) -> bool:
    return COMP.get(a) == b


def variant_keys(cs: pd.DataFrame) -> set[str]:
    keys = set(cs["variantId"])
    for s in cs["locus"]:
        keys.update(v for v, _, _ in json.loads(s))
    return keys


def read_outcome(path: Path, fmt: str, keys: set[str]) -> pd.DataFrame:
    """Outcome rows for the instrument positions (chr_pos_ref_alt keys, either allele order)."""
    want = {tuple(k.split("_")[:2]) for k in keys}
    if fmt == "gwas_ssf":
        cols = {"chrom": "chromosome", "pos": "base_pair_location", "effect": "effect_allele", "other": "other_allele",
                "beta": "beta", "se": "standard_error", "p": "p_value", "rsid": "rsid"}
    elif fmt == "gwas_catalog_harmonised":
        cols = {"chrom": "hm_chrom", "pos": "hm_pos", "effect": "hm_effect_allele", "other": "hm_other_allele",
                "beta": "hm_beta", "se": "standard_error", "p": "p_value", "rsid": "hm_rsid"}
    else:
        raise ValueError(f"unknown outcome format {fmt}")
    rows = []
    with gzip.open(path, "rt") as f:
        header = f.readline().rstrip("\n").split("\t")
        ix = {h: i for i, h in enumerate(header)}
        need = {k: ix.get(v) for k, v in cols.items()}
        for line in f:
            x = line.rstrip("\n").split("\t")
            if (x[need["chrom"]], x[need["pos"]]) in want:
                rows.append({k: (x[i] if i is not None else "") for k, i in need.items()})
    g = pd.DataFrame(rows)
    for c in ("beta", "se", "p"):
        g[c] = pd.to_numeric(g[c], errors="coerce")
    return g.dropna(subset=["beta", "se"])


# ---------------------------------------------------------------- instruments, harmonisation, estimate
def instruments(extract: pd.DataFrame, st: pd.DataFrame, p_instrument: float, mhc: list, z_from_p: bool) -> pd.DataFrame:
    cs = extract.copy()
    cs["p"] = cs["pValueMantissa"].astype(float) * 10.0 ** cs["pValueExponent"].astype(float)
    cs = cs[(~cs["isTransQtl"].fillna(False)) & (cs["p"] < p_instrument)].copy()
    s = st.set_index("studyId")
    cs = cs[cs["studyId"].isin(s.index)]
    cs["gene"] = cs["studyId"].map(s["gene"])
    if z_from_p:      # eQTL credible sets carry no z-score: |z| from the p-value (mantissa and exponent, so no underflow)
        from scipy.special import ndtri_exp
        logp = np.log(cs["pValueMantissa"].astype(float)) + cs["pValueExponent"].astype(float) * np.log(10)
        cs["zScore"] = cs["zScore"].fillna(pd.Series(-ndtri_exp(logp - np.log(2)), index=cs.index))
    cs = cs.dropna(subset=["gene", "beta", "zScore"])
    cs = cs[cs["zScore"] != 0]
    cs["se"] = (cs["beta"] / cs["zScore"]).abs()
    on_mhc = (cs["chromosome"] == mhc[0]) & cs["position"].between(mhc[1], mhc[2])
    return cs[~on_mhc]


def _lookup(gw: dict, vid: str):
    """Outcome effect of the variant's ALT allele (Open Targets variant ids are chr_pos_ref_alt, beta for alt)."""
    c, p, ref, alt = vid.split("_")
    for r in gw.get((c, p), []):
        if r["effect"] == alt and r["other"] == ref:
            return r["beta"], r["se"], r["p"], r["rsid"]
        if r["effect"] == ref and r["other"] == alt:
            return -r["beta"], r["se"], r["p"], r["rsid"]
    return None


def harmonise(cs: pd.DataFrame, g: pd.DataFrame) -> pd.DataFrame:
    gw: dict = {}
    for r in g.to_dict("records"):
        gw.setdefault((r["chrom"], r["pos"]), []).append(r)
    rows = []
    for r in cs.itertuples():
        c, p, ref, alt = r.variantId.split("_")
        if len(ref) != 1 or len(alt) != 1 or _palindromic(ref, alt):
            continue
        used, hit, b_exp, pp = r.variantId, _lookup(gw, r.variantId), r.beta, None
        if hit is None:  # another variant of the same 95 % credible set, with its own exposure effect (same allele order)
            for tag, t_pp, t_beta in sorted(json.loads(r.locus), key=lambda x: -x[1]):
                tc, tp, tref, talt = tag.split("_")
                if tag == r.variantId or len(tref) != 1 or len(talt) != 1 or _palindromic(tref, talt) or not t_beta:
                    continue
                hit = _lookup(gw, tag)
                if hit is not None:
                    used, b_exp, pp = tag, t_beta, t_pp
                    break
            if hit is None:
                continue
        b_out, se_out, p_out, rsid = hit
        rows.append({"gene": r.gene, "studyId": r.studyId, "studyLocusId": r.studyLocusId, "lead_variant": r.variantId,
                     "gwas_variant": used, "rsid": rsid, "substitute_pp": pp, "beta_exposure": b_exp, "se_exposure": r.se,
                     "p_exposure": r.p, "beta_outcome": b_out, "se_outcome": se_out, "p_outcome": p_out})
    h = pd.DataFrame(rows)
    # one instrument per credible set; independent credible sets of one gene and study are combined
    return h.drop_duplicates(["studyLocusId"]).drop_duplicates(["studyId", "gwas_variant"])


def per_study(h: pd.DataFrame) -> pd.DataFrame:
    """Wald ratio or fixed-effect IVW per gene and study."""
    out = []
    for (gene, study), d in h.groupby(["gene", "studyId"]):
        ratio = d["beta_outcome"] / d["beta_exposure"]
        se = d["se_outcome"] / d["beta_exposure"].abs()
        w = 1 / se ** 2
        b = float((w * ratio).sum() / w.sum())
        s = float(np.sqrt(1 / w.sum()))
        het_p = float(stats.chi2.sf(float((w * (ratio - b) ** 2).sum()), len(d) - 1)) if len(d) > 1 else None
        out.append({"gene": gene, "studyId": study, "n_instruments": len(d), "method": "IVW" if len(d) > 1 else "Wald ratio",
                    "beta": b, "se": s, "p": float(2 * stats.norm.sf(abs(b / s))), "or_per_sd": float(np.exp(b)),
                    "heterogeneity_p": het_p, "min_p_exposure": float(d["p_exposure"].min()),
                    "lead_instrument": d.sort_values("p_exposure").iloc[0]["lead_variant"],
                    "uses_tag_variant": bool(d["substitute_pp"].notna().any())})
    return pd.DataFrame(out)


def summarise(est: pd.DataFrame, kind: str) -> pd.DataFrame:
    """One row per gene for a layer, with its q value (Benjamini-Hochberg across genes)."""
    from statsmodels.stats.multitest import multipletests
    d = est.copy()
    if kind in ("protein", "tissue"):
        n_studies = d.groupby("gene").size()
        best = d.sort_values(["gene", "n_instruments", "min_p_exposure"], ascending=[True, False, True]).drop_duplicates("gene").copy()
        best["studies"] = best["gene"].map(n_studies)
    elif kind == "cell":     # the strongest cell type, Bonferroni-corrected for the number of cell types tested for that gene
        d["n_celltypes"] = d.groupby("gene")["studyId"].transform("size")
        d["p_raw"] = d["p"]
        d["p"] = (d["p"] * d["n_celltypes"]).clip(upper=1)
        best = d.sort_values(["gene", "p"]).drop_duplicates("gene").copy()
    else:
        raise ValueError(f"unknown layer kind {kind}")
    best["q"] = multipletests(best["p"], method="fdr_bh")[1]
    return best.sort_values("p").reset_index(drop=True)


# ---------------------------------------------------------------- colocalisation (Open Targets API; answers cached)
def _coloc_query(sl: str, cache_path: Path) -> dict:
    import time
    import requests
    cache = json.loads(cache_path.read_text(encoding="utf-8")) if cache_path.exists() else {}
    if sl in cache:
        return cache[sl]
    for attempt in range(5):
        try:
            r = requests.post("https://api.platform.opentargets.org/api/v4/graphql",
                              json={"query": COLOC_Q, "variables": {"id": sl}}, timeout=120)
            r.raise_for_status()
            cache[sl] = r.json()
            cache_path.parent.mkdir(parents=True, exist_ok=True)
            cache_path.write_text(json.dumps(cache), encoding="utf-8")
            return cache[sl]
        except Exception:
            time.sleep(min(2 ** attempt, 20))
    return {}


def coloc(study_locus_ids: list[str], trait_regex: str, cache_path: Path) -> dict[str, dict]:
    pat = re.compile(trait_regex, re.I)
    out = {}
    for sl in study_locus_ids:
        r = _coloc_query(sl, cache_path)
        rows = (((r.get("data") or {}).get("credibleSet") or {}).get("colocalisation") or {}).get("rows") or []
        best = {"h4": None, "clpp": None, "trait": None, "study": None}
        for x in rows:
            s = (x.get("otherStudyLocus") or {}).get("study") or {}
            names = " ".join([s.get("traitFromSource") or ""] + [d["name"] for d in s.get("diseases") or []])
            if not pat.search(names):
                continue
            h4, clpp = x.get("h4"), x.get("clpp")
            if (h4 or 0) > (best["h4"] or 0) or ((clpp or 0) > (best["clpp"] or 0)):
                best = {"h4": max(h4 or 0, best["h4"] or 0) if h4 is not None or best["h4"] is not None else None,
                        "clpp": max(clpp or 0, best["clpp"] or 0) if clpp is not None or best["clpp"] is not None else None,
                        "trait": s.get("traitFromSource"), "study": s.get("id")}
        out[sl] = best
    return out


# ---------------------------------------------------------------- layers
def run_layer(name: str, c: dict | None = None, outcome_cache: dict | None = None, with_coloc: bool = True) -> dict:
    """Estimate one layer. Returns {"genes": per-gene table, "instruments": harmonised instruments, "status": ...}.
    A layer whose credible-set extract has not been built yet is reported as `extract_missing`, never silently skipped."""
    c = c or cfg()
    spec = c["layers"][name]
    path = RAW / spec["extract"]
    if not path.exists():
        return {"status": "extract_missing", "extract": spec["extract"]}
    st = select_studies(spec["select"])
    cs = instruments(pd.read_parquet(path), st, c["p_instrument"], c["mhc"], spec.get("z_from_p", False))
    keys = variant_keys(cs)
    o = c["outcome"]
    g = read_outcome(RAW / o["file"], o["format"], keys)
    h = harmonise(cs, g)
    est = per_study(h)
    lab = st.set_index("studyId")["label"]
    est["label"] = est["studyId"].map(lab)
    res = summarise(est, spec["kind"])
    if with_coloc and len(res):
        sig = res[res["q"] < c["q_coloc"]]
        loci = h.merge(sig[["gene", "studyId"]], on=["gene", "studyId"])
        cl = coloc(sorted(loci["studyLocusId"].unique()), c["coloc_trait_regex"], RAW / c["coloc_cache"])
        best: dict = {}
        for row in loci.itertuples():
            x = cl.get(row.studyLocusId) or {}
            b = best.setdefault((row.gene, row.studyId), {"coloc_h4": None, "coloc_clpp": None, "coloc_trait": None})
            for k_src, k in (("h4", "coloc_h4"), ("clpp", "coloc_clpp")):
                if x.get(k_src) is not None and (b[k] is None or x[k_src] > b[k]):
                    b[k] = round(float(x[k_src]), 4)
                    b["coloc_trait"] = x.get("trait")
        for k in ("coloc_h4", "coloc_clpp", "coloc_trait"):
            res[k] = [best.get((a, b_), {}).get(k) for a, b_ in zip(res["gene"], res["studyId"])]
        yes = (res["coloc_h4"].astype(float).fillna(0) >= 0.8) | (res["coloc_clpp"].astype(float).fillna(0) >= 0.01)
        res["colocalises"] = pd.Series(np.where(res["q"] < c["q_coloc"], yes, None), index=res.index, dtype=object)
    res["layer"] = name
    res["exposure_kind"] = spec.get("exposure_kind", "")
    return {"status": "ok", "genes": res, "instruments": h.assign(layer=name), "studies_selected": int(len(st)),
            "credible_sets": int(len(cs)), "genes_tested": int(len(res))}


# ---------------------------------------------------------------- controls
def evaluate_positive(layer_table: pd.DataFrame, controls: list[dict], alpha: float = 0.05) -> dict:
    """A positive control is recovered when the gene has an estimate, the sign matches the published direction and p < alpha.
    `direction` is +1 when higher exposure raises the risk of the outcome and -1 when it lowers it."""
    t = layer_table.set_index("gene")
    items = []
    for ctl in controls:
        sym = ctl["gene"]
        if sym not in t.index:
            items.append({"gene": sym, "published_direction": ctl["direction"], "estimate": False, "recovered": False})
            continue
        r = t.loc[sym]
        ok = bool(np.sign(r["beta"]) == ctl["direction"] and r["p"] < alpha)
        items.append({"gene": sym, "published_direction": ctl["direction"], "estimate": True, "n_instruments": int(r["n_instruments"]),
                      "method": r["method"], "beta": round(float(r["beta"]), 4), "se": round(float(r["se"]), 4),
                      "or_per_sd": round(float(r["or_per_sd"]), 3), "p": float(f"{r['p']:.3g}"), "q": float(f"{r['q']:.3g}"),
                      "same_direction": bool(np.sign(r["beta"]) == ctl["direction"]), "recovered": ok})
    return {"items": items, "recovered": sum(i["recovered"] for i in items)}


def evaluate_negative(layer_table: pd.DataFrame, genes: list[str], alpha: float = 0.05) -> dict:
    """No systematic signal: among the control genes that have an estimate, the number with p < alpha is not above chance
    (one-sided exact binomial test against alpha)."""
    t = layer_table.set_index("gene")
    have = [g for g in genes if g in t.index]
    k = int((t.loc[have, "p"] < alpha).sum()) if have else 0
    p_binom = float(stats.binomtest(k, len(have), alpha, alternative="greater").pvalue) if have else None
    return {"genes_in_panel": len(genes), "with_an_estimate": len(have), "p_below_alpha": k,
            "expected_by_chance": round(alpha * len(have), 2), "binomial_p_one_sided": None if p_binom is None else round(p_binom, 4),
            "no_systematic_signal": None if p_binom is None else bool(p_binom > 0.05)}


def inflation(layer_table: pd.DataFrame) -> float | None:
    """Genomic-inflation style lambda of the layer: median chi-square of the MR z-scores over its expectation."""
    z = (layer_table["beta"] / layer_table["se"]).to_numpy(float)
    return float(np.median(z ** 2) / 0.4549364) if len(z) else None
