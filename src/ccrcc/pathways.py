"""B13-M61: pathway and transcription-factor activity in ccRCC.

Port of the colitis atlas module (ucatlas.pathways, M15): the same method and the same parameters, which are read from
config.yaml (`pathways`) instead of being fixed in the code, so the two atlases differ only in their cohorts.

  PROGENy (14 pathways, top-N target genes) and CollecTRI transcription-factor activity are estimated per sample with the
  univariate linear model of decoupler (`ulm`) on gene-centred expression; tumour vs normal with Welch's t test;
  Benjamini-Hochberg across sources inside each cohort; then the number of cohorts whose change is significant in the
  same direction. The paired t test on matched tumour/adjacent-normal samples is added as a sensitivity analysis only:
  the pre-registered controls (evals/history.md, B13-M61) are judged on the primary Welch columns.

Cohorts, both already on disk (no new raw file): CPTAC ccRCC RNA and TCGA-KIRC RNA (UCSC Xena), tumour vs normal.
Outputs: data/processed/pathway_activity.parquet, data/processed/tf_activity.parquet and the tracked summary
evals/block13/m61_pathways_ccrcc.json. `load()` writes the layer into kg.sqlite; it is run only at B13-M70, because the
graph is frozen until then.
"""
from __future__ import annotations

import hashlib
import json
from datetime import date

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

from . import config as _config
from .omics import build_symbol_map, load_hgnc, read_matrix
from .paths import PROCESSED, RAW, ROOT

SUMMARY = ROOT / "evals" / "block13" / "m61_pathways_ccrcc.json"


def _cfg() -> dict:
    return _config.load()["pathways"]


# ---------------------------------------------------------------- matrices
def _rekey(x: pd.DataFrame, hgnc: pd.DataFrame) -> pd.DataFrame:
    """Index a genes x samples matrix on current HGNC symbols, with the rules every other ccRCC layer uses: the approved
    symbol first, then a unique previous/alias symbol; when several source symbols map to one gene the row whose symbol
    is already approved wins, then the one with the highest mean expression."""
    src = pd.Series(x.index.astype(str))
    m = build_symbol_map(sorted(src.unique()), hgnc).set_index("dataset_symbol")
    mapped = src.map(m["symbol"])
    key = mapped.fillna(src)
    d = x.reset_index(drop=True)
    pref = pd.DataFrame({"key": key, "approved": (src == mapped).astype(int), "q": d.mean(axis=1).fillna(-np.inf)})
    keep = sorted(pref.sort_values(["approved", "q"], ascending=False, kind="stable").drop_duplicates("key").index)
    out = d.loc[keep]
    out.index = key.loc[keep].to_numpy()
    return out


def _finish(x: pd.DataFrame, tumour: list[str], normal: list[str], pairs: list[tuple[str, str]], hgnc) -> dict:
    x = _rekey(x, hgnc)
    n0 = len(x)
    x = x.dropna(how="any")       # the model needs complete rows; RNA-seq matrices have almost none missing
    return {"x": x, "tumour": tumour, "normal": normal, "pairs": pairs, "genes_dropped_missing": n0 - len(x)}


def _cptac(spec: dict, hgnc: pd.DataFrame) -> dict:
    t, n = read_matrix(spec["tumor"]), read_matrix(spec["normal"])
    cases = [c for c in t.columns if c in set(n.columns)]
    t.columns, n.columns = ["T|" + c for c in t.columns], ["N|" + c for c in n.columns]
    x = t.join(n, how="inner")
    return _finish(x, list(t.columns), list(n.columns), [("T|" + c, "N|" + c) for c in cases], hgnc)


def _xena(spec: dict, hgnc: pd.DataFrame) -> dict:
    x = pd.read_csv(RAW / spec["file"], sep="\t", index_col=0)
    ts, ns = spec["tumor_suffix"], spec["normal_suffix"]
    tum = [c for c in x.columns if c.endswith(ts)]
    nor = [c for c in x.columns if c.endswith(ns)]
    by_patient = {c[:12]: c for c in nor}
    pairs = [(c, by_patient[c[:12]]) for c in tum if c[:12] in by_patient]
    return _finish(x[tum + nor], tum, nor, pairs, hgnc)


def cohort_matrices(cohorts: dict | None = None) -> dict[str, dict]:
    cohorts = cohorts or _cfg()["cohorts"]
    hgnc = load_hgnc()
    loaders = {"cptac_cct": _cptac, "xena_matrix": _xena}
    return {name: loaders[spec["kind"]](spec, hgnc) for name, spec in cohorts.items()}


# ---------------------------------------------------------------- activity
def activity(net: pd.DataFrame, kind: str, mats: dict[str, dict], tmin: int = 5, fdr: float = 0.05) -> pd.DataFrame:
    import decoupler as dc
    rows = []
    for cohort, m in mats.items():
        x = m["x"]
        x = x.sub(x.mean(axis=1), axis=0)                       # gene-centred so activities compare samples
        est, _ = dc.mt.ulm(data=x.T, net=net, tmin=tmin, verbose=False)
        a, b = m["tumour"], m["normal"]
        t, p = stats.ttest_ind(est.loc[a], est.loc[b], equal_var=False)
        d = pd.DataFrame({"source": est.columns, "diff": est.loc[a].mean().values - est.loc[b].mean().values,
                          "t": t, "p": p, "cohort": cohort, "n_disease": len(a), "n_control": len(b)})
        d["padj"] = multipletests(d["p"].fillna(1), method="fdr_bh")[1]
        if m["pairs"]:                                           # sensitivity: matched tumour / adjacent normal
            te = est.loc[[u for u, _ in m["pairs"]]].to_numpy()
            ne = est.loc[[v for _, v in m["pairs"]]].to_numpy()
            pt, pp = stats.ttest_rel(te, ne, axis=0)
            d["paired_diff"], d["paired_t"], d["paired_p"] = (te - ne).mean(axis=0), pt, pp
            d["paired_padj"] = multipletests(pd.Series(pp).fillna(1), method="fdr_bh")[1]
            d["n_pairs"] = len(m["pairs"])
        rows.append(d)
    d = pd.concat(rows, ignore_index=True)
    sig = d[d.padj < fdr]
    summary = d.groupby("source").agg(mean_t=("t", "mean")).join(
        sig.assign(up=sig.t > 0).groupby("source")["up"].agg(cohorts_up="sum", cohorts_sig="count"), how="left").fillna(0)
    summary["cohorts_down"] = summary["cohorts_sig"] - summary["cohorts_up"]
    d = d.merge(summary[["cohorts_up", "cohorts_down"]], left_on="source", right_index=True)
    d["kind"] = kind
    return d


def coverage(mats: dict[str, dict], universe: set[str], nets: dict[str, pd.DataFrame]) -> dict:
    out = {}
    for name, m in mats.items():
        genes = set(m["x"].index)
        out[name] = {
            "n_tumour": len(m["tumour"]), "n_normal": len(m["normal"]), "n_pairs": len(m["pairs"]),
            "genes_in_matrix": len(genes), "genes_dropped_missing": m["genes_dropped_missing"],
            "atlas_universe": len(universe), "atlas_universe_in_matrix": len(universe & genes),
            "universe_coverage": round(len(universe & genes) / len(universe), 4),
            **{f"{k}_target_coverage": round(len(set(net["target"]) & genes) / net["target"].nunique(), 4)
               for k, net in nets.items()}}
    return out


def _met(frame: pd.DataFrame, source: str, n_cohorts: int, fdr: float) -> dict:
    rows = frame[frame["source"] == source]
    per = {r.cohort: {"diff": round(float(r.diff), 4), "t": round(float(r.t), 2), "padj": float(f"{r.padj:.3g}")}
           for r in rows.itertuples()}
    ok = len(per) == n_cohorts and all(v["diff"] > 0 and v["padj"] < fdr for v in per.values())
    # context for the reader: where the control sits among every source tested (1 = highest mean t across cohorts)
    mean_t = frame.groupby("source")["t"].mean().sort_values(ascending=False)
    rank = int(list(mean_t.index).index(source)) + 1 if source in mean_t.index else None
    return {"source": source, "per_cohort": per, "met": bool(ok), "rank_by_mean_t": rank, "sources_tested": int(len(mean_t))}


def evaluate_controls(pathway: pd.DataFrame, tf: pd.DataFrame, controls: dict, n_cohorts: int, fdr: float) -> dict:
    """The three positive controls fixed before the layer was computed: a control is met when the activity is higher in
    tumour than in normal with BH-adjusted p < fdr in every cohort."""
    tfs = [_met(tf, s, n_cohorts, fdr) for s in controls["transcription_factors"]]
    res = {"1_transcription_factors_HIF1A_EPAS1": {"items": tfs, "met": all(i["met"] for i in tfs)},
           "2_pathway_hypoxia": _met(pathway, controls["pathway_hypoxia"], n_cohorts, fdr),
           "3_pathway_angiogenesis_VEGF": _met(pathway, controls["pathway_angiogenesis"], n_cohorts, fdr)}
    res["all_met"] = all(v["met"] for v in res.values() if isinstance(v, dict))
    return res


def _net_sha(net: pd.DataFrame) -> str:
    return hashlib.sha256(net.sort_values(list(net.columns)).to_csv(index=False).encode()).hexdigest()


def run(write: bool = True) -> dict:
    import decoupler as dc
    cfg = _cfg()
    progeny = dc.op.progeny(organism="human", top=cfg["progeny_top"])
    collectri = dc.op.collectri(organism="human")
    mats = cohort_matrices(cfg["cohorts"])
    kw = {"tmin": cfg["ulm_tmin"], "fdr": cfg["fdr"]}
    pa, ta = activity(progeny, "pathway", mats, **kw), activity(collectri, "tf", mats, **kw)
    universe = set(pd.read_parquet(PROCESSED / "gene_universe.parquet")["gene"])
    cov = coverage(mats, universe, {"progeny": progeny, "collectri": collectri})
    controls = evaluate_controls(pa, ta, cfg["controls"], len(mats), cfg["fdr"])
    cov_ok = all(c["universe_coverage"] >= cfg["coverage_min"] for c in cov.values())

    def one(df):   # one row per source with the per-cohort statistics
        out = []
        for src, g in df.groupby("source"):
            out.append({"source": src, "cohorts_up": int(g["cohorts_up"].iloc[0]), "cohorts_down": int(g["cohorts_down"].iloc[0]),
                        "mean_t": round(float(g["t"].mean()), 2),
                        "per_cohort": {r.cohort: {"diff": round(float(r.diff), 4), "t": round(float(r.t), 2),
                                                  "padj": float(f"{r.padj:.3g}")} for r in g.itertuples()}})
        return out

    tf_rows = sorted(one(ta), key=lambda r: (-r["cohorts_up"], -r["mean_t"]))
    summary = {
        "milestone": "B13-M61", "date": date.today().isoformat(), "atlas": "ccrcc", "decoupler": dc.__version__,
        "preregistered_in": "evals/history.md (this repository), commit c71561e, before the layer was computed",
        "method": "decoupler ulm (tmin %d) on gene-centred expression; tumour vs normal Welch t; BH across sources per cohort" % cfg["ulm_tmin"],
        "parameters": {k: cfg[k] for k in ("progeny_top", "ulm_tmin", "fdr", "coverage_min")},
        "networks": {"progeny": {"edges": len(progeny), "sources": int(progeny["source"].nunique()), "sha256": _net_sha(progeny)},
                     "collectri": {"edges": len(collectri), "sources": int(collectri["source"].nunique()), "sha256": _net_sha(collectri)},
                     "retrieved_via": "decoupler -> OmniPath web service (read only; nothing is written to data/raw)"},
        "cohorts": cov,
        "coverage_rule_met": bool(cov_ok),
        "controls": controls,
        "pathways": sorted(one(pa), key=lambda r: -abs(r["mean_t"])),
        "tf_top_up": tf_rows[:15], "tf_top_down": sorted(tf_rows, key=lambda r: (-r["cohorts_down"], r["mean_t"]))[:10],
        "tf_tested": len(tf_rows),
    }
    if write:
        pa.to_parquet(PROCESSED / "pathway_activity.parquet", index=False)
        ta.to_parquet(PROCESSED / "tf_activity.parquet", index=False)
        SUMMARY.parent.mkdir(parents=True, exist_ok=True)
        SUMMARY.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    return summary


# ---------------------------------------------------------------- graph (run at B13-M70 only)
def load(store=None) -> int:
    from .graph import GraphStore, evidence_id
    store = store or GraphStore()
    today = date.today().isoformat()
    n = 0
    with store.batch():
        store.add_node("ANALYSIS:pathways", "Dataset", "Pathway (PROGENy) and TF (CollecTRI) activity, CPTAC and TCGA-KIRC")
        for kind, f in (("pathway", "pathway_activity"), ("tf", "tf_activity")):
            d = pd.read_parquet(PROCESSED / f"{f}.parquet")
            for src, g in d.groupby("source"):
                per = {r.cohort: {"t": round(float(r.t), 2), "padj": float(f"{r.padj:.3g}")} for r in g.itertuples()}
                rec = {"name": src, "kind": kind, "cohorts_up": int(g["cohorts_up"].iloc[0]),
                       "cohorts_down": int(g["cohorts_down"].iloc[0]), "per_cohort": per,
                       "method": "decoupler ulm, tumour vs normal, Welch t, BH"}
                nid = f"{'PATHWAY' if kind == 'pathway' else 'TF'}ACT:{src}"
                store.add_node(nid, "PathwayActivity", src, kind=kind)
                ev = store.add_evidence(evidence_id(f"{kind}_activity", src), f"{kind}_activity", "ANALYSIS:pathways", today, **rec)
                store.add_claim(nid, "activity_assessed_in", "ANALYSIS:pathways", ev)
                tf_node = store.resolve(src) if kind == "tf" else None
                if tf_node and tf_node["type"] == "Gene":
                    store.add_claim(tf_node["id"], "tf_activity_assessed_in", "ANALYSIS:pathways", ev)
                n += 1
    return n


if __name__ == "__main__":
    s = run()
    print("coverage rule met:", s["coverage_rule_met"], {k: v["universe_coverage"] for k, v in s["cohorts"].items()})
    print("controls:", json.dumps(s["controls"], indent=1))
