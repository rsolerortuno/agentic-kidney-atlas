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
evals/block13/m61_pathways_ccrcc.json.

B13-M62 adds the second layer of the colitis module, cell-cell communication (`communication`): OmniPath ligand-receptor pairs
(>= 2 resources; receptor side a CellPhoneDB receptor, ligand side not) scored on the single-cell groups as
expression(ligand, sender) x expression(receptor, receiver), tumour vs adjacent normal. Output: data/processed/communication.parquet
and evals/block13/m62_communication_ccrcc.json. `load()` writes the layer into kg.sqlite; it is run only at B13-M70, because the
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


# ---------------------------------------------------------------- communication (B13-M62)
COMM_SUMMARY = ROOT / "evals" / "block13" / "m62_communication_ccrcc.json"


def _comm_cfg() -> dict:
    return _cfg()["communication"]


def expression_table(cfg: dict | None = None) -> pd.DataFrame:
    """Group x condition x gene table on the CP10K scale of the colitis module (gene, health, cluster, n_cells,
    pct_expressing, mean_cp10k). Groups without a usable donor pseudobulk (NaN) are left out, as the 50-cell rule does."""
    cfg = cfg or _comm_cfg()
    sh = pd.read_parquet(PROCESSED / cfg["expression_table"],
                         columns=["hgnc_symbol", cfg["condition_column"], "cell_group", "n_cells", "pct_expressing", cfg["expression_column"]])
    sh = sh.rename(columns={"hgnc_symbol": "gene", cfg["condition_column"]: "health", "cell_group": "cluster"})
    sh["mean_cp10k"] = sh[cfg["expression_column"]].astype("float64") / cfg["cpm_to_cp10k"]
    sh = sh[sh["health"].isin([cfg["condition_case"], cfg["condition_control"]])]
    return sh.dropna(subset=["mean_cp10k"])


def ligand_receptor_pairs(lr: pd.DataFrame, ann: pd.DataFrame, min_sources: int = 2) -> pd.DataFrame:
    """Curated pairs only: >= `min_sources` resources, directed, receptor side annotated as a receptor and ligand side not."""
    is_rec = lambda g: all(bool(ann["receptor"].get(x, False)) for x in g.split("_"))
    lr = lr.copy()
    lr["n_sources"] = lr["sources"].fillna("").str.split(";").map(len)
    lr = lr[lr["is_directed"] & (lr["n_sources"] >= min_sources)]
    lr = lr[lr["target_genesymbol"].map(is_rec) & ~lr["source_genesymbol"].map(is_rec)]
    return lr[["source_genesymbol", "target_genesymbol"]].drop_duplicates()


def communication(lr: pd.DataFrame | None = None, ann: pd.DataFrame | None = None, sh: pd.DataFrame | None = None,
                  cfg: dict | None = None) -> pd.DataFrame:
    cfg = cfg or _comm_cfg()
    if lr is None:
        lr = pd.read_csv(RAW / cfg["ligrec_file"], sep="\t")
    if ann is None:
        import decoupler as dc
        ann = dc.op.resource("CellPhoneDB").drop_duplicates("genesymbol").set_index("genesymbol")
    pairs = ligand_receptor_pairs(lr, ann, cfg["min_sources"])
    sh = expression_table(cfg) if sh is None else sh
    sh = sh[sh["n_cells"] >= cfg["min_cells"]]
    mean = sh.pivot_table(index=["health", "cluster"], columns="gene", values="mean_cp10k", fill_value=0.0)
    pct = sh.pivot_table(index=["health", "cluster"], columns="gene", values="pct_expressing", fill_value=0.0)
    case, control, min_pct = cfg["condition_case"], cfg["condition_control"], cfg["min_pct"]

    def level(genes: str, tab):                       # complexes "A_B": least-expressed subunit
        parts = genes.split("_")
        return tab[parts].min(axis=1) if all(g in tab.columns for g in parts) else None

    frames = []
    for lig, rec in pairs.itertuples(index=False):
        ml, mr, pl, pr = level(lig, mean), level(rec, mean), level(lig, pct), level(rec, pct)
        if ml is None or mr is None:
            continue
        for h in (case, control):
            if h not in ml.index.get_level_values(0):
                continue
            L, R, PL, PR = ml.loc[h], mr.loc[h], pl.loc[h], pr.loc[h]
            snd, rcv = L[(PL >= min_pct) & (L > 0)], R[(PR >= min_pct) & (R > 0)]
            if snd.empty or rcv.empty:
                continue
            ss, rr = np.meshgrid(snd.index.to_numpy(), rcv.index.to_numpy(), indexing="ij")
            frames.append(pd.DataFrame({"ligand": lig, "receptor": rec, "sender": ss.ravel(), "receiver": rr.ravel(),
                                        "health": h, "score": np.outer(snd.to_numpy(), rcv.to_numpy()).ravel()}))
    d = pd.concat(frames, ignore_index=True)
    w = d.pivot_table(index=["ligand", "receptor", "sender", "receiver"], columns="health", values="score", fill_value=0.0).reset_index()
    for c in (case, control):
        if c not in w.columns:
            w[c] = 0.0
    w["log2_change"] = np.log2((w[case] + 1e-3) / (w[control] + 1e-3))
    return w.sort_values(case, ascending=False, kind="stable").reset_index(drop=True)


def communication_specificity(lr: pd.DataFrame | None = None, ann: pd.DataFrame | None = None, sh: pd.DataFrame | None = None, cfg: dict | None = None) -> pd.DataFrame:
    """B14 (pre-registered in evals/history.md before it was computed): the NATMI specificity weight of every ligand-receptor, sender, receiver combination.

    weight = (L_s / sum_g L_g) x (R_r / sum_g R_g) within one condition, where g runs over the cell groups of that condition that pass the 50-cell rule. Same pairs, same expression table, same
    conditions and the same 10 % rule as `communication`, which stays the pre-registered scoring."""
    cfg = cfg or _comm_cfg()
    if lr is None:
        lr = pd.read_csv(RAW / cfg["ligrec_file"], sep="\t")
    if ann is None:
        import decoupler as dc
        ann = dc.op.resource("CellPhoneDB").drop_duplicates("genesymbol").set_index("genesymbol")
    pairs = ligand_receptor_pairs(lr, ann, cfg["min_sources"])
    sh = expression_table(cfg) if sh is None else sh
    sh = sh[sh["n_cells"] >= cfg["min_cells"]]
    mean = sh.pivot_table(index=["health", "cluster"], columns="gene", values="mean_cp10k", fill_value=0.0)
    pct = sh.pivot_table(index=["health", "cluster"], columns="gene", values="pct_expressing", fill_value=0.0)
    case, control, min_pct = cfg["condition_case"], cfg["condition_control"], cfg["min_pct"]

    def level(genes: str, tab):
        parts = genes.split("_")
        return tab[parts].min(axis=1) if all(g in tab.columns for g in parts) else None

    frames = []
    for lig, rec in pairs.itertuples(index=False):
        ml, mr, pl, pr = level(lig, mean), level(rec, mean), level(lig, pct), level(rec, pct)
        if ml is None or mr is None:
            continue
        for h in (case, control):
            if h not in ml.index.get_level_values(0):
                continue
            L, R, PL, PR = ml.loc[h], mr.loc[h], pl.loc[h], pr.loc[h]
            snd, rcv = L[(PL >= min_pct) & (L > 0)], R[(PR >= min_pct) & (R > 0)]
            if snd.empty or rcv.empty:
                continue
            ss, rr = np.meshgrid(snd.index.to_numpy(), rcv.index.to_numpy(), indexing="ij")
            frames.append(pd.DataFrame({"ligand": lig, "receptor": rec, "sender": ss.ravel(), "receiver": rr.ravel(), "health": h,
                                        "score": np.outer(snd.to_numpy() / L.sum(), rcv.to_numpy() / R.sum()).ravel()}))
    d = pd.concat(frames, ignore_index=True)
    w = d.pivot_table(index=["ligand", "receptor", "sender", "receiver"], columns="health", values="score", fill_value=0.0).reset_index()
    for c in (case, control):
        if c not in w.columns:
            w[c] = 0.0
    w["log2_change"] = np.log2((w[case] + 1e-3) / (w[control] + 1e-3))
    return w.sort_values(case, ascending=False, kind="stable").reset_index(drop=True)


def evaluate_communication_control(w: pd.DataFrame, ctl: dict, case: str, control: str) -> dict:
    """The pre-registered control: the pair must be present with a positive case score, higher in the case than in the
    control condition, and within the top `top_fraction` of every sender-receiver-pair combination by case score."""
    d = w[w[case] > 0].copy()
    d["rank"] = d[case].rank(ascending=False, method="min")
    key = (d["ligand"] == ctl["ligand"]) & (d["receptor"] == ctl["receptor"])
    hit = d[key & (d["sender"] == ctl["sender"]) & (d["receiver"] == ctl["receiver"])]
    out = {"pair": f"{ctl['ligand']} -> {ctl['receptor']} ({ctl['sender']} -> {ctl['receiver']})",
           "combinations_with_case_score": int(len(d)), "top_fraction": ctl["top_fraction"]}
    if hit.empty:
        return {**out, "present": False, "met": False}
    r = hit.iloc[0]
    frac = float(r["rank"]) / len(d)
    best_any = d[key]
    return {**out, "present": True, case + "_score": round(float(r[case]), 3), control + "_score": round(float(r[control]), 3),
            "log2_change": round(float(r["log2_change"]), 3), "rank": int(r["rank"]), "rank_fraction": round(frac, 5),
            "best_sender_receiver_for_pair": [str(best_any.iloc[0]["sender"]), str(best_any.iloc[0]["receiver"])] if len(best_any) else None,
            "met": bool(r[case] > 0 and r["log2_change"] > 0 and frac <= ctl["top_fraction"])}


def post_hoc_context(w: pd.DataFrame, ctl: dict, case: str, control: str) -> dict:
    """Descriptive context added AFTER the pre-registered control was judged. It does not replace the control."""
    d = w[w[case] > 0]
    me = d[(d["ligand"] == ctl["ligand"]) & (d["receptor"] == ctl["receptor"]) & (d["sender"] == ctl["sender"]) & (d["receiver"] == ctl["receiver"])]
    if me.empty:
        return {}
    v = float(me.iloc[0][case])
    same_axis = d[(d["sender"] == ctl["sender"]) & (d["receiver"] == ctl["receiver"])]
    only_case = d[d[control] == 0]
    return {"note": "post hoc, not the pre-registered criterion",
            "rank_among_same_sender_receiver": [int((same_axis[case] > v).sum() + 1), int(len(same_axis))],
            "rank_among_case_only_combinations": [int((only_case[case] > v).sum() + 1), int(len(only_case))],
            "top_score_is_dominated_by": "ubiquitous high-abundance ligands (MIF, APP, B2M ...), as expected from a product of mean expressions"}


def _file_hashes(path) -> dict:
    b = path.read_bytes()
    return {"bytes": len(b), "sha256": hashlib.sha256(b).hexdigest(), "md5": hashlib.md5(b).hexdigest()}


def run_communication(write: bool = True) -> dict:
    import decoupler as dc
    cfg = _comm_cfg()
    ann = dc.op.resource("CellPhoneDB").drop_duplicates("genesymbol").set_index("genesymbol")
    lr = pd.read_csv(RAW / cfg["ligrec_file"], sep="\t")
    sh = expression_table(cfg)
    w = communication(lr=lr, ann=ann, sh=sh, cfg=cfg)
    case, control = cfg["condition_case"], cfg["condition_control"]
    ctl = evaluate_communication_control(w, cfg["control"], case, control)

    declared = json.loads((PROCESSED / "sc_summary.json").read_text(encoding="utf-8"))["cells_by_group"]
    in_case = w[w[case] > 0]
    used = set(in_case["sender"]) | set(in_case["receiver"])
    raw = pd.read_parquet(PROCESSED / cfg["expression_table"], columns=[cfg["condition_column"], "cell_group", "n_cells"])
    cells = raw.drop_duplicates([cfg["condition_column"], "cell_group"]).set_index([cfg["condition_column"], "cell_group"])["n_cells"]
    below = {h: {c: int(n) for (hh, c), n in cells.items() if hh == h and n < cfg["min_cells"]} for h in (case, control)}
    pairs = ligand_receptor_pairs(lr, ann, cfg["min_sources"])
    top = w.head(15)
    summary = {
        "milestone": "B13-M62", "date": date.today().isoformat(), "atlas": "ccrcc", "decoupler": dc.__version__,
        "preregistered_in": "evals/history.md (this repository), commit 1f99d29, before the layer was computed",
        "method": "OmniPath ligand-receptor pairs (>= %d resources; receptor side a CellPhoneDB receptor, ligand side not); score = "
                  "expression(ligand, sender) x expression(receptor, receiver); both genes in >= %s %% of the cells involved; "
                  "groups with >= %d cells; %s vs %s" % (cfg["min_sources"], cfg["min_pct"], cfg["min_cells"], case, control),
        "parameters": {k: cfg[k] for k in ("min_pct", "min_cells", "min_sources", "expression_column", "cpm_to_cp10k", "condition_case", "condition_control")},
        "declared_differences_from_colitis": [
            "expression summary: donor-averaged pseudobulk CPM / 100 (ccRCC) instead of mean CP10K per cell (colitis)",
            "condition axis: tumour vs adjacent normal (ccRCC) instead of inflamed vs non-inflamed (colitis); the interface tissue is not used"],
        "inputs": {"ligand_receptor_file": {"path": "data/raw/" + cfg["ligrec_file"], **_file_hashes(RAW / cfg["ligrec_file"]),
                                            "provenance": "copied unchanged from the colitis atlas data/raw/extra/omnipath_ligrec.tsv; no manifest entry exists upstream"},
                   "cellphonedb_receptor_annotation": {"rows": int(len(ann)), "retrieved_via": "decoupler -> OmniPath web service (read only)"}},
        "pairs_after_curation": int(len(pairs)), "combinations_total": int(len(w)),
        "combinations_with_tumour_score": int((w[case] > 0).sum()),
        "cell_type_rule": {"declared_in_sc_summary": len(declared), "groups_in_tumour_condition": len(used & set(declared)),
                           "declared_groups_missing": sorted(set(declared) - used),
                           "groups_below_min_cells": below, "met": bool(set(declared) <= used),
                           "every_missing_group_is_below_min_cells": bool(set(declared) - used <= set(below[case]))},
        "control": ctl, "control_post_hoc_context": post_hoc_context(w, cfg["control"], case, control),
        "top_by_tumour_score": [{"ligand": r.ligand, "receptor": r.receptor, "sender": r.sender, "receiver": r.receiver,
                                 case: round(float(getattr(r, case)), 2), control: round(float(getattr(r, control)), 2),
                                 "log2_change": round(float(r.log2_change), 2)} for r in top.itertuples()],
    }
    if write:
        w.to_parquet(PROCESSED / "communication.parquet", index=False)
        COMM_SUMMARY.parent.mkdir(parents=True, exist_ok=True)
        COMM_SUMMARY.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    return summary


# ---------------------------------------------------------------- graph (run at B13-M70 only)
def load(store=None) -> int:
    from .graph import V4_BUILD_DATE, GraphStore, evidence_id
    store = store or GraphStore()
    today = V4_BUILD_DATE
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
        if (PROCESSED / "communication.parquet").exists():
            n += _load_communication(store, evidence_id, today)
    return n


def _load_communication(store, evidence_id, today: str) -> int:
    cfg = _comm_cfg()
    case, control = cfg["condition_case"], cfg["condition_control"]
    store.add_node("ANALYSIS:communication", "Dataset", "Ligand-receptor communication, ccRCC single cell (tumour vs adjacent normal)")
    c = pd.read_parquet(PROCESSED / "communication.parquet")
    # deterministic selection, independent of what was loaded before: the 400 highest tumour scores overall plus, per
    # ligand-receptor pair, the three sender-receiver combinations with the highest tumour score (as in colitis)
    c = c[c[case] > 0]
    c = pd.concat([c.head(400), c.groupby(["ligand", "receptor"], group_keys=False).head(3)]).drop_duplicates(
        ["ligand", "receptor", "sender", "receiver"])
    n = 0
    for r in c.itertuples():
        rec = {"ligand": r.ligand, "receptor": r.receptor, "sender": r.sender, "receiver": r.receiver,
               "score_" + case: round(float(getattr(r, case)), 3), "score_" + control: round(float(getattr(r, control)), 3),
               "log2_change": round(float(r.log2_change), 3), "dataset": "ccRCC single-cell atlas (tumour vs adjacent normal)"}
        eid = evidence_id("communication", r.ligand, r.receptor, r.sender, r.receiver)
        nid = f"COMM:{r.ligand}->{r.receptor}:{r.sender}->{r.receiver}"
        store.add_node(nid, "CellCommunication", f"{r.ligand} -> {r.receptor} ({r.sender} -> {r.receiver})")
        store.add_evidence(eid, "cell_communication", "ANALYSIS:communication", today, **rec)
        store.add_claim(nid, "observed_in", "ANALYSIS:communication", eid)
        for gname in (r.ligand.split("_")[0], r.receptor.split("_")[0]):
            g = store.resolve(gname)
            if g and g["type"] == "Gene":
                store.add_claim(g["id"], "participates_in", nid, eid)
        n += 1
    return n


def run_communication_specificity(write: bool = True) -> dict:
    """B14: the specificity-weighted scoring and the same pre-registered control applied to it. Written to evals/block13/b14_communication_v2_ccrcc.json (not entered into the graph)."""
    cfg = _comm_cfg()
    w = communication_specificity(cfg=cfg)
    case, control = cfg["condition_case"], cfg["condition_control"]
    ctl = evaluate_communication_control(w, cfg["control"], case, control)
    d = w[w[case] > 0]
    out = {"milestone": "B14", "atlas": "ccrcc", "date": "2026-12-24", "preregistered_in": "evals/history.md, 'B14 pre-registration: a specificity-weighted communication score', before it was computed",
           "method": "NATMI specificity weight (Hou 2020): (L_sender / sum of L over the groups of the condition) x (R_receiver / sum of R); same pairs, filters and conditions as the pre-registered scoring",
           "note": "designed after the pre-registered control failed under the product of means; the verdict of the first scoring stays 'not met'; a pass here is not independent confirmation",
           "combinations_with_tumour_weight": int(len(d)), "control": ctl,
           "top_by_tumour_weight": [{"ligand": r.ligand, "receptor": r.receptor, "sender": r.sender, "receiver": r.receiver, case: round(float(getattr(r, case)), 4), control: round(float(getattr(r, control)), 4)}
                                    for r in w.head(15).itertuples()],
           "control_post_hoc_context": {k: v for k, v in post_hoc_context(w, cfg["control"], case, control).items() if k != "top_score_is_dominated_by"},
           "reading": "specificity weights favour pairs whose ligand and receptor are each confined to one cell group, including weakly expressed ones from small groups (the top of the table has such pairs); they are not a measure of how much signal is sent"}
    if write:
        w.to_parquet(PROCESSED / "communication_specificity.parquet", index=False)
        dest = ROOT / "evals" / "block13" / "b14_communication_v2_ccrcc.json"
        dest.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8", newline="\n")
    return out


if __name__ == "__main__":
    s = run()
    print("coverage rule met:", s["coverage_rule_met"], {k: v["universe_coverage"] for k, v in s["cohorts"].items()})
    print("controls:", json.dumps(s["controls"], indent=1))
    c = run_communication()
    print("communication control:", json.dumps(c["control"], indent=1))
    print("cell-type rule:", json.dumps(c["cell_type_rule"], indent=1))
