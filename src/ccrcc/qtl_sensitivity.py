"""B15: the sensitivity of the Block 13 Mendelian-randomisation layers to heterogeneity and pleiotropy (evals/history.md, "B15 pre-registration: the sensitivity of the
Block 13 Mendelian-randomisation layers to heterogeneity and pleiotropy").

Added after a review: the engine (qtl_mr.py) combines instruments with a fixed-effect inverse-variance estimate whose standard error ignores heterogeneity. For every selected
estimate of the layers below, from its stored harmonised instruments: Cochran's Q, MR-Egger and the weighted median (three or more instruments), the Steiger direction, and the
multiplicative random-effects IVW (standard error times sqrt(max(1, Q / (k - 1))), normal p, q recomputed over the genes of the layer). Nothing here replaces an estimate, a q or a
colocalisation of the published layers and nothing enters the lists, the lights, the convergence scores or the graph. The same code in both repositories; only the constants of the
next block differ.
"""
from __future__ import annotations

import json
from datetime import date

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

from .paths import PROCESSED, RAW, ROOT

# ---- the constants that differ between the two repositories -----------------------------------------------------------------------------------------------------
ATLAS = "ccrcc"
N_OUTCOME = 14627 + 738190                                                    # the sample of the outcome GWAS (cases + controls), for the Steiger r2
LAYERS = {name: (f"germline_mr_{name}.parquet", f"germline_mr_{name}_instruments.parquet") for name in ("plasma", "kidney_tissue_eqtl", "kidney_tissue_sqtl", "kidney_tissue_tuqtl", "immune_cell")}                                                     # layer -> (estimate table, instrument table) in data/processed
POSITIVE_CONTROLS = ("TYMP", "UMOD", "USP28")
LAYER_FILTER = {}                                                  # layers that share one table: layer -> the value of its `layer` column
# ------------------------------------------------------------------------------------------------------------------------------------------------------------------
SUMMARY = ROOT / "evals" / "block13" / f"b15_mr_sensitivity_{ATLAS}.json"
RNG_SEED, N_BOOT = 7, 1000


def _wmedian(b, w):
    o = np.argsort(b)
    b, w = b[o], w[o] / w.sum()
    cum = np.cumsum(w) - 0.5 * w
    return float(np.interp(0.5, cum, b))


def per_estimate(d: pd.DataFrame, n_exp: float, rng, n_outcome: float = N_OUTCOME) -> dict:
    """The sensitivity quantities of one estimate from its harmonised instruments (one row each)."""
    bx, by, sy = d.beta_exposure.to_numpy(float), d.beta_outcome.to_numpy(float), d.se_outcome.to_numpy(float)
    sx = d.se_exposure.to_numpy(float)
    ratio, se_r = by / bx, sy / np.abs(bx)
    w = 1 / se_r ** 2
    ivw = float((w * ratio).sum() / w.sum())
    se_fixed = float(np.sqrt(1 / w.sum()))
    out = {"n": len(d), "ivw": ivw, "se_fixed": se_fixed, "se_random": se_fixed, "p_fixed": float(2 * stats.norm.sf(abs(ivw / se_fixed)))}
    if len(d) >= 2:
        q = float((w * (ratio - ivw) ** 2).sum())
        out.update(cochran_q=q, het_p=float(stats.chi2.sf(q, len(d) - 1)))
        out["se_random"] = se_fixed * float(np.sqrt(max(1.0, q / (len(d) - 1))))
    out["p_random"] = float(2 * stats.norm.sf(abs(ivw / out["se_random"])))
    if len(d) >= 3:
        sgn = np.sign(bx)
        X = np.column_stack([np.ones(len(d)), np.abs(bx)])
        W = np.diag(1 / sy ** 2)
        Y = by * sgn
        cov = np.linalg.pinv(X.T @ W @ X)
        coef = cov @ X.T @ W @ Y
        resid = Y - X @ coef
        phi = max(float(resid @ W @ resid) / (len(d) - 2), 1.0)
        se = np.sqrt(np.diag(cov) * phi)
        out.update(egger_slope=float(coef[1]), egger_slope_p=float(2 * stats.t.sf(abs(coef[1] / se[1]), len(d) - 2)),
                   egger_intercept=float(coef[0]), egger_intercept_p=float(2 * stats.t.sf(abs(coef[0] / se[0]), len(d) - 2)))
        wm = _wmedian(ratio, w)
        boots = [_wmedian(rng.normal(by, sy) / rng.normal(bx, sx), w) for _ in range(N_BOOT)]
        wse = float(np.std(boots))
        out.update(wmedian=wm, wmedian_se=wse, wmedian_p=float(2 * stats.norm.sf(abs(wm / max(wse, 1e-12)))))
    zx, zy = bx / sx, by / sy
    r2x = float((zx ** 2 / (zx ** 2 + n_exp)).sum())
    r2y = float((zy ** 2 / (zy ** 2 + n_outcome)).sum())
    out.update(r2_exposure=r2x, r2_outcome=r2y, steiger_correct_direction=bool(r2x > r2y))
    return out


def layer_table(layer: str, st: pd.Series, rng) -> pd.DataFrame:
    """One row per gene of the layer: the published estimate and the sensitivity quantities, with q recomputed with the random-effects p."""
    est_f, ins_f = LAYERS[layer]
    r = pd.read_parquet(PROCESSED / est_f)
    if layer in LAYER_FILTER:
        r = r[r["layer"] == LAYER_FILTER[layer]]
    h = pd.read_parquet(PROCESSED / ins_f)
    hg = {k: d for k, d in h.groupby(["gene", "studyId"])}
    rows = []
    for x in r.itertuples():
        d = hg.get((x.gene, x.studyId))
        if d is None:
            rows.append({"gene": x.gene, "studyId": x.studyId, "layer": layer, "beta": x.beta, "p": x.p, "q": x.q, "n": int(x.n_instruments), "recomputed": False})
            continue
        n_exp = float(st.get(x.studyId, np.nan))
        n_exp = n_exp if np.isfinite(n_exp) else 500.0
        rows.append({"gene": x.gene, "studyId": x.studyId, "layer": layer, "beta": x.beta, "p": x.p, "q": x.q, "recomputed": True,
                     "n_celltypes": getattr(x, "n_celltypes", 1) if pd.notna(getattr(x, "n_celltypes", 1)) else 1, **per_estimate(d, n_exp, rng)})
    t = pd.DataFrame(rows)
    adj = t["n_celltypes"].fillna(1) if "n_celltypes" in t else 1
    p_used = np.where(t["recomputed"], (t["p_random"].fillna(t["p"]) * adj).clip(upper=1), t["p"])
    t["q_random"] = multipletests(p_used, method="fdr_bh")[1]
    t["fragile_to_heterogeneity"] = (t.get("het_p", pd.Series(np.nan, index=t.index)) < 0.05) & (t["q"] < 0.05) & (t["q_random"] >= 0.05)
    return t


def summarise(t: pd.DataFrame) -> dict:
    sig = t[t.q < 0.05]
    two, three = sig[sig.n >= 2], sig[sig.n >= 3]
    het = sig[sig.get("het_p", pd.Series(np.nan, index=sig.index)) < 0.05]
    return {"genes_tested": int(len(t)), "significant_q05": int(len(sig)), "with_2plus_instruments": int(len(two)), "with_3plus_instruments": int(len(three)),
            "heterogeneity_p05": int(len(het)), "still_significant_with_random_effects": int((sig.q_random < 0.05).sum()),
            "fragile_to_heterogeneity": sorted(sig.loc[sig.fragile_to_heterogeneity, "gene"]),
            "stay_significant_with_random_effects": sorted(sig.loc[sig.q_random < 0.05, "gene"]) if int((sig.q_random < 0.05).sum()) <= 30 else "more than 30 genes",
            "egger_intercept_p_at_least_05": int((three.egger_intercept_p >= 0.05).sum()) if len(three) else 0,
            "weighted_median_same_sign_p05": int(((np.sign(three.wmedian) == np.sign(three.beta)) & (three.wmedian_p < 0.05)).sum()) if len(three) else 0,
            "steiger_correct_direction": int(sig.steiger_correct_direction.sum())}


def run(write: bool = True) -> dict:
    st = pd.read_parquet(RAW / "extra" / "ot_study.parquet", columns=["studyId", "nSamples"]).set_index("studyId")["nSamples"]
    rng = np.random.default_rng(RNG_SEED)
    out = {"milestone": "B15-mr-sensitivity", "date": date.today().isoformat(), "atlas": ATLAS, "n_outcome": N_OUTCOME, "bootstrap": {"draws": N_BOOT, "seed": RNG_SEED},
           "preregistered_in": "evals/history.md, B15 pre-registration: the sensitivity of the Block 13 Mendelian-randomisation layers, before it was computed", "layers": {}}
    controls = {}
    for layer in LAYERS:
        if not (PROCESSED / LAYERS[layer][0]).exists():
            out["layers"][layer] = {"status": "table missing"}
            continue
        t = layer_table(layer, st, rng)
        out["layers"][layer] = summarise(t)
        if write:
            t.to_parquet(PROCESSED / f"mr_sensitivity_b15_{layer}.parquet", index=False)
        for g in POSITIVE_CONTROLS:
            r = t[t.gene == g]
            if len(r):
                x = r.iloc[0]
                controls.setdefault(g, {})[layer] = {k: (None if pd.isna(x.get(k)) else (float(x[k]) if k not in ("n",) else int(x[k]))) for k in ("n", "q", "het_p", "q_random", "p_fixed", "p_random") if k in x}
    out["positive_controls"] = controls
    if write:
        SUMMARY.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8", newline="\n")
    return out


if __name__ == "__main__":
    print(json.dumps(run(), indent=1))
