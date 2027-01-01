"""Sensitivity estimands for the published convergence score, preserving every legacy component."""
import json
from pathlib import Path
import numpy as np
import pandas as pd
from .integrate import compute, load, PROCESSED


def alternatives(values, available, weights):
    if not values.index.is_unique or not values.index.equals(available.index):
        raise ValueError("ambiguous gene alignment")
    if set(values) != set(weights) or set(available) != set(weights):
        raise ValueError("component mismatch")
    w = pd.Series(weights, dtype=float)
    if not np.isfinite(w).all() or (w <= 0).any():
        raise ValueError("weights")
    if available.isna().any().any() or not all(pd.api.types.is_bool_dtype(t) for t in available.dtypes):
        raise ValueError("unknown coverage")
    observed = values.where(available)
    if (observed.isna() & available).any().any() or np.isinf(observed.to_numpy(float)).any():
        raise ValueError("missing observed value")
    weight = available.mul(w).sum(axis=1)
    total = observed.mul(w).sum(axis=1, min_count=1)
    return pd.DataFrame(dict(covered_weight=weight / w.sum(), measured_sum=total,
                             complete_only=total.where(available.all(axis=1)),
                             adjusted=total * w.sum() / weight.where(weight > 0)))


def inputs():
    t = compute().set_index("gene")
    weights = load()["convergence"]["stream_weights"]
    ot = pd.read_parquet(PROCESSED / "external_ot_associations.parquet").set_index("symbol").reindex(t.index)
    mask = pd.DataFrame(index=t.index)
    mask["literature"] = t.n_literature.gt(0) | ot.dt_literature.notna()
    mask["genetics"] = ot.dt_genetic_association.notna()
    if __package__ == "ucatlas":
        records = json.loads((PROCESSED / "external_targets.json").read_bytes())
        meta = pd.read_parquet(PROCESSED / "meta.parquet").set_index("gene").reindex(t.index)
        mask["expression"] = t.meta_padj.notna() & t.meta_log2fc.notna()
        mask["replication"] = mask.expression & meta[["n_sig_up", "n_sig_down"]].notna().all(axis=1)
        mask["inflammation"] = t.paired_log2fc.notna() & t.paired_padj.notna()
        mask["tractability"] = [bool((records.get(g) or {}).get("open_targets")) for g in t.index]
    else:
        from .scores import tractability_table, _by_symbol
        cis = _by_symbol(PROCESSED / "layer_cis_dosage.parquet").reindex(t.index)
        dep = _by_symbol(PROCESSED / "layer_dependency.parquet").reindex(t.index)
        def pair(prefix):
            return t[prefix + "_log2fc"].notna() & t[prefix + "_padj"].notna()
        mask["omics"] = pair("rna") | pair("protein") | pair("phospho")
        measured = [(cis[k+"_rho"].notna() & cis[k+"_padj"].notna()) for k in ("rna", "protein")]
        mask["cnv"] = t.cnv_freq.notna() & (measured[0] | measured[1])
        mask["genetics"] |= t.mutation_padj.notna()
        mask["tractability"] = t.index.isin(tractability_table().index)
        mask["dependency"] = dep[["selectivity", "frac_ccrcc_dependent", "mean_effect_ccrcc"]].notna().all(axis=1)
        mask["replication"] = pair("tcga") & (pair("rna") | pair("protein"))
    values = t[["c_" + k for k in weights]].copy()
    values.columns = list(weights)
    if not np.allclose(values.mul(pd.Series(weights)).sum(axis=1), t.score, atol=1e-10, rtol=0):
        raise ValueError("legacy score drift")
    return t, values, mask, weights


def run(output):
    t, values, mask, weights = inputs()
    result = alternatives(values, mask, weights)
    result["legacy"] = t.score
    out = result.join(mask.add_prefix("available_")).join(values.where(mask).add_prefix("observed_"))
    out.to_csv(output, mode="x")
    return {"genes": len(out), "unavailable": (~mask).sum().to_dict(),
            "weights": weights, "comparable": result.notna().sum().to_dict(),
            "leaders": {k: (str(result[k].idxmax()) if result[k].notna().any() else None)
                        for k in ("legacy", "adjusted", "complete_only")}}


if __name__ == "__main__":
    import sys
    print(json.dumps(run(Path(sys.argv[1])), indent=2))
