"""Grouped AP, exact tied-cutoff bounds and retrospective feature sensitivity."""
import pandas as pd
import numpy as np
from .integrate import compute, load


def grouped(score, positive, ks):
    v = np.asarray(score, float)
    y = np.asarray(positive)
    if y.dtype != bool or v.ndim != 1 or v.shape != y.shape or not np.isfinite(v).all():
        raise ValueError("Invalid aligned scores or labels")
    if not y.any():
        raise ValueError("No reference positives")
    _, idx, counts = np.unique(-np.round(v, 9), return_inverse=True, return_counts=True)
    hits = np.bincount(idx, weights=y).astype(int)
    n, h = counts.cumsum(), hits.cumsum()
    ap = np.dot(h / n, hits) / y.sum()
    for k in ks:
        if not 1 <= k <= len(v):
            raise ValueError("Invalid cutoff")
        j = np.searchsorted(n, k)
        before = h[j] - hits[j]
        places = k - (n[j] - counts[j])
        lo = before + max(0, places - (counts[j] - hits[j]))
        hi = before + min(places, hits[j])
        mean = before + places * hits[j] / counts[j]
        yield dict(k=k, universe=len(v), references=y.sum(), prevalence=y.mean(),
                   tie_size=counts[j], tie_references=hits[j], minimum=lo,
                   expected=mean, maximum=hi, expected_precision=mean/k,
                   expected_recall=mean/y.sum(), grouped_ap=ap)


def run():
    t = compute()
    if __package__ == "ucatlas":
        from .evaluate import clinical_targets
        from .profiles import components
        t = components(t)
    else:
        from .outcomes import clinical_targets
    ct = clinical_targets()
    if t.gene.duplicated().any() or ct.gene.duplicated().any():
        raise ValueError("Repeated candidate")
    gold = set(ct.gene)
    future = set(ct.loc[ct.holdout, "gene"])
    weights = load()["profiles"]["target"]
    sw = load()["convergence"]["stream_weights"]
    matrix = t[["c_" + k for k in weights]].to_numpy(float)
    base = np.array(list(weights.values()))
    models = {"convergence": t.score.to_numpy(), "target": matrix @ base,
              "predicted_only": t.c_tractability_predicted.to_numpy(),
              "without_literature_and_tractability": (t.score - sw["literature"]*t.c_literature
                                                     - sw["tractability"]*t.c_tractability).to_numpy()}
    for j, k in enumerate(weights):
        for factor in (0, 0.5, 2):
            w = base.copy()
            w[j] *= factor
            models[f"target_{k}_x{factor}"] = matrix @ w
    rows = []
    for group, excluded, refs in [("all", set(), gold), ("later_retrospective", gold-future, future)]:
        keep = ~t.gene.isin(excluded).to_numpy()
        y = t.gene.isin(refs).to_numpy()[keep]
        for name, value in models.items():
            for record in grouped(value[keep], y, (20, 50, 100, 200, 500)):
                rows.append(dict(group=group, model=name, **record))
    return pd.DataFrame(rows)


if __name__ == "__main__":
    import sys
    table = run()
    table.to_csv(sys.argv[1], index=False, mode="x")
    print(table.query("group=='all' and k==100").iloc[:4][
        ["model", "tie_size", "minimum", "expected", "maximum", "grouped_ap"]].to_string(index=False))
