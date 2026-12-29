"""B14: Plotly figures for the Pathways and Genetics tabs, of the same kinds as in the colitis report.

Every figure is built from data/processed (the germline Mendelian-randomisation tables and the pathway and transcription-factor
activities); nothing comes from text.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
import plotly.graph_objects as go

from .paths import PROCESSED
from .report_figures import CAT, GRAY, _html

COHORTS = ("CPTAC", "TCGA-KIRC")


def _mr(layer: str) -> pd.DataFrame:
    return pd.read_parquet(PROCESSED / f"germline_mr_{layer}.parquet")


def mr_volcano(layer: str, title: str, label_n: int = 15) -> str:
    r = _mr(layer)
    y = -np.log10(r.p.clip(lower=1e-300))
    sig = r.q < 0.05
    col = np.where(~sig, "rgba(137,135,129,.45)", np.where(r.beta > 0, "#c03130", "#184f95"))
    fig = go.Figure(go.Scattergl(x=r.beta, y=y, mode="markers", marker=dict(size=5, color=col), text=r.gene,
                                 hovertemplate="%{text}<br>log OR %{x:.2f}<br>-log10 p %{y:.1f}<extra></extra>"))
    lab = r[sig].nsmallest(label_n, "p")
    fig.add_trace(go.Scatter(x=lab.beta, y=-np.log10(lab.p.clip(lower=1e-300)), mode="markers+text", text=lab.gene, textposition="top center",
                             textfont=dict(size=9), marker=dict(size=7, color="#1c1c1b"), hoverinfo="skip"))
    fig.update_xaxes(title="log odds ratio of ccRCC per SD")
    fig.update_yaxes(title="−log10 p")
    return _html(fig, 450, f"{title}: {len(r):,} genes, {int(sig.sum())} with q < 0.05", showlegend=False)


def mr_agreement() -> str | None:
    p = _mr("plasma").set_index("gene")
    k = _mr("kidney_tissue_eqtl").set_index("gene")
    j = p[["beta", "q"]].merge(k[["beta", "q"]], left_index=True, right_index=True, suffixes=("", "_kidney"), how="inner")
    if j.empty:
        return None
    sig = (j.q < 0.05) | (j.q_kidney < 0.05)
    fig = go.Figure()
    fig.add_trace(go.Scatter(x=j.loc[~sig, "beta"], y=j.loc[~sig, "beta_kidney"], mode="markers", name="neither significant",
                             marker=dict(color=GRAY, size=5, opacity=.5), text=j.index[~sig],
                             hovertemplate="%{text}: plasma %{x:.2f}, kidney %{y:.2f}<extra></extra>"))
    s = j[sig]
    fig.add_trace(go.Scatter(x=s.beta, y=s.beta_kidney, mode="markers+text", name="significant in at least one", marker=dict(color=CAT[1], size=8),
                             text=s.index, textposition="top center", textfont=dict(size=9),
                             hovertemplate="%{text}: plasma %{x:.2f}, kidney %{y:.2f}<extra></extra>"))
    fig.add_hline(y=0, line=dict(color=GRAY, width=1))
    fig.add_vline(x=0, line=dict(color=GRAY, width=1))
    same = float((np.sign(j.beta) == np.sign(j.beta_kidney)).mean())
    fig.update_xaxes(title="log OR per SD of plasma protein (UKB-PPP)")
    fig.update_yaxes(title="log OR per SD of kidney cortex expression (GTEx v10)")
    return _html(fig, 450, f"Blood and kidney genetics: {len(j)} genes tested in both ({same:.0%} same sign)")


def pathway_bars() -> str:
    d = pd.read_parquet(PROCESSED / "pathway_activity.parquet")
    d = d[d.kind == "pathway"]
    m = d.pivot_table(index="source", columns="cohort", values="t")[list(COHORTS)]
    m = m.loc[m.mean(axis=1).sort_values().index]
    fig = go.Figure()
    for c, col in zip(COHORTS, (CAT[0], CAT[1])):
        q = d[d.cohort == c].set_index("source").reindex(m.index)
        fig.add_trace(go.Bar(x=m[c], y=m.index, orientation="h", name=c, marker_color=col, customdata=np.c_[q["diff"], q["padj"]],
                             hovertemplate="%{y} · " + c + ": t %{x:.1f}, difference %{customdata[0]:.2f}, adjusted p %{customdata[1]:.1e}<extra></extra>"))
    fig.update_layout(barmode="group")
    fig.update_xaxes(title="activity t, tumour against normal kidney")
    return _html(fig, 520, "Pathway activity in ccRCC (PROGENy), two cohorts")


def tf_bars(n: int = 10) -> str:
    d = pd.read_parquet(PROCESSED / "tf_activity.parquet")
    d = d[d.kind == "tf"]
    both = d.pivot_table(index="source", columns="cohort", values="t")[list(COHORTS)].dropna()
    padj = d.pivot_table(index="source", columns="cohort", values="padj").reindex(both.index)
    mean = both.mean(axis=1).sort_values()
    pick = pd.concat([mean.head(n), mean.tail(n)])
    sig = (padj.loc[pick.index] < 0.05).all(axis=1)
    col = [CAT[7] if (t > 0 and s) else CAT[0] if (t < 0 and s) else GRAY for t, s in zip(pick, sig)]
    fig = go.Figure(go.Bar(x=pick.values, y=pick.index, orientation="h", marker_color=col, customdata=np.c_[both.loc[pick.index, COHORTS[0]], both.loc[pick.index, COHORTS[1]]],
                           hovertemplate="%{y}: mean t %{x:.1f} (CPTAC %{customdata[0]:.1f}, TCGA-KIRC %{customdata[1]:.1f})<extra></extra>"))
    fig.update_xaxes(title="mean activity t, tumour against normal kidney (coloured: BH < 0.05 in both cohorts)")
    return _html(fig, max(380, 20 * len(pick) + 110), "Transcription-factor activity in ccRCC (CollecTRI)", showlegend=False)
