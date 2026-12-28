"""Architecture picture of one atlas as an SVG, with the counts read from the repository at --root.

What is read from the repository: the specialist agents, the support roles, the MCP servers with their tools (scripts/agentic_parity.py
inventory), the number of tabs of the committed report. What is written here: the layer texts and the few measured figures, each of which
is a sentence of the README of that atlas. One generator, the same file in both atlas repositories:
    uv run python scripts/make_architecture_svg.py            # writes assets/architecture.svg
    uv run python scripts/make_architecture_svg.py --check    # exit 1 when the committed file is not what the repository produces
(tests/test_architecture_svg.py runs the check, so the picture cannot fall behind the agents, servers and tools of the code).
This SVG is the checked drawing of what the picture must say (agents, servers, tools, tabs, numbers). The picture shown in the READMEs, the guides and the overview of each
interactive report is the illustrated assets/architecture.png: when this SVG changes, redraw the PNG and render the reports of BOTH atlases again (tests/test_architecture_svg.py checks that the report holds the current PNG).
"""
from __future__ import annotations

import argparse
import importlib.util
import re
from html import escape
from pathlib import Path

W = 1600
FONT = "'Segoe UI', 'Helvetica Neue', Arial, sans-serif"
INK, MUTED = "#1c2430", "#4b5968"

AGENT_NAMES = {"omics-agent": "Omics", "cell-agent": "Cells", "pathway-agent": "Pathways",
               "external-agent": "External genetics & drugs", "literature-agent": "Literature", "applied-agent": "Translational"}
ROLE_NAMES = {"relation-extractor": "Relation extractor", "claim-reader": "Claim reader", "expert-reviewer": "Expert reviewer",
              "literature-classifier": "Literature classifier"}
ORDER = ["omics-agent", "cell-agent", "pathway-agent", "external-agent", "literature-agent", "applied-agent"]

ATLASES = {
    "colitis": {
        "title": "Colitis multi-omic GraphRAG", "subtitle": "Evidence from eight omic layers, scored on one scale, read by agents and checked sentence by sentence",
        "report": "reports/uc_report.html",
        "chips": [("Biopsy RNA", "8 cohorts"), ("Cell mix of each biopsy", "tissue change or cells arriving"), ("Single cells", "4 atlases"),
                  ("Tissue sections", "Xenium · CosMx · Visium"), ("Proteomics", "does the RNA change reach the protein"),
                  ("Human genetics", "Open Targets · Mendelian randomisation · DNA-sequence effects"), ("Disease activity", "genes that follow severity"),
                  ("Pathways · signalling · treatment", "circuits and response to four biologics"), ("Literature", "checked word for word"),
                  ("Drugs · structure · safety · mouse", "tractability and colitis models")],
        "streams": "six streams", "lists": "five lists", "decision": "5 genes per list, from group A",
        "heldout": "Held-out validation: Spearman rho 0.83 and 0.77 in two colitis cohorts",
        "verifier": "none of 104 statements flagged, 21 specialist findings dropped before assembly; a reading check found 29 of 471 claims unsupported",
    },
    "ccrcc": {
        "title": "ccRCC multi-omic GraphRAG", "subtitle": "Evidence from tumour, cell and genetic layers, scored on one scale, read by agents and checked sentence by sentence",
        "report": "reports/ccrcc_report.html",
        "chips": [("Tumour against matched normal", "RNA · protein · phospho · 110 CPTAC tumours"), ("Copy number & mutations", "recurrent drivers, gains and losses"),
                  ("Replication & outcome", "TCGA-KIRC · four GEO cohorts · survival"), ("Cell-line CRISPR", "DepMap dependency"),
                  ("Purity & immune estimates", "tumour cells or infiltrating cells"), ("Single cells", "2 atlases"),
                  ("Tissue sections", "16 Visium sections · 38,836 spots"), ("Human genetics", "Open Targets · Mendelian randomisation (plasma, kidney, immune cells)"),
                  ("Treatment · pathways · signalling", "two trials · circuits"), ("Literature · drugs · safety · mouse", "tractability, surface proteins, normal organs")],
        "streams": "seven streams", "lists": "five lists", "decision": "5 genes per list (k = 20), from group A",
        "heldout": "Held-out validation: Spearman rho 0.86, 0.81 and 0.68 in three cohorts",
        "verifier": "none of 212 statements flagged; a reading check found 46 of 942 claims unsupported",
    },
}


def _load_inventory(root: Path) -> dict:
    spec = importlib.util.spec_from_file_location("agentic_parity_for_svg", root / "scripts" / "agentic_parity.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod.inventory(root)


def _wrap(text: str, width_px: float, size: float) -> list[str]:
    """Greedy wrap by an estimate of the text width (0.54 em per character)."""
    per = size * 0.54
    out, cur = [], ""
    for word in text.split():
        trial = (cur + " " + word).strip()
        if len(trial) * per > width_px and cur:
            out.append(cur)
            cur = word
        else:
            cur = trial
    if cur:
        out.append(cur)
    return out


class Svg:
    def __init__(self):
        self.parts: list[str] = []
        self.y = 0

    def add(self, s: str):
        self.parts.append(s)

    def text(self, x, y, s, size=16, weight=400, fill=INK, anchor="start"):
        self.add(f'<text x="{x:.0f}" y="{y:.0f}" font-size="{size}" font-weight="{weight}" fill="{fill}" text-anchor="{anchor}">{escape(s)}</text>')

    def box(self, x, y, w, h, fill, stroke, r=12, sw=1.5, dash=None):
        d = f' stroke-dasharray="{dash}"' if dash else ""
        self.add(f'<rect x="{x:.0f}" y="{y:.0f}" width="{w:.0f}" height="{h:.0f}" rx="{r}" fill="{fill}" stroke="{stroke}" stroke-width="{sw}"{d}/>')

    def card(self, x, y, w, h, title, body, fill, stroke, tsize=17, bsize=14.5, tag=None):
        self.box(x, y, w, h, fill, stroke)
        ty = y + 8 + tsize
        for line in _wrap(title, w - 24, tsize * 1.05):
            self.text(x + 12, ty, line, tsize, 700)
            ty += tsize + 3
        by = ty + 2
        for line in _wrap(body, w - 24, bsize):
            self.text(x + 12, by + bsize * 0.2, line, bsize, 400, MUTED)
            by += bsize + 4
        if tag:
            tw = len(tag) * 7.4 + 16
            self.box(x + w - tw - 8, y + h - 26, tw, 20, "#fff4d6", "#d9a400", r=10, sw=1)
            self.text(x + w - tw / 2 - 8, y + h - 12, tag, 12, 600, "#7a5a00", "middle")

    @staticmethod
    def measure(w, title, body, tsize=17, bsize=14.5, tag=None):
        tl = len(_wrap(title, w - 24, tsize * 1.05))
        bl = len(_wrap(body, w - 24, bsize)) if body else 0
        return 8 + tsize + (tl - 1) * (tsize + 3) + 2 + bl * (bsize + 4) + 16 + (22 if tag else 0)

    def row(self, x0, y, total_w, items, fill, stroke, gap=14, tsize=16, bsize=13.5, min_h=0):
        """Equal-height cards side by side; items are (title, body, tag). Returns the row height."""
        n = len(items)
        w = (total_w - (n - 1) * gap) / n
        h = max([min_h] + [self.measure(w, t, b, tsize, bsize, tag) for t, b, tag in items])
        for i, (t, b, tag) in enumerate(items):
            self.card(x0 + i * (w + gap), y, w, h, t, b, fill, stroke, tsize=tsize, bsize=bsize, tag=tag)
        return h

    def layer(self, y, h, title, fill, stroke):
        self.box(24, y, W - 48, h, fill, stroke, r=16, sw=2)
        self.text(44, y + 30, title, 22, 800)

    def arrow(self, y):
        self.add(f'<path d="M{W/2:.0f} {y:.0f} l0 22 m-8 -8 l8 8 l8 -8" fill="none" stroke="#7b8794" stroke-width="2.5" stroke-linecap="round" stroke-linejoin="round"/>')


def build(root: Path, atlas: str) -> str:
    A = ATLASES[atlas]
    inv = _load_inventory(root)
    agents = inv["agents"]
    analysis = [a for a in ORDER if a in agents and agents[a]["writes"]]
    roles = [r for r in ROLE_NAMES if r in agents]
    servers = {k: v for k, v in inv["servers"].items() if v["tools"] is not None}      # the specialist servers of this package, not the general Ask the Atlas server
    n_tools = sum(len(v["tools"] or []) for v in servers.values())
    html = (root / A["report"]).read_text(encoding="utf-8")
    tabs = len(re.findall(r'<section class="panel"', html)) or len(re.findall(r"data-name=", html))

    s = Svg()
    s.text(W / 2, 52, A["title"], 38, 800, INK, "middle")
    s.text(W / 2, 84, A["subtitle"], 19, 400, MUTED, "middle")
    y = 108

    # 1 data layers: two rows of five chips
    chips = A["chips"]
    inner = W - 48 - 40
    h1 = max(Svg.measure((inner - 4 * 12) / 5, t, b, 16, 13.5) for t, b in chips[:5])
    h2 = max(Svg.measure((inner - 4 * 12) / 5, t, b, 16, 13.5) for t, b in chips[5:])
    s.layer(y, 46 + h1 + 12 + h2 + 14, "Public data, one question per layer", "#eaf3fd", "#5b8def")
    s.row(44, y + 46, inner, [(t, b, None) for t, b in chips[:5]], "#ffffff", "#9bbcf2", gap=12, min_h=h1)
    s.row(44, y + 46 + h1 + 12, inner, [(t, b, None) for t, b in chips[5:]], "#ffffff", "#9bbcf2", gap=12, min_h=h2)
    y += 46 + h1 + 12 + h2 + 14 + 8
    s.arrow(y)
    y += 30

    # 2 deterministic analysis
    boxes = [("Score", f"convergence score ({A['streams']}) and target and biomarker profiles; weights fixed in config.yaml before the results were seen"),
             ("Lights", "nine green, amber, red or grey checks for each listed gene; grey adds nothing"),
             ("Lists and decision", f"{A['lists']}; the decision pool takes {A['decision']}"),
             ("Validation", A["heldout"].replace("Held-out validation: ", "Held-out cohorts: "))]
    h = max(Svg.measure((inner - 3 * 14) / 4, t, b, 16, 13.5) for t, b in boxes)
    s.layer(y, 46 + h + 14, "Deterministic analysis: no language model computes a number", "#f0ecfb", "#8b6fe0")
    s.row(44, y + 46, inner, [(t, b, None) for t, b in boxes], "#ffffff", "#c2b3f0", min_h=h)
    y += 46 + h + 14 + 8
    s.arrow(y)
    y += 30

    # 3 graph
    s.layer(y, 84, "Evidence graph (SQLite)", "#e3f6f2", "#3aaf9a")
    s.text(44, y + 62, "Every result is a claim attached to an evidence record with its value, dataset and date; a claim without a record is refused; the graph is pinned by hash.", 15.5, 400, MUTED)
    y += 84 + 8
    s.arrow(y)
    y += 30

    # 4 servers
    items = [(name, f"{len(v['tools'] or [])} tools", None) for name, v in servers.items()]
    h = max(Svg.measure((inner - (len(items) - 1) * 14) / len(items), t, b, 16, 14) for t, b, _ in items)
    s.layer(y, 44 + h + 14, f"MCP servers: {len(servers)} servers, {n_tools} read-only tools", "#e8f6e8", "#4caf50")
    s.row(44, y + 44, inner, items, "#ffffff", "#a5d6a7", tsize=16, bsize=14, min_h=h)
    y += 44 + h + 14 + 8
    s.arrow(y)
    y += 30

    # 5 agents
    role_text = {"relation-extractor": "reads abstracts into verified relations", "claim-reader": "splits every claim and checks it against its record",
                 "expert-reviewer": "reads the decision as an expert, with PubMed citations", "literature-classifier": "classifies what each paper says about a candidate"}
    a_items = [(AGENT_NAMES.get(a, a), "", None) for a in analysis]
    ha = max(Svg.measure((inner - (len(a_items) - 1) * 12) / len(a_items), t_, "", 15.5, 12) for t_, _, _ in a_items)
    r_items = [("Orchestrator", "chooses the targets to test first from the pools and writes the summary", None)]
    r_items += [(ROLE_NAMES[r], role_text[r], None) for r in roles]
    hr = max(Svg.measure((inner - (len(r_items) - 1) * 12) / len(r_items), t_, b_, 15.5, 13, tag) for t_, b_, tag in r_items)
    s.layer(y, 44 + ha + 12 + hr + 14, f"Claude Code orchestration: {len(analysis)} specialist agents and {len(roles)} support roles", "#fdf2de", "#f0a030")
    s.row(44, y + 44, inner, a_items, "#ffffff", "#f5cb8a", gap=12, tsize=15.5, bsize=12, min_h=ha)
    s.row(44, y + 44 + ha + 12, inner, r_items, "#ffffff", "#f5cb8a", gap=12, tsize=15.5, bsize=13, min_h=hr)
    y += 44 + ha + 12 + hr + 14 + 8
    s.arrow(y)
    y += 30

    # 6 checks
    checks = [("Verifier", "record exists and belongs to the gene · number, unit and sign · direction · cohort scope · record not changed · " + A["verifier"], None),
              ("Reading check", "every claim of every finding and paragraph read against the record it cites; a quote must be verbatim", None),
              ("Expert review", "a verdict per decision card; every fact it adds is a verbatim sentence of a peer-reviewed abstract", None),
              ("Audits", "sabotage test of the verifier · tool fault injection, six modes · epistemic blinding of gene and drug names", None)]
    h = max(Svg.measure((inner - 3 * 14) / 4, t_, b_, 16, 13, tag) for t_, b_, tag in checks)
    s.layer(y, 44 + h + 14, "Checks that no agent can skip", "#fbe9ee", "#e0607e")
    s.row(44, y + 44, inner, checks, "#ffffff", "#f0a6b8", tsize=16, bsize=13, min_h=h)
    y += 44 + h + 14 + 8
    s.arrow(y)
    y += 30

    # 7 report
    s.layer(y, 82, f"Interactive report: {tabs} tabs", "#e9edfb", "#6b80e0")
    s.text(44, y + 62, "Python builds the HTML; every sentence carries its citations; the decision tab shows the pools, the orchestrator's choice and the reviewer's verdicts.", 15.5, 400, MUTED)
    y += 82 + 10

    s.box(24, y, W - 48, 44, "#eef0f2", "#9aa5b1", r=12)
    s.text(W / 2, y + 28, "Reproducibility: frozen local inputs · SHA-256 hashes · saved model outputs · offline rebuild", 16, 600, MUTED, "middle")
    y += 44 + 20

    body = "\n".join(s.parts)
    y = int(round(y))
    return (f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {y}" width="{W}" height="{y}" font-family="{FONT}" role="img" '
            f'aria-label="{escape(A["title"])}: data layers, deterministic analysis, evidence graph, MCP servers, agents, checks and report">\n'
            f'<rect width="{W}" height="{y}" fill="#ffffff"/>\n{body}\n</svg>\n')


def main() -> int:
    ap = argparse.ArgumentParser()
    root = Path(__file__).resolve().parents[1]
    ap.add_argument("--root", type=Path, default=root)
    ap.add_argument("--out", type=Path, default=None, help="default: <root>/assets/architecture.svg")
    ap.add_argument("--check", action="store_true", help="exit 1 when the file differs from what the repository produces")
    a = ap.parse_args()
    pkg = "ccrcc" if (a.root / "src" / "ccrcc").exists() else "colitis"
    a.out = a.out or a.root / "assets" / "architecture.svg"
    svg = build(a.root, pkg)
    if a.check:
        return 0 if a.out.exists() and a.out.read_text(encoding="utf-8") == svg else 1
    a.out.write_text(svg, encoding="utf-8", newline="\n")
    print(f"{a.out}: {len(svg)} bytes")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
