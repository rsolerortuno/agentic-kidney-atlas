"""Offline regression tests. Run with python tests/test_integrity_offline.py."""
import ast
import runpy
import unittest
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src" / "ccrcc"
UC = SRC.name == "ucatlas"
direction = runpy.run_path(str(SRC / "semantic.py"))["_direction"]


def ranking():
    # Exercise the actual function body without importing FastMCP or opening the graph.
    path = SRC / "mcp_servers" / "omics.py"
    node = next(n for n in ast.parse(path.read_text(encoding="utf8")).body
                if isinstance(n, ast.FunctionDef) and n.name == "top_genes")
    node.decorator_list = []
    ns = dict(pd=pd, LAYERS=("protein",), COHORT_TEXT=dict.fromkeys(range(8)),
              _meta=lambda: pd.DataFrame(dict(gene=["A", "B"], meta_log2fc=[1., -2.],
                  meta_padj=[.01, .01], n_sig_up=[3, 2], n_sig_down=[0, 3])).set_index("gene"),
              meta_analysis=lambda g: g,
              load=lambda: {"omics": {"padj": .05, "min_abs_log2fc": {"protein": .5}}},
              _de=lambda: pd.DataFrame(dict(layer=["protein"]*2, padj=[.01]*2,
                                             log2fc=[1., -2.], gene=["A", "B"])),
              _row=lambda r: r.gene)
    exec(compile(ast.Module([node], []), str(path), "exec"), ns)
    return ns["top_genes"]


class Regression(unittest.TestCase):
    def check_text(self, text, value=0.058):
        return direction(text, "SORT1", [dict(type="omics_de", significant=True,
                         layer="rna", gene="SORT1", log2fc=value, padj=.001)])

    def test_noun(self):
        self.assertTrue(self.check_text("SORT1 RNA log2FC = 0.058. Strong expression downregulation predicted across liver tissues."))

    def test_negated(self):
        self.assertTrue(self.check_text("SORT1 RNA was not increased."))

    def test_controls(self):
        self.assertFalse(self.check_text("SORT1 RNA was increased."))
        self.assertFalse(self.check_text("SORT1 RNA was not decreased."))
        self.assertTrue(self.check_text("SORT1 RNA was decreased."))

    def test_negative_effect(self):
        self.assertTrue(self.check_text("SORT1 RNA up-regulation.", -1))

    def test_case(self):
        self.assertEqual(ranking()(direction=" UP ".strip()), ["A"])

    def test_mixed(self):
        self.assertEqual(ranking()(direction="up"), ["A"])
        self.assertEqual(ranking()(direction="down"), ["B"])

    def test_invalid(self):
        with self.assertRaises(ValueError):
            ranking()(direction="sideways")

    def test_limits(self):
        with self.assertRaises(ValueError):
            ranking()(n=-1)


    def test_denial_scope(self):
        check = self.check_text
        assert check("SORT1 RNA was not significantly upregulated.")
        assert check("SORT1 RNA was neither increased nor decreased.")
        assert not check("SORT1 RNA was not significantly decreased.")
        assert not check("SORT1 RNA was not only increased but also replicated.")


if __name__ == "__main__":
    unittest.main()
