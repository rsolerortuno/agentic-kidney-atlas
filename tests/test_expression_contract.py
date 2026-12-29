"""Contract tests with synthetic metadata and isolated trace output."""
import json
import os
import runpy
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

api = runpy.run_path(str(Path(__file__).resolve().parents[1] / "src/ccrcc/integrity.py"))
ctx = dict(gene="A", layer="rna", contrast="case_vs_control",
           provenance=dict(commit="fixture", dataset_version="v1", input_hash="fixture", method="paired"))
row = dict(gene="A", layer="rna", contrast="case_vs_control", type="omics_de",
           source="fixture", evidence_id="EV:test:1", log2fc=1., padj=.4)


class Contracts(unittest.TestCase):
    def test_missing_and_zero(self):
        for value, expected in [(None, "unknown"), (0., "zero"), (-1., "negative")]:
            self.assertEqual(api["expression"](dict(row, log2fc=value), **ctx)["direction"], expected)

    def test_bindings(self):
        for k, v in [("gene", "B"), ("layer", "protein"), ("unit", "percent"),
                     ("contrast", "control_vs_case"), ("padj", 2), ("log2fc", float("nan")),
                     ("direction", "negative"), ("measurement_status", "failed")]:
            with self.subTest(field=k), self.assertRaises(ValueError):
                api["expression"](dict(row, **{k: v}), **ctx)


    def test_native(self):
        old = dict(row, unit="log2 FPKM", significant=False, padj=.001)
        del old["contrast"]
        with self.assertRaises(ValueError):
            api["adapt_legacy"](old, **ctx)
        metadata = dict(ctx["provenance"], source="fixture", source_contrast=ctx["contrast"])
        adapted = api["adapt_legacy"](old, **dict(ctx, provenance=metadata))
        self.assertEqual(adapted["native_unit"], "log2 FPKM")
        self.assertEqual(adapted["significance"], "non_significant")
        self.assertNotIn("contrast", old)

    def test_render(self):
        self.assertIn("positive log2FC=1.0 (non_significant)", api["render_expression"](row, **ctx))

    def test_limits_and_scope(self):
        def top_tfs(direction="up", n=4):
            return direction
        checked = api["guard"](top_tfs)
        self.assertEqual(checked(" DOWN "), "down")
        for args in [("bad",), ("up", -1), ("up", True)]:
            with self.assertRaises(ValueError):
                checked(*args)

    def test_trace_and_identity(self):
        def get_de_results(gene, layer="rna", query="private data"):
            return [row]
        tool = api["guard"](get_de_results, lambda x: {"old": "A"}.get(x, x))
        with tempfile.TemporaryDirectory() as d:
            path = Path(d) / "trace"
            with patch.dict(os.environ, {"ATLAS_INTEGRITY_LOG": str(path), "ATLAS_BLINDING_MAP": ""}):
                self.assertEqual(tool("old"), [row])
                for args in [("B",), ("A", "protein"), ("A", "unknown")]:
                    with self.assertRaises(ValueError):
                        tool(*args)
            raw = path.read_text(encoding="utf8")
            self.assertNotIn("private data", raw)
            events = list(map(json.loads, raw.splitlines()))
            self.assertEqual(events[0]["evidence_ids"], ["EV:test:1"])
            self.assertEqual([x["status"] for x in events], ["success"] + ["error"]*3)


if __name__ == "__main__":
    unittest.main()
