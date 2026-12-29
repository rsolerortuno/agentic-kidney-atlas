"""Test the published MCP registrations with an in-memory decorator and service."""
import ast
import runpy
import tempfile
import unittest
import os
from pathlib import Path
from unittest.mock import patch

SRC = Path(__file__).resolve().parents[1] / "src/ccrcc"


def bind():
    registered = {}

    class Server:
        def tool(self):
            def register(f):
                registered[f.__name__] = f
                return f
            return register

    class Service:
        def explore_gene(self, **kw):
            return kw

    path = SRC / "atlas_app/mcp_server.py"
    tree = ast.parse(path.read_text(encoding="utf8"))
    nodes = [n for n in ast.walk(tree) if isinstance(n, ast.FunctionDef)
             and any(ast.unparse(d) == "server.tool()" for d in n.decorator_list)]
    ns = dict(server=Server(), svc=Service(), Any=object,
              guard=runpy.run_path(str(SRC / "integrity.py"))["guard"])
    exec(compile(ast.Module(nodes, []), str(path), "exec"), ns)
    return registered


class Registration(unittest.TestCase):
    def test_limit(self):
        with self.assertRaises(ValueError):
            bind()["explore_gene"]("fixture", "A", limit=-1)

    def test_trace(self):
        with tempfile.TemporaryDirectory() as d:
            log = Path(d) / "trace"
            with patch.dict(os.environ, {"ATLAS_INTEGRITY_LOG": str(log)}):
                tools = bind()
                self.assertEqual(len(tools), 8)
                self.assertEqual(tools["explore_gene"]("fixture", "A")["gene"], "A")
                self.assertTrue(log.exists())


if __name__ == "__main__":
    unittest.main()

