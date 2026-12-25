"""Guard for the code-hygiene finding of the Block 16 review: no mutable default arguments in the package."""
from __future__ import annotations

import ast
from pathlib import Path

SRC = Path(__file__).resolve().parents[1] / "src" / "ccrcc"
MUTABLE_CALLS = {"list", "dict", "set", "defaultdict", "deque", "Counter", "OrderedDict", "bytearray"}
MUTABLE_LITERALS = (ast.List, ast.Dict, ast.Set, ast.ListComp, ast.DictComp, ast.SetComp)


def mutable_defaults() -> list[str]:
    hits = []
    for path in sorted(SRC.rglob("*.py")):
        tree = ast.parse(path.read_text(encoding="utf-8"), filename=str(path))
        for node in ast.walk(tree):
            if not isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.Lambda)):
                continue
            for d in [*node.args.defaults, *[k for k in node.args.kw_defaults if k is not None]]:
                is_call = isinstance(d, ast.Call) and isinstance(d.func, ast.Name) and d.func.id in MUTABLE_CALLS
                if isinstance(d, MUTABLE_LITERALS) or is_call:
                    hits.append(f"{path.relative_to(SRC).as_posix()}:{d.lineno}")
    return hits


def test_no_function_of_the_package_has_a_mutable_default_argument():
    assert mutable_defaults() == []
