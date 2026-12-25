"""Mutation probe: how many single changes to a function would the tests of its module notice? (a development tool; the same file is in both atlas repositories)

It changes one operator, one numeric constant or one Boolean at a time inside the named functions of a module (+ and -, * and /, < and <=, > and >=, == and !=, and and or, `not`
removed, a constant moved by one or doubled, a bool flipped), runs the given tests after each change and reports the changes that no test noticed (the survivors). Many survivors are
equivalent changes (a rounding digit, a default argument, a comparison that cannot matter); the others are the checks that a test is missing. The file is written back byte for byte after
every run; the probe refuses to start when the module has uncommitted changes or when the tests do not pass on the unchanged module (a mistyped test path would otherwise make every change look caught).

    python scripts/mutation_probe.py src/ucatlas/qtl_mr.py harmonise,per_study tests/test_qtl_mr.py,tests/test_qtl_mr_engine.py --max 120 --seed 1

Run it from the repository root. Do not run it on the scoring files that the held-out validation pins by hash (integrate, profiles, evaluate, config, scores, outcomes): the probe restores them,
but they are not to be edited at all.
"""
from __future__ import annotations

import argparse
import ast
import hashlib
import os
import random
import subprocess
import sys
from pathlib import Path

SWAP = {ast.Add: ast.Sub, ast.Sub: ast.Add, ast.Mult: ast.Div, ast.Div: ast.Mult}
CMP = {ast.Lt: ast.LtE, ast.LtE: ast.Lt, ast.Gt: ast.GtE, ast.GtE: ast.Gt, ast.Eq: ast.NotEq, ast.NotEq: ast.Eq}


class _Walker(ast.NodeVisitor):
    """Visits the nodes of the chosen functions; subclasses decide what to do at each mutation site."""

    def __init__(self, funcs):
        self.funcs, self.inside = set(funcs), 0

    def visit_FunctionDef(self, node):
        hit = node.name in self.funcs
        self.inside += hit
        self.generic_visit(node)
        self.inside -= hit


class Sites(_Walker):
    def __init__(self, funcs):
        super().__init__(funcs)
        self.sites = []

    def add(self, node, kind):
        if self.inside:
            self.sites.append((node.lineno, node.col_offset, kind, type(node).__name__))

    def visit_BinOp(self, node):
        if type(node.op) in SWAP:
            self.add(node, "binop")
        self.generic_visit(node)

    def visit_Compare(self, node):
        if len(node.ops) == 1 and type(node.ops[0]) in CMP:
            self.add(node, "cmp")
        self.generic_visit(node)

    def visit_BoolOp(self, node):
        self.add(node, "boolop")
        self.generic_visit(node)

    def visit_UnaryOp(self, node):
        if isinstance(node.op, ast.Not):
            self.add(node, "not")
        self.generic_visit(node)

    def visit_Constant(self, node):
        if isinstance(node.value, (bool, int, float)):
            self.add(node, "const")

    def visit_JoinedStr(self, node):          # f-strings are not mutated
        pass


class Mutate(ast.NodeTransformer):
    def __init__(self, funcs, target):
        self.funcs, self.target, self.inside, self.done = set(funcs), target, 0, False

    def visit_FunctionDef(self, node):
        hit = node.name in self.funcs
        self.inside += hit
        node = self.generic_visit(node)
        self.inside -= hit
        return node

    def hit(self, node, kind):
        return self.inside and not self.done and (node.lineno, node.col_offset, kind, type(node).__name__) == self.target

    def visit_BinOp(self, node):
        self.generic_visit(node)
        if type(node.op) in SWAP and self.hit(node, "binop"):
            node.op, self.done = SWAP[type(node.op)](), True
        return node

    def visit_Compare(self, node):
        self.generic_visit(node)
        if len(node.ops) == 1 and type(node.ops[0]) in CMP and self.hit(node, "cmp"):
            node.ops, self.done = [CMP[type(node.ops[0])]()], True
        return node

    def visit_BoolOp(self, node):
        self.generic_visit(node)
        if self.hit(node, "boolop"):
            node.op, self.done = (ast.Or() if isinstance(node.op, ast.And) else ast.And()), True
        return node

    def visit_UnaryOp(self, node):
        self.generic_visit(node)
        if isinstance(node.op, ast.Not) and self.hit(node, "not"):
            self.done = True
            return node.operand
        return node

    def visit_Constant(self, node):
        if isinstance(node.value, (bool, int, float)) and self.hit(node, "const"):
            v = node.value
            self.done = True
            return ast.copy_location(ast.Constant((not v) if isinstance(v, bool) else (v + 1 if isinstance(v, int) else (1.0 if v == 0 else v * 2))), node)
        return node


def probe(module: Path, funcs: list[str], tests: list[str], max_mutants: int = 120, seed: int = 1, timeout: int = 180) -> tuple[int, list[tuple]]:
    """Returns (number caught, survivors); each survivor is (line, column, kind, node type)."""
    if subprocess.run(["git", "diff", "--quiet", "--", str(module)], check=False).returncode != 0:
        raise SystemExit(f"{module} has uncommitted changes: commit or stash them first")
    env = {**os.environ, "PYTHONDONTWRITEBYTECODE": "1"}
    base = subprocess.run([sys.executable, "-B", "-m", "pytest", *tests, "-x", "-q", "-p", "no:cacheprovider"], capture_output=True, text=True, timeout=timeout * 3, check=False, env=env)
    if base.returncode != 0:      # a mistyped test path or a failing test would make every change look caught
        raise SystemExit(f"the tests do not pass on the unchanged module (pytest exit code {base.returncode}); nothing was probed:\n" + "\n".join(base.stdout.splitlines()[-8:]))
    original = module.read_bytes()
    digest = hashlib.sha256(original).hexdigest()
    src = original.decode("utf-8")
    walker = Sites(funcs)
    walker.visit(ast.parse(src))
    sites = walker.sites
    random.Random(seed).shuffle(sites)
    sites = sites[:max_mutants]
    print(f"{module}: {len(walker.sites)} mutation sites in {funcs}; testing {len(sites)}", flush=True)
    caught, survivors = 0, []
    try:
        for site in sites:
            tree = ast.parse(src)
            m = Mutate(funcs, site)
            tree = m.visit(tree)
            ast.fix_missing_locations(tree)
            if not m.done:
                continue
            module.write_text(ast.unparse(tree), encoding="utf-8", newline="\n")
            try:
                r = subprocess.run([sys.executable, "-B", "-m", "pytest", *tests, "-x", "-q", "-p", "no:cacheprovider"], capture_output=True, text=True, timeout=timeout, check=False, env=env)
                noticed = r.returncode != 0
            except subprocess.TimeoutExpired:
                noticed = True
            if noticed:
                caught += 1
            else:
                survivors.append(site)
    finally:
        module.write_bytes(original)
    assert hashlib.sha256(module.read_bytes()).hexdigest() == digest, "the original file was not restored"
    return caught, survivors


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("module", type=Path)
    ap.add_argument("functions", help="comma-separated names of the functions to change")
    ap.add_argument("tests", help="comma-separated test files or ids to run after each change")
    ap.add_argument("--max", type=int, default=120, dest="max_mutants")
    ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args()
    caught, survivors = probe(a.module, a.functions.split(","), a.tests.split(","), a.max_mutants, a.seed)
    lines = a.module.read_text(encoding="utf-8").splitlines()
    print(f"caught {caught} of {caught + len(survivors)}; survivors {len(survivors)}")
    for ln, col, kind, name in sorted(survivors):
        print(f"  SURVIVOR line {ln} col {col} {kind}/{name}: {lines[ln - 1].strip()[:150]}")


if __name__ == "__main__":
    main()
