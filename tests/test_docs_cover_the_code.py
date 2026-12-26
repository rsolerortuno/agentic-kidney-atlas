"""The documents of this repository that describe code say what the code has: every MCP server and tool is in docs/mcp-setup.md with the right count, every
coverage declaration is in docs/coverage-standard.md with its state, and docs/expert-review.md names every command of the review module."""
import importlib.util
import json
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
_spec = importlib.util.spec_from_file_location("agentic_parity", ROOT / "scripts" / "agentic_parity.py")
ap = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(ap)
INV = ap.inventory(ROOT)


def _doc(name: str) -> str:
    return (ROOT / "docs" / name).read_text(encoding="utf-8")


def test_mcp_setup_lists_every_server_and_tool_with_its_count():
    doc = _doc("mcp-setup.md")
    servers = {k: v["tools"] for k, v in INV["servers"].items() if v["tools"] is not None}
    assert len(servers) == 5
    for key, tools in servers.items():
        row = re.search(rf"^\| `{re.escape(key)}` \| `[\w.]+` \| (\d+) \|", doc, re.M)
        assert row and int(row.group(1)) == len(tools), f"{key}: the summary table has {row and row.group(1)}, the code has {len(tools)}"
        assert f"**`{key}`** ({len(tools)} tools)" in doc, key
        for tool in tools:
            assert f"| `{tool}` |" in doc, f"{key}: tool {tool} is not in docs/mcp-setup.md"
    assert f"{sum(len(t) for t in servers.values())} tools in all" in doc


def test_mcp_setup_names_the_variables_the_servers_read():
    doc = _doc("mcp-setup.md")
    common = (ROOT / "src" / "ccrcc" / "mcp_servers" / "common.py").read_text(encoding="utf-8")
    spec = (ROOT / ".mcp.json").read_text(encoding="utf-8")
    for var in ("CCRCC_RUN_DIR", "ATLAS_BLINDING_MAP", "ATLAS_FAULT_SPEC"):
        assert var in doc and (var in common or var in spec), var


def test_coverage_standard_lists_every_declaration_with_its_state():
    doc = _doc("coverage-standard.md")
    data = json.loads((ROOT / "reproducibility" / "coverage_declarations.json").read_text(encoding="utf-8"))
    assert len(data["declarations"]) == 7
    for d in data["declarations"]:
        assert re.search(rf"^\| `{d['slot']}` \| .*\| `{d['classification']}` \| {d['audit_date']} \|", doc, re.M), d["slot"]
    for state in ap.STATES:
        assert f"`{state}`" in doc, state


def test_expert_review_document_names_every_command_of_the_module():
    doc = _doc("expert-review.md")
    src = (ROOT / "src" / "ccrcc" / "expert_review.py").read_text(encoding="utf-8")
    verbs = set(re.findall(r'"(prepare|validate|seed|score)"', src.split("def main", 1)[1]))
    assert verbs == {"prepare", "validate", "seed", "score"}
    for v in verbs:
        assert f"expert_review {v}" in doc or f"ccrcc.expert_review {v}" in doc, v
    assert "--second-pass" in doc and "evals/expert_review.json" in doc
