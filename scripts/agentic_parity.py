"""The agentic layer, slot by slot: the contract, its check against the code and the generated page.

The same file lives in both atlas repositories (colitis and ccRCC). The contract, `docs/agentic-layer-contract.json`, lists
every slot of the agentic layer with a state for each atlas: the specialist agents and support roles, the MCP servers and
their tools, the commands, the steps of the analysis command and the audit modules. `check()` compares the column of the
repository it runs in with that repository's code; `render()` writes `docs/agentic-layer-parity.md` from the contract.
Nothing here touches the graph, the scoring or any file pinned for the held-out validation.

  uv run python scripts/agentic_parity.py --check              # list the problems, exit 1 if there is any
  uv run python scripts/agentic_parity.py --write              # regenerate docs/agentic-layer-parity.md
  uv run python scripts/agentic_parity.py --peer ../other-repo # the two contract files must be identical
"""
from __future__ import annotations

import argparse
import ast
import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CONTRACT = Path("docs") / "agentic-layer-contract.json"
DOC = Path("docs") / "agentic-layer-parity.md"
STATES = ("functional_real", "not_implemented", "not_applicable_construct", "unavailable_data", "blocked_permissions",
          "fixture_only", "pending_review")
KINDS = ("agents", "servers", "tools", "commands", "steps", "audits")
COVERAGE_URL = "https://github.com/rsolerortuno/agentic-colitis-atlas/blob/main/docs/coverage-standard.md"
TOOL = re.compile(r"@mcp\.tool\([^)]*\)\s*\n\s*(?:async\s+)?def\s+(\w+)")


# ------------------------------------------------------------------ what the code has
def read(path: Path) -> str:
    return path.read_text(encoding="utf-8")


def detect_package(root: Path) -> str:
    """The Python package of the atlas, from the module paths of its MCP servers."""
    mcp = json.loads(read(root / ".mcp.json"))["mcpServers"]
    for spec in mcp.values():
        m = re.search(r"-m\s+(\w+)\.mcp_servers\.", " ".join(spec.get("args", [])))
        if m:
            return m.group(1)
    raise SystemExit("no MCP server of the form <package>.mcp_servers.<name> in .mcp.json")


def frontmatter(text: str) -> dict:
    lines = text.split("\n")
    if not lines or lines[0].strip() != "---":
        return {}
    out = {}
    for line in lines[1:]:
        if line.strip() == "---":
            break
        key, sep, value = line.partition(":")
        if sep:
            out[key.strip()] = value.strip()
    return out


def inventory(root: Path = ROOT) -> dict:
    """Agents, servers (with their tools), commands and AGENT_FILES of the repository at `root`."""
    pkg = detect_package(root)
    agents = {}
    for p in sorted((root / ".claude" / "agents").glob("*.md")):
        fm = frontmatter(read(p))
        m = re.search(r"Writes (agent_\w+\.json)", fm.get("description", ""))
        agents[p.stem] = {"tools": [t.strip() for t in fm.get("tools", "").split(",") if t.strip()],
                          "writes": m.group(1) if m else None}
    servers = {}
    for key, spec in json.loads(read(root / ".mcp.json"))["mcpServers"].items():
        m = re.search(r"-m\s+([\w.]+)", " ".join(spec.get("args", [])))
        module = m.group(1) if m else ""
        tools = None
        if module.startswith(f"{pkg}.mcp_servers."):
            path = (root / "src" / Path(*module.split("."))).with_suffix(".py")
            if path.exists():
                tools = TOOL.findall(read(path))
        servers[key] = {"module": module, "tools": tools}
    commands = {p.stem: read(p) for p in sorted((root / ".claude" / "commands").glob("*.md"))}
    return {"package": pkg, "agents": agents, "servers": servers, "commands": commands,
            "agent_files": agent_files(root, pkg)}


def agent_files(root: Path, pkg: str) -> tuple:
    """`AGENT_FILES` of src/<package>/verify.py, read without importing the package."""
    tree = ast.parse(read(root / "src" / pkg / "verify.py"))
    for node in ast.walk(tree):
        if isinstance(node, ast.Assign) and any(isinstance(t, ast.Name) and t.id == "AGENT_FILES" for t in node.targets):
            return tuple(ast.literal_eval(node.value))
    return ()


# ------------------------------------------------------------------ the contract
def load_contract(root: Path = ROOT) -> dict:
    return json.loads(read(root / CONTRACT))


def atlas_of(contract: dict, pkg: str) -> str:
    for key, meta in contract["atlases"].items():
        if meta["package"] == pkg:
            return key
    raise SystemExit(f"package {pkg!r} is not in the contract")


def tool_pairs(entry: dict) -> list[tuple[str, str]]:
    return [(s, t) for s, t in entry.get("tools", [])]


def check(root: Path = ROOT, contract: dict | None = None, check_doc: bool = True) -> list[str]:
    """Problems of this repository against the contract (an empty list means the column is true and complete)."""
    contract = contract if contract is not None else load_contract(root)
    inv = inventory(root)
    pkg = inv["package"]
    own = atlas_of(contract, pkg)
    atlases = list(contract["atlases"])
    problems: list[str] = []
    seen: set[str] = set()
    declared = {"agents": set(), "servers": set(), "tools": set(), "commands": set()}
    analysis_writes: set[str] = set()

    for section in contract["sections"]:
        kind = section["id"]
        if kind not in KINDS:
            problems.append(f"unknown section {kind!r}")
            continue
        for slot in section["slots"]:
            sid = slot.get("id", "?")
            if sid in seen:
                problems.append(f"{sid}: duplicated slot id")
            seen.add(sid)
            if not slot.get("title"):
                problems.append(f"{sid}: no title")
            states = set()
            names = set()
            for a in atlases:
                entry = slot.get(a)
                if not isinstance(entry, dict):
                    problems.append(f"{sid}: no entry for {a}")
                    continue
                state = entry.get("state")
                states.add(state)
                if state not in STATES:
                    problems.append(f"{sid}/{a}: state {state!r} is not one of the coverage states")
                    continue
                if state != "functional_real":
                    if not str(entry.get("reason", "")).strip():
                        problems.append(f"{sid}/{a}: state {state} without a reason")
                    continue
                names.add(json.dumps({k: v for k, v in entry.items() if k not in ("state", "reason")}, sort_keys=True))
            if len(names) > 1 and not str(slot.get("note", "")).strip():
                problems.append(f"{sid}: the two atlases use different artifacts and the slot has no note")
            entry = slot.get(own)
            if not isinstance(entry, dict) or entry.get("state") != "functional_real":
                continue
            problems += _check_artifact(root, inv, pkg, kind, slot, entry, declared, analysis_writes)

    # nothing in the code may be missing from the contract
    for name in sorted(set(inv["agents"]) - declared["agents"]):
        problems.append(f"undeclared agent: .claude/agents/{name}.md")
    for name in sorted(set(inv["servers"]) - declared["servers"]):
        problems.append(f"undeclared MCP server: {name}")
    code_tools = {(s, t) for s, v in inv["servers"].items() for t in (v["tools"] or [])}
    for s, t in sorted(code_tools - declared["tools"]):
        problems.append(f"undeclared tool: {s}.{t}")
    for name in sorted(set(inv["commands"]) - declared["commands"]):
        problems.append(f"undeclared command: .claude/commands/{name}.md")
    # every MCP tool an agent may call must exist
    for name, a in sorted(inv["agents"].items()):
        for tool in a["tools"]:
            m = re.fullmatch(r"mcp__([\w-]+)__(\w+)", tool)
            if not m:
                continue
            s, t = m.groups()
            if s not in inv["servers"]:
                problems.append(f"agent {name} lists {tool}: there is no MCP server {s} in .mcp.json")
            elif inv["servers"][s]["tools"] is not None and t not in inv["servers"][s]["tools"]:
                problems.append(f"agent {name} lists {tool}: {s} has no tool {t}")
    expected_files = analysis_writes | {"agent_single.json"}
    if set(inv["agent_files"]) != expected_files:
        problems.append("AGENT_FILES of verify.py differs from the analysis agents of the contract: "
                        f"only in verify.py {sorted(set(inv['agent_files']) - expected_files)}, "
                        f"only in the contract {sorted(expected_files - set(inv['agent_files']))}")
    if check_doc:
        path = root / DOC
        if not path.exists():
            problems.append(f"{DOC} does not exist: run scripts/agentic_parity.py --write")
        elif read(path) != render(contract, root):
            problems.append(f"{DOC} is not the page generated from the contract: run scripts/agentic_parity.py --write")
    return problems


def _check_artifact(root, inv, pkg, kind, slot, entry, declared, analysis_writes) -> list[str]:
    sid, out = slot["id"], []
    if kind == "agents":
        name = entry.get("agent")
        if name not in inv["agents"]:
            return [f"{sid}: .claude/agents/{name}.md does not exist"]
        declared["agents"].add(name)
        if slot.get("kind") == "analysis":
            w = inv["agents"][name]["writes"]
            if not w:
                out.append(f"{sid}: the description of {name} does not say which agent_*.json it writes")
            else:
                analysis_writes.add(w)
    elif kind == "servers":
        key = entry.get("server")
        if key not in inv["servers"]:
            return [f"{sid}: server {key} is not in .mcp.json"]
        declared["servers"].add(key)
    elif kind == "tools":
        for s, t in tool_pairs(entry):
            if s not in inv["servers"] or inv["servers"][s]["tools"] is None:
                out.append(f"{sid}: server {s} has no readable module")
            elif t not in inv["servers"][s]["tools"]:
                out.append(f"{sid}: {s} has no tool {t}")
            else:
                declared["tools"].add((s, t))
    elif kind == "commands":
        name = entry.get("command")
        if name not in inv["commands"]:
            return [f"{sid}: .claude/commands/{name}.md does not exist"]
        declared["commands"].add(name)
    elif kind == "steps":
        name, needle = entry.get("command"), str(entry.get("contains", "")).replace("{pkg}", pkg)
        if name not in inv["commands"]:
            out.append(f"{sid}: .claude/commands/{name}.md does not exist")
        elif needle not in inv["commands"][name]:
            out.append(f"{sid}: {name}.md does not contain {needle!r}")
    elif kind == "audits":
        module = entry.get("module")
        if not ((root / "src" / pkg / f"{module}.py").exists() or (root / "src" / pkg / module).is_dir()):
            out.append(f"{sid}: src/{pkg}/{module}.py does not exist")
    return out


# ------------------------------------------------------------------ the page
def _cell(slot: dict, atlas: str) -> str:
    entry = slot[atlas]
    if entry["state"] != "functional_real":
        return f"`{entry['state']}`"
    if "agent" in entry:
        return f"`{entry['agent']}`"
    if "server" in entry:
        return f"`{entry['server']}`"
    if "tools" in entry:
        servers = sorted({s for s, _ in tool_pairs(entry)})
        return ", ".join(f"`{t}`" for _, t in tool_pairs(entry)) + " · " + ", ".join(f"`{s}`" for s in servers)
    if "contains" in entry:
        return f"`{entry['contains']}`".replace("{pkg}", "<pkg>")
    if "command" in entry:
        return f"`{entry['command']}`"
    return f"`{entry.get('module', 'yes')}`"


def _why(slot: dict, atlases: dict) -> str:
    parts = []
    if slot.get("note"):
        parts.append(slot["note"].strip())
    for a, meta in atlases.items():
        e = slot[a]
        if e["state"] != "functional_real":
            parts.append(f"{meta['label']}: {e['reason'].strip()}")
    return " ".join(parts) if parts else "same"


def _esc(s: str) -> str:
    return s.replace("|", "\\|").replace("\n", " ")


def counts(contract: dict, atlas: str) -> dict:
    c = dict.fromkeys(("Analysis agents", "Support roles", "Specialist MCP servers", "MCP tools", "Commands",
                       "Pipeline steps built", "Audit modules built"), 0)
    total = {"Pipeline steps built": 0, "Audit modules built": 0}
    for section in contract["sections"]:
        for slot in section["slots"]:
            e = slot[atlas]
            ok = e["state"] == "functional_real"
            k = section["id"]
            if k == "agents":
                if ok:
                    c["Analysis agents" if slot.get("kind") == "analysis" else "Support roles"] += 1
            elif k == "servers":
                if ok and str(e.get("server", "")).endswith("-mcp"):
                    c["Specialist MCP servers"] += 1
            elif k == "tools":
                if ok:
                    c["MCP tools"] += len(tool_pairs(e))
            elif k == "commands":
                c["Commands"] += int(ok)
            elif k == "steps":
                total["Pipeline steps built"] += 1
                c["Pipeline steps built"] += int(ok)
            elif k == "audits":
                total["Audit modules built"] += 1
                c["Audit modules built"] += int(ok)
    return {k: (f"{v} of {total[k]}" if k in total else str(v)) for k, v in c.items()}


def render(contract: dict, root: Path = ROOT) -> str:
    atlases = contract["atlases"]
    keys = list(atlases)
    std = "docs/coverage-standard.md" if (root / "docs" / "coverage-standard.md").exists() else COVERAGE_URL
    head = [
        "# The agentic layer, slot by slot",
        "",
        "Colitis and ccRCC run the same engine (deterministic integration, an evidence graph, claim verification) with "
        "specialist agents that read the graph through MCP servers. This page compares the two atlases on that layer: which "
        "specialist agents and support roles exist, which MCP servers and tools the agents can call, which commands and "
        "pipeline steps run them and which audit modules test them.",
        "",
        "*Equal* means the same role in the same slot wherever both atlases have the data. Where one atlas lacks a slot, the "
        f"page says so with a state and a reason (the states of the [coverage standard]({std})): "
        + ", ".join(f"`{s}`" for s in STATES) + ".",
        "",
        "The page is generated from `docs/agentic-layer-contract.json` by `scripts/agentic_parity.py`; do not edit it by hand. "
        "`tests/test_agentic_parity.py` checks the column of this repository against its code and fails when an agent, a tool "
        "or a command is missing from the contract, so a difference cannot go undeclared. Both repositories carry the same "
        "contract file. The page compares what each atlas can do, not how well; for results see the evaluations.",
        "",
        "## Summary",
        "",
        "| | " + " | ".join(atlases[k]["label"] for k in keys) + " |",
        "|---|" + "---|" * len(keys),
    ]
    per = {k: counts(contract, k) for k in keys}
    for row in per[keys[0]]:
        head.append(f"| {row} | " + " | ".join(per[k][row] for k in keys) + " |")
    out = head + [""]
    for section in contract["sections"]:
        out += [f"## {section['title']}", ""]
        if section.get("intro"):
            out += [section["intro"].strip(), ""]
        out += ["| Slot | " + " | ".join(atlases[k]["label"] for k in keys) + " | Why they differ |",
                "|---|" + "---|" * len(keys) + "---|"]
        for slot in section["slots"]:
            out.append(f"| {_esc(slot['title'])} | " + " | ".join(_esc(_cell(slot, k)) for k in keys)
                       + f" | {_esc(_why(slot, atlases))} |")
        out.append("")
    return "\n".join(out).rstrip("\n") + "\n"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--write", action="store_true", help="regenerate docs/agentic-layer-parity.md")
    ap.add_argument("--check", action="store_true", help="check this repository against the contract")
    ap.add_argument("--peer", type=Path, help="path of the other atlas repository: its contract must be identical")
    a = ap.parse_args(argv)
    contract = load_contract()
    if a.write:
        (ROOT / DOC).write_text(render(contract), encoding="utf-8", newline="\n")
        print(f"wrote {DOC}")
    status = 0
    if a.check or not (a.write or a.peer):
        problems = check(check_doc=True)
        for p in problems:
            print("PROBLEM:", p)
        print(f"{len(problems)} problem(s)")
        status = 1 if problems else 0
    if a.peer:
        same = read(a.peer / CONTRACT) == read(ROOT / CONTRACT)
        print("peer contract identical" if same else "PROBLEM: the contract differs from the peer's")
        status = status or (0 if same else 1)
    return status


if __name__ == "__main__":
    sys.exit(main())
