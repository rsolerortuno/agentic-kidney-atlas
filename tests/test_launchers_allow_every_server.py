"""The launchers that run the agents headless allow every specialist MCP server of .mcp.json and, for the full command, the `python -m <package>` steps
(the ccRCC full-run launcher once forgot the pathway server, so that a specialist could not have called a tool)."""
import json
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PACKAGE = "ccrcc" if (ROOT / "src" / "ccrcc").exists() else "ucatlas"
AGENT_LAUNCHERS = ["scripts/run_informe.ps1", "scripts/run_informe.sh", "scripts/run_informe_k20.ps1", "scripts/run_b18v2_blinding.ps1"]
FULL_COMMAND_LAUNCHERS = ["scripts/run_informe.ps1", "scripts/run_informe.sh"]


def _specialist_servers() -> list[str]:
    spec = json.loads((ROOT / ".mcp.json").read_text(encoding="utf-8-sig"))["mcpServers"]
    out = []
    for name, s in spec.items():
        m = re.search(r"-m\s+([\w.]+)", " ".join(s.get("args", [])))
        if m and m.group(1).startswith(f"{PACKAGE}.mcp_servers."):
            out.append(name)
    return out


def test_every_launcher_allows_every_specialist_server():
    servers = _specialist_servers()
    assert len(servers) >= 4
    for rel in AGENT_LAUNCHERS:
        p = ROOT / rel
        if not p.exists():
            continue
        text = p.read_text(encoding="utf-8-sig")
        missing = [s for s in servers if f"mcp__{s}" not in text]
        assert not missing, f"{rel} does not allow {missing}"


def test_the_full_command_launchers_allow_the_module_steps_of_the_command():
    steps = set(re.findall(rf"uv run python -m ({PACKAGE}\.\w+)", (ROOT / ".claude" / "commands" / "informe.md").read_text(encoding="utf-8-sig")))
    assert steps, "the command has no python -m step"
    for rel in FULL_COMMAND_LAUNCHERS:
        text = (ROOT / rel).read_text(encoding="utf-8-sig")
        assert f"uv run python -m {PACKAGE}.*" in text, f"{rel} does not allow the module steps {sorted(steps)}"
