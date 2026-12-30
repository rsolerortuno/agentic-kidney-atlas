import json
from scripts.b18_codex import command, collect


def test_transport():
    cmd = command("omics-agent", "sample", True)
    assert "gpt-6.2-sol" in cmd
    assert "mcp_servers.cell-mcp.enabled=false" in cmd
    assert any("enabled_tools" in field and "cnv_frequency" in field for field in cmd)
    assert sum(x.endswith(".enabled=false") for x in command("synthesis", "sample")) == 5
    assert "gpt-6.3-astra" in command("single", "sample")


def test_audit_translation(tmp_path):
    raw = tmp_path / "events"
    output = tmp_path / "calls.jsonl"
    item = dict(type="mcp_tool_call", id="a", server="kg-mcp", tool="neighbors",
                result={"content": [{"type":"text", "text":"GENE_00014"}]})
    raw.write_text(json.dumps(dict(type="item.completed", item=item)))
    assert collect(raw, output)["tool_replies"] == 1
    assert json.loads(output.read_text())["message"]["content"][1]["content"] == item["result"]["content"]


def test_team_plan_is_offline_and_covers_all_servers():
    import subprocess
    import sys
    from pathlib import Path
    from scripts.b18_codex import SERVERS
    plan = subprocess.check_output([sys.executable,"scripts/b18_codex.py","2026-12-30_v2k20codexhteam2","--dry-run"],text=True)
    calls = [json.loads(line) for line in plan.splitlines()]
    assert len(calls)==7
    assert "gpt-6.3-astra" in calls[0]
    assert all("gpt-6.2-sol" in cmd for cmd in calls[1:])
    assert set(SERVERS)=={s for s in json.loads(Path(".mcp.json").read_text())["mcpServers"] if s.endswith("-mcp")}
    for server in SERVERS:
        assert any("mcp_servers."+server+".enabled_tools=" in arg for cmd in calls[1:] for arg in cmd)
