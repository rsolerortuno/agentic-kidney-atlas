"""The architecture picture is generated from the repository: the agents, servers and tools of the code and the tabs of the committed report."""
import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def _generator():
    spec = importlib.util.spec_from_file_location("make_architecture_svg", ROOT / "scripts" / "make_architecture_svg.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_the_picture_is_what_the_repository_produces():
    mod = _generator()
    pkg = "ccrcc" if (ROOT / "src" / "ccrcc").exists() else "colitis"
    committed = (ROOT / "assets" / "architecture.svg").read_text(encoding="utf-8")
    assert committed == mod.build(ROOT, pkg), "the agents, servers, tools or tabs changed: uv run python scripts/make_architecture_svg.py"


def test_the_picture_names_every_specialist_agent_and_server_of_the_code():
    mod = _generator()
    inv = mod._load_inventory(ROOT)
    svg = (ROOT / "assets" / "architecture.svg").read_text(encoding="utf-8")
    for a, info in inv["agents"].items():
        name = mod.AGENT_NAMES.get(a) if info["writes"] else mod.ROLE_NAMES.get(a)
        assert name and all(w in svg for w in name.replace("&", "&amp;").split()), a                 # a long name is wrapped over two lines
    specialist = {k: v for k, v in inv["servers"].items() if v["tools"] is not None}
    assert f"MCP servers: {len(specialist)} servers, {sum(len(v['tools']) for v in specialist.values())} read-only tools" in svg


def test_the_committed_report_embeds_the_current_picture():
    """The README, the guide and the overview of the interactive report show assets/architecture.png: when it changes, render the report again."""
    import base64
    report = next((ROOT / "reports").glob("*_report.html"))
    png = base64.b64encode((ROOT / "assets" / "architecture.png").read_bytes()).decode()
    assert f"data:image/png;base64,{png}" in report.read_text(encoding="utf-8"), "render the report again (scripts/render.py) and commit it: it embeds an older picture"
