"""Integration checks with the author's local graph, without model calls."""
import asyncio
import sys
import json
from pathlib import Path
import pytest
from mcp import ClientSession, StdioServerParameters
from mcp.client.stdio import stdio_client
from ccrcc.paths import GRAPH_DB

GENE = "CXCR2" if "ccrcc" == "ucatlas" else "CA9"


@pytest.mark.skipif(not GRAPH_DB.exists(), reason="local graph required")
@pytest.mark.parametrize("module,operation,args", [
    ("omics", "get_de_results", {"gene": GENE}),
    ("kg", "search_literature", {"query": GENE, "k": 2}),
    ("pathway", "pathway_activity", {}),
    ("cell", "celltype_expression", {"gene": GENE}),
    ("external", "mr_hits", {"n": 2}),
])
def test_local_request(module, operation, args):
    async def probe():
        params = StdioServerParameters(command=sys.executable,
                                       args=["-B", "-m", "ccrcc.mcp_servers." + module],
                                       cwd=str(Path(__file__).resolve().parents[1]))
        async with stdio_client(params) as (r, w):
            async with ClientSession(r, w) as session:
                await session.initialize()
                tools = (await session.list_tools()).tools
                assert operation in {t.name for t in tools}
                result = await session.call_tool(operation, args)
                assert not result.isError and result.content
                records = [json.loads(c.text) for c in result.content]
                assert any(v and "error" not in v for v in records)
    asyncio.run(asyncio.wait_for(probe(), timeout=90))
