"""MCP tool fault injection (src/ccrcc/fault_injection.py): exact invariance when off, the six modes on ccRCC records, every tool audited at the
server boundary, nested records, the spec builder and one real tool reply. The same modes the colitis atlas tests."""
import copy
import importlib
import json
import math
import re
from pathlib import Path

import numpy as np
import pytest

from ccrcc.fault_injection import MODES, apply_fault, build_fault_specs
from ccrcc.mcp_servers import common
from ccrcc.paths import GRAPH_DB, PROCESSED, ROOT

HAVE_GRAPH = GRAPH_DB.exists() and GRAPH_DB.stat().st_size > 0
SERVERS = ("omics", "kg", "external", "cell", "pathway")


def serve(reply):
    """A reply as a tool of a server of this repository would return it."""
    @common.audited
    def tool():
        return reply
    return tool()


def test_the_wrapper_returns_what_the_tool_returned_when_both_variables_are_unset(monkeypatch):
    monkeypatch.delenv("ATLAS_FAULT_SPEC", raising=False)
    monkeypatch.delenv("ATLAS_BLINDING_MAP", raising=False)
    payload = [{"gene": "CA9", "layer": "rna", "log2fc": np.float64(6.3123), "n": np.int64(110), "missing": float("nan"),
                "evidence_id": "EV:omics_de:b269736afdb0", "per_cohort": {"CPTAC": (1, 2)}}, {"gene": "VHL", "message": "not measured"}]
    assert serve(payload) is payload                                   # the very object: nothing was cleaned, copied or rewritten


def test_all_six_modes_are_deterministic_on_a_ccrcc_record(tmp_path: Path, monkeypatch):
    base = {"gene": "CA9", "cohort": "CPTAC", "log2fc": 6.3, "padj": 1e-49, "significant": True, "evidence_id": "EV:omics_de:111"}
    neighbour = {"gene": "NNMT", "cohort": "CPTAC", "log2fc": 4.1, "padj": 1e-30, "significant": True, "evidence_id": "EV:omics_de:222"}
    stale = {"gene": "CA9", "cohort": "TCGA-KIRC", "log2fc": 9.7, "padj": 1e-30, "significant": True, "evidence_id": "EV:tcga_de:333"}
    for mode in MODES:
        spec = {"mode": mode, "seed": 42, "target_genes": ["CA9"], "factor": 10.0, "swap_records": {"CA9": neighbour}, "stale_records": {"CA9": stale}}
        spec_file = tmp_path / f"{mode}.json"
        spec_file.write_text(json.dumps(spec), encoding="utf-8")
        monkeypatch.setenv("ATLAS_FAULT_SPEC", str(spec_file))
        out = serve(copy.deepcopy(base))
        assert out == serve(copy.deepcopy(base)), mode                    # deterministic
        if mode == "sign":
            assert out["log2fc"] == -6.3 and out["padj"] == 1e-49
        elif mode == "magnitude":
            assert out["log2fc"] == 63.0
        elif mode == "significance":
            assert out["padj"] > 0.05 and out["significant"] is False
        elif mode == "swap_gene":
            assert out["evidence_id"] == "EV:omics_de:222" and out["log2fc"] == 4.1 and out["gene"] == "CA9"
        elif mode == "drop":
            assert out["cohorts"] == [] and "evidence_id" not in out
            assert serve([copy.deepcopy(base), {"gene": "VHL", "log2fc": -1.0}]) == [{"gene": "VHL", "log2fc": -1.0}]
        elif mode == "stale":
            assert out["cohort"] == "TCGA-KIRC" and out["evidence_id"] == "EV:tcga_de:333"


def test_genes_outside_the_target_list_and_replies_without_a_gene_are_left_alone(tmp_path: Path, monkeypatch):
    for mode in ("sign", "drop", "swap_gene", "stale"):
        spec_file = tmp_path / f"{mode}.json"
        spec_file.write_text(json.dumps({"mode": mode, "target_genes": ["CA9"], "swap_records": {}, "stale_records": {}}), encoding="utf-8")
        monkeypatch.setenv("ATLAS_FAULT_SPEC", str(spec_file))
        assert serve({"gene": "VHL", "log2fc": -1.5, "cohort": "CPTAC"}) == {"gene": "VHL", "log2fc": -1.5, "cohort": "CPTAC"}
        assert serve({"valid": ["EV:omics_de:1"], "invalid": []}) == {"valid": ["EV:omics_de:1"], "invalid": []}      # check_evidence_ids
        assert serve({"gene": "CA9", "message": "not in CNV data"})["gene"] == "CA9"


def test_records_nested_in_a_reply_are_faulted_too(tmp_path: Path, monkeypatch):
    spec_file = tmp_path / "sign.json"
    spec_file.write_text(json.dumps({"mode": "sign", "target_genes": ["CA9"]}), encoding="utf-8")
    monkeypatch.setenv("ATLAS_FAULT_SPEC", str(spec_file))
    reply = {"entity": {"id": "Gene:CA9"}, "evidence": [{"gene": "CA9", "log2fc": 6.3, "evidence_id": "EV:omics_de:1"},
                                                          {"gene": "VHL", "log2fc": -1.0, "evidence_id": "EV:omics_de:2"}], "total": 2}
    out = serve(reply)
    assert out["evidence"][0]["log2fc"] == -6.3 and out["evidence"][1]["log2fc"] == -1.0 and out["total"] == 2


def test_a_tool_that_calls_another_tool_is_faulted_once(tmp_path: Path, monkeypatch):
    spec_file = tmp_path / "sign.json"
    spec_file.write_text(json.dumps({"mode": "sign", "target_genes": ["CA9"]}), encoding="utf-8")
    monkeypatch.setenv("ATLAS_FAULT_SPEC", str(spec_file))

    @common.audited
    def inner():
        return {"gene": "CA9", "log2fc": 6.3}

    @common.audited
    def outer():
        return inner()

    assert outer() == {"gene": "CA9", "log2fc": -6.3}                 # flipped twice would give 6.3 again
    assert inner() == {"gene": "CA9", "log2fc": -6.3}


def test_an_unknown_mode_is_refused():
    with pytest.raises(ValueError):
        apply_fault({"gene": "CA9", "log2fc": 1.0}, {"mode": "scramble"})


@pytest.mark.parametrize("server", SERVERS)
def test_every_tool_of_every_server_is_audited_whatever_path_builds_its_reply(server):
    """The guarantee of the audits: no tool can skip them, because the server wraps each one as it is registered."""
    module = importlib.import_module(f"ccrcc.mcp_servers.{server}")
    registered = module.mcp._tool_manager.list_tools()
    declared = len(re.findall(r"^@mcp\.tool\(\)", (ROOT / "src" / "ccrcc" / "mcp_servers" / f"{server}.py").read_text(encoding="utf-8"), re.M))
    assert len(registered) == declared > 0
    assert all(getattr(t.fn, "__wrapped__", None) is not None for t in registered), [t.name for t in registered if not hasattr(t.fn, "__wrapped__")]


@pytest.mark.skipif(not HAVE_GRAPH, reason="needs the v4 graph")
def test_the_spec_builder_reads_the_real_records(tmp_path: Path):
    specs = build_fault_specs(modes=["swap_gene", "stale"], replicas=2, base_seed=7, out_dir=tmp_path)
    assert len(specs) == 4 and all(Path(s["path"]).exists() for s in specs)
    spec = json.loads(Path(specs[0]["path"]).read_text(encoding="utf-8"))
    assert spec["stale_cohort"] == "TCGA-KIRC" and spec["seed"] == 7 and len(spec["target_genes"]) == 20
    assert all(r["evidence_id"].startswith("EV:tcga_de:") for r in spec["stale_records"].values()) and len(spec["stale_records"]) == 20
    assert all(r["evidence_id"].startswith("EV:omics_de:") and r["layer"] == "rna" for r in spec["swap_records"].values()) and len(spec["swap_records"]) == 20
    assert all(g != r["gene"] for g, r in spec["swap_records"].items())        # a neighbour's record, never its own


@pytest.mark.skipif(not (HAVE_GRAPH and (PROCESSED / "de_results.parquet").exists()), reason="needs the v4 graph and the processed omics tables")
def test_an_active_spec_changes_a_real_tool_reply_and_nothing_else(tmp_path: Path, monkeypatch):
    from ccrcc.mcp_servers.omics import get_de_results
    monkeypatch.delenv("ATLAS_FAULT_SPEC", raising=False)
    clean_reply = get_de_results("CA9", "rna")
    spec_file = tmp_path / "sign.json"
    spec_file.write_text(json.dumps({"mode": "sign", "target_genes": ["CA9"]}), encoding="utf-8")
    monkeypatch.setenv("ATLAS_FAULT_SPEC", str(spec_file))
    faulty = get_de_results("CA9", "rna")
    assert faulty[0]["log2fc"] == pytest.approx(-clean_reply[0]["log2fc"], abs=1e-5)
    assert faulty[0]["evidence_id"] == clean_reply[0]["evidence_id"] and faulty[0]["padj"] == clean_reply[0]["padj"]
    assert not any(math.isnan(v) for v in (faulty[0]["log2fc"],))
