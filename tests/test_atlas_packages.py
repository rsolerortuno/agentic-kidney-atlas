"""The local ccRCC atlas package (src/ccrcc/atlas_app): the synthetic demo, the export of a graph (clean and --local-full), the atomic install, update, rollback and remove,
the SHA-256 check of the doctor, the read-only opening and the independence from the colitis repository. The real graph is used only when it is on the machine."""
import json
import re
import shutil
import sqlite3
from pathlib import Path

import pytest

from ccrcc.atlas_app import packages as P
from ccrcc.atlas_app.contracts import AtlasManifest
from ccrcc.atlas_app.store import EVIDENCE_TYPE_PRIORITY, ReadOnlyAtlasStore, evidence_priority
from ccrcc.graph import GraphStore, evidence_id
from ccrcc.paths import GRAPH_DB, ROOT

APP = ROOT / "src" / "ccrcc" / "atlas_app"


@pytest.fixture()
def home(tmp_path):
    return tmp_path / "atlas_home"


def test_the_demo_package_is_small_synthetic_redistributable_and_free_of_the_excluded_types(tmp_path):
    m = P.build_demo_package(tmp_path / "demo")
    assert isinstance(m, AtlasManifest) and m.is_synthetic and m.redistributable and m.atlas_id == "demo"
    assert m.total_bytes < 200_000 and {f.filename for f in m.files} == {"kg.sqlite", "chunks.json"}
    P.PackageManager.verify_package_dir(tmp_path / "demo")
    with ReadOnlyAtlasStore(tmp_path / "demo") as st:
        types = {r[0] for r in st.conn.execute("SELECT DISTINCT type FROM evidence")}
        assert not (types & P.CCRCC_EXCLUDED_TYPES) and {"omics_de", "tcga_de", "purity", "cohort_metadata"} <= types


def test_install_update_rollback_remove_and_the_active_pointer(home):
    pm = P.PackageManager(home=home)
    a = pm.install("demo")
    assert a["version"] == "1.0.0" and a["previous_version"] is None and (home / "packages" / "demo" / "1.0.0" / "manifest.json").exists()
    b = pm.install("demo", version="1.1.0")
    assert b["previous_version"] == "1.0.0" and pm.list_installed()[0]["active_version"] == "1.1.0"
    with pm.open_store("demo") as st:
        assert any(r.source == "DATASET:DEMO_EXTRA" for r in st.list_cohorts())          # the update added a cohort
    r = pm.rollback("demo")
    assert r["active_version"] == "1.0.0"
    with pm.open_store("demo") as st:
        assert not any(r.source == "DATASET:DEMO_EXTRA" for r in st.list_cohorts())
    assert pm.remove("demo")["atlas_id"] == "demo" and pm.list_installed() == []


def test_install_from_a_source_directory_and_an_interrupted_or_altered_source_changes_nothing(home, tmp_path):
    src = tmp_path / "src"
    P.build_demo_package(src, version="2.0.0")
    pm = P.PackageManager(home=home)
    pm.install("demo")                                                                   # 1.0.0 is active
    bad = tmp_path / "bad"
    shutil.copytree(src, bad)
    (bad / "chunks.json").write_text("[]", encoding="utf-8")                           # altered after the manifest was written
    with pytest.raises(P.PackageError):
        pm.install("demo", source=bad)
    assert pm.list_installed()[0]["active_version"] == "1.0.0" and not list(home.glob(".staging-*"))
    assert pm.install("demo", source=src)["version"] == "2.0.0"


def test_doctor_checks_the_sha256_of_every_file(home):
    pm = P.PackageManager(home=home)
    pm.install("demo")
    rep = pm.doctor()
    assert rep["ok"] and rep["packages"][0]["integrity"] == "ok" and rep["offline_explorer_ready"]
    chunks = home / "packages" / "demo" / "1.0.0" / "chunks.json"
    chunks.write_bytes(chunks.read_bytes() + b" ")
    bad = pm.doctor()
    assert not bad["ok"] and "SHA-256" in bad["packages"][0]["error"] or "Size mismatch" in bad["packages"][0]["error"]


def test_the_package_database_opens_read_only(home):
    pm = P.PackageManager(home=home)
    pm.install("demo")
    with pm.open_store("demo") as st:
        assert st.conn.execute("PRAGMA query_only").fetchone()[0] == 1
        with pytest.raises(sqlite3.OperationalError):
            st.conn.execute("DELETE FROM evidence")


def _small_graph(path: Path) -> None:
    st = GraphStore(path)
    with st.batch():
        st.add_node("MONDO:0005005", "Disease", "clear cell renal cell carcinoma")
        st.add_node("gene:CA9", "Gene", "CA9")
        for t, extra in (("omics_de", {"layer": "rna", "log2fc": 5.0, "padj": 1e-9}), ("literature_relation", {"sentence": "verbatim abstract sentence"}),
                         ("literature_review", {"source_quotes": ["a verbatim quote"]}), ("pubmed_quote", {"quote": "q"}), ("chunk", {"text": "raw abstract"}),
                         ("depmap_dependency", {"selectivity": 0.3})):
            eid = evidence_id(t, "CA9")
            st.add_evidence(eid, t, "DATASET:X", date="2026-12-28", gene="CA9", **extra)
            st.add_claim("gene:CA9", "upregulated_in", "MONDO:0005005", eid)
    st.conn.close()


def test_the_clean_export_leaves_out_the_verbatim_text_and_local_full_keeps_it_and_says_so(tmp_path):
    src = tmp_path / "kg.sqlite"
    _small_graph(src)
    before = P.sha256_file(src)
    clean = P.export_ccrcc_package(src, tmp_path / "clean")
    full = P.export_ccrcc_package(src, tmp_path / "full", local_full=True)
    types = lambda d: {r[0] for r in sqlite3.connect(d / "kg.sqlite").execute("SELECT DISTINCT type FROM evidence")}
    assert types(tmp_path / "clean") == {"omics_de", "depmap_dependency"} and clean.redistributable and clean.atlas_id == "ccrcc"
    assert "literature_relation" in types(tmp_path / "full") and not full.redistributable and "LOCAL" in full.license
    assert P.sha256_file(src) == before                                                    # the source graph is never written


def test_the_package_manager_installs_the_export_of_a_graph_and_keeps_it_away_from_the_repository(home, tmp_path):
    src = tmp_path / "kg.sqlite"
    _small_graph(src)
    res = P.PackageManager(home=home).install("ccrcc", source_kg=src)
    assert res["atlas_id"] == "ccrcc" and ROOT not in Path(res["path"]).parents
    assert P.atlas_home(home) == home.resolve()


def test_the_default_home_is_the_kidney_directory_not_a_shared_one(monkeypatch):
    monkeypatch.delenv("ATLAS_HOME", raising=False)
    monkeypatch.setenv("LOCALAPPDATA", "C:/x")
    monkeypatch.setenv("XDG_DATA_HOME", "/x")
    assert P.atlas_home().name == "agentic-kidney-atlas"
    monkeypatch.setenv("ATLAS_HOME", "/somewhere")
    assert P.atlas_home().name == "somewhere"


def test_the_evidence_order_puts_the_tumour_against_normal_layers_first():
    order = sorted(EVIDENCE_TYPE_PRIORITY, key=evidence_priority)
    assert order[:3] == ["omics_de", "confirmatory_replication", "tcga_de"] and evidence_priority("unknown_future_type") == 50
    assert evidence_priority("omics_de") < evidence_priority("depmap_dependency") < evidence_priority("germline_etiology_mr") < evidence_priority("literature_relation")


def test_the_app_is_independent_of_the_colitis_repository_and_has_no_web_or_graph_flow_dependency():
    text = "\n".join(p.read_text(encoding="utf-8") for p in APP.glob("*.py"))
    assert "ucatlas" not in text.replace("`ucatlas`", "")
    assert not re.search(r"^\s*(import|from)\s+(langgraph|fastapi|uvicorn|httpx|docker)\b", text, re.M)
    assert sorted(p.name for p in APP.glob("*.py")) == ["__init__.py", "cli.py", "contracts.py", "mcp_server.py", "packages.py", "store.py", "verification.py"]


@pytest.mark.skipif(not GRAPH_DB.exists(), reason="needs the local ccRCC graph")
def test_the_real_graph_exports_clean_and_the_explorer_orders_ca9_enpp3_and_hk2(tmp_path):
    before = P.sha256_file(GRAPH_DB)
    m = P.export_ccrcc_package(GRAPH_DB, tmp_path / "pkg")
    assert P.sha256_file(GRAPH_DB) == before and m.redistributable and m.total_bytes > 1_000_000
    with ReadOnlyAtlasStore(tmp_path / "pkg") as st:
        types = {r[0] for r in st.conn.execute("SELECT DISTINCT type FROM evidence")}
        assert not (types & P.CCRCC_EXCLUDED_TYPES) and "omics_de" in types
        for gene in ("CA9", "ENPP3", "HK2"):
            recs = st.explore_gene(gene, limit=12)
            assert recs and all(r.gene == gene for r in recs) and recs[0].type == "omics_de"
            plot = st.plot_data_for_gene(gene)
            assert plot["found"] and plot["expression_by_cohort"] and plot["expression_by_cohort"][0]["log2fc"] is not None

def _zip_of(folder, zpath, extra=None):
    import zipfile
    with zipfile.ZipFile(zpath, "w", zipfile.ZIP_DEFLATED) as zf:
        for f in sorted(folder.iterdir()):
            zf.write(f, f.name)
        for name, data in (extra or {}).items():
            zf.writestr(name, data)
    return zpath


def test_a_downloaded_package_zip_installs_like_a_folder_and_an_unsafe_or_altered_zip_changes_nothing(home, tmp_path):
    src = tmp_path / "src"
    P.build_demo_package(src, version="2.0.0")
    pm = P.PackageManager(home=home)
    assert pm.install("demo", source=_zip_of(src, tmp_path / "ok.zip"))["version"] == "2.0.0"
    assert P.PackageManager.verify_package_dir(home / "packages" / "demo" / "2.0.0").version == "2.0.0" and not list(home.glob(".unzip-*")) and not list(home.glob(".staging-*"))
    with pytest.raises(P.PackageError, match="Unsafe name"):
        pm.install("demo", source=_zip_of(src, tmp_path / "slip.zip", {"../evil.txt": "x"}))
    with pytest.raises(P.PackageError, match="Not a zip"):
        (tmp_path / "plain.zip").write_text("not a zip", encoding="utf-8")
        pm.install("demo", source=tmp_path / "plain.zip")
    bad = tmp_path / "bad"
    shutil.copytree(src, bad)
    (bad / "chunks.json").write_text("[]", encoding="utf-8")                           # altered after the manifest was written
    with pytest.raises(P.PackageError):
        pm.install("demo", source=_zip_of(bad, tmp_path / "bad.zip"))
    assert not list(home.glob(".unzip-*")) and not list(home.glob(".staging-*")) and pm.list_installed()[0]["active_version"] == "2.0.0"

def test_the_published_package_registry_matches_what_the_readme_and_the_guide_say():
    """reproducibility/atlas_package_release.json names the release asset; the README and the setup guide must give the same URL and SHA-256."""
    import re
    reg = json.loads((ROOT / "reproducibility" / "atlas_package_release.json").read_text(encoding="utf-8"))
    assert re.fullmatch(r"[0-9a-f]{64}", reg["asset_sha256"]) and reg["redistributable"] is True and {"kg.sqlite", "chunks.json"} <= set(reg["files_sha256"])
    assert reg["url"] == f"https://github.com/rsolerortuno/agentic-kidney-atlas/releases/download/{reg['release_tag']}/{reg['asset']}"
    assert not set(reg["excluded_evidence_types"]) & {"omics_de"}
    for doc in ("README.md", "docs/mcp-setup.md"):
        text = (ROOT / doc).read_text(encoding="utf-8")
        assert reg["url"] in text and reg["asset_sha256"] in text.lower(), doc


def test_the_package_carries_the_unambiguous_hgnc_aliases_of_its_genes(tmp_path):
    """aliases.json lets a standalone zip resolve an old symbol with no repository: only aliases that name one gene of the graph, and are not approved for another gene, are written."""
    from ccrcc.atlas_app.packages import hgnc_aliases
    from ccrcc.graph import GraphStore
    table = tmp_path / "hgnc.txt"
    table.write_text("symbol\talias_symbol\tprev_symbol\\nCXCL8\t\tIL8|3-10C\\nXYZ1\tAMB|ONLY1\t\\nXYZ2\tAMB\t\\nGENEB\t\tXYZ1\\nNOTINGRAPH\tNIG1\t\\n".replace("\\n", "\n"), encoding="utf-8")
    st = GraphStore(tmp_path / "kg.sqlite")
    for g in ("CXCL8", "XYZ1", "XYZ2", "GENEB"):
        st.add_node(f"GENE:{g}", "Gene", g)
    st.conn.commit()
    st.conn.close()
    got = hgnc_aliases(tmp_path / "kg.sqlite", table)
    assert got == {"3-10C": "CXCL8", "IL8": "CXCL8", "ONLY1": "XYZ1"}      # AMB names two genes, XYZ1 is itself approved, NIG1 belongs to a gene that is not in the graph
