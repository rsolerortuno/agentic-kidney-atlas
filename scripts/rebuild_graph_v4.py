"""B13-M70, ccRCC: load the Block 13 layers into the evidence graph and keep the v3 graph beside it, with both hashes.

Every run starts from the frozen v3 copy (data/graph/kg_v3_frozen.sqlite, made the first time after checking its sha256 against the pinned one), so the result does not depend on how
many times this script ran. The graph files are not tracked by git; the hashes are recorded in evals/block13/m70_kg_hashes_ccrcc.json. The loaders write a fixed build date (V4_BUILD_DATE in graph.py), so running
this script on another day gives the same file: tests/test_kg_hashes_v4.py compares a rebuild with the recorded hash.
  uv run python scripts/rebuild_graph_v4.py
"""
import hashlib
import json
import shutil
import sqlite3
from datetime import date

from ccrcc import geo_cohorts, germline, integrate, mouse_phenotype, pathways
from ccrcc.paths import ROOT

V3_SHA = "70AA58EE91E25ACA76239954743757BBA33020AC3A66C2233EE0BB6F2FD29977"
DB, FROZEN = ROOT / "data" / "graph" / "kg.sqlite", ROOT / "data" / "graph" / "kg_v3_frozen.sqlite"


def sha(p) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 24), b""):
            h.update(chunk)
    return h.hexdigest().upper()


def counts(p) -> dict:
    con = sqlite3.connect(f"file:{p.as_posix()}?mode=ro", uri=True)
    out = {"nodes": con.execute("select count(*) from nodes").fetchone()[0], "claims": con.execute("select count(*) from claims").fetchone()[0],
           "evidence": con.execute("select count(*) from evidence").fetchone()[0], "evidence_by_type": dict(con.execute("select type, count(*) from evidence group by type"))}
    con.close()
    return out


def main() -> dict:
    if not FROZEN.exists():
        if sha(DB) != V3_SHA:
            raise SystemExit("data/graph/kg.sqlite is not the v3 graph and there is no frozen copy: refusing to continue")
        shutil.copy2(DB, FROZEN)
    if sha(FROZEN) != V3_SHA:
        raise SystemExit("the frozen v3 copy does not match the pinned sha256")
    shutil.copy2(FROZEN, DB)
    before = counts(DB)
    loaded = {"pathway_tf_activity_and_communication (B13-M61, M62)": pathways.load(), "germline_aetiology_mr, five layers (B13-M65)": germline.load(),
              "replication_cohorts (B13-M67)": geo_cohorts.load(), "mouse_phenotype (B13-M68)": mouse_phenotype.load(), "convergence_v4 top 100 (B13-M70)": integrate.load_v4()}
    from ccrcc.graph import GraphStore
    from ccrcc.paths import PROCESSED
    (PROCESSED / "graph_stats.json").write_text(json.dumps(GraphStore().stats(), indent=1))   # the report and a test compare it with the graph
    after = counts(DB)
    new_types = {t: n - before["evidence_by_type"].get(t, 0) for t, n in after["evidence_by_type"].items() if n != before["evidence_by_type"].get(t, 0)}
    out = {"milestone": "B13-M70", "atlas": "ccrcc", "date": date.today().isoformat(),
           "v3": {"sha256": V3_SHA, "bytes": FROZEN.stat().st_size, "published_run": "2026-11-03", "kept_as": "data/graph/kg_v3_frozen.sqlite (untracked)", **before},
           "v4": {"sha256": sha(DB), "bytes": DB.stat().st_size, "built_on": date.today().isoformat(), **after},
           "loaders": loaded, "evidence_added_by_type": new_types, "claims_added": after["claims"] - before["claims"], "nodes_added": after["nodes"] - before["nodes"]}
    (ROOT / "evals" / "block13" / "m70_kg_hashes_ccrcc.json").write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8", newline="\n")
    return out


if __name__ == "__main__":
    r = main()
    print("v3", r["v3"]["sha256"], r["v3"]["claims"], "claims |", "v4", r["v4"]["sha256"], r["v4"]["claims"], "claims")
    print("loaded:", r["loaders"], "\nevidence added:", r["evidence_added_by_type"], "| claims added:", r["claims_added"], "| nodes added:", r["nodes_added"])
