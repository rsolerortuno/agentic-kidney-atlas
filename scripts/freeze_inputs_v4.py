"""Write reproducibility/inputs_v4.json: the difference between the frozen v3 inventory (reproducibility/inputs.json, never rewritten) and the tree as Block 13 leaves it.

The delta is computed by the verifier itself: every file of an input tree that the v3 inventory does not list is added with its hash, every listed file whose bytes changed is recorded with
the new hash (and the v3 one), and the configuration and the lock are hashed on LF-normalised bytes. A missing v3 file stops the script: that is damage, not a delta.
  uv run python scripts/freeze_inputs_v4.py [--trees raw] [--exclude 'raw/extra/_manual_parts/*'] [--run runs/2026-11-28]
"""
import argparse
import json
from datetime import date

from ccrcc import reproducibility as R
from ccrcc.paths import DATA, ROOT


def main(trees: list[str], exclusions: list[str], run: str | None = None) -> dict:
    base = json.loads(R.BASE.read_text(encoding="utf-8"))
    probe = dict(base)
    probe["input_trees"] = list(dict.fromkeys(base.get("input_trees", []) + trees))
    probe["generated_exclusions"] = list(base.get("generated_exclusions", [])) + exclusions
    res = R.verify(probe)
    changed, added = [], []
    for e in res["errors"]:
        path = DATA / e["path"]
        if e["error"] == "missing":
            raise SystemExit(f"a file of the frozen v3 inventory is missing: {e['path']}")
        if e["error"] == "checksum mismatch":
            old = next(x for x in base["files"] if x["path"] == e["path"])
            changed.append({"path": e["path"], "bytes": path.stat().st_size, "sha256": R.sha256(path), "v3_sha256": old["sha256"]})
        elif e["error"] == "unlisted input in frozen tree":
            added.append({"path": e["path"], "bytes": path.stat().st_size, "sha256": R.sha256(path)})
        elif "configuration/lock" not in e["error"]:
            raise SystemExit(f"unexpected difference: {e}")
    doc = {"schema_version": 1, "extends": "inputs.json", "frozen_on": date.today().isoformat(),
           "status": "Block 13 delta over the frozen v3 inventory: files changed and files added since the published run, with the configuration and lock of the v4 tree",
           "v3": {"config_sha256": base.get("config_sha256"), "uv_lock_sha256": base.get("uv_lock_sha256")},
           "config_lf_sha256": R.sha256_lf(ROOT / "config.yaml"), "uv_lock_lf_sha256": R.sha256_lf(ROOT / "uv.lock"),
           "files_changed": sorted(changed, key=lambda x: x["path"]), "files_added": sorted(added, key=lambda x: x["path"]),
           "input_trees_added": trees, "generated_exclusions_added": exclusions}
    if run:    # the published run becomes the frozen analysis run: its saved outputs are listed with their hashes (generated verification files are not)
        files = sorted(p for p in (ROOT / run).glob("*.json") if not p.name.startswith("verification"))
        doc["analysis_run"] = run
        doc["project_files_added"] = [{"path": p.relative_to(ROOT).as_posix(), "sha256": R.sha256(p)} for p in files]
    R.DELTA.write_text(json.dumps(doc, indent=1) + "\n", encoding="utf-8", newline="\n")
    after = R.verify(R.DELTA)
    doc["verified_after_writing"] = after["ok"]
    return {"changed": len(changed), "added": len(added), "added_bytes": sum(x["bytes"] for x in added), "ok": after["ok"], "errors": after["errors"][:5]}


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--trees", nargs="*", default=[])
    ap.add_argument("--exclude", nargs="*", default=[])
    ap.add_argument("--run", default=None, help="published run to freeze as the analysis run, e.g. runs/2026-11-28")
    a = ap.parse_args()
    print(json.dumps(main(a.trees, a.exclude, a.run), indent=1))
