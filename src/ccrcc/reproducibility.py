"""Immutable input inventory: verify bytes, never refresh expectations during a run."""
from __future__ import annotations

import argparse
from contextlib import contextmanager
import hashlib
from fnmatch import fnmatchcase
import json
from pathlib import Path

from .paths import DATA, ROOT

BASE = ROOT / "reproducibility" / "inputs.json"        # the frozen v3 inventory; it is never rewritten
DELTA = ROOT / "reproducibility" / "inputs_v4.json"    # what Block 13 changed or added to the tree, written by scripts/freeze_inputs_v4.py
MANIFEST = DELTA if DELTA.is_file() else BASE


def sha256(path: Path) -> str:
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def sha256_lf(path: Path) -> str:
    """sha256 of the file with CRLF turned into LF, so a Windows checkout (autocrlf) and a Linux one agree."""
    return hashlib.sha256(path.read_bytes().replace(b"\r\n", b"\n")).hexdigest()


def load_manifest(manifest) -> dict:
    """The inventory to verify. A delta (it has "extends") is merged over the frozen inventory it extends: the v3 files stay as frozen,
    the files Block 13 changed carry their new hash, the files it added are listed, and the configuration and lock are hashed on LF-normalised bytes."""
    if isinstance(manifest, dict):
        return manifest
    path = Path(manifest)
    doc = json.loads(path.read_text(encoding="utf-8"))
    if "extends" not in doc:
        return doc
    base = json.loads((path.parent / doc["extends"]).read_text(encoding="utf-8"))
    base.pop("config_sha256", None)
    base.pop("uv_lock_sha256", None)
    for key in ("config_lf_sha256", "uv_lock_lf_sha256"):
        base[key] = doc[key]
    changed = {e["path"]: e for e in doc.get("files_changed", [])}
    base["files"] = [changed.get(e["path"], e) for e in base["files"]] + list(doc.get("files_added", []))
    base["input_trees"] = list(dict.fromkeys(base.get("input_trees", []) + doc.get("input_trees_added", [])))
    base["generated_exclusions"] = list(base.get("generated_exclusions", [])) + list(doc.get("generated_exclusions_added", []))
    base["project_files"] = list(base.get("project_files", [])) + list(doc.get("project_files_added", []))
    if doc.get("analysis_run"):
        base["analysis_run"] = doc["analysis_run"]
    base["v4"] = {k: doc[k] for k in ("frozen_on", "status") if k in doc}
    return base


def verify(manifest=MANIFEST, data: Path = DATA, project: Path = ROOT) -> dict:
    expected = load_manifest(manifest)
    errors = []
    for key, name, digest in (("config_sha256", "config.yaml", sha256), ("uv_lock_sha256", "uv.lock", sha256),
                              ("config_lf_sha256", "config.yaml", sha256_lf), ("uv_lock_lf_sha256", "uv.lock", sha256_lf)):
        if key in expected:
            path = project / name
            if not path.is_file() or digest(path) != expected[key]:
                errors.append({"path":name, "error":"project configuration/lock checksum mismatch"})
    root = data.resolve()
    for entry in expected["files"]:
        path = (root / entry["path"]).resolve()
        if not path.is_relative_to(root):
            errors.append({"path": entry["path"], "error": "outside data root"})
        elif not path.is_file():
            errors.append({"path": entry["path"], "error": "missing"})
        elif path.stat().st_size != entry["bytes"] or sha256(path) != entry["sha256"]:
            errors.append({"path": entry["path"], "error": "checksum mismatch"})
    # A new cached response can change the analysis just as a changed file can.
    # Declared input trees must match the snapshot inventory, not merely contain it.
    listed = {entry["path"] for entry in expected["files"]}
    for directory in expected.get("input_trees", []):
        tree = (root / directory).resolve()
        if not tree.is_relative_to(root):
            errors.append({"path": directory, "error": "outside data root"})
            continue
        for path in sorted(tree.rglob("*")):
            relative = path.relative_to(root).as_posix()
            generated = any(fnmatchcase(relative, pattern)
                            for pattern in expected.get("generated_exclusions", []))
            if path.is_file() and not generated and relative not in listed:
                errors.append({"path": path.relative_to(root).as_posix(),
                               "error": "unlisted input in frozen tree"})
    project_root = project.resolve()
    for entry in expected.get("project_files", []):
        path = (project_root / entry["path"]).resolve()
        if not path.is_relative_to(project_root):
            errors.append({"path": entry["path"], "error": "outside project root"})
        elif not path.is_file() or sha256(path) != entry["sha256"]:
            errors.append({"path": entry["path"], "error": "saved analysis input checksum mismatch"})
    project_listed = {entry["path"] for entry in expected.get("project_files", [])}
    for pattern in expected.get("project_input_globs", []):
        if Path(pattern).is_absolute() or ".." in Path(pattern).parts:
            errors.append({"path": pattern, "error": "outside project root"})
            continue
        for path in sorted(project_root.glob(pattern)):
            relative = path.relative_to(project_root).as_posix()
            if path.is_file() and relative not in project_listed:
                errors.append({"path": relative, "error": "unlisted saved analysis input"})
    analysis_run = expected.get("analysis_run")
    if analysis_run:
        selected = (project_root / analysis_run).resolve()
        if not selected.is_relative_to(project_root / "runs"):
            errors.append({"path": analysis_run, "error": "analysis run outside runs directory"})
        elif (selected / "narrative.json").relative_to(project_root).as_posix() not in project_listed:
            errors.append({"path": analysis_run, "error": "selected narrative is not frozen"})
    return {"manifest": "v3 inventory plus the Block 13 delta" if "v4" in expected else "frozen v3 inventory", "checked": len(expected["files"]),
            "project_checked": len(expected.get("project_files", [])),
            "analysis_run": analysis_run,
            "errors": errors, "ok": not errors}


def require_verified(manifest=MANIFEST, data: Path = DATA, project: Path = ROOT) -> dict:
    result = verify(manifest, data, project)
    if not result["ok"]:
        raise RuntimeError("Frozen input verification failed; expectations were not changed: " + json.dumps(result["errors"]))
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", type=Path, default=MANIFEST)
    parser.add_argument("--data", type=Path, default=DATA)
    args = parser.parse_args()
    result = verify(args.manifest, args.data)
    print(json.dumps(result, indent=2))
    raise SystemExit(0 if result["ok"] else 1)


if __name__ == "__main__":
    main()


@contextmanager
def offline_inputs():
    """Fail on a cache miss instead of silently fetching a newer remote response.

    All HTTP clients in this pipeline use requests. Patch its common transport
    entry point so retries cannot bypass the frozen-input policy. Restore it on
    exit, including on failure; this does not change system network settings.
    """
    from unittest.mock import patch

    def reject_request(self, method, url, *args, **kwargs):
        raise RuntimeError(
            f"Frozen reproduction attempted network access ({method} {url}). "
            "Restore the missing input from the published snapshot; "
            "do not refresh the expected hashes during reproduction."
        )

    with patch("requests.sessions.Session.request", reject_request):
        yield
