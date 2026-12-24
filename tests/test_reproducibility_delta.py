"""B14: the v4 inventory is a delta over the frozen v3 one; the verifier merges them and neither is rewritten."""
import json

from ccrcc.reproducibility import load_manifest, sha256, sha256_lf, verify


def _tree(tmp_path):
    data = tmp_path / "data"
    (data / "raw").mkdir(parents=True)
    keep, changed = data / "raw" / "keep.bin", data / "raw" / "manifest.json"
    keep.write_bytes(b"frozen"), changed.write_bytes(b"v3 content")
    base = {"files": [{"path": "raw/keep.bin", "bytes": 6, "sha256": sha256(keep)}, {"path": "raw/manifest.json", "bytes": 10, "sha256": sha256(changed)}], "input_trees": ["raw"]}
    (tmp_path / "inputs.json").write_text(json.dumps(base))
    return data, keep, changed


def test_the_frozen_inventory_alone_flags_what_block_13_changed_and_added(tmp_path):
    data, keep, changed = _tree(tmp_path)
    changed.write_bytes(b"v4 content with a new entry")
    (data / "raw" / "new_input.bin").write_bytes(b"added by block 13")
    errors = {(e["path"], e["error"]) for e in verify(tmp_path / "inputs.json", data)["errors"]}
    assert errors == {("raw/manifest.json", "checksum mismatch"), ("raw/new_input.bin", "unlisted input in frozen tree")}


def test_the_delta_makes_the_tree_verify_and_still_catches_corruption(tmp_path):
    data, keep, changed = _tree(tmp_path)
    changed.write_bytes(b"v4 content with a new entry")
    added = data / "raw" / "new_input.bin"
    added.write_bytes(b"added by block 13")
    config = tmp_path / "config.yaml"
    config.write_bytes(b"a: 1\r\nb: 2\r\n")
    delta = {"extends": "inputs.json", "config_lf_sha256": sha256_lf(config), "uv_lock_lf_sha256": "0" * 64,
             "files_changed": [{"path": "raw/manifest.json", "bytes": changed.stat().st_size, "sha256": sha256(changed)}],
             "files_added": [{"path": "raw/new_input.bin", "bytes": added.stat().st_size, "sha256": sha256(added)}]}
    (tmp_path / "inputs_v4.json").write_text(json.dumps(delta))
    lock = tmp_path / "uv.lock"
    lock.write_bytes(b"")
    delta["uv_lock_lf_sha256"] = sha256_lf(lock)
    (tmp_path / "inputs_v4.json").write_text(json.dumps(delta))
    assert verify(tmp_path / "inputs_v4.json", data, tmp_path)["ok"]
    assert load_manifest(tmp_path / "inputs.json")["files"][1]["sha256"] != load_manifest(tmp_path / "inputs_v4.json")["files"][1]["sha256"]
    keep.write_bytes(b"froZen")                                       # a frozen v3 file changed: still an error
    assert verify(tmp_path / "inputs_v4.json", data, tmp_path)["errors"][0]["error"] == "checksum mismatch"


def test_line_endings_of_the_checkout_do_not_change_the_configuration_hash(tmp_path):
    a, b = tmp_path / "a.yaml", tmp_path / "b.yaml"
    a.write_bytes(b"x: 1\ny: 2\n")
    b.write_bytes(b"x: 1\r\ny: 2\r\n")
    assert sha256_lf(a) == sha256_lf(b) and sha256(a) != sha256(b)
