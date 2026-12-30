"""Run the 12 external repository checks. Never edit the original audit or its results."""
import datetime
import hashlib
import importlib.util
import json
from pathlib import Path
import sys
import tempfile

root, uc, cc, output = map(lambda x: Path(x).resolve(), sys.argv[1:])
src = root / "scripts/verify_heldout_v4.py"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


if sha(src) != "2fd1e4a6aba7ef5ed798931f6604f5fe3382514ebb37ff74cc5995d4fe2611cc":
    raise ValueError("Unexpected external verifier")
spec = importlib.util.spec_from_file_location("external", src)
v = importlib.util.module_from_spec(spec)
sys.dont_write_bytecode = True
spec.loader.exec_module(v)
audit = root / "manifests/v4_inputs_audit.json"
snapshot = root / "manifests/v4_inputs_snapshot.json"
report = {"time": datetime.datetime.now(datetime.timezone.utc).isoformat(),
          "verifier": sha(src), "audit": sha(audit), "snapshot": sha(snapshot),
          "commits": {k: v.git(p, "rev-parse", "HEAD").stdout.strip()
                      for k,p in [("uc",uc),("ccrcc",cc)]}}


def run(key):
    v.CHECKS = []
    v.repos()
    report[key] = v.CHECKS
    if len(v.CHECKS) != 12:
        raise ValueError("Expected 12 joint checks")
    return sum(c["ok"] for c in v.CHECKS)


original = run("external_original")
paths = {v.UC: uc, v.CC: cc}
v.UC, v.CC = uc, cc


def mapped(path):
    path = Path(path)
    for old, new in paths.items():
        if path.is_relative_to(old):
            return new / path.relative_to(old)
    return path


v.Path = mapped
literal = run("worktrees_literal")
# A second, explicitly separate check applies the empty inventory expected of
# clean worktrees. Only inventory and location differ. All hashes remain locked.
with tempfile.TemporaryDirectory() as temp:
    copy = Path(temp) / audit.name
    data = json.loads(audit.read_text(encoding="utf-8"))
    for atlas in ("uc","ccrcc"):
        data[atlas]["untracked_entries"] = []
    copy.write_text(json.dumps(data),encoding="utf-8")

    class Root:
        def __truediv__(self, sub):
            return copy if root / sub == audit else root / sub

    v.ROOT = Root()
    clean = run("worktrees_clean_inventory")
report["counts"] = dict(original=original, literal=literal, clean_inventory=clean)
print(report["counts"])
output.write_text(json.dumps(report,indent=2)+"\n",encoding="utf-8",newline="\n")
sys.exit(0 if original == literal == clean == 12 else 1)
