"""Run one pre-registered Codex X5 arm using the original paired driver."""
import hashlib
import json
import re
import shutil
import sys
import tempfile
from pathlib import Path
from unittest.mock import patch

import run_b18v2_blinding as driver
from b18_codex import session, STRONG, WEAK, SHA


def run(name):
    if not re.fullmatch(r"\d{4}-\d\d-\d\d_v2codex(?:normal|blind)[12](?:retry1)?", name):
        raise ValueError(name)
    condition = "blinded" if "blind" in name else "normal"
    folder = Path("runs") / name
    graph = Path("data/graph/kg.sqlite")
    if folder.exists() or hashlib.sha256(graph.read_bytes()).hexdigest().upper() != SHA:
        raise RuntimeError("Run exists or graph drift")
    calls = {}

    def invoke(cmd, prompt, transcript, env, timeout):
        role = transcript.stem
        rec = session(role, name, prompt, transcript, env, timeout)
        rec.update(is_error=bool(rec["exit_code"]), models={STRONG: None})
        calls[transcript] = rec
        return rec["exit_code"]

    with tempfile.TemporaryDirectory(dir=".venv") as temp:
        backup = Path(temp)/"graph.bak"
        shutil.copyfile(graph, backup)
        try:
            with patch.object(driver, "find_claude", return_value=["codex"]), \
                 patch.object(driver, "call", invoke), patch.object(driver, "result_of", calls.__getitem__):
                code = driver.main(["--run", name, "--condition", condition, "--model", STRONG])
        finally:
            if hashlib.sha256(graph.read_bytes()).hexdigest().upper() != SHA:
                shutil.copyfile(backup, graph)
            if hashlib.sha256(graph.read_bytes()).hexdigest().upper() != SHA:
                raise RuntimeError("Graph restoration failed")
    record = json.loads((folder/"b18v2_run.json").read_text())
    record.update(strong=STRONG, weak=WEAK, billing="subscription", all_roles=STRONG)
    (folder/"session.json").write_text(json.dumps(record, indent=2)+"\n", newline="\n")
    return code


if __name__ == "__main__":
    sys.exit(run(sys.argv[1]))
