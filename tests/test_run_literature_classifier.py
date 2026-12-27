"""The driver of the literature classifier (Block 18 v2, L1): one call per batch, skipping what is classified, one repeat of a call that wrote nothing, a log line per call and a stop after
three failed batches. A test double stands in for Claude Code: no model call."""
import importlib.util
import json
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
_spec = importlib.util.spec_from_file_location("run_literature_classifier", ROOT / "scripts" / "run_literature_classifier.py")
C = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(C)

FAKE = '''
import json, os, re, sys
prompt = sys.stdin.read()
args = sys.argv[1:]
m = re.search(r"records of (\\S+) following your instructions and write the result to (\\S+)\\.", prompt)
src, out = m.group(1), m.group(2)
name = os.path.basename(src)
fails = os.environ.get("FAKE_FAIL", "").split(",")
counter = os.path.join(os.path.dirname(out), "_attempts_" + name)
n = int(open(counter).read()) + 1 if os.path.exists(counter) else 1
open(counter, "w").write(str(n))
always = name in fails
once = name + ":once" in fails and n == 1
if not (always or once):
    with open(out, "w") as fh:
        for line in open(src):
            r = json.loads(line)
            fh.write(json.dumps({"gene": r["gene"], "id": r["id"], "kind": "not_about_gene"}) + "\\n")
print(json.dumps({"type": "result", "total_cost_usd": 0.1, "num_turns": 3, "is_error": False, "stop_reason": "end_turn", "modelUsage": {"claude-sonnet-5-5": {"costUSD": 0.1}},
                  "agent": args[args.index("--agent") + 1], "tools": args[args.index("--allowedTools") + 1]}))
'''


@pytest.fixture()
def workspace(tmp_path, monkeypatch):
    monkeypatch.setattr(C, "ROOT", tmp_path)
    fake = tmp_path / "fake_claude.py"
    fake.write_text(FAKE, encoding="utf-8")
    monkeypatch.setenv("B18V2_CLAUDE", str(fake))
    base = tmp_path / "data" / "literature" / "lists" / "known"
    (base / "batches").mkdir(parents=True)
    for i in range(4):
        (base / "batches" / f"batch_{i:03d}.jsonl").write_text(json.dumps({"gene": "G", "id": str(i)}) + "\n", encoding="utf-8")
    return base


def _log(base):
    return [json.loads(l) for l in (base / "classified" / "_calls.jsonl").read_text(encoding="utf-8").splitlines()]


def test_every_batch_without_output_gets_one_call_and_a_log_line(workspace):
    res = C.classify(workspace, "claude-test", 2.0)
    assert res == {"batches": 4, "classified_now": 4, "failed_now": 0, "remaining": 0}
    log = _log(workspace)
    assert [l["batch"] for l in log] == [f"batch_{i:03d}.jsonl" for i in range(4)] and all(l["output_exists"] and l["attempt"] == 1 and l["cost_usd"] == 0.1 for l in log)
    assert log[0]["models"] == {"claude-sonnet-5-5": 0.1}
    assert json.loads((workspace / "classified" / "batch_002.jsonl").read_text(encoding="utf-8").splitlines()[0])["id"] == "2"


def test_a_second_run_only_does_what_is_left(workspace):
    C.classify(workspace, "claude-test", 2.0, limit=2)
    assert len(_log(workspace)) == 2
    res = C.classify(workspace, "claude-test", 2.0)
    assert res["classified_now"] == 2 and res["remaining"] == 0 and len(_log(workspace)) == 4


def test_a_call_that_wrote_nothing_is_repeated_once_and_both_attempts_stay_in_the_log(workspace, monkeypatch):
    monkeypatch.setenv("FAKE_FAIL", "batch_001.jsonl:once")
    res = C.classify(workspace, "claude-test", 2.0)
    assert res["classified_now"] == 4 and res["failed_now"] == 0
    second = [l for l in _log(workspace) if l["batch"] == "batch_001.jsonl"]
    assert [(l["attempt"], l["output_exists"]) for l in second] == [(1, False), (2, True)]


def test_three_failed_batches_in_a_row_stop_the_run(workspace, monkeypatch):
    monkeypatch.setenv("FAKE_FAIL", "batch_000.jsonl,batch_001.jsonl,batch_002.jsonl")
    res = C.classify(workspace, "claude-test", 2.0)
    assert res["failed_now"] == 3 and res["classified_now"] == 0 and res["remaining"] == 4
    assert len(_log(workspace)) == 6        # two attempts each, then the stop: batch_003 was never tried
