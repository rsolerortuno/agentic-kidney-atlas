from types import SimpleNamespace
import json
import pytest
from ccrcc import execution_guard as guard


def test_query():
    catalog = {"search": lambda query: [query]}
    call = lambda q: json.loads(guard.response("search", json.dumps({"query": q}), catalog, 0, 6))
    assert call("x"*125)["maximum"] == 120
    assert call("x"*120) == ["x"*120]
    assert json.loads(guard.response("search", "{}", catalog, 6, 6))["error"] == "budget_exhausted"
    for data in [dict(n=True), [], dict(n=41)]:
        assert "error" in guard.response("search", json.dumps(data), catalog, 0, 6)
    huge = guard.response("long", "{}", {"long": lambda: ["x"*10001]}, 0, 6)
    assert json.loads(huge)["error"] == "reply_too_large"


def test_order():
    rows = [{"index": str(i), "experiment": "X1" if i < 5 else "X5", "family": "GPT"}
            for i in range(1, 9)]
    assert guard.schedule(rows) == list("56781234")


def test_latch(tmp_path, monkeypatch):
    folder = tmp_path / "uc/docs/v5-codex"
    folder.mkdir(parents=True)
    (folder / "SCHEDULE.csv").write_text("index,family,experiment\n1,GPT,X1\n2,GPT,X1\n")
    import hashlib
    monkeypatch.setattr(guard, "SCHEDULE_SHA", hashlib.sha256((folder / "SCHEDULE.csv").read_bytes()).hexdigest())
    calls = []

    def runner(*args, **kw):
        calls.append(1)
        return SimpleNamespace(returncode=0, stdout="usage limit reached", stderr="")

    for index, available in [("2", True), ("1", False)]:
        with pytest.raises(RuntimeError):
            guard.dispatch(tmp_path, index, lambda: available, runner)
    lock = tmp_path / "active.lock"
    lock.touch()
    with pytest.raises(RuntimeError):
        guard.dispatch(tmp_path, "1", lambda: True, runner)
    lock.unlink()
    assert not calls
    for _ in range(2):
        with pytest.raises(RuntimeError):
            guard.dispatch(tmp_path, "1", lambda: True, runner)
    assert calls == [1] and (tmp_path / "integrity.hold").exists()


def test_partial(tmp_path):
    folder = tmp_path / "1"
    folder.mkdir()
    with pytest.raises(RuntimeError):
        guard.ready(tmp_path, ["1", "2"], "2")
    (folder / "1.call").touch()
    (folder / "2.call").touch()
    (folder / "2.reply").write_text("broken [truncated]")
    assert guard.inspect_attempt(folder) == dict(attempts=2, missing_reply=1, invalid_or_truncated=1)


def test_attempts_charge_errors_and_log_refusals(tmp_path):
    for i in range(7):
        r = guard.recorded_query(tmp_path, "specialist", "unknown", "{}", {})
        assert json.loads(r)["error"] == ("budget_exhausted" if i == 6 else "unknown_operation")
    assert guard.inspect_attempt(tmp_path) == dict(attempts=6, denied=1, error=6)
