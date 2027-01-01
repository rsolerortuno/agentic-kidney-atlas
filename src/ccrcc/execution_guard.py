"""Prospective controls for the fixed GPT schedule. No dispatch on import."""
from collections import Counter
import csv
import inspect
import json
from pathlib import Path
import re
import subprocess
import sys

SCHEDULE_SHA = "31999a41db9c20c417f6f342e831a1f27d7487a5de717edefad28bc8bb433653"
QUOTA = re.compile(r"usage limit|insufficient[_ ]quota|quota (?:has been )?(?:reached|exceeded|exhausted)|"
                   r"rate[_ ]limit|out of credits|try again at|l[ií]mite de uso|cuota agotada|"
                   r"too many requests|\b429\b", re.I)


def response(tool, arguments, catalog, used, limit):
    def fail(code, **details):
        return json.dumps(dict(error=code, **details))
    if used >= limit:
        return fail("budget_exhausted", limit=limit)
    if tool not in catalog:
        return fail("unknown_operation")
    if len(arguments) >= 400:
        return fail("arguments_too_long", maximum=399)
    try:
        kw = json.loads(arguments)
        if not isinstance(kw, dict):
            return fail("object_required")
        inspect.signature(catalog[tool]).bind(**kw)
    except (TypeError, ValueError):
        return fail("invalid_arguments")
    for k, v in kw.items():
        if k in ("n", "k", "min_cohorts"):
            if type(v) is not int or not 1 <= v <= 40:
                return fail("out_of_range", field=k, minimum=1, maximum=40)
        elif not isinstance(v, str) or any(t in v for t in ("/", "\\", "..", ":")):
            return fail("invalid_text", field=k)
        elif len(v) > 120:
            return fail("text_too_long", field=k, maximum=120)
    try:
        value = catalog[tool](**kw)
        out = json.dumps(value, ensure_ascii=False, allow_nan=False, separators=(",", ":"))
        if len(out) > 10000:
            return fail("reply_too_large", maximum=10000, received=len(out))
        return out
    except Exception as exc:
        return fail("operation_failed", kind=type(exc).__name__)


def inspect_attempt(folder):
    files = list(folder.rglob("*.call"))
    stats = Counter(attempts=len(files))
    denied = len(list(folder.rglob("*.denied")))
    if denied:
        stats["denied"] = denied
    for f in files:
        reply = f.with_suffix(".reply")
        if not reply.exists():
            stats["missing_reply"] += 1
            continue
        try:
            v = json.loads(reply.read_bytes())
        except ValueError:
            raw = reply.read_text("utf8", errors="replace")
            category = "error" if raw.startswith("Unavailable:") else "invalid_or_truncated"
            stats[category] += 1
            continue
        if isinstance(v, dict) and "error" in v:
            stats["error"] += 1
        elif v in (None, [], {}, ""):
            stats["empty"] += 1
        else:
            stats["nonempty"] += 1
    for p in folder.rglob("result.json"):
        item = json.loads(p.read_bytes())
        stats["denied_or_unrecorded"] += max(0, item.get("mc", 0) - item.get("receipts", 0))
        if item.get("bad") or item.get("exit_code") or not item.get("finished"):
            stats["failed"] += 1
    for name in ("stderr.txt", "events.jsonl", "result.json", "delivery.json"):
        for p in folder.rglob(name):
            if QUOTA.search(p.read_text("utf8", errors="replace")):
                stats["quota_signal"] += 1
    return dict(stats)


def ready(ledger, order, index):
    if len(set(order)) != len(order) or index not in order:
        raise ValueError("schedule")
    assigned = [i for i in order if (ledger / i).exists()]
    if assigned != order[:len(assigned)] or order[len(assigned):][:1] != [index]:
        raise RuntimeError("out of order or already assigned")
    for i in assigned:
        folder = ledger / i
        for name in ("assignment.json", "end.json", "delivery.json"):
            if not (folder / name).is_file():
                raise RuntimeError("incomplete prior assignment")
        start, end, delivery = [json.loads((folder / f"{n}.json").read_bytes())
                                for n in ("assignment", "end", "delivery")]
        if (start["row"]["index"] != i or not start.get("graph") or start["graph"] != end["graph"]
                or not delivery.get("answer") or not any(folder.rglob("result.json"))):
            raise RuntimeError("quarantine")
        stats = inspect_attempt(folder)
        if any(stats.get(k) for k in ("quota_signal", "missing_reply", "failed")):
            raise RuntimeError("stop for audit")


def schedule(rows):
    groups = {name: [r["index"] for r in rows if r["family"] == "GPT" and r["experiment"] == name]
              for name in ("X1", "X5")}
    order = []
    if len(groups["X5"]) % 4 or len(groups["X1"]) % 2:
        raise ValueError("partial schedule")
    for step in range(max(len(groups["X5"]) // 4, len(groups["X1"]) // 2)):
        order.extend(groups["X5"][4*step:4*step+4])
        order.extend(groups["X1"][2*step:2*step+2])
    return order


def dispatch(workspace, index, available, runner=subprocess.run):
    """Stop after one assigned run. A failed launch latches a hold for human audit."""
    import hashlib
    here = workspace / "uc/docs/v5-codex"
    manifest = here / "SCHEDULE.csv"
    if hashlib.sha256(manifest.read_bytes()).hexdigest() != SCHEDULE_SHA:
        raise RuntimeError("schedule changed")
    with manifest.open(encoding="utf-8-sig") as f:
        order = schedule(list(csv.DictReader(f)))
    lock = workspace / "integrity.lock"
    hold = workspace / "integrity.hold"
    with lock.open("x") as f:
        f.write(index)
    try:
        if (workspace / "active.lock").exists() or hold.exists():
            raise RuntimeError("residual lock or hold")
        ready(workspace / "ledger", order, index)
        if available() is not True:
            raise RuntimeError("availability not confirmed")
        hold.touch(exist_ok=False)
        result = runner([sys.executable, str(here / "launch.py"), str(workspace), index],
                        capture_output=True, text=True)
        if result.returncode or QUOTA.search(result.stdout + result.stderr):
            raise RuntimeError("stop for audit")
        if (workspace / "active.lock").exists():
            raise RuntimeError("partial attempt")
        ready(workspace / "ledger", order + ["END"], order[order.index(index)+1:][:1][0]
              if index != order[-1] else "END")
        stats = inspect_attempt(workspace / "ledger" / index)
        hold.unlink()
        return stats
    finally:
        lock.unlink()


def recorded_query(dest, role, tool, arguments, catalog):
    """Prospective gateway adapter. Pass only the fixed allowlisted, redacted catalog."""
    cap = 36 if role == "single" else 6
    for i in range(cap):
        marker = dest / f"{i}.call"
        try:
            handle = marker.open("x", encoding="utf8")
        except FileExistsError:
            continue
        with handle:
            handle.write(json.dumps([tool, arguments]))
        reply = response(tool, arguments, catalog, i, cap)
        with marker.with_suffix(".reply").open("x", encoding="utf8") as handle:
            handle.write(reply)
        return reply
    import uuid
    (dest / (uuid.uuid4().hex + ".denied")).touch(exist_ok=False)
    return json.dumps({"error": "budget_exhausted", "limit": cap})
