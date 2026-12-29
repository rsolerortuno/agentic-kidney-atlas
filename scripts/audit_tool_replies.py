"""The exposure audit of a blinded run: which tool replies still carry a real gene symbol (Block 18 v2, X5). The same file is in both atlas repositories.

A blinded specialist must never see a real symbol, and the symbols reach it only in the replies of the MCP tools (and of Read on a file that holds them). The scrubber of the
repository (`blinding.Blinder`) is applied at the server boundary; this audit does not trust that. It takes the stream-json transcript of each call of a blinded run
(`claude -p ... --output-format stream-json --verbose`), reads every tool reply and passes it through the scrubber again: a reply that the scrubber still changes carried a
name that was not masked. This is a fixed-point audit: masking an already masked reply must change nothing. The audit says nothing about what the model knows from its
training; the guess rate of the zero-tool auditor (b18v2_blinding_score.py) is the measure of that.

  uv run python scripts/audit_tool_replies.py --map data/blinding/seed_42/map.json --transcripts runs/2026-12-26_v2blind1/transcripts [--out report.json]
  (a normal run audited with the same map is the positive control: nearly every gene reply is exposed)
"""
from __future__ import annotations

import argparse
import hashlib
import importlib
import json
import re
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PACKAGE = "ccrcc" if (ROOT / "src" / "ccrcc").exists() else "ucatlas"


def load_blinder(map_path: Path):
    mod = importlib.import_module(f"{PACKAGE}.blinding")
    return mod.Blinder(json.loads(Path(map_path).read_text(encoding="utf-8")))


def _texts(content) -> list[str]:
    """The text parts of a tool_result content (a string or a list of blocks)."""
    if isinstance(content, str):
        return [content]
    out = []
    for block in content or []:
        if isinstance(block, dict) and block.get("type") == "text":
            out.append(str(block.get("text", "")))
        elif isinstance(block, str):
            out.append(block)
    return out


def replies(transcript: Path):
    """Yield (tool name, tool_use_id, reply text, is_error) for every tool reply of one stream-json transcript."""
    names: dict[str, str] = {}
    for line in Path(transcript).read_text(encoding="utf-8-sig", errors="replace").splitlines():
        line = line.strip()
        if not line:
            continue
        try:
            ev = json.loads(line)
        except json.JSONDecodeError:
            continue
        msg = ev.get("message") if isinstance(ev, dict) else None
        if not isinstance(msg, dict) or not isinstance(msg.get("content"), list):
            continue
        for block in msg["content"]:
            if not isinstance(block, dict):
                continue
            if block.get("type") == "tool_use":
                names[block.get("id", "")] = block.get("name", "?")
            elif block.get("type") == "tool_result":
                for text in _texts(block.get("content")):
                    yield names.get(block.get("tool_use_id", ""), "?"), block.get("tool_use_id", ""), text, bool(block.get("is_error"))


def _strings(obj):
    if isinstance(obj, str):
        yield obj
    elif isinstance(obj, dict):
        for k, v in obj.items():
            if isinstance(k, str):
                yield k
            yield from _strings(v)
    elif isinstance(obj, list):
        for v in obj:
            yield from _strings(v)


def exposed_terms(blinder, text: str) -> list[str]:
    """The words of `text` that the scrubber still replaces; [] when the reply is a fixed point of the scrubber."""
    try:
        obj = json.loads(text)
    except ValueError:
        obj = None
    if obj is not None and not isinstance(obj, (dict, list)):
        obj = None
    if obj is not None:
        changed = blinder.blind_obj(obj)
        if changed == obj:
            return []
        leaves = list(_strings(obj))
    else:
        if blinder.blind_text(text) == text:
            return []
        leaves = [text]
    terms: list[str] = []
    for s in leaves:
        b = blinder.blind_text(s)
        if b == s:
            continue
        before, after = set(blinder._token_re.findall(s)), set(blinder._token_re.findall(b))
        terms += sorted(before - after) or [s[:60]]
    return list(dict.fromkeys(terms)) or ["(a value)"]


def audit(blinder, transcripts: list[Path]) -> dict:
    per_file, by_tool_total, by_tool_exposed = [], Counter(), Counter()
    symbols, protein_or_drug, examples = Counter(), Counter(), []
    n_total = n_exposed = n_errors = 0
    for tp in transcripts:
        t_total = t_exposed = 0
        for tool, _, text, is_error in replies(tp):
            t_total += 1
            by_tool_total[tool] += 1
            if is_error:       # a refusal or a missing file written by the harness, not a reply of a data tool: counted, not audited (the smoke test of 2026-12-27 flagged the word "Bash" of such a message)
                n_errors += 1
                continue
            terms = exposed_terms(blinder, text)
            if not terms:
                continue
            t_exposed += 1
            by_tool_exposed[tool] += 1
            for term in terms:
                (symbols if blinder.encode_gene(term) != term else protein_or_drug)[term] += 1
            if len(examples) < 12:
                examples.append({"transcript": Path(tp).name, "tool": tool, "terms": terms[:8], "excerpt": re.sub(r"\s+", " ", text)[:160]})
        tp_path = Path(tp)
        tp_bytes = tp_path.read_bytes()
        per_file.append({
            "transcript": tp_path.name,
            "run": tp_path.parent.parent.name if tp_path.parent.name == "transcripts" else tp_path.parent.name,
            "bytes": len(tp_bytes),
            "sha256": hashlib.sha256(tp_bytes).hexdigest(),
            "tool_replies": t_total,
            "exposed_replies": t_exposed,
        })
        n_total += t_total
        n_exposed += t_exposed
    audited = n_total - n_errors
    return {"transcripts": len(per_file), "tool_replies": n_total, "error_replies_not_audited": n_errors, "audited_replies": audited, "exposed_replies": n_exposed,
            "exposed_share": round(n_exposed / audited, 4) if audited else None,
            "distinct_real_symbols": len(symbols), "real_symbols": dict(symbols.most_common(40)),
            "other_exposed_terms": dict(protein_or_drug.most_common(20)),
            "by_tool": {t: {"replies": by_tool_total[t], "exposed": by_tool_exposed[t]} for t in sorted(by_tool_total)},
            "per_transcript": per_file, "examples": examples,
            "transcript_archive_policy": "Raw stream-json transcripts remain outside git under runs/*/transcripts/ (size and local-path hygiene); each audited file is fingerprinted here by bytes and SHA-256 so local archive holders can verify exact replay identity."}


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--map", type=Path, required=True, help="the blinding map of the run (read only)")
    ap.add_argument("--transcripts", type=Path, nargs="+", required=True, help="stream-json files or folders that hold them")
    ap.add_argument("--out", type=Path, default=None)
    a = ap.parse_args(argv)
    files: list[Path] = []
    for p in a.transcripts:
        files += sorted(p.glob("*.jsonl")) if p.is_dir() else [p]
    res = audit(load_blinder(a.map), files)
    if a.out:
        a.out.parent.mkdir(parents=True, exist_ok=True)
        a.out.write_text(json.dumps(res, indent=1, ensure_ascii=False) + "\n", encoding="utf-8", newline="\n")
    print(json.dumps({k: res[k] for k in ("transcripts", "tool_replies", "exposed_replies", "exposed_share", "distinct_real_symbols")}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
