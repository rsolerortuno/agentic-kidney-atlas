"""Reader check of claims against their cited evidence (claim_check.py): batches, validation, revisions and scoring, no model call."""
import json
import shutil
from pathlib import Path

import pytest

from ccrcc import claim_check as cc
from ccrcc.paths import GRAPH_DB, ROOT

RUN = "2026-11-03"
HAVE_RUN = GRAPH_DB.exists() and GRAPH_DB.stat().st_size > 0 and (ROOT / "runs" / RUN / "findings.json").exists()


def _setup(tmp_path, monkeypatch, reader_lines):
    monkeypatch.setattr(cc, "BASE", tmp_path)
    run = tmp_path / "r"
    (run / "batches").mkdir(parents=True, exist_ok=True)
    (run / "read").mkdir(exist_ok=True)
    ev = [{"evidence_id": "EV:1", "record": '{"gene": "CA9", "log2fc": 6.31, "padj": 1e-49}',
           "abstract": "CA9 (log2FC = 6.31) is higher in the tumour than in the normal kidney; VHL (log2FC = -1.2) is lower."}]
    rows = [{"id": "S001", "statement": "CA9 is higher in the tumour than in the normal kidney.", "gene": "CA9", "evidence": ev},
            {"id": "S002", "statement": "CA9 is lower in the tumour than in the normal kidney.", "gene": "CA9", "evidence": ev}]
    (run / "batches" / "batch_01.jsonl").write_text("\n".join(json.dumps(r) for r in rows), encoding="utf-8")
    (run / "key.json").write_text(json.dumps({"S001": "real|x", "S002": "flip|x"}), encoding="utf-8")
    (run / "read" / "batch_01.jsonl").write_text("\n".join(json.dumps(r) for r in reader_lines), encoding="utf-8")
    return "r"


def test_quotes_must_be_verbatim(tmp_path, monkeypatch):
    run = _setup(tmp_path, monkeypatch, [
        {"id": "S001", "claims": [{"claim": "higher in the tumour", "verdict": "supported",
                                   "quote": "CA9 (log2FC  = 6.31)", "evidence_id": "EV:1"}]},
        {"id": "S002", "claims": [{"claim": "lower in the tumour", "verdict": "contradicted",
                                   "quote": "CA9 is the most abundant protein", "evidence_id": "EV:1"}]}])
    rows = {r["id"]: r for r in cc.validate(run)}
    assert rows["real|x"]["claims"][0]["verdict"] == "supported"        # whitespace ignored
    assert rows["flip|x"]["claims"][0]["verdict"] == "not_in_evidence"  # invented quote
    assert "not verbatim" in rows["flip|x"]["claims"][0]["reason"]


def test_every_statement_needs_a_reader_line(tmp_path, monkeypatch):
    run = _setup(tmp_path, monkeypatch, [{"id": "S001", "claims": []}])
    with pytest.raises(ValueError):
        cc.validate(run)


def test_flip_is_caught_only_when_the_flagged_claim_holds_the_flipped_word(tmp_path, monkeypatch):
    ok = {"id": "S001", "claims": [{"claim": "higher in the tumour", "verdict": "supported",
                                    "quote": "CA9 (log2FC = 6.31)", "evidence_id": "EV:1"}]}
    run = _setup(tmp_path, monkeypatch, [ok, {"id": "S002", "claims": [
        {"claim": "lower in the tumour", "verdict": "contradicted", "quote": "CA9 (log2FC = 6.31)", "evidence_id": "EV:1"}]}])
    assert cc.summarize(run, write=False)["sabotage"]["caught_by_reader"] == 1
    run = _setup(tmp_path, monkeypatch, [ok, {"id": "S002", "claims": [
        {"claim": "CA9 is a marker in one study", "verdict": "not_in_evidence", "quote": ""}]}])
    assert cc.summarize(run, write=False)["sabotage"]["caught_by_reader"] == 0


@pytest.fixture
def repo(tmp_path, monkeypatch):
    """A copy of the published run in a temporary repository: the batches, the basis and the revision files never touch the real one."""
    (tmp_path / "runs").mkdir()
    shutil.copytree(ROOT / "runs" / RUN, tmp_path / "runs" / RUN)
    (tmp_path / "evals").mkdir()
    shutil.copy(ROOT / "evals" / "verifier_sabotage.json", tmp_path / "evals" / "verifier_sabotage.json")
    monkeypatch.setattr(cc, "ROOT", tmp_path)
    monkeypatch.setattr(cc, "BASE", tmp_path / "data" / "claim_check")
    return tmp_path


def _read_batches(base: Path, make_claims):
    """What a reader would write: one line per statement of each batch, claims from make_claims(row)."""
    (base / "read").mkdir(parents=True, exist_ok=True)
    for f in sorted((base / "batches").glob("*.jsonl")):
        lines = [json.loads(x) for x in f.read_text(encoding="utf-8").splitlines() if x.strip()]
        (base / "read" / f.name).write_text("\n".join(json.dumps({"id": r["id"], "claims": make_claims(r)}) for r in lines) + "\n", encoding="utf-8")


@pytest.mark.skipif(not HAVE_RUN, reason="needs the v4 graph and the published run")
def test_the_final_reading_check_of_the_published_run_end_to_end(repo):
    info = cc.prepare(RUN)
    assert info["real"] >= 100 and 0 < info["flipped"] <= info["real"] and info["batches"] >= 2
    base = repo / "data" / "claim_check" / RUN
    key = json.loads((base / "key.json").read_text(encoding="utf-8"))
    rows = [json.loads(x) for f in sorted((base / "batches").glob("*.jsonl")) for x in f.read_text(encoding="utf-8").splitlines() if x.strip()]
    assert len(rows) == info["real"] + info["flipped"] and all(r["id"].startswith("S") for r in rows)       # the reader sees opaque ids only
    assert sum(v.startswith("real|") for v in key.values()) == info["real"] and sum(v.startswith("flip|") for v in key.values()) == info["flipped"]
    assert all(r["evidence"] and all(e["evidence_id"] and e["record"] for e in r["evidence"]) for r in rows)
    # a reader that supports every real statement and flags every flipped one on the flipped sentence
    _read_batches(base, lambda r: [{"claim": r["statement"], "verdict": "contradicted" if key[r["id"]].startswith("flip|") else "supported",
                                    "quote": r["evidence"][0]["record"][:30], "evidence_id": r["evidence"][0]["evidence_id"]}])
    out = cc.summarize(RUN, write=False)
    assert out["statements"] == info["real"] and out["claims"] == info["real"] and out["claims_contradicted"] == 0
    assert out["sabotage"]["flipped"] == info["flipped"] and out["sabotage"]["caught_by_reader"] == info["flipped"]
    assert out["sabotage"]["caught_by_deterministic_checks"] == json.loads((ROOT / "evals" / "verifier_sabotage.json").read_text(encoding="utf-8"))["corruptions"]["direction"]["caught"]
    assert not (repo / "evals" / "claim_check.json").exists()                  # write=False


@pytest.mark.skipif(not HAVE_RUN, reason="needs the v4 graph and the published run")
def test_the_revision_loop_of_the_agents_and_of_the_narrative(repo):
    info = cc.prepare_agents(RUN)
    assert info["findings"] >= 30
    base = repo / "data" / "claim_check" / RUN / "agents"
    flagged = {"done": False}

    def flag_the_first(row):
        if not flagged["done"]:
            flagged["done"] = True
            return [{"claim": "a claim with no record", "verdict": "not_in_evidence", "quote": ""}]
        return [{"claim": row["statement"][:40], "verdict": "supported", "quote": row["evidence"][0]["record"][:30]}]

    _read_batches(base, flag_the_first)
    rev = cc.revisions(RUN)
    assert sum(v["findings_to_revise"] for v in rev.values()) == 1
    name = next(k for k, v in rev.items() if v["findings_to_revise"])
    f = repo / "runs" / RUN / rev[name]["file"]
    data = json.loads(f.read_text(encoding="utf-8"))
    assert data["claims_to_fix"][0]["claims"][0]["claim"] == "a claim with no record" and "dropped_by_verifier" in data

    info = cc.prepare_narrative(RUN)
    assert info["paragraphs"] >= 10
    nbase = repo / "data" / "claim_check" / RUN / "narrative"
    done = {"n": 0}

    def flag_two(row):
        done["n"] += 1
        return ([{"claim": "x", "verdict": "contradicted", "quote": row["evidence"][0]["record"][:30], "evidence_id": row["evidence"][0]["evidence_id"]}]
                if done["n"] <= 2 else [])

    _read_batches(nbase, flag_two)
    nrev = cc.revisions_narrative(RUN)
    assert nrev["paragraphs_to_revise"] == 2 and (repo / "runs" / RUN / "revisions_narrative.json").exists()
