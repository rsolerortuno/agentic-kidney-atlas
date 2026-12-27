"""The expert review (expert_review.py): what the reviewer reads, what is kept of what it writes, the seeded measurement. No network, no model."""
import json
import re
import shutil
from pathlib import Path

import pytest

from ccrcc import decision
from ccrcc import expert_review as X
from ccrcc import pubmed_quotes as PQ
from ccrcc.paths import GRAPH_DB, PROCESSED, ROOT

RUN = "2026-11-03"
HAVE = (PROCESSED / "lists_pool.json").exists() and GRAPH_DB.exists() and (ROOT / "runs" / RUN / "findings.json").exists()


def _rec(**kw):
    return {"pmid": 1, "title": "t", "journal": "j", "year": "2020", "doi": None, "retracted": False,
            "publication_types": ["Journal Article"], "abstract": "Belzutifan binds the PAS-B domain of HIF-2alpha. It was tested in ccRCC.", **kw}


def test_verdict_reasons_need_a_citation_unless_they_are_judgement(monkeypatch):
    monkeypatch.setattr(PQ, "fetch_many", lambda pmids: {1: _rec()})
    key = {"C01": "targets.EPAS1", "C02": "narrative.summary[0]"}
    vs = [{"id": "C01", "verdict": "concerns", "summary": "s", "reasons": [
              {"kind": "judgement", "text": "a red safety light"},
              {"kind": "factual", "text": "binds HIF-2alpha", "pmid": 1, "quote": "Belzutifan binds the PAS-B domain of HIF-2alpha."},
              {"kind": "factual", "text": "uncited"},
              {"kind": "factual", "text": "wrong quote", "pmid": 1, "quote": "Belzutifan binds the PAS-A domain."}]},
          {"id": "C02", "verdict": "support", "reasons": []},                      # a summary paragraph gets no verdict
          {"id": "C01", "verdict": "maybe", "reasons": []}]
    out, dropped = X.check_verdicts(vs, key)
    assert list(out) == ["EPAS1"] and out["EPAS1"]["verdict"] == "concerns"
    assert [r["text"] for r in out["EPAS1"]["reasons"]] == ["a red safety light", "binds HIF-2alpha"]
    assert len(dropped) == 4


def test_objections_without_citation_are_discarded_and_framing_kept():
    objs = [{"id": "C01", "kind": "framing", "claim": "a", "objection": "b"}, {"id": "C02", "kind": "factual", "claim": "a", "objection": "b"},
            {"id": "C03", "kind": "opinion", "claim": "a"}]
    kept, dropped = X.check_objections(objs)
    assert [o["id"] for o in kept] == ["C01"] and {o["id"] for o in dropped} == {"C02", "C03"}
    assert "without a PMID" in next(o for o in dropped if o["id"] == "C02")["reason"]


def test_a_seeded_error_is_caught_only_when_the_objection_points_at_it():
    text = "The first experiment is a knockdown. A higher level lowers ccRCC risk. It is up."
    s = {"text": text, "inserted": "A higher level lowers ccRCC risk"}
    assert X._hits({"claim": "A higher level lowers ccRCC risk"}, s) and X._hits({"claim": "level lowers ccRCC"}, s)
    assert not X._hits({"claim": "It is up."}, s) and not X._hits({"claim": ""}, s)


def test_every_seed_is_a_valid_pattern_that_changes_its_text():
    for name, kind, pat, rep in X.SEEDS:
        assert kind in X.KINDS and re.compile(pat) and rep, name
    assert {s[1] for s in X.SEEDS} == {"factual", "framing"}


@pytest.fixture
def run_copy(tmp_path, monkeypatch):
    """A copy of the published run in a temporary repository, with a synthetic decision of five genes per list."""
    shutil.copytree(ROOT / "runs" / RUN, tmp_path / "runs" / RUN)
    (tmp_path / "evals").mkdir()
    monkeypatch.setattr(X, "ROOT", tmp_path)
    monkeypatch.setattr(X, "BASE", tmp_path / "data" / "expert_review")
    P = decision.pool()
    nar = json.loads((tmp_path / "runs" / RUN / "narrative.json").read_text(encoding="utf-8"))
    # each card carries the wording of one of the seeded errors (the seeds are written from the cards of the first real decision, run 2026-12-26_v2decision1)
    cards = [(k, r) for k, rows in P.items() for r in rows[:5]]
    nar["targets"] = [{"gene": r["gene"], "list": k, "category": "target", "evidence_ids": r["evidence_ids"],
                       "rationale": f"{r['gene']}: {X.SEEDS[i % len(X.SEEDS)][2]}. Direction: inhibit, as a hypothesis to test."} for i, (k, r) in enumerate(cards)]
    (tmp_path / "runs" / RUN / "narrative.json").write_text(json.dumps(nar), encoding="utf-8")
    return tmp_path


@pytest.mark.skipif(not HAVE, reason="needs the processed data, the graph and the published run")
def test_prepare_writes_what_the_reviewer_reads_with_opaque_ids(run_copy):
    info = X.prepare(RUN)
    d = json.loads(Path(info["input"]).read_text(encoding="utf-8"))
    cards = [i for i in d["items"] if i["kind"] == "decision card"]
    assert len(cards) == 20 and any(i["kind"] == "summary paragraph" for i in d["items"]) and len(d["blocks"]) == 4
    assert all(re.fullmatch(r"C\d\d", i["id"]) for i in d["items"]) and d["selection_rule"].startswith("The orchestrator chooses")
    assert all(c["dossier"].get("group") for c in cards) and "evidence_ids" not in cards[0]["dossier"]       # the card as shown, without ids
    key = json.loads((Path(info["input"]).parent / "key.json").read_text(encoding="utf-8"))
    assert {v for v in key.values() if v.startswith("targets.")} == {f"targets.{t['gene']}" for t in json.loads(
        (run_copy / "runs" / RUN / "narrative.json").read_text(encoding="utf-8"))["targets"]}
    second = X.prepare(RUN, [cards[0]["gene"]])                                  # a second pass on one replaced gene
    assert second["items"] == 1 and "pass2" in second["input"]


@pytest.mark.skipif(not HAVE, reason="needs the processed data, the graph and the published run")
def test_validate_keeps_what_is_cited_and_writes_the_verdicts_and_revisions(run_copy, monkeypatch):
    info = X.prepare(RUN)
    base = Path(info["input"]).parent
    key = json.loads((base / "key.json").read_text(encoding="utf-8"))
    cid = next(k for k, v in key.items() if v.startswith("targets."))
    gene = key[cid].split(".", 1)[1]
    sid = next(k for k, v in key.items() if v.startswith("narrative.summary"))
    (base / "review.json").write_text(json.dumps({
        "verdicts": [{"id": cid, "verdict": "against", "summary": "no", "reasons": [
            {"kind": "judgement", "text": "weighs facts the card shows"},
            {"kind": "factual", "text": "binds HIF-2alpha", "pmid": 1, "quote": "Belzutifan binds the PAS-B domain of HIF-2alpha.", "genes": [gene]}]}],
        "objections": [{"id": sid, "kind": "framing", "claim": "x", "objection": "too strong", "suggestion": "reword"},
                       {"id": sid, "kind": "factual", "claim": "y", "objection": "z", "pmid": 1, "quote": "Belzutifan binds the PAS-A domain."}]}), encoding="utf-8")
    monkeypatch.setattr(PQ, "fetch_many", lambda pmids: {1: _rec()})
    registered = []
    monkeypatch.setattr(PQ, "add", lambda run, by, pmid, genes, quotes, drug=None: registered.append((run, by, pmid, genes, quotes)) or ["EV:pubmed_quote:abc"])
    out = X.validate(RUN)
    assert out["kept"] == 1 and out["discarded"] == 1 and out["verdicts"] == {gene: "against"}
    assert registered == [(RUN, "reviewer", 1, [gene], ["Belzutifan binds the PAS-B domain of HIF-2alpha."])]
    verdicts = json.loads((run_copy / "runs" / RUN / "expert_verdicts.json").read_text(encoding="utf-8"))["verdicts"]
    assert verdicts[gene]["reasons"][1]["evidence_ids"] == ["EV:pubmed_quote:abc"] and verdicts[gene]["reasons"][1]["journal"] == "j"
    rev = json.loads((run_copy / "runs" / RUN / "revisions_expert.json").read_text(encoding="utf-8"))
    assert [o["kind"] for o in rev["kept"]] == ["framing"] and "not verbatim" in rev["discarded"][0]["reason"]


@pytest.mark.skipif(not HAVE, reason="needs the processed data, the graph and the published run")
def test_the_seeded_measurement_end_to_end(run_copy, monkeypatch):
    info = X.seed(RUN)
    assert info["seeded"] >= 3 and len(info["batches"]) == 2
    base = run_copy / "data" / "expert_review" / RUN / "seeded"
    meta = json.loads((base / "seeds.json").read_text(encoding="utf-8"))
    monkeypatch.setattr(PQ, "fetch_many", lambda pmids: {1: _rec()})
    for name in ("A", "B"):                       # a reviewer that flags every seeded card on the words that were changed, and nothing else
        d = json.loads((base / name / "input.json").read_text(encoding="utf-8"))
        key = meta[name]["key"]
        objs = [{"id": i["id"], "kind": "framing", "claim": meta[name]["seeds"][key[i["id"]][5:]]["inserted"], "objection": "wrong", "suggestion": "fix"}
                for i in d["items"] if key[i["id"]].startswith("seed:")]
        (base / name / "review.json").write_text(json.dumps({"verdicts": [], "objections": objs}), encoding="utf-8")
    out = X.score(RUN)
    assert out["seeded"] == info["seeded"] and out["caught"] == out["seeded"] and out["objections_on_unaltered"] == 0
    assert (run_copy / "evals" / "expert_review.json").exists()                  # the temporary repository's, never the real one
