"""The literature classifier of the ccRCC target lists (Block 18 v2, L1): the names searched, the records kept, the batches, the verbatim check, the light, the registry, the graph records
and the displacement of the lists, on small synthetic inputs. No network, no model call, no data files."""
import json

import pandas as pd
import pytest

from ccrcc import lists as L
from ccrcc import shortlist_literature as S
from ccrcc.graph import GraphStore

HG = pd.DataFrame({"prev_symbol": [None, None, "OLD1", None], "alias_symbol": ["GENA1|AB|GENB1", None, None, "GENB1"]}, index=pd.Index(["GENEA", "GENEB", "GENEC", "GENED"], name="symbol"))
ALIASES = {"GENA1": {"GENEA"}, "AB": {"GENEA"}, "GENB1": {"GENEA", "GENED"}, "OLD1": {"GENEC"}}


@pytest.fixture()
def workspace(tmp_path, monkeypatch):
    monkeypatch.setattr(S, "PROCESSED", tmp_path / "processed")
    monkeypatch.setattr(S, "DIR", tmp_path / "lists")
    monkeypatch.setattr(S, "CACHE", tmp_path / "lists" / "cache")
    monkeypatch.setattr(S, "REGISTRY", tmp_path / "list_literature.json")
    (tmp_path / "processed").mkdir()
    for w in S.SETS:
        monkeypatch.setitem(S.SETS[w], "dir", tmp_path / "lists" / w)
    monkeypatch.setattr(S, "_HG", HG)
    return tmp_path


def rec(pmid, title="CA tumour study of GENEA", abstract="GENEA is up in renal cell carcinoma.", source="MED", types=("Journal Article",), pmcid=None):
    return {"pmid": str(pmid), "id": str(pmid), "source": source, "title": title, "abstractText": abstract, "pubYear": "2020", "pmcid": pmcid, "pubTypeList": {"pubType": list(types)}}


def test_the_names_are_the_symbol_and_the_aliases_that_belong_to_this_gene_alone():
    assert S.names("GENEA", HG, ALIASES) == ["GENEA", "GENA1"]           # AB is too short; GENB1 is shared with GENED
    assert S.names("GENEC", HG, ALIASES) == ["GENEC", "OLD1"]
    assert S.names("NOPE", HG, ALIASES) == ["NOPE"]


def test_only_peer_reviewed_journal_articles_of_pubmed_are_kept():
    assert S.citable(rec(1)) and not S.citable(rec(2, source="PPR")) and not S.citable(rec(3, types=("Journal Article", "Preprint")))
    for bad in ("Comment", "Editorial", "Letter", "Published Erratum", "Retracted Publication", "Congress", "Meeting Abstract", "News"):
        assert not S.citable(rec(9, types=("Journal Article", bad))), bad


def test_records_come_from_both_searches_once_each_and_the_gene_must_be_readable(workspace, monkeypatch):
    seen = []

    def fake_search(query, n):
        seen.append(query)
        return [rec(1), rec(2, source="PPR")] if "TITLE_ABS" not in query else [rec(1), rec(3, title="Another", abstract="no gene here", pmcid="PMC3")]
    monkeypatch.setattr(S, "_search", fake_search)
    rows = S._gene_records("GENEA", ("any_text", "title_abstract"), 60, HG, ALIASES)
    assert [r["id"] for r in rows] == ["1", "3"] and rows[0]["found_by"] == "any_text" and rows[0]["gene_in_abstract"] and not rows[1]["gene_in_abstract"]
    assert rows[1]["_pending_fulltext"] and all("SRC:MED" in q for q in seen) and any('"GENA1"' in q for q in seen)
    assert len(S._gene_records("GENEA", ("title_abstract",), 25, HG, ALIASES)) == 2 and len(seen) == 3


def test_retrieve_writes_the_records_and_the_batches_of_25_with_only_the_readable_ones(workspace, monkeypatch):
    monkeypatch.setattr(S, "genes", lambda which: ["GENEA"])
    monkeypatch.setattr(S, "_search", lambda q, n: [rec(i) for i in range(1, 31)] + [rec(99, title="x", abstract="y", pmcid="PMC99")])
    monkeypatch.setattr(S, "_fulltext_sentences", lambda pmcid, tok: [])
    res = S.retrieve("known")
    assert res["records"] == 31 and res["usable"] == 30 and res["batches"] == 2 and res["gene_only_in_inaccessible_full_text"] == 1
    lines = (S.SETS["known"]["dir"] / "batches" / "batch_000.jsonl").read_text(encoding="utf-8").splitlines()
    assert len(lines) == 25 and json.loads(lines[0])["gene"] == "GENEA" and json.loads(lines[0])["names"][0] == "GENEA"


def _classified(workspace, lines):
    d = S.SETS["known"]["dir"] / "classified"
    d.mkdir(parents=True, exist_ok=True)
    (d / "batch_000.jsonl").write_text("\n".join(l if isinstance(l, str) else json.dumps(l) for l in lines) + "\n", encoding="utf-8")


def test_validate_keeps_a_line_only_with_a_verbatim_quote_and_closed_values(workspace, monkeypatch):
    monkeypatch.setattr(S, "genes", lambda which: ["GENEA"])
    monkeypatch.setattr(S, "_search", lambda q, n: [rec(1), rec(2), rec(3)])
    monkeypatch.setattr(S, "_fulltext_sentences", lambda pmcid, tok: [])
    S.retrieve("known")
    ok = {"gene": "GENEA", "id": "1", "kind": "functional", "system": "cells", "direction": "pathogenic", "quote": "GENEA is up in renal cell carcinoma.", "summary": "s"}
    _classified(workspace, [ok, {**ok, "id": "2", "quote": "invented sentence"}, {**ok, "id": "3", "kind": "other"}, {**ok, "id": "77"}, "not json",
                            {"gene": "GENEA", "id": "3", "kind": "not_about_gene"}])
    res = S.validate("known")
    assert res["kept"] == 2 and res["rejected_by_reason"] == {"quote_not_in_text": 1, "kind_not_allowed": 1, "record_not_retrieved": 1, "invalid_json": 1}
    k = pd.read_parquet(S.PROCESSED / "known_literature_papers.parquet")
    assert sorted(k.id) == ["1", "3"] and k.set_index("id").loc["1", "pmid"] == "1"


def papers(rows):
    return pd.DataFrame(rows, columns=["kind", "direction"])


def test_the_light_rules_of_the_classified_literature():
    f = lambda rows: S.gene_light(papers(rows), papers(rows)[papers(rows).kind == "functional"])
    assert f([])[0] == "grey" and f([("list_mention", "neutral"), ("review", "neutral")])[0] == "grey"
    assert f([("functional", "pathogenic"), ("expression", "neutral")])[0] == "green"
    assert f([("functional", "protective")])[0] == "red" and "inhibition may harm" in f([("functional", "protective")])[1]
    assert f([("functional", "pathogenic"), ("functional", "protective")])[0] == "amber"
    light, verdict = f([("biomarker", "neutral"), ("expression", "neutral")])
    assert light == "amber" and verdict.startswith("only ") and "biomarker" in verdict and "expression" in verdict


def test_summarize_the_registry_and_the_graph_records(workspace, monkeypatch, tmp_path):
    monkeypatch.setattr(S, "genes", lambda which: ["GENEA", "GENEB"])
    monkeypatch.setattr(S, "_search", lambda q, n: [rec(1)])
    monkeypatch.setattr(S, "_fulltext_sentences", lambda pmcid, tok: [])
    S.retrieve("known")
    _classified(workspace, [{"gene": "GENEA", "id": "1", "kind": "functional", "system": "mouse", "direction": "pathogenic", "quote": "GENEA is up in renal cell carcinoma.", "summary": "up"}])
    S.validate("known")
    res = S.summarize("known")
    assert res["lights"] == {"green": 1, "grey": 1} and res["green"] == ["GENEA"]
    for w in ("shortlist", "repurposing"):                       # the other sets are empty here: write their tables so that the registry covers the three
        pd.DataFrame(columns=["gene", "light", "verdict", "about_gene", "functional", "pathogenic", "protective", "by_kind", "key_papers"]).to_parquet(S.PROCESSED / f"{S.SETS[w]['out']}.parquet")
    assert S.write_registry() == {"shortlist": 0, "known": 2, "repurposing": 0}
    entry = S.classified_of("GENEA")
    assert entry["light"] == "green" and entry["set"] == "known" and entry["key_papers"][0]["pmid"] == "1" and S.classified_of("UNKNOWN") is None
    store = GraphStore(tmp_path / "kg.sqlite")
    with store.batch():
        store.add_node("HGNC:1", "Gene", "GENEA")
    assert S.load(store) == 1
    claims = store.claims_for("HGNC:1")
    assert any(c["predicate"] == "has_literature_review_in" for c in claims)
    ev = store.get_evidence([c["evidence_id"] for c in claims if c["predicate"] == "has_literature_review_in"])
    assert ev[0]["type"] == "known_literature" and ev[0]["light"] == "green" and ev[0]["gene"] == "GENEA"


def test_the_displacement_says_which_genes_a_classified_light_would_move(workspace, monkeypatch):
    def row(i, lit):
        c = {k: ["green" if k in ("reproducible", "protein", "tissue") else "grey", "x"] for k in L.CRITERIA}
        c["literature"] = [lit, "x"]
        return {"gene": f"G{i}", "criteria": json.dumps(c), "score": L.points(c), "greens": sum(v[0] == "green" for v in c.values()), "rna_log2fc": 1.0 + 0.01 * i}
    rows = [row(i, "green" if i < 4 else "grey") for i in range(8)]
    pd.DataFrame(rows).to_parquet(S.PROCESSED / "lists_known.parquet")
    pd.DataFrame(rows[:1]).to_parquet(S.PROCESSED / "lists_first.parquet")
    pd.DataFrame(rows[:1]).to_parquet(S.PROCESSED / "lists_repurposing.parquet")
    S.REGISTRY.write_text(json.dumps({"sets": {"known": {"genes": {"G4": {"light": "green"}, "G0": {"light": "red"}}}}}), encoding="utf-8")
    d = S.displacement()["known"]
    assert d["pool_now"] == ["G3", "G2", "G1", "G0", "G7"] and d["enter"] == ["G4"] and d["leave"] == ["G0"] and "G4" in d["pool_with_classified_light"]
    assert d["group_changes"] == {}                    # eight genes are all inside the first ten under every scoring: the groups do not move


def test_the_retest_sample_is_the_same_every_time_and_the_agreement_is_counted(workspace, monkeypatch):
    for w in S.SETS:
        b = S.SETS[w]["dir"] / "batches"
        b.mkdir(parents=True)
        (b / "batch_000.jsonl").write_text("\n".join(json.dumps({"gene": f"{w}{i}", "id": str(i), "names": [], "title": "t", "abstract": "a", "fulltext_sentences": []}) for i in range(60)) + "\n", encoding="utf-8")
    a = S.retest_prepare()
    first = (S.DIR / "retest" / "sample.json").read_text(encoding="utf-8")
    S.retest_prepare()
    assert a["sampled"] == 100 and a["of"] == 180 and (S.DIR / "retest" / "sample.json").read_text(encoding="utf-8") == first
    sample = json.loads(first)
    keep = sample[:10]
    pd.DataFrame([{"gene": g, "id": i, "kind": "functional", "direction": "pathogenic"} for w, g, i in keep if w == "known"]).to_parquet(S.PROCESSED / "known_literature_papers.parquet")
    pd.DataFrame([{"gene": g, "id": i, "kind": "functional", "direction": "pathogenic"} for w, g, i in keep if w != "known"]).to_parquet(S.PROCESSED / "shortlist_literature_papers.parquet")
    out = S.DIR / "retest" / "classified"
    out.mkdir()
    lines = [json.dumps({"gene": g, "id": i, "kind": "functional" if n % 2 == 0 else "expression", "direction": "pathogenic"}) for n, (w, g, i) in enumerate(keep)]
    (out / "batch_000.jsonl").write_text("\n".join(lines) + "\n", encoding="utf-8")
    res = S.retest_score()
    assert res["classified_in_both"] == 10 and res["same_kind"] == 5 and res["same_direction"] == 10
