"""What the literature says about each candidate of the three ccRCC target lists (Block 18 v2, L1; port of the colitis module `ucatlas.shortlist_literature`, written 2026-12-27).

The ccRCC literature light of the lists counts verbatim-validated relations and ccRCC papers (`lists.l_literature`); nothing said what the papers show about each gene. This layer reads them.
1. retrieve(): for each gene of a list (the tables of B14: lists_first, lists_known, lists_repurposing), Europe PMC records of PubMed (`SRC:MED`) that are peer-reviewed journal
   articles and that name the gene (its approved symbol or an alias that belongs to it alone, the rule of `discovery.gene_terms_v2`) with a ccRCC term: for the first-in-class set the
   gene anywhere in the text and the gene in the title or abstract (the search that counts `ccrcc_papers`), for the other two sets the second only; the most cited first, at most
   60 (first-in-class) or 25 records per gene. For each record the title and abstract and, for open-access papers whose abstract does not name the gene, up to four full-text
   sentences that do. Written as JSONL batches of 25 for the classifier. Nothing is written into data/raw or data/cache (frozen trees): data/literature/lists/.
2. The classifier subagent (.claude/agents/clasificador-literatura.md) reads each record and writes one JSON line: whether the paper is about the gene, the kind of evidence (list
   mention, expression, biomarker, functional, genetic, review), the system, the direction for a drug that would inhibit the gene (pathogenic: higher activity promotes the tumour or its
   resistance, or blocking it slows it; protective: the gene restrains the tumour, or its loss accelerates it; neutral; unclear) and one sentence copied verbatim from the text given.
3. validate(): keeps the lines whose sentence is verbatim in the record text (case and spaces ignored) with allowed values; the rest is rejected with a reason.
4. summarize(): a paper is relevant when a ccRCC term is in its title, abstract or the sentences given. Per gene, counts by kind and direction and a light of the classified literature:
   green, a functional study (human, mouse or cells) with a pathogenic direction and none protective; red, functional evidence of a protective role and none pathogenic; amber, a specific
   expression, biomarker or genetic result, or functional studies in both directions; grey, no paper about the gene, or only list mentions and reviews.
The classified light is reported next to the count light of B14 and does NOT replace it: the points, the groups and the pools of the lists are those fixed before any run (evals/history.md,
B14 and L1 pre-registrations). `displacement()` says what a replacement would change. The tracked registry reproducibility/list_literature.json holds the result per gene; `load()` writes it
into the working graph of a run (evidence type shortlist_literature, known_literature, repurposing_literature), which the launcher restores afterwards as for the PubMed quotes.

  uv run python -m ccrcc.shortlist_literature retrieve|validate|summarize|registry|displacement|retest-prepare|retest-score [shortlist|known|repurposing]
"""
from __future__ import annotations

import hashlib
import json
import random
import re
import time
import xml.etree.ElementTree as ET
from datetime import date
from pathlib import Path

import pandas as pd

from .external import CCRCC_TERMS
from .paths import LITERATURE, PROCESSED, RAW, ROOT
from .pubmed_quotes import NOT_PEER_REVIEWED

DIR = LITERATURE / "lists"
CACHE = DIR / "cache"
REGISTRY = ROOT / "reproducibility" / "list_literature.json"
EPMC = "https://www.ebi.ac.uk/europepmc/webservices/rest"
BATCH_SIZE = 25
RETEST_N, RETEST_SEED = 100, 7
KINDS = {"not_about_gene", "list_mention", "expression", "biomarker", "functional", "genetic", "review"}
DIRECTIONS = {"pathogenic", "protective", "neutral", "unclear"}
SYSTEMS = {"human_tissue", "human_blood", "mouse", "cells", "organoids", "in_silico", "other"}
RCC = re.compile(r"renal cell|kidney cancer|kidney neoplasm|ccRCC|\bRCC\b|clear cell renal|renal carcinoma|renal cancer|kidney tumou?r|renal tumou?r", re.I)
NOT_JOURNAL = set(NOT_PEER_REVIEWED) | {"Congress", "Meeting Abstract"}

SETS = {
    "shortlist": {"table": "lists_first", "dir": DIR / "shortlist", "out": "shortlist_literature", "max_records": 60, "queries": ("any_text", "title_abstract"),
                  "dataset": ("DATASET:SHORTLIST_LIT", "Literature review of the first-in-class ccRCC candidates (Europe PMC, classified by a subagent, verbatim-checked)")},
    "known": {"table": "lists_known", "dir": DIR / "known", "out": "known_literature", "max_records": 25, "queries": ("title_abstract",),
              "dataset": ("DATASET:KNOWN_LIT", "Literature review of the well-known undrugged ccRCC genes (Europe PMC, classified by a subagent, verbatim-checked)")},
    "repurposing": {"table": "lists_repurposing", "dir": DIR / "repurposing", "out": "repurposing_literature", "max_records": 25, "queries": ("title_abstract",),
                    "dataset": ("DATASET:REPURPOSING_LIT", "Literature review of the ccRCC repurposing candidates (Europe PMC, classified by a subagent, verbatim-checked)")},
}


def genes(which: str) -> list[str]:
    return pd.read_parquet(PROCESSED / f"{SETS[which]['table']}.parquet")["gene"].tolist()


# ------------------------------------------------------------------------------------------------------------------------------ names
_HG = None


def _hgnc() -> pd.DataFrame:
    global _HG
    if _HG is None:
        _HG = pd.read_csv(RAW / "hgnc_complete_set.txt", sep="\t", dtype=str, usecols=["symbol", "prev_symbol", "alias_symbol"]).dropna(subset=["symbol"]).drop_duplicates("symbol").set_index("symbol")
    return _HG


def names(symbol: str, hg: pd.DataFrame | None = None, aliases: dict | None = None) -> list[str]:
    """The approved symbol and the aliases that belong to this gene alone (the rule of discovery.gene_terms_v2, which counts `ccrcc_papers`)."""
    from .discovery import alias_index
    hg = _hgnc() if hg is None else hg
    aliases = alias_index(hg) if aliases is None else aliases
    out = [symbol]
    if symbol in hg.index:
        for col in ("prev_symbol", "alias_symbol"):
            v = hg.loc[symbol, col]
            for a in (v.split("|") if isinstance(v, str) else []):
                a = a.strip()
                if len(a) >= 3 and a.replace("-", "").isalnum() and a.upper() == a and a not in hg.index and aliases.get(a, set()) == {symbol} and a not in out:
                    out.append(a)
    return out


def _token(nm: list[str]) -> re.Pattern:
    return re.compile(r"(?<![A-Za-z0-9])(" + "|".join(re.escape(n) for n in nm) + r")(?![A-Za-z0-9])", re.I)


# ------------------------------------------------------------------------------------------------------------------------------ Europe PMC
_SESSION = None


def _session():
    global _SESSION
    if _SESSION is None:
        import requests
        from requests.adapters import HTTPAdapter
        _SESSION = requests.Session()
        _SESSION.mount("https://", HTTPAdapter(pool_connections=4, pool_maxsize=16))
    return _SESSION


def _get(url: str, params: dict | None = None, kind: str = "json"):
    """Cached GET in data/literature/lists/cache (never in the frozen data/cache); a missing full text (404) is cached as None."""
    import requests
    key = url + json.dumps(params or {}, sort_keys=True)
    p = CACHE / (hashlib.sha1(key.encode()).hexdigest()[:20] + ".json")
    if p.exists():
        return json.loads(p.read_text(encoding="utf-8"))["data"]

    def fetch():
        for attempt in range(5):
            try:
                r = _session().get(url, params=params, timeout=40)
            except requests.RequestException:
                time.sleep(2 * (attempt + 1))
                continue
            if r.status_code == 404:
                return None
            if r.status_code == 200:
                return r.json() if kind == "json" else r.text
            time.sleep(2 * (attempt + 1))
        raise RuntimeError(f"Europe PMC failed: {url}")
    data = fetch()
    CACHE.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps({"key": key, "retrieved_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), "data": data}), encoding="utf-8")
    return data


def _search(query: str, max_records: int) -> list[dict]:
    out, cursor = [], "*"
    while len(out) < max_records:
        d = _get(f"{EPMC}/search", {"query": query, "format": "json", "pageSize": min(100, max_records - len(out)), "resultType": "core", "cursorMark": cursor, "sort": "CITED desc"})
        res = d.get("resultList", {}).get("result", [])
        out += res
        if not res or d.get("nextCursorMark") in (None, cursor):
            break
        cursor = d["nextCursorMark"]
    return out[:max_records]


def citable(rec: dict) -> bool:
    """A peer-reviewed journal article of PubMed: not a preprint, comment, editorial, letter, news item, erratum, retraction or congress item."""
    types = set((rec.get("pubTypeList") or {}).get("pubType", []))
    return rec.get("source") == "MED" and not (types & NOT_JOURNAL)


def _fulltext_sentences(pmcid: str, tok: re.Pattern, k: int = 4) -> list[str]:
    try:
        xml = _get(f"{EPMC}/{pmcid}/fullTextXML", kind="text")
        if not xml:
            return []
        root = ET.fromstring(xml)
    except (ET.ParseError, RuntimeError):
        return []
    text = " ".join(" ".join(p.itertext()) for p in root.iter("p"))
    sents = re.split(r"(?<=[.!?])\s+(?=[A-Z])", re.sub(r"\s+", " ", text))
    return [s.strip() for s in sents if tok.search(s) and 30 <= len(s) <= 600][:k]


def _gene_records(g: str, queries: tuple, max_records: int, hg=None, aliases=None) -> list[dict]:
    nm = names(g, hg, aliases)
    tok = _token(nm)
    q_names = " OR ".join(f'"{n}"' for n in nm)
    q_abs = " OR ".join(f'TITLE_ABS:"{n}"' for n in nm)
    found: dict = {}
    for why, q in (("any_text", f"({q_names}) AND {CCRCC_TERMS} AND SRC:MED"), ("title_abstract", f"({q_abs}) AND {CCRCC_TERMS} AND SRC:MED")):
        if why not in queries:
            continue
        for r in _search(q, max_records):
            key = r.get("pmid") or r.get("id")
            if key not in found and citable(r):
                found[key] = (r, why)
    rows = []
    for key, (r, why) in found.items():
        title, abstract = r.get("title") or "", re.sub(r"<[^>]+>", "", r.get("abstractText") or "")
        in_abs = bool(tok.search(title + " " + abstract))
        rows.append({"gene": g, "id": str(key), "pmid": r.get("pmid"), "pmcid": r.get("pmcid"), "_pending_fulltext": not in_abs and bool(r.get("pmcid")),
                     "year": int(r["pubYear"]) if str(r.get("pubYear", "")).isdigit() else None, "title": title, "abstract": abstract, "fulltext_sentences": [],
                     "gene_in_abstract": in_abs, "found_by": why, "names_searched": nm, "pub_type": "; ".join((r.get("pubTypeList") or {}).get("pubType", []))[:120]})
    return rows


def retrieve(which: str = "shortlist", gene_list: list[str] | None = None) -> dict:
    from concurrent.futures import ThreadPoolExecutor
    from functools import partial
    from .discovery import alias_index
    cfg = SETS[which]
    gl = gene_list or genes(which)
    hg = _hgnc()
    aliases = alias_index(hg)
    with ThreadPoolExecutor(8) as ex:
        per_gene = list(ex.map(partial(_gene_records, queries=cfg["queries"], max_records=cfg["max_records"], hg=hg, aliases=aliases), gl))
    rows = [r for rs in per_gene for r in rs]
    pending = [r for r in rows if r.pop("_pending_fulltext", False)]
    if pending:
        with ThreadPoolExecutor(8) as ex:
            for r, snip in zip(pending, ex.map(lambda r: _fulltext_sentences(r["pmcid"], _token(r["names_searched"])), pending)):
                r["fulltext_sentences"] = snip
    d = pd.DataFrame(rows)
    if d.empty:
        return {"genes": len(gl), "records": 0, "usable": 0, "batches": 0}
    return _write(d, gl, cfg["dir"])


def _write(d: pd.DataFrame, gl: list[str], base: Path) -> dict:
    base.mkdir(parents=True, exist_ok=True)
    batches = base / "batches"
    d.to_parquet(base / "records.parquet", index=False)
    usable = d[d.gene_in_abstract | (d.fulltext_sentences.map(len) > 0)].reset_index(drop=True)
    batches.mkdir(parents=True, exist_ok=True)
    for f in batches.glob("batch_[0-9]*.jsonl"):
        f.unlink()
    for i in range(0, len(usable), BATCH_SIZE):
        with open(batches / f"batch_{i // BATCH_SIZE:03d}.jsonl", "w", encoding="utf-8", newline="\n") as fh:
            for r in usable.iloc[i:i + BATCH_SIZE].itertuples():
                fh.write(json.dumps({"gene": r.gene, "id": r.id, "names": list(r.names_searched), "title": r.title, "abstract": r.abstract,
                                     "fulltext_sentences": list(r.fulltext_sentences)}, ensure_ascii=False) + "\n")
    return {"genes": len(gl), "records": len(d), "usable": len(usable), "gene_only_in_inaccessible_full_text": int(len(d) - len(usable)),
            "batches": len(list(batches.glob("batch_[0-9]*.jsonl")))}


# ------------------------------------------------------------------------------------------------------------------------------ validation and summary
def _norm(s: str) -> str:
    return re.sub(r"\s+", " ", s or "").strip().lower()


def validate(which: str = "shortlist") -> dict:
    cfg = SETS[which]
    rec = pd.read_parquet(cfg["dir"] / "records.parquet")
    text = {(r.gene, str(r.id)): _norm(" ".join([r.title, r.abstract] + list(r.fulltext_sentences))) for r in rec.itertuples()}
    kept, rejected = [], []
    for f in sorted((cfg["dir"] / "classified").glob("batch_*.jsonl")):
        for line in f.read_text(encoding="utf-8").splitlines():
            if not line.strip():
                continue
            try:
                r = json.loads(line)
            except json.JSONDecodeError:
                rejected.append({"reason": "invalid_json", "raw": line[:200]})
                continue
            k = (r.get("gene"), str(r.get("id")))
            reason = None
            if k not in text:
                reason = "record_not_retrieved"
            elif r.get("kind") not in KINDS:
                reason = "kind_not_allowed"
            elif r.get("kind") != "not_about_gene" and r.get("direction") not in DIRECTIONS:
                reason = "direction_not_allowed"
            elif r.get("kind") != "not_about_gene" and r.get("system") not in SYSTEMS:
                reason = "system_not_allowed"
            elif r.get("kind") != "not_about_gene" and (not r.get("quote") or _norm(r["quote"]) not in text[k]):
                reason = "quote_not_in_text"
            if reason:
                rejected.append({"reason": reason, **{x: r.get(x) for x in ("gene", "id", "kind", "quote")}})
            else:
                kept.append({"gene": k[0], "id": k[1], "kind": r["kind"], "direction": r.get("direction", "unclear"), "system": r.get("system", "other"),
                             "quote": r.get("quote", ""), "summary": (r.get("summary") or "")[:300]})
    k = pd.DataFrame(kept, columns=["gene", "id", "kind", "direction", "system", "quote", "summary"]).drop_duplicates(["gene", "id"], keep="last")
    k = k.merge(rec[["gene", "id", "pmid", "pmcid", "year", "title"]], on=["gene", "id"], how="left")
    k.to_parquet(PROCESSED / f"{cfg['out']}_papers.parquet", index=False)
    (PROCESSED / f"{cfg['out']}_rejected.json").write_text(json.dumps(rejected, indent=1), encoding="utf-8")
    return {"kept": len(k), "rejected": len(rejected), "rejected_by_reason": pd.Series([x["reason"] for x in rejected]).value_counts().to_dict() if rejected else {}}


def gene_light(x: pd.DataFrame, func: pd.DataFrame) -> tuple[str, str]:
    """The light of the classified literature of one gene: `x` its relevant papers about the gene, `func` the functional ones among them."""
    n_path, n_prot = int((func.direction == "pathogenic").sum()), int((func.direction == "protective").sum())
    if x.empty:
        return "grey", "no paper about the gene in ccRCC"
    if x.kind.isin(["list_mention", "review"]).all():
        return "grey", f"only named in lists or reviews ({len(x)} paper{'s' if len(x) > 1 else ''}): nothing specific"
    if n_path and not n_prot:
        return "green", f"{n_path} functional stud{'y' if n_path == 1 else 'ies'} with a pathogenic role"
    if n_prot and not n_path:
        return "red", f"{n_prot} functional stud{'y' if n_prot == 1 else 'ies'} with a protective role: inhibition may harm"
    if n_prot and n_path:
        return "amber", f"functional studies in both directions ({n_path} pathogenic, {n_prot} protective)"
    kinds = x.kind.value_counts()
    return "amber", "only " + ", ".join(f"{v} {k.replace('_', ' ')}" for k, v in kinds.items())


def summarize(which: str = "shortlist") -> dict:
    cfg = SETS[which]
    p = pd.read_parquet(PROCESSED / f"{cfg['out']}_papers.parquet")
    rec = pd.read_parquet(cfg["dir"] / "records.parquet")
    txt = {(r.gene, str(r.id)): " ".join([r.title, r.abstract] + list(r.fulltext_sentences)) for r in rec.itertuples()}
    p["relevant"] = [bool(RCC.search(txt.get((g, str(i)), ""))) for g, i in zip(p.gene, p.id)]
    p.to_parquet(PROCESSED / f"{cfg['out']}_papers.parquet", index=False)
    rows = []
    for g in genes(which):
        allx = p[(p.gene == g) & (p.kind != "not_about_gene")]
        x = allx[allx.relevant]
        func = x[x.kind == "functional"]
        ctx = allx[~allx.relevant & (allx.kind == "functional") & allx.direction.isin(["pathogenic", "protective"])]
        light, verdict = gene_light(x, func)
        if len(ctx):
            verdict += " (" + "; ".join(f"outside ccRCC: {r.direction} in {r.system.replace('_', ' ')} (PMID {r.pmid})" for r in ctx.itertuples()) + ")"
        key = pd.concat([func, x[x.kind.isin(["biomarker", "genetic"])], x[x.kind == "expression"], ctx]).drop_duplicates("id")
        rows.append({"gene": g, "light": light, "verdict": verdict, "papers_any_context": len(allx), "list_or_review": int(x.kind.isin(["list_mention", "review"]).sum()),
                     "records_retrieved": int((rec.gene == g).sum()), "records_readable": int(((rec.gene == g) & (rec.gene_in_abstract | (rec.fulltext_sentences.map(len) > 0))).sum()),
                     "about_gene": len(x), "functional": len(func), "pathogenic": int((func.direction == "pathogenic").sum()), "protective": int((func.direction == "protective").sum()),
                     "by_kind": json.dumps(x.kind.value_counts().to_dict()),
                     "key_papers": json.dumps([{"pmid": r.pmid, "pmcid": r.pmcid, "year": None if pd.isna(r.year) else int(r.year), "kind": r.kind, "direction": r.direction,
                                                "system": r.system, "quote": r.quote, "summary": r.summary} for r in key.head(4).itertuples()], ensure_ascii=False)})
    d = pd.DataFrame(rows)
    d.to_parquet(PROCESSED / f"{cfg['out']}.parquet", index=False)
    return {"genes": len(d), "lights": d.light.value_counts().to_dict(), "green": d.gene[d.light == "green"].tolist(), "red": d.gene[d.light == "red"].tolist()}


# ------------------------------------------------------------------------------------------------------------------------------ registry, graph, displacement
def write_registry() -> dict:
    """reproducibility/list_literature.json: the result per gene of the three sets, tracked so that a run can load it into its working graph."""
    out = {"schema_version": "1.0", "milestone": "B18v2-L1", "atlas": "ccrcc", "sets": {}}
    for which, cfg in SETS.items():
        d = pd.read_parquet(PROCESSED / f"{cfg['out']}.parquet")
        out["sets"][which] = {"evidence_type": cfg["out"], "dataset": list(cfg["dataset"]), "genes": {
            r.gene: {"light": r.light, "verdict": r.verdict, "papers_about_gene": int(r.about_gene), "functional": int(r.functional), "pathogenic": int(r.pathogenic),
                     "protective": int(r.protective), "by_kind": json.loads(r.by_kind), "key_papers": json.loads(r.key_papers)} for r in d.itertuples()}}
    REGISTRY.parent.mkdir(parents=True, exist_ok=True)
    REGISTRY.write_text(json.dumps(out, indent=1, ensure_ascii=False) + "\n", encoding="utf-8", newline="\n")
    return {w: len(s["genes"]) for w, s in out["sets"].items()}


def load_registry() -> dict:
    return json.loads(REGISTRY.read_text(encoding="utf-8")) if REGISTRY.exists() else {}


def classified_of(gene: str) -> dict | None:
    """The registry entry of a gene (whichever set holds it), for the dossier of the decision; None when the gene was not read."""
    for which, s in load_registry().get("sets", {}).items():
        if gene in s["genes"]:
            return {"set": which, "evidence_type": s["evidence_type"], **s["genes"][gene]}
    return None


def load(store=None, day: str | None = None) -> int:
    """Write the registry into the working graph (evidence of the gene, claim gene -has_literature_review_in-> dataset). The v4 graph file is never committed with them.
    `day` dates the records (default: today); the fingerprint of a record does not include it."""
    from .graph import GraphStore, evidence_id
    store = store or GraphStore()
    n = 0
    with store.batch():
        for which, s in load_registry().get("sets", {}).items():
            store.add_node(s["dataset"][0], "Dataset", s["dataset"][1])
            for g, r in s["genes"].items():
                node = store.resolve(g)
                if not node or node["type"] != "Gene":
                    continue
                ev = store.add_evidence(evidence_id(s["evidence_type"], g), s["evidence_type"], s["dataset"][0], day or date.today().isoformat(), gene=g, light=r["light"], verdict=r["verdict"],
                                        papers_about_gene=r["papers_about_gene"], functional=r["functional"], pathogenic=r["pathogenic"], protective=r["protective"], key_papers=r["key_papers"])
                store.add_claim(node["id"], "has_literature_review_in", s["dataset"][0], ev)
                n += 1
    return n


def displacement() -> dict:
    """What replacing the count light of B14 by the classified light would change, per list: the genes that enter or leave the pool of five and the genes whose group changes."""
    from . import lists as L
    reg = load_registry().get("sets", {})
    out = {}
    for which, key in (("shortlist", "first"), ("known", "known"), ("repurposing", "repurposing")):
        t = pd.read_parquet(PROCESSED / f"{SETS[which]['table']}.parquet")
        cls = {g: v["light"] for g, v in reg.get(which, {}).get("genes", {}).items()}
        rows = t.to_dict("records")
        changed = []
        for r in rows:
            c = json.loads(r["criteria"])
            new = cls.get(r["gene"])
            if new:
                c["literature"] = [new, "classified literature"]
            changed.append({**r, "criteria": json.dumps(c), "score": L.points(c), "greens": sum(v[0] == "green" for v in c.values())})
        a, b = L.rank(rows), L.rank(changed)
        pa, pb = list(a.gene[:L.PER_LIST]), list(b.gene[:L.PER_LIST])
        ga, gb = dict(zip(a.gene, a.group)), dict(zip(b.gene, b.group))
        out[key] = {"pool_now": pa, "pool_with_classified_light": pb, "enter": [g for g in pb if g not in pa], "leave": [g for g in pa if g not in pb],
                    "group_changes": {g: [ga[g], gb[g]] for g in ga if ga[g] != gb.get(g)},
                    "light_cross_table": pd.crosstab(pd.Series({r["gene"]: json.loads(r["criteria"])["literature"][0] for r in rows}, name="count_light"),
                                                     pd.Series(cls, name="classified_light")).to_dict()}
    return out


# ------------------------------------------------------------------------------------------------------------------------------ test-retest of the classifier
def retest_prepare() -> dict:
    """100 usable records drawn at random (seed 7) from the batches of the three sets, written as batches of 25 for fresh calls of the classifier."""
    pool = []
    for which, cfg in SETS.items():
        for f in sorted((cfg["dir"] / "batches").glob("batch_[0-9]*.jsonl")):
            pool += [(which, json.loads(line)) for line in f.read_text(encoding="utf-8").splitlines() if line.strip()]
    rng = random.Random(RETEST_SEED)
    pick = sorted(rng.sample(range(len(pool)), min(RETEST_N, len(pool))))
    base = DIR / "retest"
    (base / "batches").mkdir(parents=True, exist_ok=True)
    chosen = [pool[i] for i in pick]
    for i in range(0, len(chosen), BATCH_SIZE):
        with open(base / "batches" / f"batch_{i // BATCH_SIZE:03d}.jsonl", "w", encoding="utf-8", newline="\n") as fh:
            for _, r in chosen[i:i + BATCH_SIZE]:
                fh.write(json.dumps(r, ensure_ascii=False) + "\n")
    (base / "sample.json").write_text(json.dumps([[w, r["gene"], r["id"]] for w, r in chosen]), encoding="utf-8")
    return {"sampled": len(chosen), "of": len(pool), "batches": (len(chosen) + BATCH_SIZE - 1) // BATCH_SIZE}


def retest_score() -> dict:
    base = DIR / "retest"
    sample = json.loads((base / "sample.json").read_text(encoding="utf-8"))
    second = {}
    for f in sorted((base / "classified").glob("batch_*.jsonl")):
        for line in f.read_text(encoding="utf-8").splitlines():
            if line.strip():
                r = json.loads(line)
                second[(r.get("gene"), str(r.get("id")))] = r
    first = {}
    for which in SETS:
        p = PROCESSED / f"{SETS[which]['out']}_papers.parquet"
        if p.exists():
            for r in pd.read_parquet(p).itertuples():
                first[(r.gene, str(r.id))] = {"kind": r.kind, "direction": r.direction}
    pairs = [(first[(g, str(i))], second[(g, str(i))]) for _, g, i in sample if (g, str(i)) in first and (g, str(i)) in second]
    n = len(pairs)
    same_kind = sum(a["kind"] == b.get("kind") for a, b in pairs)
    same_dir = sum(a["direction"] == b.get("direction") for a, b in pairs)
    light_pair = lambda r: (r.get("kind") == "functional", r.get("direction") if r.get("kind") == "functional" else None)
    same_pair = sum(light_pair(a) == light_pair(b) for a, b in pairs)
    return {"sampled": len(sample), "classified_in_both": n, "same_kind": same_kind, "same_direction": same_dir, "same_functional_pair": same_pair}


def main(argv: list[str] | None = None) -> int:
    import sys
    argv = argv or sys.argv[1:]
    step = argv[0] if argv else "retrieve"
    which = argv[1] if len(argv) > 1 else "shortlist"
    fn = {"retrieve": lambda: retrieve(which), "validate": lambda: validate(which), "summarize": lambda: summarize(which), "registry": write_registry,
          "displacement": displacement, "retest-prepare": retest_prepare, "retest-score": retest_score}[step]
    print(json.dumps(fn(), indent=1, default=str))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
