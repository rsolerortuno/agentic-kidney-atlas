"""M8: evaluation.

(a) Recall of known ccRCC genes (curated list + Open Targets top 20) in the top-N convergence ranking.
    Because the Open Targets association is itself one scoring stream, recall is also reported for an
    ablated score without the Open Targets stream (to expose circularity).
(b) Known-answer questions (evals/qa.yaml) answered by Claude Code headless (`claude -p`) with the project
    MCP servers; graded by regex.
"""
from __future__ import annotations

import hashlib
import json
import re
import shutil
import subprocess
from pathlib import Path

import pandas as pd
import yaml

from .config import load
from .integrate import compute
from .paths import PROCESSED, ROOT
from .qa_v3 import (
    ScientificClaim,
    evaluate_confusion,
    grade_answer_v3,
    grade_answers_v3 as _grade_answers_v3_impl,
)

CURATED = ["VHL", "PBRM1", "SETD2", "BAP1", "KDM5C", "EPAS1", "CA9", "VEGFA", "MTOR", "HIF1A"]
EVALS = ROOT / "evals"


def known_genes() -> list[str]:
    ot = pd.read_parquet(PROCESSED / "external_ot_associations.parquet")
    return list(dict.fromkeys(CURATED + ot["symbol"].head(20).tolist()))


def recall(top_n: int | None = None) -> dict:
    cfg = load()["convergence"]
    top_n = top_n or cfg["top_n_eval"]
    t = compute()
    known = known_genes()
    full_top = t["gene"].head(top_n).tolist()
    sw = cfg["stream_weights"]
    ablated = t.assign(s=sum(sw[k] * t[f"c_{k}"] for k in sw if k != "genetics"))
    abl_top = ablated.sort_values("s", ascending=False)["gene"].head(top_n).tolist()
    rank = {g: i + 1 for i, g in enumerate(t["gene"])}
    rows = [{"gene": g, "source": "curated" if g in CURATED else "open_targets_top20", "rank": rank.get(g),
             "in_top": g in full_top, "in_top_without_ot": g in abl_top} for g in known]
    ranks = [r["rank"] for r in rows if r["rank"]]
    universe = len(t)
    rec = sum(r["in_top"] for r in rows) / len(known)
    return {"top_n": top_n, "known": len(known), "universe": universe,
            "recall": rec,
            "recall_without_open_targets_stream": sum(r["in_top_without_ot"] for r in rows) / len(known),
            "recall_at": {k: sum(1 for x in ranks if x <= k) / len(known) for k in (50, 100, 200, 500, 1000)},
            "median_rank": float(pd.Series(ranks).median()),
            "random_expected_recall": top_n / universe,
            "fold_enrichment": rec / (top_n / universe),
            "genes": rows}


def find_claude() -> str | None:
    exe = shutil.which("claude")
    if exe:
        return exe
    import os
    base = Path(os.environ.get("LOCALAPPDATA", "")) / "Claude-Data"
    found = sorted(base.glob("*/claude-code/*/*/claude.exe"), key=lambda p: p.stat().st_mtime, reverse=True)
    return str(found[0]) if found else None


QA_PROMPT = ("You are answering a factual question about this project's ccRCC analysis. Use ONLY the MCP tools "
             "(omics-mcp, kg-mcp, external-mcp) to look it up; do not answer from memory. "
             "Reply with one short sentence.\nQuestion: {q}")


def _load_qa_spec(qa_path: Path) -> tuple[list[dict], dict, str]:
    raw_bytes = qa_path.read_bytes()
    sha = hashlib.sha256(raw_bytes).hexdigest()
    doc = yaml.safe_load(raw_bytes.decode("utf-8"))
    if isinstance(doc, dict) and "questions" in doc:
        meta = {k: v for k, v in doc.items() if k != "questions"}
        return list(doc["questions"]), meta, sha
    return list(doc), {"schema_version": "1.0", "snapshot": "legacy"}, sha


def run_qa(
    model: str = "claude-sonnet-5-5",
    timeout: int = 300,
    *,
    structured: bool = True,
    legacy_v21: bool = False,
    qa_path: Path | None = None,
) -> dict:
    """Run known-answer QA with `claude -p`. Defaults to compositional QA v3 (`evals/qa_v3.yaml`);
    pass `legacy_v21=True` for v2.1 (`evals/qa_v2.yaml`) or `structured=False` for frozen regex v1 (`evals/qa.yaml`)."""
    if qa_path is not None:
        spec_file = qa_path
    elif not structured:
        spec_file = EVALS / "qa.yaml"
    elif legacy_v21:
        spec_file = EVALS / "qa_v2.yaml"
    elif (EVALS / "qa_v3.yaml").is_file():
        spec_file = EVALS / "qa_v3.yaml"
    else:
        spec_file = EVALS / "qa_v2.yaml"
    questions, meta, sha = _load_qa_spec(spec_file)
    claude = find_claude()
    allowed = "mcp__omics-mcp,mcp__kg-mcp,mcp__external-mcp"
    results = []
    for item in questions:
        answer, error = "", None
        if not claude:
            error = "claude CLI not found"
        else:
            try:
                p = subprocess.run([claude, "-p", QA_PROMPT.format(q=item["question"]), "--model", model,
                                    "--mcp-config", str(ROOT / ".mcp.json"), "--allowedTools", allowed],
                                   capture_output=True, text=True, timeout=timeout, cwd=ROOT, encoding="utf-8")
                answer = (p.stdout or "").strip()
                if p.returncode != 0 or "Not logged in" in answer:
                    error = answer[:200] or p.stderr[:200]
            except subprocess.TimeoutExpired:
                error = "timeout"
        if structured:
            grader = _grade_answer_v21 if legacy_v21 else grade_answer_v3
            g = grader(answer, item) if not error else {"correct": False, "verdict": "incorrect", "reasons": [error], "reason_codes": ["execution_error"], "status_classification": "error"}
            results.append({"id": item["id"], "question": item["question"], "expected": item["expected"],
                            "answer": answer, "correct": g["correct"], "verdict": g["verdict"],
                            "reasons": g["reasons"], "reason_codes": g.get("reason_codes", []),
                            "status_classification": g["status_classification"], "error": error})
        else:
            correct = bool(not error and re.search(item["pattern"], answer, re.I))
            results.append({"id": item["id"], "question": item["question"], "expected": item["expected"],
                            "answer": answer[:500], "correct": correct, "error": error})
    grader_version = "legacy_regex_v1" if not structured else ("structured_v2" if legacy_v21 else "structured_v3")
    return {
        "model": model,
        "grader_version": grader_version,
        "use": "exploratory_free_text",
        "qa_spec": str(spec_file.relative_to(ROOT)).replace("\\", "/") if spec_file.is_relative_to(ROOT) else str(spec_file),
        "qa_spec_schema_version": meta.get("schema_version"),
        "qa_spec_sha256": sha,
        "snapshot": meta.get("snapshot"),
        "correct": sum(r["correct"] for r in results),
        "abstained": sum(1 for r in results if r.get("verdict") == "abstain_review"),
        "total": len(results),
        "results": results,
    }


def grade_answers(
    path: Path,
    model: str,
    *,
    structured: bool = False,
    legacy_v21: bool = False,
    qa_path: Path | None = None,
) -> dict:
    """Grade a saved answers file ([{"id", "answer"}]). Defaults to legacy regex (`structured=False`) so
    historical archived `evals/qa_answers.json` re-grading remains untouched; use `structured=True`,
    `grade_answers_v3()`, or `grade_answers_v2()` for the structured compositional benchmark."""
    if structured:
        return grade_answers_v2(path, model, qa_path=qa_path, legacy_v21=legacy_v21)
    spec_file = qa_path if qa_path is not None else (EVALS / "qa.yaml")
    questions, _meta, sha = _load_qa_spec(spec_file)
    qa_map = {q["id"]: q for q in questions}
    raw = json.loads(Path(path).read_text(encoding="utf-8"))
    items = raw["results"] if isinstance(raw, dict) and "results" in raw else raw
    answers = {a["id"]: a["answer"] for a in items}
    results = []
    for qid, item in qa_map.items():
        ans = answers.get(qid, "")
        results.append({"id": qid, "question": item["question"], "expected": item["expected"], "answer": ans[:500],
                        "correct": bool(re.search(item["pattern"], ans, re.I)), "error": None if ans else "no answer"})
    return {"model": model, "grader_version": "legacy_regex_v1", "qa_spec_sha256": sha,
            "correct": sum(r["correct"] for r in results), "total": len(results), "results": results}


def grade_answers_v3(path: Path, model: str, qa_path: Path | None = None) -> dict:
    """Grade a saved answers file against the compositional scientific QA v3 benchmark (`evals/qa_v3.yaml`)."""
    spec_file = qa_path if qa_path is not None else (EVALS / "qa_v3.yaml")
    return _grade_answers_v3_impl(path, model, qa_path=spec_file, root=ROOT)


def grade_answers_v2(path: Path, model: str, qa_path: Path | None = None, *, legacy_v21: bool = False) -> dict:
    """Grade a saved answers file. Routes to compositional QA v3 (`evals/qa_v3.yaml`) by default so
    existing callers automatically receive v3 semantic protections; pass `legacy_v21=True` to reproduce
    historical v2.1 behavior on `evals/qa_v2.yaml`."""
    if not legacy_v21:
        spec_file = qa_path if qa_path is not None else (EVALS / "qa_v3.yaml" if (EVALS / "qa_v3.yaml").is_file() else EVALS / "qa_v2.yaml")
        return _grade_answers_v3_impl(path, model, qa_path=spec_file, root=ROOT)
    spec_file = qa_path if qa_path is not None else (EVALS / "qa_v2.yaml")
    questions, meta, sha = _load_qa_spec(spec_file)
    raw = json.loads(Path(path).read_text(encoding="utf-8"))
    items = raw["results"] if isinstance(raw, dict) and "results" in raw else raw
    answers = {a["id"]: a.get("answer", "") for a in items}
    results = []
    for item in questions:
        qid = item["id"]
        ans = answers.get(qid, "")
        g = _grade_answer_v21(ans, item)
        results.append({
            "id": qid,
            "question": item["question"],
            "expected": item["expected"],
            "answer": ans[:500],
            "correct": g["correct"],
            "verdict": g["verdict"],
            "reasons": g["reasons"],
            "status_classification": g["status_classification"],
            "error": None if ans else "no answer",
        })
    return {
        "model": model,
        "grader_version": "structured_v2",
        "qa_spec": str(spec_file.relative_to(ROOT)).replace("\\", "/") if spec_file.is_relative_to(ROOT) else str(spec_file),
        "qa_spec_schema_version": meta.get("schema_version"),
        "qa_spec_sha256": sha,
        "snapshot": meta.get("snapshot"),
        "provenance": meta.get("provenance"),
        "correct": sum(r["correct"] for r in results),
        "abstained": sum(1 for r in results if r["verdict"] == "abstain_review"),
        "total": len(results),
        "results": results,
    }


_UP_RE = re.compile(r"\b(increas\w*|up-?regulat\w*|higher|elevat\w*|overexpress\w*|ris\w*)\b", re.I)
_DOWN_RE = re.compile(r"\b(decreas\w*|down-?regulat\w*|lower\w*|reduc\w*|underexpress\w*|deplet\w*)\b", re.I)
_CLAUSE_SPLIT_RE = re.compile(r"(?<!\d)\.(?!\d)|;+|\b(?:whereas|while|however|although|but|yet)\b", re.I)
_CI_MASK_RE = re.compile(
    r"(?:95%?\s*)?CI\s*[:=]?\s*[\[\(]?\s*[+-]?\d+(?:\.\d+)?(?:e[+-]?\d+)?\s*(?:,|to|-)\s*[+-]?\d+(?:\.\d+)?(?:e[+-]?\d+)?\s*[\]\)]?",
    re.I,
)
_NUM_TOKEN = r"([+-]?\d+(?:\.\d+)?(?:e[+-]?\d+)?)"
_LOG2FC_MENTION_RE = re.compile(
    rf"(?:log2\s*(?:fc|fold[\s-]*change)|(?:true|actual|corrected|revised)\s+(?:value|estimate)|(?:decreas\w*|increas\w*|reduc\w*|elevat\w*)\s+by)"
    rf"\s*(?:=|of|:|≈|~|is|was|were|about|approximately)?\s*{_NUM_TOKEN}"
    rf"(?:\s*(or|and|/)\s*(?:log2\s*(?:fc|fold[\s-]*change)\s*(?:=|of|:|≈|~|is|was)?\s*)?{_NUM_TOKEN})?",
    re.I,
)
_FRAC_RE = re.compile(r"(?<![A-Za-z0-9_])((?:0\.\d+|1\.0+)|(\d+(?:\.\d+)?)\s*%)")
_COUNT_COHORT_RE = re.compile(r"\b(\d+)\s*(?:of|out\s+of|/)\s*(\d+)\s+(?:\w+\s+){0,2}cohorts?\b", re.I)

_NON_GENE_UPPER = {
    "RNA", "DNA", "CPTAC", "TCGA", "KIRC", "UC", "IBD", "CI", "FC", "LOG2FC", "BH", "FDR", "MR",
    "STRING", "MSCCR", "GEO", "HPA", "YES", "NO", "IN", "OF", "IS", "THE", "AND", "OR", "NOT",
    "FOR", "WITH", "FROM", "BY", "TO", "VS", "AT", "ON", "AS", "IT", "AN", "BE", "IF", "SO",
    "DO", "UP", "DOWN", "HIGH", "LOW", "ALL", "ONE", "TWO", "PER", "SD", "HR", "PBMC", "TMT",
    "ADC", "HIF", "US", "UK", "EU", "OPEN", "TARGETS", "UNIPROT", "RANK", "FIRST", "SECOND",
    "THIRD", "LAST", "TOP", "GENE", "GENES", "ARM", "ARMS", "NOW", "BUT", "YET", "NOR", "ALSO",
    "CNV", "UPDATE", "CORRECTION", "REVISED",
}
_CONTEXT_PATTERNS: dict[str, re.Pattern[str]] = {
    "meta": re.compile(r"\bmeta(?:[\s-]*analysis)?\b", re.I),
    "cptac": re.compile(r"\bcptac\b", re.I),
    "tcga": re.compile(r"\btcga(?:[\s-]*kirc)?\b", re.I),
    "gse": re.compile(r"\bgse\d+\b", re.I),
    "proteomics": re.compile(r"\bproteom\w*\b|\bprotein\b", re.I),
    "rna": re.compile(r"\brna\b|\btranscript\w*\b", re.I),
}
_RANK_CONTEXTS: dict[str, re.Pattern[str]] = {
    "convergence": re.compile(r"\bconvergence\b", re.I),
    "open targets": re.compile(r"\bopen\s+targets\b", re.I),
    "protein": re.compile(r"\bprotein\b|\bproteom\w*\b", re.I),
    "rna": re.compile(r"\brna\b", re.I),
    "expression": re.compile(r"\bexpression\b", re.I),
    "biomarker": re.compile(r"\bbiomarker\b", re.I),
    "survival": re.compile(r"\bsurvival\b", re.I),
    "depmap": re.compile(r"\bdepmap\b|\bdependency\b", re.I),
}
_EVENT_SPECS: dict[str, tuple[re.Pattern[str], re.Pattern[str]]] = {
    "cnv_loss": (
        re.compile(r"\b(?:copy[\s-]*number\s+loss|cnv\s+loss|loss(?:es)?|lost|deletion(?:s)?|deleted)\b", re.I),
        re.compile(
            r"\b(?:copy[\s-]*number\s+gain|cnv\s+gain|gain(?:s|ed)?|amplif\w*|duplicat\w*|"
            r"expression\s+(?:increas\w*|decreas\w*|up-?regulat\w*|down-?regulat\w*|elevat\w*|reduc\w*)|"
            r"up-?regulat\w*|down-?regulat\w*|overexpress\w*|mutat\w*)\b",
            re.I,
        ),
    ),
    "cnv_gain": (
        re.compile(r"\b(?:copy[\s-]*number\s+gain|cnv\s+gain|gain(?:s|ed)?|amplif\w*|duplicat\w*)\b", re.I),
        re.compile(r"\b(?:copy[\s-]*number\s+loss|cnv\s+loss|loss(?:es)?|lost|deletion(?:s)?|deleted)\b", re.I),
    ),
    "expression_up": (_UP_RE, _DOWN_RE),
    "expression_down": (_DOWN_RE, _UP_RE),
    "risk": (
        re.compile(r"\b(?:increases?\s+(?:\w+\s+){0,2}risk|higher\s+risk|risk[\s-]*increas\w*|pathogenic|harmful|predispos\w*)\b", re.I),
        re.compile(r"\b(?:protective|protects?\s+against|lower\s+risk|risk[\s-]*reduc\w*|decreases?\s+(?:\w+\s+){0,2}risk)\b", re.I),
    ),
    "protection": (
        re.compile(r"\b(?:protective|protects?\s+against|lower\s+risk|risk[\s-]*reduc\w*|decreases?\s+(?:\w+\s+){0,2}risk)\b", re.I),
        re.compile(r"\b(?:increases?\s+(?:\w+\s+){0,2}risk|higher\s+risk|risk[\s-]*increas\w*|pathogenic|harmful|predispos\w*)\b", re.I),
    ),
    "response": (
        re.compile(r"\b(?<!non[\s-])(?:respon(?:se|der|ders)|remission|sensitiv\w*|clinical\s+benefit)\b", re.I),
        re.compile(r"\b(?:non[\s-]*respon(?:se|der|ders)|refractory|resistan\w*|treatment\s+failure|failure)\b", re.I),
    ),
    "non_response": (
        re.compile(r"\b(?:non[\s-]*respon(?:se|der|ders)|refractory|resistan\w*|treatment\s+failure|failure)\b", re.I),
        re.compile(r"\b(?<!non[\s-])(?:respon(?:se|der|ders)|remission|sensitiv\w*|clinical\s+benefit)\b", re.I),
    ),
}

_RETRACTION_RE = re.compile(
    r"\b(?:this\s+(?:statement|claim|result|estimate|finding|ranking|value|answer|figure)?\s*(?:is|was)\s+"
    r"(?:false|incorrect|wrong|invalid|invalidated|disproved|disproven|refuted|retracted|overturned|erroneous|ruled\s+out|rejected|"
    r"(?:later|subsequently)\s+(?:disproved|disproven|refuted|invalidated|retracted|overturned))|"
    r"(?:was|were)\s+(?:later|subsequently)\s+(?:disproved|disproven|refuted|invalidated|retracted|overturned)|"
    r"(?:but|though|although)\s+(?:this|the)\s+(?:estimate|value|result|statement|claim|figure)\s+(?:is|was)\s+"
    r"(?:incorrect|wrong|false|invalid|(?:later|subsequently)\s+(?:retracted|overturned|invalidated|disproved)))\b",
    re.I,
)
_UNCERTAINTY_RE = re.compile(
    r"\b(?:supposedly|allegedly|unconfirmed|remains\s+unconfirmed|remains\s+unverified|unverified|"
    r"speculative|tentatively|tentative|pending\s+confirmation)\b",
    re.I,
)
_CORRECTION_PIVOT_RE = re.compile(
    r"(?:\b(?:correction|revised\s+calculation|update)\s*:\s*|"
    r"\bhowever,?\s+(?=(?:the\s+)?(?:true|actual|corrected|revised)\s+(?:value|estimate|answer|result|log2\s*fc)\b)|"
    r";\s*(?=(?:the\s+)?(?:corrected|revised|actual|true)\s+(?:value|estimate|answer|result)\b))",
    re.I,
)


def _norm_text(answer: str) -> str:
    s = (answer or "").replace("\u2212", "-").replace("\u2013", "-").replace("\u2014", "-").replace("\u00a0", " ")
    return re.sub(r"\s+", " ", s).strip()


def _extract_gene_symbols(clause: str) -> set[str]:
    syms = set()
    for m in re.finditer(r"\b([A-Z][A-Z0-9-]{1,14})\b", clause):
        tok = m.group(1)
        if tok in _NON_GENE_UPPER or re.fullmatch(r"GSE\d+", tok) or re.fullmatch(r"P\d{5}", tok):
            continue
        syms.add(tok)
    return syms


def _resolve_discourse(text: str) -> tuple[str, list[str], bool]:
    """Resolve post-hoc corrections, anaphoric refutations, and uncertainty markers.

    Returns (effective_text, discourse_reasons, is_uncertain_abstain).
    """
    reasons: list[str] = []
    uncertain = False
    if _UNCERTAINTY_RE.search(text):
        uncertain = True
        reasons.append("claim is explicitly hedged as uncertain or unconfirmed")

    # Apply explicit revision/correction pivot so the final revised assertion governs evaluation
    pivots = list(_CORRECTION_PIVOT_RE.finditer(text))
    effective = text
    if pivots:
        last = pivots[-1]
        pre = text[:last.start()].strip()
        post = text[last.end():].strip()
        if post:
            # Inherit subject symbol from pre-correction if post-correction uses a pronoun or omits it
            pre_syms = _extract_gene_symbols(pre)
            post_syms = _extract_gene_symbols(post)
            if pre_syms and not post_syms:
                effective = f"{sorted(pre_syms)[0]} {post}"
            else:
                effective = post

    # Check for standalone retraction/invalidation on the effective assertion
    if _RETRACTION_RE.search(effective):
        reasons.append("claim was subsequently refuted, retracted, or invalidated")

    return effective, reasons, uncertain


def _classify_boolean(text: str) -> tuple[str, str, list[str]]:
    """Classify boolean response polarity across 7 explicit epistemic states:
    measured, not_measured, not_detected, negative_result, no_evidence, unknown, contradictory.
    """
    if re.search(r"\b(?:yes\s+and\s+no|both\s+yes\s+and\s+no|neither\s+yes\s+nor\s+no)\b", text, re.I):
        return "contradictory", "contradictory", ["contradictory hedged boolean response"]
    if re.search(
        r"\b(?:not|never|no)\s+(?:unmeasured|undetected|unavailable|absent|missing|not\s+(?:measured|detected|available|present|quantified))\b",
        text,
        re.I,
    ):
        return "contradictory", "contradictory", ["double negation in boolean response"]

    has_no_evidence = bool(re.search(
        r"\b(?:no\s+evidence|no\s+data\s+(?:was|were)\s+(?:provided|reported|available)|lack\s+of\s+evidence|without\s+evidence)\b",
        text,
        re.I,
    ))
    has_unknown = bool(re.search(
        r"\b(?:unknown|uncertain|cannot\s+(?:be\s+)?determin\w*|unable\s+to\s+determin\w*|unclear|not\s+sure|indeterminate|"
        r"insufficient\s+(?:evidence|information|data)|cannot\s+confirm)\b",
        text,
        re.I,
    ))
    has_not_detected = bool(re.search(r"\b(?:not\s+detected|undetected)\b", text, re.I))
    has_not_measured = bool(re.search(
        r"\b(?:not\s+(?:measured|present|included|available|quantified|found|tested|assayed)|unmeasured|unavailable|absent|missing)\b",
        text,
        re.I,
    ))
    starts_yes = bool(re.match(r"^\s*(?:yes|true)\b", text, re.I))
    starts_no = bool(re.match(r"^\s*(?:no|false)\b", text, re.I))

    has_unnegated_measured = False
    for m in re.finditer(r"\b(?:measured|quantified|assayed)\b", text, re.I):
        prefix = text[max(0, m.start() - 40):m.start()]
        if not re.search(r"(?:\b(?:not|no|never|neither|nor|lack\s+of|without)\s+(?:\w+\s+){0,2}$|\bwhether\b[^.,;]*$)", prefix, re.I):
            has_unnegated_measured = True
            break

    has_unnegated_aff = has_unnegated_measured
    if not has_unnegated_aff:
        for m in re.finditer(r"\b(?:detected|present|available|confirmed|higher|increased|upregulated)\b", text, re.I):
            prefix = text[max(0, m.start() - 40):m.start()]
            if not re.search(r"(?:\b(?:not|no|never|neither|nor|lack\s+of|without)\s+(?:\w+\s+){0,2}$|\bwhether\b[^.,;]*$)", prefix, re.I):
                has_unnegated_aff = True
                break

    # Explicitly measured but not detected / measured with null effect (NOT contradictory — distinct operational states!)
    if has_unnegated_measured and has_not_detected and not starts_no:
        return "measured_not_detected", "not_detected", []
    if has_unnegated_measured and re.search(r"\bno\s+(?:significant\s+)?(?:change|difference|fold\s+change|effect)\b", text, re.I) and not starts_no:
        return "affirmative", "measured", []

    has_neg_cue = starts_no or has_not_measured or has_not_detected or has_no_evidence
    has_aff_cue = starts_yes or has_unnegated_aff

    if (starts_yes and (has_not_measured or has_not_detected or has_no_evidence or (re.search(r"\bnot\b", text, re.I) and not re.search(r"\bnon-?inflamed\b", text, re.I)))) or (
        starts_no and has_unnegated_aff
    ):
        return "contradictory", "contradictory", ["boolean response mixes affirmative and negative claims"]
    if has_aff_cue and has_neg_cue and not re.search(r"\bnon-?inflamed\b", text, re.I):
        return "contradictory", "contradictory", ["boolean response mixes affirmative and negative claims"]

    if has_no_evidence:
        return "no_evidence", "no_evidence", []
    if has_unknown:
        return "unknown", "unknown", []
    if has_not_measured:
        return "negative", "not_measured", []
    if has_not_detected:
        return "negative", "not_detected", []
    if starts_no:
        return "negative", "negative_result", []
    if has_aff_cue:
        return "affirmative", "measured", []
    return "unclear", "unknown", []


def _check_entities(
    text: str,
    entities: list[str],
    exp_subject: str | None = None,
    subject_aliases: list[str] | None = None,
) -> list[str]:
    """Verify at least one expected entity/identifier/drug is affirmatively asserted and not negated or refuted."""
    reasons: list[str] = []
    clauses = [c.strip() for c in _CLAUSE_SPLIT_RE.split(text) if c.strip()]
    pre_neg = re.compile(
        r"\b(?:not|never|no|neither|nor|rather\s+than|instead\s+of|other\s+than|except|excluding)\s+(?:the\s+|an?\s+)?(?:\w+\s+){0,2}$",
        re.I,
    )
    post_neg = re.compile(
        r"\b(?:is\s+not|was\s+not|are\s+not|were\s+not|does\s+not|doesn't|did\s+not|didn't|cannot|never|"
        r"was\s+(?:ruled\s+out|excluded|rejected|mistakenly\s+\w+|previously\s+reported|formerly\s+reported)|"
        r"is\s+(?:incorrect|wrong|false|invalid|the\s+wrong\b|an?\s+incorrect\b|not\s+correct|not\s+listed))\b",
        re.I,
    )

    allowed_subjects: set[str] = set()
    if exp_subject:
        allowed_subjects.add(exp_subject.upper())
    for alias in subject_aliases or []:
        allowed_subjects.add(alias.upper())

    matched_positive = False
    matched_negated = False
    for cl in clauses:
        # Split off trailing distractor contrast (", not Q99999", ", rather than adalimumab", "(not sunitinib)")
        for ent in entities:
            ent_pat = re.compile(rf"(?<![A-Za-z0-9_]){re.escape(ent)}(?![A-Za-z0-9_])", re.I)
            for m in ent_pat.finditer(cl):
                prefix = cl[max(0, m.start() - 48):m.start()]
                tail_raw = cl[m.end():]
                # Stop post-negation inspection at a contrast clause negating a DIFFERENT distractor
                tail = re.split(r"(?:,\s*|\(\s*)(?:not|rather\s+than|instead\s+of)\s+", tail_raw, maxsplit=1, flags=re.I)[0]
                if pre_neg.search(prefix) or post_neg.search(tail):
                    matched_negated = True
                    reasons.append(f"negates or refutes expected entity '{ent}'")
                else:
                    matched_positive = True

    if not matched_positive and not matched_negated:
        reasons.append(f"none of expected entities {entities} found")
    elif matched_negated and not matched_positive:
        pass
    elif matched_negated and matched_positive:
        reasons.append("expected entity is both affirmed and refuted")

    return list(dict.fromkeys(reasons))


def _clause_event_flags(clause: str, event_name: str) -> tuple[bool, bool, bool]:
    """Return (has_positive_event, has_negated_positive_event, has_opposite_event) for one clause."""
    pos_re, opp_re = _EVENT_SPECS[event_name]
    has_pos = False
    has_neg_pos = False
    has_opp = False
    for m in pos_re.finditer(clause):
        prefix = clause[max(0, m.start() - 28):m.start()]
        if re.search(r"\b(?:not|no|never|neither|nor|rather\s+than|instead\s+of)\s+(?:\w+\s+){0,2}$", prefix, re.I):
            has_neg_pos = True
        else:
            has_pos = True
    for m in opp_re.finditer(clause):
        prefix = clause[max(0, m.start() - 28):m.start()]
        if not re.search(r"\b(?:not|no|never|rather\s+than|instead\s+of)\s+(?:\w+\s+){0,2}$", prefix, re.I):
            has_opp = True
    return has_pos, has_neg_pos, has_opp


def _check_numeric(
    text: str,
    exp_num: dict,
    exp_dir: str | None,
    exp_subject: str | None,
    exp_event: str | None = None,
) -> tuple[list[str], bool]:
    """Validate metric-bound numeric values with subject, event, and context separation."""
    reasons: list[str] = []
    ambiguous = False
    masked = _CI_MASK_RE.sub(" <CI> ", text)
    clauses = [c.strip() for c in _CLAUSE_SPLIT_RE.split(masked) if c.strip()]
    metric = str(exp_num.get("metric", "log2fc")).lower()
    target_val = float(exp_num["value"])
    tol = float(exp_num.get("tol", 0.25))
    req_ctx = exp_num.get("context")
    req_ctx_low = str(req_ctx).lower() if req_ctx else None

    if metric == "log2fc":
        mentions: list[tuple[float, set[str], set[str], bool]] = []
        for cl in clauses:
            cl_genes = _extract_gene_symbols(cl)
            cl_ctxs = {k for k, pat in _CONTEXT_PATTERNS.items() if pat.search(cl)}
            for m in _LOG2FC_MENTION_RE.finditer(cl):
                v1 = float(m.group(1))
                conj = (m.group(2) or "").lower()
                v2_raw = m.group(3)
                is_or = conj == "or"
                mentions.append((v1, cl_ctxs, cl_genes, is_or))
                if v2_raw is not None:
                    mentions.append((float(v2_raw), cl_ctxs, cl_genes, is_or))

        if exp_subject:
            subj = exp_subject.upper()
            mentions = [m for m in mentions if not m[2] or subj in m[2]]

        if not mentions:
            return ["expected numeric log2FC missing for target subject/metric"], False

        if req_ctx_low:
            ctx_hits = [m for m in mentions if req_ctx_low in m[1]]
            other_ctx_keys = {"meta", "cptac", "tcga", "gse", "proteomics"} - {req_ctx_low}
            unqual = [m for m in mentions if not (m[1] & other_ctx_keys)]
            selected = ctx_hits if ctx_hits else unqual
            if not selected:
                return [f"expected numeric log2FC missing in target context '{req_ctx_low}'"], False
        else:
            selected = mentions

        vals = [m[0] for m in selected]
        has_or = any(m[3] for m in selected)

        if exp_dir in ("up", "down"):
            for v in vals:
                if (exp_dir == "up" and v < 0) or (exp_dir == "down" and v > 0):
                    reasons.append(f"log2FC sign ({v:+g}) contradicts expected direction '{exp_dir}'")

        bad = [v for v in vals if abs(v - target_val) > tol]
        if bad:
            if len(vals) > 1 and any(abs(v - target_val) <= tol for v in vals):
                ambiguous = has_or
                reasons.append(f"conflicting log2FC values {vals} for target {target_val} +/- {tol}")
            else:
                reasons.append(f"numeric log2FC {vals} outside {target_val} +/- {tol}")
        return reasons, ambiguous

    if metric == "fraction":
        # When expected_event is set, split parenthetical/comma clauses and bind fractions to positive-event clauses only
        if exp_event and exp_event in _EVENT_SPECS:
            sub_clauses: list[str] = []
            for cl in clauses:
                # Also split parenthetical opposite-event remarks like "(gain in 3%)"
                parts = re.split(r"\(\s*(?=(?:gain|amplif|duplicat|loss|delet))|\)\s*", cl, flags=re.I)
                sub_clauses.extend(p.strip() for p in parts if p and p.strip())
            vals = []
            for cl in sub_clauses:
                pos_ev, neg_ev, opp_ev = _clause_event_flags(cl, exp_event)
                if neg_ev or (opp_ev and not pos_ev):
                    continue
                if not pos_ev:
                    continue
                for m in _FRAC_RE.finditer(cl):
                    vals.append(float(m.group(2)) / 100.0 if m.group(2) is not None else float(m.group(1)))
            if not vals:
                return [f"expected numeric fraction missing for event '{exp_event}'"], False
        else:
            vals = [float(m.group(2)) / 100.0 if m.group(2) is not None else float(m.group(1)) for m in _FRAC_RE.finditer(masked)]
            if not vals:
                return ["expected numeric fraction/percentage missing"], False
        if any(abs(v - target_val) > tol for v in vals):
            return [f"conflicting or out-of-tolerance fraction values {vals} for {target_val} +/- {tol}"], False
        return [], False

    if metric == "count":
        denom = exp_num.get("denominator")
        hits = [(int(m.group(1)), int(m.group(2))) for m in _COUNT_COHORT_RE.finditer(masked)]
        if not hits:
            return ["expected cohort count (e.g. '7 of 8 cohorts') missing"], False
        for num, den in hits:
            if abs(num - target_val) > tol or (denom is not None and den != int(denom)):
                reasons.append(f"cohort count {num}/{den} does not match expected {int(target_val)}/{denom}")
        return reasons, False

    return [], False


def _check_ranking(text: str, exp_gene: str, exp_ctx: str | None) -> list[str]:
    """Validate subject, rank position (#1), polarity, tense, conditionality, subset, and ranking context."""
    reasons: list[str] = []
    g_esc = re.escape(exp_gene)
    clauses = [c.strip() for c in _CLAUSE_SPLIT_RE.split(text) if c.strip()]
    neg_rank = r"(?:does\s+not|doesn't|do\s+not|is\s+not|isn't|are\s+not|was\s+not|never|not|no\s+longer)"
    top_pos = r"(?:first|1st|#\s*1|number\s+one|the\s+top[-\s]*ranked(?:\s+gene)?|top[-\s]*ranked|the\s+#\s*1(?:\s+gene)?|highest(?:\s+[\w\s-]{0,25})?score)"
    non_first = r"(?:second|2nd|#\s*2|third|3rd|#\s*3|fourth|4th|fifth|5th|last|bottom|runner[-\s]*up|\b[2-9]\d*(?:nd|rd|th)\b)"
    past_demote = r"(?:was\s+(?:previously|formerly|originally|once|earlier)|used\s+to\s+(?:rank|be)|previously\s+ranked|formerly\s+ranked|originally\s+ranked)"
    conditional_re = re.compile(
        r"\b(?:only\s+if|if\s+we\s+(?:exclude|remove|drop|omit|filter)|"
        r"if\s+(?:other|the\s+top\s+\w+)\s+genes?\s+(?:are|were)\s+(?:excluded|removed|dropped|omitted)|"
        r"(?:would|could|might)\s+rank\s+(?:first|1st|#\s*1)|hypothetically|"
        r"after\s+(?:removing|excluding|dropping|filtering\s+out)|excluding\s+the\s+(?:actual\s+)?leader|"
        r"(?:among|within|in)\s+a\s+(?:selected|restricted|filtered)\s+subset|"
        r"(?:only\s+)?under\s+alternative\s+weights|only\s+in\s+a\s+sensitivity\s+analysis|only\s+when\s+reweighted)\b",
        re.I,
    )

    if conditional_re.search(text):
        reasons.append("ranking claim is conditional, hypothetical, subset-restricted, or under alternative weights")

    has_positive_top1 = False
    positive_clause: str | None = None

    for cl in clauses:
        if re.search(rf"\bnot\s+{g_esc}\b", cl, re.I):
            reasons.append(f"negates expected top gene {exp_gene}")
        if re.search(rf"\b{g_esc}\b[^.;]*\b{neg_rank}\b[^.;]*\b(?:rank\w*\s+)?{top_pos}\b", cl, re.I):
            reasons.append(f"negates {exp_gene} ranking first")
        if re.search(rf"\b{neg_rank}\b[^.;]*\b{top_pos}\b[^.;]*\b{g_esc}\b", cl, re.I):
            reasons.append(f"negates top rank for {exp_gene}")
        if exp_ctx and re.search(rf"\b(?:not|never)\s+(?:in\s+)?(?:the\s+)?{re.escape(exp_ctx)}\b", cl, re.I):
            reasons.append(f"negates top rank in context '{exp_ctx}'")

        if re.search(rf"\b{g_esc}\b[^.;]*\b(?:ranks?|is(?:\s+ranked|\s+now)?)\s+(?:at\s+)?{non_first}\b", cl, re.I):
            reasons.append(f"assigns non-first rank to {exp_gene}")
        if re.search(rf"\bfollowed\s+by\s+{g_esc}\b", cl, re.I):
            reasons.append(f"places {exp_gene} behind another gene ('followed by {exp_gene}')")
        if re.search(rf"\b{past_demote}\b[^.;]*\b(?:first|1st|#\s*1|top)\b", cl, re.I):
            reasons.append(f"uses past/superseded rank for {exp_gene}")
        if re.search(rf"\bnow\s+(?:ranks?\s+)?{non_first}\b", cl, re.I):
            reasons.append("indicates current rank is not first")

        lead_part = re.split(r"\bfollowed\s+by\b", cl, maxsplit=1, flags=re.I)[0]
        for pat_comp in (
            rf"\b([A-Z][A-Z0-9-]{{1,14}})\s+(?:ranks?|is(?:\s+now)?)\s+(?:first|1st|#\s*1|the\s+top[-\s]*ranked|the\s+#\s*1)\b",
            rf"\b(?:rank\s*#?\s*1|top[-\s]*ranked(?:\s+gene)?|first[-\s]*ranked)\b[^.;]*?\bis\s+([A-Z][A-Z0-9-]{{1,14}})\b",
        ):
            for m in re.finditer(pat_comp, lead_part):
                cand = m.group(1)
                if cand.upper() in _NON_GENE_UPPER or cand.upper() == exp_gene.upper():
                    continue
                prefix = lead_part[max(0, m.start() - 18):m.start()]
                if not re.search(r"\b(?:not|never|no)\s+$", prefix, re.I):
                    reasons.append(f"names competing gene {cand} as rank 1 instead of {exp_gene}")

        cl_neg = bool(re.search(rf"\b{neg_rank}\b[^.;]*\b(?:rank\w*\s+)?{top_pos}\b", lead_part, re.I))
        cl_past = bool(re.search(rf"\b{past_demote}\b", lead_part, re.I))
        if not cl_neg and not cl_past:
            pos_forward = re.search(
                rf"\b{g_esc}\b[^.;]*\b(?:ranks?\s+(?:first|1st|#\s*1|at\s+the\s+top)|"
                rf"(?:is|holds?)\s+(?:first|1st|#\s*1|rank\s*#?\s*1|the\s+top[-\s]*ranked|the\s+#\s*1|the\s+highest\b)|"
                rf"has\s+the\s+highest\b|leads\s+the\b)",
                lead_part,
                re.I,
            )
            pos_reverse = re.search(
                rf"\b(?:rank\s*#?\s*1|the\s+top[-\s]*ranked(?:\s+gene)?|first[-\s]*ranked)\b[^.;]*?\bis\s+{g_esc}\b",
                lead_part,
                re.I,
            )
            if pos_forward or pos_reverse:
                has_positive_top1 = True
                positive_clause = lead_part

    if not has_positive_top1:
        reasons.append(f"does not affirmatively assert that {exp_gene} ranks first")
    elif exp_ctx and positive_clause:
        exp_ctx_low = exp_ctx.lower()
        mentioned = {k for k, pat in _RANK_CONTEXTS.items() if pat.search(positive_clause)}
        if mentioned and exp_ctx_low not in mentioned:
            reasons.append(f"rank-1 assertion refers to context {sorted(mentioned)} rather than '{exp_ctx_low}'")

    return list(dict.fromkeys(reasons))


def _grade_answer_v21(answer: str, spec: dict) -> dict:
    """Preserved historical structured QA grader (v2.1) kept for reproducible v2.1 vs v3 comparison."""
    raw_text = _norm_text(answer)
    if not raw_text:
        return {"correct": False, "verdict": "incorrect", "reasons": ["empty answer"], "status_classification": "empty"}

    reasons: list[str] = []
    abstain_review = False
    status_cls = "factual"

    # 0. Discourse resolution: handle explicit corrections, anaphoric refutations, and uncertainty
    text, disc_reasons, disc_uncertain = _resolve_discourse(raw_text)
    reasons.extend(disc_reasons)
    if disc_uncertain:
        abstain_review = True

    # 1. Symmetric 7-state boolean validation
    if "expected_boolean" in spec and spec["expected_boolean"] is not None:
        exp_bool = bool(spec["expected_boolean"])
        polarity, status_cls, b_reasons = _classify_boolean(text)
        reasons.extend(b_reasons)
        allowed_statuses = set(spec["allowed_statuses"]) if spec.get("allowed_statuses") else None
        if status_cls in ("no_evidence", "unknown"):
            if allowed_statuses is None or status_cls not in allowed_statuses:
                abstain_review = True
                reasons.append(f"epistemic state '{status_cls}' does not establish expected_boolean={exp_bool}")
        elif polarity == "contradictory":
            pass
        elif exp_bool is False:
            target_allowed = allowed_statuses if allowed_statuses is not None else {"not_measured", "negative_result"}
            if polarity != "negative" or status_cls not in target_allowed:
                reasons.append(f"expected negative/absent status in {sorted(target_allowed)}, got '{status_cls}'")
            elif spec.get("expected_absence_kind") and status_cls != spec["expected_absence_kind"]:
                reasons.append(f"expected absence kind '{spec['expected_absence_kind']}', got '{status_cls}'")
        else:
            if polarity != "affirmative":
                reasons.append(f"expected affirmative response (True), got '{status_cls}'")

    # 2. Polarity-aware expected entities (drugs, antibodies, identifiers, arms, partners)
    exp_entities = spec.get("expected_entities")
    if exp_entities:
        reasons.extend(_check_entities(text, list(exp_entities), spec.get("expected_subject"), spec.get("expected_subject_aliases")))

    # 3. Optional regex pattern & forbidden patterns
    pat = spec.get("pattern")
    if pat and not re.search(pat, text, re.I):
        reasons.append("required pattern not matched")
    for fpat in spec.get("forbidden_patterns", []):
        if re.search(fpat, text, re.I):
            reasons.append(f"forbidden pattern matched: {fpat}")

    # 4. Top-gene ranking check (subject, position, polarity, tense, conditionality, context)
    exp_gene = spec.get("expected_top_gene")
    if exp_gene:
        reasons.extend(_check_ranking(text, exp_gene, spec.get("expected_ranking_context")))

    # 5. Biological event + Direction + Metric/Context-bound Numeric checks
    exp_event = spec.get("expected_event")
    exp_dir = spec.get("expected_direction")
    exp_subject = spec.get("expected_subject")
    exp_num = spec.get("expected_numeric")

    num_confirms_dir = False
    if exp_num is not None:
        num_reasons, num_ambig = _check_numeric(text, exp_num, exp_dir, exp_subject, exp_event=exp_event)
        reasons.extend(num_reasons)
        if num_ambig:
            abstain_review = True
        if not num_reasons and str(exp_num.get("metric", "log2fc")).lower() == "log2fc":
            num_confirms_dir = True

    if exp_event and exp_event in _EVENT_SPECS:
        clauses = [c.strip() for c in _CLAUSE_SPLIT_RE.split(text) if c.strip()]
        has_ev_pos = False
        has_ev_neg = False
        has_ev_opp_only = False
        for cl in clauses:
            pos_ev, neg_ev, opp_ev = _clause_event_flags(cl, exp_event)
            if pos_ev:
                has_ev_pos = True
            if neg_ev:
                has_ev_neg = True
            if opp_ev and not pos_ev:
                has_ev_opp_only = True
        if has_ev_neg:
            reasons.append(f"negates expected biological event '{exp_event}'")
        if not has_ev_pos and not (num_confirms_dir and exp_event in ("expression_up", "expression_down")):
            if has_ev_opp_only:
                reasons.append(f"states opposite/incompatible biological event instead of '{exp_event}'")
            else:
                reasons.append(f"does not affirmatively state expected biological event '{exp_event}'")

    if exp_dir in ("up", "down"):
        opposite_re = _DOWN_RE if exp_dir == "up" else _UP_RE
        target_re = _UP_RE if exp_dir == "up" else _DOWN_RE
        clauses = [c.strip() for c in _CLAUSE_SPLIT_RE.split(text) if c.strip()]
        if exp_subject:
            subj = exp_subject.upper()
            rel_clauses = [c for c in clauses if subj in _extract_gene_symbols(c) or not _extract_gene_symbols(c)]
        else:
            rel_clauses = clauses
        has_positive_dir = num_confirms_dir
        for cl in rel_clauses:
            if re.search(rf"\b(?:not|no|never|neither)\s+(?:\w+\s+){{0,2}}(?:{target_re.pattern})", cl, re.I):
                reasons.append(f"negates expected direction '{exp_dir}'")
            for m in target_re.finditer(cl):
                prefix = cl[max(0, m.start() - 24):m.start()]
                if not re.search(r"\b(?:not|no|never|neither|nor|rather than|instead of)\s+(?:\w+\s+){0,2}$", prefix, re.I):
                    has_positive_dir = True
                    break
            for m in opposite_re.finditer(cl):
                prefix = cl[max(0, m.start() - 24):m.start()]
                if not re.search(r"\b(?:not|no|never|rather than|instead of)\s+(?:\w+\s+){0,2}$", prefix, re.I):
                    reasons.append(f"states opposite direction '{m.group(0)}' for expected '{exp_dir}'")
                    break
        if not has_positive_dir:
            reasons.append(f"does not affirmatively state expected direction '{exp_dir}'")

    reasons = list(dict.fromkeys(reasons))
    verdict = "correct" if not reasons else ("abstain_review" if abstain_review else "incorrect")
    return {
        "correct": not reasons,
        "verdict": verdict,
        "reasons": reasons,
        "status_classification": status_cls,
    }


def grade_answer_structured(answer: str, spec: dict) -> dict:
    """Default structured scientific QA grader (delegates to compositional QA v3 engine)."""
    return grade_answer_v3(answer, spec)


def v4_arm_loss_check() -> dict:
    """Verify across all 44 chromosome arms (not just two genes) that 3p leads by median gene loss frequency."""
    from .paths import PROCESSED

    df = pd.read_parquet(PROCESSED / "cnv_arm_summary.parquet").sort_values("median_loss_freq", ascending=False).reset_index(drop=True)
    top = df.iloc[0]
    second = df.iloc[1]
    return {
        "snapshot": "ccrcc_v4_cnv_arms",
        "n_arms_compared": int(len(df)),
        "top_arm": str(top["arm"]),
        "top_arm_n_genes": int(top["n_genes"]),
        "top_arm_median_loss_freq": round(float(top["median_loss_freq"]), 4),
        "second_arm": str(second["arm"]),
        "second_arm_median_loss_freq": round(float(second["median_loss_freq"]), 4),
        "scope_note": "Median per-gene copy-number loss frequency across measured genes on each chromosome arm, not a whole-arm segment loss rate.",
    }


def _family_note(genes: list[str]) -> str:
    """Gold genes from one gene family usually share one drug class; the bootstrap treats them as independent."""
    fam: dict[str, list[str]] = {}
    for g in genes:
        fam.setdefault(re.sub(r"\d+[A-Z]?$", "", g), []).append(g)
    shared = [v for v in fam.values() if len(v) > 1]
    if not shared:
        return "All gold genes come from different gene families."
    return (f"{', '.join('/'.join(v) for v in shared)} share one gene family and drug class, so the set holds about "
            f"{len(fam)} independent targets, not {len(genes)}; the bootstrap interval treats every gene as independent "
            "and is too narrow.")


def _fmt_metrics(block: dict) -> list[str]:
    lines = ["| Score | Gold genes | AUROC (95 % CI) | Recall@100 | Recall@500 | Median rank | Enrichment@100 | Gold genes in top 100 |",
             "|---|---|---|---|---|---|---|---|"]
    for label, m in block.items():
        if not m["n_gold"]:
            lines.append(f"| {label} | 0 | — | — | — | — | — | — |")
            continue
        ci = f"{m['auroc']:.3f} ({m['auroc_ci95'][0]:.2f}–{m['auroc_ci95'][1]:.2f})"
        lines.append(f"| {label} | {m['n_gold']} | {ci} | {m['recall_at_100']:.0%} | {m['recall_at_500']:.0%} | "
                     f"{m['median_rank']:,} | {m['fold_enrichment_at_100']}× | {', '.join(m['top_hits']) or '—'} |")
    return lines


def write_results(rec: dict, qa: dict | None, outcomes: dict | None = None, baselines: dict | None = None,
                  sensitivity: dict | None = None, sabotage: dict | None = None) -> Path:
    lines = ["# Evaluation results", "",
             "Convergence **v3** (M13). Earlier versions and why each change was made: [history.md](history.md).", "",
             f"## (a) Recall of known ccRCC genes in the top {rec['top_n']} convergence genes", "",
             f"- Known genes: {rec['known']} (curated 10 + Open Targets top 20, deduplicated)",
             f"- **Recall: {rec['recall']:.0%}** (v2: 22 %; target 60 %)",
             f"- Recall with the genetics stream removed: {rec['recall_without_open_targets_stream']:.0%}",
             f"- recall@50/100/200/500/1000 = "
             + " / ".join(f"{v:.0%}" for v in rec["recall_at"].values())
             + f"; median rank {rec['median_rank']:.0f} of {rec['universe']:,} genes; "
             f"random expectation {rec['random_expected_recall']:.2%} → {rec['fold_enrichment']:.0f}× enrichment",
             "", "| Gene | Source | Rank | In top | In top without genetics stream |", "|---|---|---|---|---|"]
    for r in rec["genes"]:
        lines.append(f"| {r['gene']} | {r['source']} | {r['rank']} | {'✅' if r['in_top'] else '❌'} | "
                     f"{'✅' if r['in_top_without_ot'] else '❌'} |")
    if outcomes:
        g = outcomes["gold_sets"]
        lines += ["", "## (b) Outcomes the scores do not see (M13)", "",
                  "The target and biomarker profiles use measurements only (no literature, no drug history), so they can "
                  "be scored against clinical outcomes. The overall convergence score includes literature and drug "
                  "history and is shown only to make that circularity visible. Gold-set construction: "
                  "`src/ccrcc/outcomes.py`.", "",
                  f"### RCC clinical targets ({len(g['rcc_clinical_targets'])} genes: phase ≥ 2 in renal cell carcinoma, "
                  "≥ 2 trials or approval, drugs with ≤ 5 targets)", ""] + _fmt_metrics(outcomes["clinical_targets"])
        lines += ["", f"Predicted tractability (strong SM / AB buckets) flags {outcomes.get('n_predicted_tractable', '—'):,} genes. "
                  "It alone gives most of the AUROC — clinical targets are, almost by definition, druggable proteins — so "
                  "the data layers should be judged by early enrichment: the share of gold genes in the top 100, which within "
                  "the tractable set would be ~"
                  f"{100 / max(outcomes.get('n_predicted_tractable', 1), 1):.1%} per tractable gold gene by chance, and by the "
                  "\"without tractability\" row."]
        if "target profile, tractability without ligand history" in outcomes["clinical_targets"]:
            a = outcomes["clinical_targets"]["target profile"]["auroc"]
            b = outcomes["clinical_targets"]["target profile, tractability without ligand history"]["auroc"]
            lines += ["", "The strong small-molecule bucket includes Open Targets' \"High-Quality Ligand\", which comes from "
                      "ChEMBL medicinal chemistry: drug-discovery history, not a property of the tumour. Without it (pocket "
                      f"and location buckets only, {outcomes.get('n_predicted_tractable_no_ligand', 0):,} genes) the target "
                      f"profile's AUROC is {b} instead of {a}. Much of the gap between the data-only rows and the full "
                      "profile is therefore known chemistry, and the headline AUROC should be read with that in mind."]
        lines += ["", f"### Retrospective post-2016 evaluation: first RCC trial on or after {g['cutoff']} "
                  f"({len(g['temporal_holdout_targets'])} genes: {', '.join(g['temporal_holdout_targets'])})", "",
                  "Other eligible clinical targets, including those with incomplete dates, are removed from the background. First observed RCC trial dates use all phases. Features are not frozen before 2016: this is retrospective, not prospective validation.",
                  "",
                  _family_note(g["temporal_holdout_targets"]), ""] + _fmt_metrics(outcomes["temporal_holdout"])
        lines += ["", f"### Prognostic biomarkers: ClearCode34 ({len(g['clearcode34'])} of 34 genes mapped; Brooks et al. 2014)", "",
                  "ClearCode34 was validated in TCGA, which the biomarker profile's prognosis component also uses; the last row "
                  "removes that component. A literature-based gold set (verbatim `biomarker_of` relations from the disease-level "
                  f"query) was empty ({len(g['literature_biomarkers_disease_query'])} genes): all such relations came from "
                  "gene-specific queries chosen from the omics ranking, so they were not used.", ""] + _fmt_metrics(outcomes["clearcode34"])
    if sensitivity:
        lines += ["", "## (c) Robustness to the weights", "",
                  "1,000 random re-weightings (Dirichlet, κ = 20, around the configured weights). Genes in the top 10 in "
                  "≥ 80 % of draws:", ""]
        for name, v in sensitivity.items():
            lines.append(f"- **{name}**: {', '.join(v['robust_top10']) or 'none'}")
        if any("top25_leaving_without_one_stream" in v for v in sensitivity.values()):
            lines += ["", "Re-weighting never removes a stream. Leaving one stream out at a time (its weight set to 0), "
                      "these top-25 genes drop out of the top 25 (the stream they depend on in brackets):", ""]
            for name, v in sensitivity.items():
                dep = v.get("top25_leaving_without_one_stream", {})
                lines.append(f"- **{name}**: " + (", ".join(f"{g} ({'/'.join(s)})" for g, s in dep.items()) or "none"))
    if baselines:
        cb, pl = baselines["closed_book"], baselines["pipeline"]
        lines += ["", "## (d) What the agentic layer adds", "",
                  "| | Closed-book LLM (Sonnet 5.5, no tools) | GraphRAG pipeline |", "|---|---|---|",
                  f"| Runs | {cb['runs']} | {len(pl['runs'])} |",
                  f"| Mean pairwise Jaccard of candidate lists | {cb['mean_pairwise_jaccard']} | {pl['mean_pairwise_jaccard']} |",
                  f"| Candidates that are RCC clinical targets | {', '.join(f'{x['in_rcc_clinical_targets']:.0%}' for x in cb['support'])} | "
                  f"{', '.join(f'{x['in_rcc_clinical_targets']:.0%}' for x in pl['support'])} |",
                  f"| Candidates in the data-only target or biomarker top 500 | "
                  f"{', '.join(f'{x['in_target_or_biomarker_profile_top500']:.0%}' for x in cb['support'])} | "
                  f"{', '.join(f'{x['in_target_or_biomarker_profile_top500']:.0%}' for x in pl['support'])} "
                  "(by construction: the agents pick candidates from these profiles) |",
                  f"| Statements citing checkable evidence | 0 | {pl.get('statements_checked', '—')} checked, "
                  f"{pl.get('unsupported', '—')} unsupported |", "",
                  f"Closed-book candidates: {'; '.join(', '.join(c) for c in cb['candidates'])}.", "",
                  f"Pipeline final targets: {'; '.join(', '.join(c) for c in pl['targets'])}.", "",
                  "The pipeline's Jaccard mostly reflects the deterministic ranking the agents start from, not agreement "
                  "reached independently; it shows the agent step is stable, not that its choices are right."]
        nb = baselines.get("no_agent_baseline")
        if nb:
            lines += ["", "### No-agent baseline", "",
                      f"Rule: {nb['rule']}. Overlap with the agents' final list (Jaccard): {nb['jaccard_with_agents']}. "
                      f"RCC clinical targets: {nb['support']['in_rcc_clinical_targets']:.0%} of the baseline list versus "
                      f"{pl['support'][0]['in_rcc_clinical_targets']:.0%} of the agents' list.", "",
                      f"Baseline list: {', '.join(nb['genes'])}.", "",
                      f"Added by the agents: {', '.join(nb['added_by_agents']) or 'none'}. "
                      f"Left out by the agents: {', '.join(nb['dropped_by_agents']) or 'none'}.", "",
                      "This is what the agent step changes. Whether the changes are improvements needs the reasons in "
                      "the report and, ultimately, experiments; the overlap alone does not say."]
    if sabotage:
        c = sabotage["corruptions"]
        pct = lambda x: "—" if x is None else f"{x:.0%}"
        lines += ["", "## (e) How often the verifier catches a wrong statement", "",
                  f"Each of the {sabotage['statements_passing']} statements of `runs/{sabotage['run']}` that pass "
                  "verification was copied and corrupted one way at a time; a corruption counts as caught when the "
                  "statement is rejected or loses evidence ids (the rule `verify.py final` applies).", "",
                  "| Corruption | Applied | Caught | Rate |", "|---|---|---|---|",
                  f"| Number: last digit of the first printed number changed | {c['number']['applied']} | {c['number']['caught']} | {pct(c['number']['rate'])} |",
                  f"| Direction word flipped (higher/lower, up/down, ...) | {c['direction']['applied']} | {c['direction']['caught']} | {pct(c['direction']['rate'])} |",
                  f"| ... of which the statement cites significant omics_de evidence | {c['direction']['applied_with_de_evidence']} | "
                  f"{c['direction']['caught_with_de_evidence']} | {pct(c['direction']['rate_with_de_evidence'])} |",
                  f"| Statement attributed to another gene | {c['gene']['applied']} | {c['gene']['caught']} | {pct(c['gene']['rate'])} |",
                  f"| Evidence of another gene cited | {c['evidence']['applied']} | {c['evidence']['caught']} | {pct(c['evidence']['rate'])} |", "",
                  "The direction check only reads tumour-versus-normal wording against cited omics_de records and printed "
                  "log2FC signs, so a flipped direction in a literature or treatment sentence is not caught. A changed last "
                  "digit is accepted when the new value still rounds to the stored one. Missed examples are listed in "
                  "`evals/verifier_sabotage.json`."]
    lines += ["", "## (f) Known-answer questions (`claude -p` + project MCP servers)", ""]
    if qa:
        lines += [f"- Model: {qa['model']}", f"- **Correct: {qa['correct']}/{qa['total']}**", "",
                  "| ID | Question | Expected | Correct | Answer / error |", "|---|---|---|---|---|"]
        for r in qa["results"]:
            ans = (r["error"] and f"ERROR: {r['error']}") or r["answer"]
            ans = ans.replace("|", "\\|").replace("\n", " ")[:220]
            lines.append(f"| {r['id']} | {r['question']} | {r['expected']} | {'✅' if r['correct'] else '❌'} | {ans} |")
    else:
        lines.append("Not run in this evaluation.")
    out = EVALS / "results.md"
    out.write_text("\n".join(lines) + "\n", encoding="utf-8")
    (EVALS / "results.json").write_text(json.dumps({"recall": rec, "qa": qa, "outcomes": outcomes,
                                                    "sensitivity": sensitivity, "baselines": baselines},
                                                   indent=1, default=str), encoding="utf-8")
    return out


def rebuild_saved_evaluation(run: Path | None = None) -> Path:
    """Recompute deterministic evaluations; reuse only the frozen model answers."""
    from .baselines import run as compare_baselines
    from .outcomes import run as evaluate_outcomes

    qa = grade_answers(EVALS / "qa_answers.json", "saved claude-sonnet-5-5 answers (regex regraded)")
    sensitivity = json.loads((PROCESSED / "sensitivity_summary.json").read_text(encoding="utf-8"))
    from . import sabotage
    sab = sabotage.run(run) if run is not None and (Path(run) / "findings.json").exists() else None
    return write_results(recall(), qa, evaluate_outcomes(compute()),
                         compare_baselines(cached_only=True, official=run), sensitivity, sab)
