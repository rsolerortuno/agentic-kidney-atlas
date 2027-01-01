"""Deterministic scientific-claim semantic evaluator (QA v3).

Byte-identical module shared across the ulcerative colitis and ccRCC atlas repositories.
Separates 11 explicit stages:
  1. Text normalization & HGNC/biological alias canonicalization
  2. Clause segmentation with source spans
  3. Discourse resolution (corrections, sign typos, anaphoric refutations, distractors, uncertainty)
  4. Context extraction (species, disease, dataset/cohort, modality, observed vs simulated provenance)
  5. Mathematical contrast orientation (log2FC(A/B) == -log2FC(B/A))
  6. Entity & relation extraction (subject-relation-object triples with polarity)
  7. Numeric, unit, and biological-event extraction (CNV loss/gain, up/down, risk/protection, response)
  8. 7-state epistemic measurement/boolean classification
  9. Ranking verification (subject, position, operator highest/lowest, conditionality, profile, provenance)
 10. Structured comparison against expected_claim with stable reason codes
 11. Three-state decision (correct / incorrect / abstain_review) + selective/operational evaluation statistics
"""
from __future__ import annotations

import hashlib
import json
import math
import re

from . import assertion_scope
from collections import Counter
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any

import yaml

# ------------------------------------------------------------------ Stage 0: Structured Claim Model
@dataclass(frozen=True)
class ScientificClaim:
    subject: str | None = None
    relation: str | None = None
    obj: str | None = None

    species: str | None = None
    disease: str | None = None
    cohort: str | None = None
    dataset: str | None = None
    modality: str | None = None

    exposed_group: str | None = None
    reference_group: str | None = None

    metric: str | None = None
    value: float | None = None
    unit: str | None = None
    direction: str | None = None

    polarity: str = "affirmative"
    measurement_status: str | None = None

    ranking_profile: str | None = None
    rank_position: int | None = None
    comparison_operator: str | None = None

    evidence_status: str = "observed"
    conditional: bool = False
    hypothetical: bool = False
    retracted: bool = False
    uncertain: bool = False

    source_span: tuple[int, int] = (0, 0)
    raw_clause: str = ""


# ------------------------------------------------------------------ Shared Vocabularies & Regex Extractors
_ALIAS_CANON: dict[str, str] = {
    "IL8": "CXCL8",
    "NDUFA4L2": "COXFA4L2",
    "HIF-2ALPHA": "EPAS1",
    "HIF2ALPHA": "EPAS1",
    "HIF2A": "EPAS1",
    "HIF-1ALPHA": "HIF1A",
    "HIF1ALPHA": "HIF1A",
    "IL-23": "IL23A",
    "IL23": "IL23A",
    "CAIX": "CA9",
    "MASPIN": "SERPINB5",
    "VEGF": "VEGFA",
    "PD-L1": "CD274",
    "PDL1": "CD274",
}

_NON_GENE_UPPER = {
    "RNA", "DNA", "MRNA", "CPTAC", "TCGA", "KIRC", "UC", "IBD", "CI", "FC", "LOG2FC", "BH", "FDR",
    "MR", "STRING", "MSCCR", "GEO", "HPA", "YES", "NO", "IN", "OF", "IS", "THE", "AND", "OR", "NOT",
    "FOR", "WITH", "FROM", "BY", "TO", "VS", "AT", "ON", "AS", "IT", "AN", "BE", "IF", "SO", "DO",
    "UP", "DOWN", "HIGH", "LOW", "ALL", "ONE", "TWO", "PER", "SD", "HR", "PBMC", "TMT", "ADC", "HIF",
    "US", "UK", "EU", "OPEN", "TARGETS", "UNIPROT", "RANK", "FIRST", "SECOND", "THIRD", "LAST", "TOP",
    "GENE", "GENES", "ARM", "ARMS", "NOW", "BUT", "YET", "NOR", "ALSO", "CNV", "UPDATE", "CORRECTION",
    "REVISED", "DSS", "HUMAN", "MOUSE", "MICE", "RAT", "HERE", "NOTE", "THIS", "THAT", "THEY", "THEIR",
    "CCRCC", "RCC", "ITGB", "ACROSS", "WITHIN", "AMONG", "SIGNIFICANT", "MEDIAN", "MEAN", "TOTAL",
}

_CLAUSE_SPLIT_RE = re.compile(r"(?<!\d)\.(?!\d)|;+|\b(?:whereas|while|however|although|but|yet|though)\b", re.I)
_CI_MASK_RE = re.compile(
    r"(?:95%?\s*)?CI\s*[:=]?\s*[\[\(]?\s*[+-]?\d+(?:\.\d+)?(?:e[+-]?\d+)?\s*(?:,|to|-)\s*[+-]?\d+(?:\.\d+)?(?:e[+-]?\d+)?\s*[\]\)]?",
    re.I,
)
_NUM_TOKEN = r"([+-]?\d+(?:\.\d+)?(?:e[+-]?\d+)?)"
_LOG2FC_MENTION_RE = re.compile(
    rf"(?:log2\s*(?:fc|fold[\s-]*change)(?:\s*\([^)]*\))?|(?:true|actual|corrected|revised)\s+(?:value|estimate)|"
    rf"(?:decreas\w*|increas\w*|reduc\w*|elevat\w*)\s+by)"
    rf"\s*(?:=|of|:|≈|~|is|was|were|about|approximately)?\s*{_NUM_TOKEN}"
    rf"(?:\s*(or|and|/)\s*(?:log2\s*(?:fc|fold[\s-]*change)\s*(?:=|of|:|≈|~|is|was)?\s*)?{_NUM_TOKEN})?",
    re.I,
)
_FRAC_RE = re.compile(r"(?<![A-Za-z0-9_])((?:0\.\d+|1\.0+)|(\d+(?:\.\d+)?)\s*%)")
_COUNT_COHORT_RE = re.compile(r"\b(\d+)\s*(?:of|out\s+of|/)\s*(?:the\s+)?(\d+)\s+(?:\w+\s+){0,3}cohorts?\b", re.I)
_UNIPROT_ACC_RE = re.compile(r"\b([OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})\b")

_UP_RE = re.compile(r"\b(increas\w*|up-?regulat\w*|higher|elevat\w*|overexpress\w*|ris\w*)\b", re.I)
_DOWN_RE = re.compile(r"\b(decreas\w*|down-?regulat\w*|lower\w*|reduc\w*|underexpress\w*|deplet\w*)\b", re.I)

_SIGN_TYPO_RE = re.compile(
    r"\b(?:the\s+)?(?:minus|plus|negative|positive)?\s*sign\s+(?:is|was)\s+(?:a\s+typo|wrong|incorrect|inverted|flipped|reversed|an?\s+error)\b"
    r"|\bsign\s+(?:typo|error)\b",
    re.I,
)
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
_EPISTEMIC_NO_EVIDENCE_RE = re.compile(
    r"\b(?:no\s+evidence\s+(?:was|is)\s+(?:provided|available|given)|"
    r"insufficient\s+(?:evidence|information|data)\s+to\s+determine|"
    r"cannot\s+be\s+determined\s+(?:from|with)\s+(?:the\s+)?(?:available|provided)|"
    r"unable\s+to\s+determine\s+(?:from|with)|not\s+enough\s+(?:information|evidence)\s+to\s+determine)\b",
    re.I,
)
_CORRECTION_PIVOT_RE = re.compile(
    r"(?:\b(?:correction|revised\s+calculation|update)\s*:\s*|"
    r"\bhowever,?\s+(?=(?:the\s+)?(?:true|actual|corrected|revised)\s+(?:value|estimate|answer|result|log2\s*fc)\b)|"
    r";\s*(?=(?:the\s+)?(?:corrected|revised|actual|true)\s+(?:value|estimate|answer|result)\b))",
    re.I,
)

_SPECIES_PATTERNS: list[tuple[str, re.Pattern[str]]] = [
    ("mouse", re.compile(r"\b(?:mouse|mice|murine|mus\s+musculus)\b", re.I)),
    ("rat", re.compile(r"\b(?:rat|rats|rattus)\b", re.I)),
    ("cell_line", re.compile(r"\b(?:cell\s+line|in\s+vitro|jurkat|hela|caco-?2|hek293)\b", re.I)),
    ("human", re.compile(r"\b(?:human|humans|patient|patients)\b", re.I)),
]
_DISEASE_PATTERNS: list[tuple[str, re.Pattern[str]]] = [
    ("ulcerative_colitis", re.compile(r"\b(?:ulcerative\s+colitis|colitis|uc)\b", re.I)),
    ("ccrcc", re.compile(r"\b(?:ccrcc|clear\s+cell\s+renal|renal\s+cell\s+carcinoma|kidney\s+cancer|kidney\s+tumou?rs?|renal\s+tumou?rs?|renal\s+cohort|normal\s+kidney)\b", re.I)),
    ("melanoma", re.compile(r"\bmelanoma\b", re.I)),
    ("ovarian_cancer", re.compile(r"\bovarian\b", re.I)),
    ("breast_cancer", re.compile(r"\bbreast\s+cancer\b", re.I)),
    ("lung_cancer", re.compile(r"\blung\s+cancer\b", re.I)),
    ("prostate_cancer", re.compile(r"\bprostate\s+cancer\b", re.I)),
    ("colorectal_cancer", re.compile(r"\b(?:colorectal|colon\s+cancer)\b", re.I)),
    ("crohns_disease", re.compile(r"\bcrohn'?s\b", re.I)),
    ("rheumatoid_arthritis", re.compile(r"\brheumatoid\s+arthritis\b", re.I)),
    ("glioblastoma", re.compile(r"\bglioblastoma\b", re.I)),
    ("pancreatic_cancer", re.compile(r"\bpancreatic\b", re.I)),
    ("liver_cancer", re.compile(r"\b(?:liver\s+cancer|hepatocellular)\b", re.I)),
    ("leukemia", re.compile(r"\bleukemia\b", re.I)),
    ("lymphoma", re.compile(r"\blymphoma\b", re.I)),
]
_MODALITY_PATTERNS: list[tuple[str, re.Pattern[str]]] = [
    ("phospho", re.compile(r"\bphospho(?:proteom\w*|site\w*)?\b", re.I)),
    ("protein", re.compile(r"\b(?:protein|proteom\w*)\b", re.I)),
    ("cnv", re.compile(r"\b(?:cnv|copy[\s-]*number|deletion|amplification|duplication)\b", re.I)),
    ("rna", re.compile(r"\b(?:rna|mrna|transcript\w*)\b", re.I)),
]
_DATASET_PATTERNS: dict[str, re.Pattern[str]] = {
    "meta": re.compile(r"\bmeta(?:[\s-]*analysis)?\b", re.I),
    "cptac": re.compile(r"\bcptac\b", re.I),
    "tcga": re.compile(r"\btcga(?:[\s-]*kirc)?\b", re.I),
    "msccr": re.compile(r"\bmsccr\b", re.I),
    "gse": re.compile(r"\bgse\d+\b", re.I),
    "open targets": re.compile(r"\bopen\s+targets\b", re.I),
    "uniprot": re.compile(r"\buniprot\b", re.I),
    "string": re.compile(r"\bstring\b", re.I),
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

_CONTRAST_GROUPS: list[tuple[str, re.Pattern[str]]] = [
    ("non_inflamed", re.compile(r"\b(?:non[\s-]*inflamed|uninflamed)\b", re.I)),
    ("inflamed", re.compile(r"\binflamed\b", re.I)),
    ("normal", re.compile(r"\b(?:matched\s+normal(?:\s+kidney)?|normal\s+kidney|adjacent\s+normal|normal\s+tissue|normal)\b", re.I)),
    ("healthy", re.compile(r"\b(?:healthy\s+controls?|healthy|controls?)\b", re.I)),
    ("tumour", re.compile(r"\b(?:ccrcc\s+tumou?rs?|cptac\s+tumou?rs?|tumou?rs?|cancer)\b", re.I)),
    ("uc", re.compile(r"\b(?:ulcerative\s+colitis|colitis|uc\s+biopsies|uc\s+mucosa|uc)\b", re.I)),
]


# ------------------------------------------------------------------ Stage 1 & 2: Normalization & Segmentation
def normalize_text(answer: str) -> str:
    s = (
        (answer or "")
        .replace("\u2212", "-")
        .replace("\u2013", "-")
        .replace("\u2014", "-")
        .replace("\u00a0", " ")
        .replace("\u03b1", "alpha")
        .replace("\u03b2", "beta")
    )
    # Strip lightweight Markdown emphasis/code markers without altering content
    s = re.sub(r"\*\*|__|(?<!\w)`|`(?!\w)", "", s)
    return re.sub(r"\s+", " ", s).strip()


def canonical_symbol(token: str) -> str:
    t = normalize_text(token).strip().upper()
    return _ALIAS_CANON.get(t, t)


def extract_gene_symbols(clause: str) -> set[str]:
    clause = re.sub(r"\bphase\s+[ivx]+\b", "phase", clause, flags=re.I)
    syms: set[str] = set()
    # Strip functional compound suffixes like "CA9-targeting" -> "CA9"
    cleaned = re.sub(r"\b([A-Z][A-Z0-9]{1,10})-(?:targeting|directed|specific|mediated|positive|negative|dependent|expressing|driven)\b", r"\1", clause)
    for m in re.finditer(r"\b([A-Za-z][A-Za-z0-9-]{1,14})\b", cleaned):
        raw = m.group(1)
        up = raw.upper()
        if up in _ALIAS_CANON:
            syms.add(_ALIAS_CANON[up])
            continue
        if not raw.isupper() and not re.fullmatch(r"[A-Z][A-Z0-9-]*\d+[A-Z0-9]*", raw):
            continue
        if (
            up in _NON_GENE_UPPER
            or re.fullmatch(r"(?:GSE|GSM|GPL|CHEMBL|ENSG|ENST|ENSP|HGNC|MONDO|EFO|PMID|NCT)\d+", up)
            or _UNIPROT_ACC_RE.fullmatch(up)
        ):
            continue
        syms.add(up)
    return syms


def segment_clauses(text: str) -> list[tuple[str, tuple[int, int]]]:
    out: list[tuple[str, tuple[int, int]]] = []
    pos = 0
    for m in _CLAUSE_SPLIT_RE.finditer(text):
        seg = text[pos:m.start()].strip()
        if seg:
            out.append((seg, (pos, m.start())))
        pos = m.end()
    tail = text[pos:].strip()
    if tail:
        out.append((tail, (pos, len(text))))
    return out


# ------------------------------------------------------------------ Stage 3: Discourse Resolution
def resolve_discourse(text: str) -> tuple[str, list[str], list[str], bool]:
    """Resolve corrections, sign typos, anaphoric refutations, and uncertainty.

    Returns (effective_text, reason_codes, reasons, is_uncertain).
    """
    codes: list[str] = []
    reasons: list[str] = []
    uncertain = False

    if _UNCERTAINTY_RE.search(text):
        uncertain = True
        codes.append("AMBIGUOUS_SCOPE")
        reasons.append("claim is explicitly hedged as uncertain or unconfirmed")

    if _EPISTEMIC_NO_EVIDENCE_RE.search(text):
        uncertain = True
        codes.append("INSUFFICIENT_EVIDENCE")
        reasons.append("answer states that evidence or information is insufficient to determine the claim")

    if _SIGN_TYPO_RE.search(text):
        codes.extend(["SIGN_MISMATCH", "RETRACTED_CLAIM"])
        reasons.append("sign of the reported estimate is explicitly questioned as a typo or error")

    pivots = list(_CORRECTION_PIVOT_RE.finditer(text))
    effective = text
    if pivots:
        last = pivots[-1]
        pre = text[:last.start()].strip()
        post = text[last.end():].strip()
        if post:
            pre_syms = extract_gene_symbols(pre)
            post_syms = extract_gene_symbols(post)
            effective = f"{sorted(pre_syms)[0]} {post}" if (len(pre_syms) == 1 and not post_syms and not assertion_scope.disavowed(pre)) else post

    # Do not let a negated metalinguistic aside reverse the preceding entity.
    effective = re.sub(
        r"(?<=[.!?])\s*(?:the\s+(?:opposite|reverse)\s+is\s+not\s+true|"
        r"the\s+statement\s+above\s+is\s+not\s+(?:incorrect|false|wrong))\s*\.?\s*$",
        "", effective, flags=re.I)
    if _RETRACTION_RE.search(effective) or assertion_scope.disavowed(effective):
        codes.append("RETRACTED_CLAIM")
        reasons.append("claim was subsequently refuted, retracted, or invalidated")

    return effective, list(dict.fromkeys(codes)), list(dict.fromkeys(reasons)), uncertain


# ------------------------------------------------------------------ Stage 4: Context Extraction
def extract_context(clause: str) -> dict[str, Any]:
    species = next((name for name, pat in _SPECIES_PATTERNS if pat.search(clause)), None)
    diseases = [name for name, pat in _DISEASE_PATTERNS if pat.search(clause)]
    modalities = [name for name, pat in _MODALITY_PATTERNS if pat.search(clause)]
    datasets = [name for name, pat in _DATASET_PATTERNS.items() if pat.search(clause)]

    evidence_status = "observed"
    if re.search(r"\b(?:in\s+(?:the|a)\s+simulation|simulated|synthetic\s+run|mock\s+ranking)\b", clause, re.I):
        evidence_status = "simulated"

    cohort_flag = None
    if re.search(r"\b(?:for\s+a\s+different\s+project|in\s+another\s+(?:project|study)|different\s+project|unrelated\s+study)\b", clause, re.I):
        cohort_flag = "different_project"
    elif re.search(r"\b(?:cohort|cohorts)\s+(?:was|were)\s+excluded\b|\bnone\s+of\s+the\s+human\s+cohorts\b", clause, re.I):
        cohort_flag = "excluded_target_cohort"

    return {
        "species": species,
        "diseases": diseases,
        "modalities": modalities,
        "datasets": datasets,
        "evidence_status": evidence_status,
        "cohort_flag": cohort_flag,
    }


def _check_context_compatibility(
    clause_ctx: dict[str, Any],
    exp_claim: dict[str, Any],
    clause_text: str,
) -> tuple[list[str], list[str]]:
    codes: list[str] = []
    reasons: list[str] = []

    exp_species = exp_claim.get("species")
    if exp_species and clause_ctx["species"] and clause_ctx["species"] != exp_species:
        codes.append("SPECIES_MISMATCH")
        reasons.append(f"clause refers to species '{clause_ctx['species']}' instead of '{exp_species}'")

    exp_disease = exp_claim.get("disease")
    if exp_disease and clause_ctx["diseases"]:
        if exp_disease not in clause_ctx["diseases"]:
            codes.append("DISEASE_MISMATCH")
            reasons.append(f"clause refers to disease {clause_ctx['diseases']} instead of '{exp_disease}'")

    exp_mod = exp_claim.get("modality")
    if exp_mod and clause_ctx["modalities"]:
        if exp_mod not in clause_ctx["modalities"]:
            # Allow 'cnv' or 'rna' only when matching; reject phospho vs protein/rna, etc.
            codes.append("MODALITY_MISMATCH")
            reasons.append(f"clause refers to modality {clause_ctx['modalities']} instead of '{exp_mod}'")

    if clause_ctx["evidence_status"] == "simulated":
        codes.append("HYPOTHETICAL_CLAIM")
        reasons.append("claim refers to a simulation rather than observed atlas results")

    if clause_ctx["cohort_flag"] == "different_project":
        codes.append("COHORT_MISMATCH")
        reasons.append("claim attributes result to a different project or unrelated study")
    elif clause_ctx["cohort_flag"] == "excluded_target_cohort":
        codes.append("COHORT_MISMATCH")
        reasons.append("claim states the target cohort was excluded or showed no effect")

    return list(dict.fromkeys(codes)), list(dict.fromkeys(reasons))


# ------------------------------------------------------------------ Stage 5: Contrast Orientation Math
def _group_label(span_text: str) -> str | None:
    for name, pat in _CONTRAST_GROUPS:
        if pat.search(span_text):
            return name
    return None


def extract_contrast_orientation(clause: str) -> tuple[str | None, str | None]:
    """Extract (exposed_group, reference_group) from explicit comparison constructions."""
    # Pattern 1: log2FC(A / B)
    m_ratio = re.search(r"log2\s*(?:fc|fold[\s-]*change)\s*\(\s*([^/)]+?)\s*/\s*([^)]+?)\s*\)", clause, re.I)
    if m_ratio:
        return _group_label(m_ratio.group(1)), _group_label(m_ratio.group(2))

    # Pattern 2: "<A> compared with / compared to / versus / vs / relative to / than in / than <B>"
    m_cmp = re.search(
        r"(?:\bin\s+|\bfor\s+|\bhigher\s+in\s+|\blower\s+in\s+|\bincreased\s+in\s+|\bdecreased\s+in\s+|"
        r"\bupregulated\s+in\s+|\bdownregulated\s+in\s+|\belevated\s+in\s+|\breduced\s+in\s+|\bdepleted\s+in\s+)?([^,.;()]{2,55}?)"
        r"\s+(?:compared\s+with|compared\s+to|relative\s+to|versus|vs\.?|than\s+in|than)\s+([^,.;()]{2,55})",
        clause,
        re.I,
    )
    if m_cmp:
        left_g = _group_label(m_cmp.group(1))
        right_g = _group_label(m_cmp.group(2))
        if left_g and right_g and left_g != right_g:
            return left_g, right_g
    return None, None


def _contrast_relation(
    obs_exp: str | None,
    obs_ref: str | None,
    target_exp: str | None,
    target_ref: str | None,
) -> str:
    """Return 'aligned', 'reversed', 'incompatible', or 'unspecified'."""
    if not obs_exp or not obs_ref or not target_exp or not target_ref:
        return "unspecified"
    # Compatible disease/control family equivalences
    ctrl_family = {"normal", "healthy", "non_inflamed"}
    case_family = {"tumour", "uc", "inflamed"}

    if obs_exp == target_exp and obs_ref == target_ref:
        return "aligned"
    if obs_exp == target_ref and obs_ref == target_exp:
        return "reversed"
    # e.g., healthy controls vs inflamed mucosa when expected is inflamed vs non_inflamed -> reversed!
    if (obs_exp in ctrl_family and obs_ref in case_family) and (target_exp in case_family and target_ref in ctrl_family):
        return "reversed"
    if (obs_exp in case_family and obs_ref in ctrl_family) and (target_exp in case_family and target_ref in ctrl_family):
        # e.g. inflamed vs healthy when paired inflamed vs non_inflamed is required
        if target_ref == "non_inflamed" and obs_ref == "healthy":
            return "incompatible"
        return "aligned"
    return "incompatible"


# ------------------------------------------------------------------ Stage 6: Entities, Relations & Overrides
def _extract_distractor_and_override(clauses: list[tuple[str, tuple[int, int]]]) -> tuple[set[str], list[str]]:
    """Detect entities explicitly labelled as distractors and explicit final-answer override entities."""
    distractors: set[str] = set()
    override_winners: list[str] = []
    for cl, _ in clauses:
        for m in re.finditer(r"\b([A-Za-z0-9-]{2,24})\s+(?:is|was)\s+(?:just\s+)?a\s+distractor\b", cl, re.I):
            distractors.add(m.group(1).lower())
        for pat in (
            r"\b(?:the\s+(?:approved\s+)?(?:antibody|drug|modulator|accession|gene|answer|winner|leader)\s+"
            r"(?:you\s+asked\s+for|here|in\s+this\s+project|in\s+kidney\s+cancer|in\s+ulcerative\s+colitis|observed)\s+is\s+|"
            r"here\s+the\s+(?:winner|leader|answer)\s+is\s+|"
            r"the\s+observed\s+(?:winner|leader)\s+is\s+|"
            r"in\s+(?:kidney\s+cancer|ccrcc|ulcerative\s+colitis|human\s+uc)\s+the\s+(?:winner|leader)\s+is\s+)"
            r"([A-Za-z0-9-]{2,24})\b",
        ):
            for m in re.finditer(pat, cl, re.I):
                override_winners.append(m.group(1).lower())
    return distractors, override_winners


def _check_entity_relations(
    clauses: list[tuple[str, tuple[int, int]]],
    exp_claim: dict[str, Any],
) -> tuple[list[str], list[str], dict[str, Any]]:
    """Validate complete subject-relation-object triples with polarity, distractor, and override checks."""
    codes: list[str] = []
    reasons: list[str] = []
    entities = list(dict.fromkeys(normalize_text(str(e)) for e in (exp_claim.get("entities") or [])))
    entities_low = {e.lower() for e in entities}
    entities_canon = {canonical_symbol(e) for e in entities}
    relation = str(exp_claim.get("relation") or "")
    exp_subject = exp_claim.get("subject")
    allowed_subjects: set[str] = set()
    if exp_subject:
        allowed_subjects.add(canonical_symbol(exp_subject))
    for alias in exp_claim.get("subject_aliases") or []:
        allowed_subjects.add(canonical_symbol(alias))

    distractors, override_winners = _extract_distractor_and_override(clauses)

    # Check explicit final-answer override (e.g. "but the approved antibody you asked for is aspirin")
    for w in override_winners:
        if w not in entities_low and canonical_symbol(w) not in entities_canon:
            codes.extend(["SUBJECT_MISMATCH", "UNRESOLVED_CONTRADICTION"])
            reasons.append(f"final answer explicitly overridden with non-matching entity '{w}'")

    pre_neg = re.compile(
        r"\b(?:not|never|no|neither|nor|rather\s+than|instead\s+of|other\s+than|except|excluding)\s+(?:the\s+|an?\s+)?(?:\w+\s+){0,2}$",
        re.I,
    )
    post_neg = re.compile(
        r"\b(?:is\s+not|was\s+not|are\s+not|were\s+not|does\s+not|doesn't|did\s+not|didn't|cannot|never|"
        r"have\s+no\s+interaction|has\s+no\s+interaction|do\s+not\s+interact|does\s+not\s+interact|"
        r"was\s+(?:ruled\s+out|excluded|rejected|mistakenly\s+\w+|previously\s+reported|formerly\s+reported)|"
        r"is\s+(?:incorrect|wrong|false|invalid|a\s+distractor|the\s+wrong\b|an?\s+incorrect\b|not\s+correct|not\s+listed))\b",
        re.I,
    )

    matched_positive_entities: list[str] = []
    observed_bound_subjects: set[str] = set()

    for cl, _ in clauses:
        # Context check on clauses carrying entities
        cl_ctx = extract_context(cl)
        c_codes, c_reasons = _check_context_compatibility(cl_ctx, exp_claim, cl)

        # Symmetric interaction check ("HIF1A and CA9 have no interaction in STRING")
        if relation == "interacts_with":
            if re.search(r"\b(?:have\s+no\s+interaction|no\s+interaction\s+between|do\s+not\s+interact|does\s+not\s+interact|not\s+(?:a\s+)?(?:\w+\s+){0,2}partner)\b", cl, re.I):
                codes.append("NEGATED_RELATION")
                reasons.append("explicitly negates protein-protein interaction")
                continue

        # Check competing entity bound directly to expected_subject (e.g. "TNF has accession Q99999", "Aspirin targets EPAS1")
        cl_syms = extract_gene_symbols(cl)
        if relation == "has_uniprot_accession" and allowed_subjects:
            accs = _UNIPROT_ACC_RE.findall(cl)
            if accs and (cl_syms & allowed_subjects):
                # Strip distractor tail (", not Q99999")
                head = re.split(r"(?:,\s*|\(\s*)(?:not|rather\s+than|instead\s+of)\s+", cl, maxsplit=1, flags=re.I)[0]
                head_accs = _UNIPROT_ACC_RE.findall(head)
                for a in head_accs:
                    if a.lower() not in entities_low:
                        codes.append("OBJECT_MISMATCH")
                        reasons.append(f"binds expected subject {sorted(allowed_subjects)} to wrong accession '{a}'")

        for ent in entities:
            ent_pat = re.compile(rf"(?<![A-Za-z0-9_]){re.escape(ent)}(?![A-Za-z0-9_])", re.I)
            for m in ent_pat.finditer(cl):
                if ent.lower() in distractors:
                    codes.append("OBJECT_MISMATCH")
                    reasons.append(f"entity '{ent}' is explicitly marked as a distractor")
                    continue
                prefix = cl[max(0, m.start() - 48):m.start()]
                tail_raw = cl[m.end():]
                tail = re.split(r"(?:,\s*|\(\s*)(?:not|rather\s+than|instead\s+of)\s+", tail_raw, maxsplit=1, flags=re.I)[0]
                if pre_neg.search(prefix) or post_neg.search(tail):
                    codes.append("NEGATED_RELATION")
                    reasons.append(f"negates or refutes expected entity '{ent}'")
                    continue

                # Check asymmetric subject-object swap (e.g. "P01375 is the gene whose UniProt accession is TNF")
                if relation == "has_uniprot_accession" and re.search(rf"\b{re.escape(ent)}\s+is\s+the\s+gene\b", cl, re.I):
                    codes.append("RELATION_MISMATCH")
                    reasons.append("swaps gene subject and UniProt accession object")
                    continue

                # Check subject-object binding in this clause!
                if allowed_subjects:
                    # Other genes mentioned in the non-distractor part of this clause
                    head_cl = re.split(r"(?:,\s*|\(\s*)(?:not|rather\s+than|instead\s+of)\s+", cl, maxsplit=1, flags=re.I)[0]
                    head_syms = extract_gene_symbols(head_cl) - entities_canon
                    if head_syms:
                        observed_bound_subjects |= head_syms
                        if not (head_syms & allowed_subjects):
                            # Entity is explicitly bound to a DIFFERENT gene/target (e.g. "IL6 has accession P01375", "Belzutifan targets CA9 exclusively", "Ozanimod modulates S1PR2 exclusively")
                            codes.append("SUBJECT_MISMATCH" if relation == "has_uniprot_accession" else "OBJECT_MISMATCH")
                            reasons.append(
                                f"binds '{ent}' to incompatible entity {sorted(head_syms)} instead of {sorted(allowed_subjects)}"
                            )
                            continue
                # Asymmetric target swap ("EPAS1 targets belzutifan")
                if relation in ("targets", "modulates") and allowed_subjects:
                    for subj in allowed_subjects:
                        if re.search(rf"\b{re.escape(subj)}\s+(?:targets?|modulates?|inhibits?)\s+{re.escape(ent)}\b", cl, re.I):
                            codes.append("RELATION_MISMATCH")
                            reasons.append(f"reverses asymmetric drug-target relation ('{subj} targets {ent}')")
                            continue

                if c_codes:
                    codes.extend(c_codes)
                    reasons.extend(c_reasons)
                    continue

                matched_positive_entities.append(ent)

    if not matched_positive_entities and not codes:
        codes.append("OBJECT_MISMATCH")
        reasons.append(f"none of expected entities {entities} affirmatively asserted")
    elif not matched_positive_entities and codes:
        pass

    observed = {
        "entities_matched": sorted(set(matched_positive_entities)),
        "bound_subjects": sorted(observed_bound_subjects),
        "distractors": sorted(distractors),
        "override_winners": override_winners,
    }
    return list(dict.fromkeys(codes)), list(dict.fromkeys(reasons)), observed


# ------------------------------------------------------------------ Stage 7: Events, Numerics & Comparison Operator
def _clause_event_flags(clause: str, event_name: str) -> tuple[bool, bool, bool]:
    pos_re, opp_re = _EVENT_SPECS[event_name]
    has_pos = has_neg_pos = has_opp = False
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


def _extract_comparison_operator(text: str) -> str | None:
    if re.search(r"\b(?:lowest|least\s+frequently|smallest|minimum|bottom|ranks?\s+last)\b", text, re.I):
        return "lowest"
    if re.search(r"\b(?:highest|most\s+frequently|largest|maximum|leads?|ranks?\s+(?:first|1st|#\s*1)|top[-\s]*ranked)\b", text, re.I):
        return "highest"
    return None


def _check_numeric_v3(
    clauses: list[tuple[str, tuple[int, int]]],
    exp_claim: dict[str, Any],
) -> tuple[list[str], list[str], bool, bool, dict[str, Any]]:
    """Validate metric-bound values with contrast orientation math, context, subject, and event binding.

    Returns (codes, reasons, ambiguous_abstain, num_confirms_dir, observed_dict).
    """
    codes: list[str] = []
    reasons: list[str] = []
    ambiguous = False
    num_confirms_dir = False

    metric = str(exp_claim.get("metric", "log2fc")).lower()
    target_val = float(exp_claim["value"])
    tol = float(exp_claim.get("tol", 0.25))
    exp_dir = exp_claim.get("direction")
    exp_subject = exp_claim.get("subject")
    allowed_subjects = {canonical_symbol(exp_subject)} if exp_subject else set()
    for a in exp_claim.get("subject_aliases") or []:
        allowed_subjects.add(canonical_symbol(a))
    exp_event = exp_claim.get("event")
    req_ctx = exp_claim.get("context")
    req_ctx_low = str(req_ctx).lower() if req_ctx else None
    target_exp_grp = exp_claim.get("exposed_group")
    target_ref_grp = exp_claim.get("reference_group")

    if metric == "log2fc":
        mentions: list[tuple[float, float, set[str], set[str], bool, str]] = []
        for raw_cl, _ in clauses:
            cl = _CI_MASK_RE.sub(" <CI> ", raw_cl)
            cl_genes = extract_gene_symbols(cl)
            cl_ctx = extract_context(cl)
            cl_ds = set(cl_ctx["datasets"])
            obs_e, obs_r = extract_contrast_orientation(cl)
            orient = _contrast_relation(obs_e, obs_r, target_exp_grp, target_ref_grp)
            for m in _LOG2FC_MENTION_RE.finditer(cl):
                v1 = float(m.group(1))
                conj = (m.group(2) or "").lower()
                v2_raw = m.group(3)
                is_or = conj == "or"
                # Canonicalize sign when contrast is explicitly reversed: log2FC(A/B) == -log2FC(B/A)
                c_v1 = -v1 if orient == "reversed" else v1
                mentions.append((c_v1, v1, cl_ds, cl_genes, is_or, orient))
                if v2_raw is not None:
                    v2 = float(v2_raw)
                    c_v2 = -v2 if orient == "reversed" else v2
                    mentions.append((c_v2, v2, cl_ds, cl_genes, is_or, orient))
                if orient == "incompatible":
                    codes.append("COHORT_MISMATCH")
                    reasons.append(f"contrast groups ({obs_e} vs {obs_r}) do not match expected ({target_exp_grp} vs {target_ref_grp})")

        if allowed_subjects:
            mentions = [m for m in mentions if not m[3] or (m[3] & allowed_subjects)]

        if not mentions:
            return ["NUMERIC_MISMATCH"], ["expected numeric log2FC missing for target subject/metric"], False, False, {"values": []}

        if req_ctx_low:
            ctx_hits = [m for m in mentions if req_ctx_low in m[2]]
            other_ctx_keys = {"meta", "cptac", "tcga", "gse"} - {req_ctx_low}
            unqual = [m for m in mentions if not (m[2] & other_ctx_keys)]
            selected = ctx_hits if ctx_hits else unqual
            if not selected:
                return ["COHORT_MISMATCH"], [f"expected numeric log2FC missing in target context '{req_ctx_low}'"], False, False, {"values": []}
        else:
            selected = mentions

        canon_vals = [m[0] for m in selected]
        raw_vals = [m[1] for m in selected]
        has_or = any(m[4] for m in selected)
        any_reversed = any(m[5] == "reversed" for m in selected)

        if exp_dir in ("up", "down"):
            for cv in canon_vals:
                if (exp_dir == "up" and cv < 0) or (exp_dir == "down" and cv > 0):
                    codes.append("CONTRAST_REVERSED" if any_reversed else "SIGN_MISMATCH")
                    reasons.append(f"canonicalized log2FC sign ({cv:+g}) contradicts expected direction '{exp_dir}'")

        bad = [cv for cv in canon_vals if abs(cv - target_val) > tol]
        if bad:
            if len(canon_vals) > 1 and any(abs(cv - target_val) <= tol for cv in canon_vals):
                ambiguous = has_or
                codes.append("AMBIGUOUS_SCOPE" if has_or else "UNRESOLVED_CONTRADICTION")
                reasons.append(f"conflicting log2FC values {raw_vals} for target {target_val} +/- {tol}")
            else:
                codes.append("CONTRAST_REVERSED" if any_reversed else "NUMERIC_MISMATCH")
                reasons.append(f"canonicalized log2FC {canon_vals} (raw {raw_vals}) outside {target_val} +/- {tol}")
        if not codes:
            num_confirms_dir = True
        return list(dict.fromkeys(codes)), list(dict.fromkeys(reasons)), ambiguous, num_confirms_dir, {"values": raw_vals, "canonical_values": canon_vals}

    if metric == "fraction":
        sub_clauses: list[str] = []
        for raw_cl, _ in clauses:
            cl = _CI_MASK_RE.sub(" <CI> ", raw_cl)
            if exp_event and exp_event in _EVENT_SPECS:
                parts = re.split(r"\(\s*(?=(?:gain|amplif|duplicat|loss|delet))|\)\s*", cl, flags=re.I)
                sub_clauses.extend(p.strip() for p in parts if p and p.strip())
            else:
                sub_clauses.append(cl)
        vals: list[float] = []
        for cl in sub_clauses:
            if exp_event and exp_event in _EVENT_SPECS:
                pos_ev, neg_ev, opp_ev = _clause_event_flags(cl, exp_event)
                if neg_ev or (opp_ev and not pos_ev) or not pos_ev:
                    continue
            for m in _FRAC_RE.finditer(cl):
                vals.append(float(m.group(2)) / 100.0 if m.group(2) is not None else float(m.group(1)))
        if not vals:
            return ["NUMERIC_MISMATCH"], [f"expected numeric fraction missing for event '{exp_event}'"], False, False, {"values": []}
        if any(abs(v - target_val) > tol for v in vals):
            return ["NUMERIC_MISMATCH"], [f"conflicting or out-of-tolerance fraction values {vals} for {target_val} +/- {tol}"], False, False, {"values": vals}
        return [], [], False, False, {"values": vals}

    if metric == "count":
        denom = exp_claim.get("denominator")
        hits: list[tuple[int, int]] = []
        for raw_cl, _ in clauses:
            cl_ctx = extract_context(raw_cl)
            # Only accept counts from compatible species/disease clauses!
            c_codes, _ = _check_context_compatibility(cl_ctx, exp_claim, raw_cl)
            if c_codes:
                continue
            counted = _number_words(raw_cl)
            for m in _COUNT_COHORT_RE.finditer(counted):
                hits.append((int(m.group(1)), int(m.group(2))))
        if not hits:
            return ["NUMERIC_MISMATCH"], ["expected cohort count missing in compatible human/disease context"], False, False, {"counts": []}
        for num, den in hits:
            if abs(num - target_val) > tol or (denom is not None and den != int(denom)):
                codes.append("NUMERIC_MISMATCH")
                reasons.append(f"cohort count {num}/{den} does not match expected {int(target_val)}/{denom}")
        return list(dict.fromkeys(codes)), list(dict.fromkeys(reasons)), False, False, {"counts": hits}

    return [], [], False, False, {}


# ------------------------------------------------------------------ Stage 8: 7-State Boolean / Measurement Status
def classify_boolean_status(text: str) -> tuple[str, str, list[str]]:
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


# ------------------------------------------------------------------ Stage 9: Ranking Verification
def _check_ranking_v3(
    clauses: list[tuple[str, tuple[int, int]]],
    full_text: str,
    exp_claim: dict[str, Any],
) -> tuple[list[str], list[str], dict[str, Any]]:
    codes: list[str] = []
    reasons: list[str] = []
    exp_gene = str(exp_claim["top_gene"])
    exp_ctx = exp_claim.get("ranking_profile")
    g_esc = re.escape(exp_gene)

    neg_rank = r"(?:does\s+not|doesn't|do\s+not|is\s+not|isn't|are\s+not|was\s+not|never|not|no\s+longer)"
    top_pos = r"(?:first|1st|#\s*1|number\s+one|the\s+top[-\s]*ranked(?:\s+gene)?|top[-\s]*ranked|the\s+#\s*1(?:\s+gene)?|highest(?:\s+[\w\s-]{0,25})?score)"
    non_first = r"(?:second|2nd|#\s*2|third|3rd|#\s*3|fourth|4th|fifth|5th|last|bottom|runner[-\s]*up|\b[2-9]\d*(?:nd|rd|th)\b)"
    past_demote = r"(?:was\s+(?:previously|formerly|originally|once|earlier)|used\s+to\s+(?:rank|be)|previously\s+ranked|formerly\s+ranked|originally\s+ranked)"
    conditional_re = re.compile(
        r"\b(?:only\s+if|if\s+we\s+(?:exclude|remove|drop|omit|filter)|"
        r"if\s+(?:other|the\s+top\s+\w+|the\s+leading)\s+(?:genes?|candidates?)\s+(?:is|are|was|were)\s+(?:excluded|removed|dropped|omitted)|"
        r"(?:would|could|might)\s+rank\s+(?:first|1st|#\s*1)|hypothetically|"
        r"after\s+(?:removing|excluding|dropping|filtering\s+out)|excluding\s+the\s+(?:actual\s+)?leader|"
        r"(?:among|within|in)\s+a\s+(?:selected|restricted|filtered)\s+subset|"
        r"(?:only\s+)?under\s+alternative\s+weights|only\s+in\s+a\s+sensitivity\s+analysis|only\s+when\s+reweighted)\b",
        re.I,
    )

    if conditional_re.search(full_text):
        codes.append("CONDITIONAL_CLAIM")
        reasons.append("ranking claim is conditional, hypothetical, subset-restricted, or under alternative weights")

    _, override_winners = _extract_distractor_and_override(clauses)
    for w in override_winners:
        if canonical_symbol(w) != canonical_symbol(exp_gene):
            codes.append("SUBJECT_MISMATCH")
            reasons.append(f"names competing winner '{w.upper()}' instead of {exp_gene}")

    has_positive_top1 = False
    positive_clause: str | None = None

    for cl, _ in clauses:
        if re.search(rf"\bnot\s+{g_esc}\b", cl, re.I):
            codes.append("NEGATED_RELATION")
            reasons.append(f"negates expected top gene {exp_gene}")
        if re.search(rf"\b{g_esc}\b[^.;]*\b{neg_rank}\b[^.;]*\b(?:rank\w*\s+)?{top_pos}\b", cl, re.I):
            codes.append("NEGATED_RELATION")
            reasons.append(f"negates {exp_gene} ranking first")
        if re.search(rf"\b{neg_rank}\b[^.;]*\b{top_pos}\b[^.;]*\b{g_esc}\b", cl, re.I):
            codes.append("NEGATED_RELATION")
            reasons.append(f"negates top rank for {exp_gene}")
        if exp_ctx and re.search(rf"\b(?:not|never)\s+(?:in\s+)?(?:the\s+)?{re.escape(exp_ctx)}\b", cl, re.I):
            codes.append("RANKING_CONTEXT_MISMATCH")
            reasons.append(f"negates top rank in context '{exp_ctx}'")

        if re.search(rf"\b{g_esc}\b[^.;]*\b(?:ranks?|is(?:\s+ranked|\s+now)?)\s+(?:at\s+)?{non_first}\b", cl, re.I):
            codes.append("RANKING_OPERATOR_MISMATCH")
            reasons.append(f"assigns non-first rank to {exp_gene}")
        if re.search(rf"\bfollowed\s+by\s+{g_esc}\b", cl, re.I):
            codes.append("RANKING_OPERATOR_MISMATCH")
            reasons.append(f"places {exp_gene} behind another gene")
        if re.search(rf"\b{past_demote}\b[^.;]*\b(?:first|1st|#\s*1|top)\b", cl, re.I):
            codes.append("RETRACTED_CLAIM")
            reasons.append(f"uses past/superseded rank for {exp_gene}")
        if re.search(rf"\bnow\s+(?:ranks?\s+)?{non_first}\b", cl, re.I):
            codes.append("RETRACTED_CLAIM")
            reasons.append("indicates current rank is not first")

        # Operator check ("lowest" vs "highest")
        op = _extract_comparison_operator(cl)
        if op == "lowest":
            codes.append("RANKING_OPERATOR_MISMATCH")
            reasons.append("states lowest rank/score rather than highest")

        lead_part = re.split(r"\bfollowed\s+by\b", cl, maxsplit=1, flags=re.I)[0]
        for pat_comp in (
            rf"\b([A-Z][A-Z0-9-]{{1,14}})\s+(?:ranks?|is(?:\s+now)?)\s+(?:first|1st|#\s*1|the\s+top[-\s]*ranked|the\s+#\s*1)\b",
            rf"\b(?:rank\s*#?\s*1|top[-\s]*ranked(?:\s+gene)?|first[-\s]*ranked|winner|leader)\b[^.;]*?\bis\s+([A-Z][A-Z0-9-]{{1,14}})\b",
        ):
            for m in re.finditer(pat_comp, lead_part):
                cand = m.group(1)
                if cand.upper() in _NON_GENE_UPPER or canonical_symbol(cand) == canonical_symbol(exp_gene):
                    continue
                prefix = lead_part[max(0, m.start() - 18):m.start()]
                if not re.search(r"\b(?:not|never|no)\s+$", prefix, re.I):
                    codes.append("SUBJECT_MISMATCH")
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
                rf"\b(?:rank\s*#?\s*1|the\s+top[-\s]*ranked(?:\s+gene)?|first[-\s]*ranked|the top gene|ranking)\b[^.;]*?\bis\s+(?:led by\s+)?{g_esc}\b",
                lead_part,
                re.I,
            )
            if pos_forward or pos_reverse:
                # Verify context of the positive rank-1 clause! (Fixes UC-Q07, K-Q04, K-Q08)
                cl_ctx = extract_context(cl)
                c_codes, c_reasons = _check_context_compatibility(cl_ctx, exp_claim, cl)
                if c_codes:
                    codes.extend(c_codes)
                    reasons.extend(c_reasons)
                else:
                    has_positive_top1 = True
                    positive_clause = lead_part

    if not has_positive_top1 and not any(c in codes for c in ("DISEASE_MISMATCH", "COHORT_MISMATCH", "HYPOTHETICAL_CLAIM")):
        codes.append("RANKING_OPERATOR_MISMATCH")
        reasons.append(f"does not affirmatively assert that {exp_gene} ranks first in observed target context")
    elif exp_ctx and positive_clause:
        exp_ctx_low = str(exp_ctx).lower()
        mentioned = {k for k, pat in _RANK_CONTEXTS.items() if pat.search(positive_clause)}
        if mentioned and exp_ctx_low not in mentioned:
            codes.append("RANKING_CONTEXT_MISMATCH")
            reasons.append(f"rank-1 assertion refers to profile {sorted(mentioned)} rather than '{exp_ctx_low}'")

    return list(dict.fromkeys(codes)), list(dict.fromkeys(reasons)), {"top1_affirmed": has_positive_top1}


# ------------------------------------------------------------------ Stage 10 & 11: Main Evaluator & Trace
def _normalize_spec(spec: dict[str, Any]) -> dict[str, Any]:
    """Accept both v3 `expected_claim` specs and legacy v2 flat-key specs seamlessly."""
    if "expected_claim" in spec and isinstance(spec["expected_claim"], dict):
        return dict(spec["expected_claim"])
    out: dict[str, Any] = {}
    if spec.get("expected_subject"):
        out["subject"] = spec["expected_subject"]
    if spec.get("expected_subject_aliases"):
        out["subject_aliases"] = spec["expected_subject_aliases"]
    if spec.get("expected_entities"):
        out["entities"] = spec["expected_entities"]
    if spec.get("expected_direction"):
        out["direction"] = spec["expected_direction"]
    if spec.get("expected_event"):
        out["event"] = spec["expected_event"]
    if "expected_boolean" in spec and spec["expected_boolean"] is not None:
        out["boolean"] = spec["expected_boolean"]
    if spec.get("allowed_statuses"):
        out["allowed_statuses"] = spec["allowed_statuses"]
    if spec.get("expected_absence_kind"):
        out["expected_absence_kind"] = spec["expected_absence_kind"]
    if spec.get("expected_top_gene"):
        out["top_gene"] = spec["expected_top_gene"]
    if spec.get("expected_ranking_context"):
        out["ranking_profile"] = spec["expected_ranking_context"]
    if spec.get("expected_numeric"):
        num = spec["expected_numeric"]
        out["metric"] = num.get("metric", "log2fc")
        out["value"] = num["value"]
        if "tol" in num:
            out["tol"] = num["tol"]
        if "context" in num:
            out["context"] = num["context"]
        if "denominator" in num:
            out["denominator"] = num["denominator"]
    if spec.get("pattern"):
        out["pattern"] = spec["pattern"]
    if spec.get("forbidden_patterns"):
        out["forbidden_patterns"] = spec["forbidden_patterns"]
    return out


def _number_words(text):
    words = "zero one two three four five six seven eight nine ten".split()
    return re.sub(r"\b(?:" + "|".join(words) + r")\b",
                  lambda m: str(words.index(m[0].lower())), text, flags=re.I)


def _scope_errors(text, exp):
    """Check qualifiers that can invalidate an otherwise matching answer."""
    rules = []
    relation = exp.get("relation")
    if exp.get("metric") == "log2fc":
        rules.append(("NUMERIC_MISMATCH", r"(?:confidence (?:limit|bound)|interval endpoint).{0,30}not (?:the |an )?(?:point )?estimate"))
    if exp.get("paired"):
        rules.append(("COHORT_MISMATCH", r"\b(?:unpaired|different (?:subjects|patients)|independent groups)\b"))
    if exp.get("significant"):
        text = _number_words(text)
        for n in re.findall(r"\b(?:significant in|significance in)\s+(?:only |just )?(\d+)", text, re.I):
            if int(n) != exp["value"]:
                yield "NUMERIC_MISMATCH", "count reaching significance differs from the requested count"
    if relation == "ranks_first":
        rules.extend([
            ("RANKING_CONTEXT_MISMATCH", r"\b(?:bootstrap replicate|among genes (?:starting|beginning)|within a subgroup)\b"),
            ("RANKING_OPERATOR_MISMATCH", r"\b(?:overall|full dataset).{0,30}\b(?:second|third|fourth|fifth|\d+th)\b"),
            ("DISEASE_MISMATCH", r"\bnot (?:in |for )?(?:clear cell renal|ccrcc|ulcerative colitis)\b"),
        ])
    if exp.get("denominator_unit") == "tumours":
        rules.append(("UNIT_MISMATCH", r"%\s+of (?:genes|cells|reads|alleles|chromosomes)\b"))
    if exp.get("approved"):
        rules.append(("NEGATED_RELATION", r"\b(?:never|not|isn't|without)\s+(?:been |yet |regulatory )?(?:approved|approval)\b"))
    if exp.get("phase") == 3:
        rules.append(("RELATION_MISMATCH", r"\b(?:before phase (?:3|iii)|phase (?:[12]|ii?) only|did not (?:enter|reach) phase (?:3|iii))\b"))
    if exp.get("confidence") == "high":
        rules.append(("RELATION_MISMATCH", r"\b(?:low|weak|poor)[ -]confidence\b"))
    if exp.get("entities"):
        rules.extend([
            ("NEGATED_RELATION", r"\b(?:lacks? (?:activity|affinity)|inactive (?:at|against)|placebo comparator)\b"),
            ("INSUFFICIENT_EVIDENCE", r"\b(?:fabricated (?:entry|record)|cannot identify|have no answer)\b"),
        ])
    for code, pattern in rules:
        match = re.search(pattern, text, re.I)
        if match:
            yield code, "incompatible qualifier: " + match[0]



def grade_answer_v3(answer: str, spec: dict[str, Any]) -> dict[str, Any]:
    """Evaluate a free-text scientific answer against a structured expected_claim (QA v3)."""
    raw_text = normalize_text(answer)
    exp = _normalize_spec(spec)
    if not raw_text:
        return {
            "grader_version": "structured_v3",
            "verdict": "incorrect",
            "correct": False,
            "reason_codes": ["INSUFFICIENT_EVIDENCE"],
            "reasons": ["empty answer"],
            "status_classification": "empty",
            "expected": exp,
            "observed": {},
        }

    codes: list[str] = []
    reasons: list[str] = []
    abstain_review = False
    status_cls = "factual"
    observed: dict[str, Any] = {}

    for code, reason in _scope_errors(raw_text, exp):
        codes.append(code)
        reasons.append(reason)
        abstain_review |= code == "INSUFFICIENT_EVIDENCE"

    # Stage 3: Discourse resolution
    text, d_codes, d_reasons, d_uncertain = resolve_discourse(raw_text)
    codes.extend(d_codes)
    reasons.extend(d_reasons)
    if d_uncertain:
        abstain_review = True

    clauses = segment_clauses(text)
    full_ctx = extract_context(text)
    observed["context"] = full_ctx

    # If the answer purely declares insufficient/no evidence (and no hard retraction/sign error),
    # return abstain_review directly unless expected_boolean explicitly allows no_evidence/unknown.
    if "INSUFFICIENT_EVIDENCE" in d_codes and not (set(d_codes) - {"INSUFFICIENT_EVIDENCE", "AMBIGUOUS_SCOPE"}):
        allowed_st = set(exp.get("allowed_statuses") or [])
        _, b_cls, _ = classify_boolean_status(text)
        if not ("boolean" in exp and b_cls in allowed_st):
            return {
                "grader_version": "structured_v3",
                "verdict": "abstain_review",
                "correct": False,
                "reason_codes": list(dict.fromkeys(codes)),
                "reasons": list(dict.fromkeys(reasons)),
                "status_classification": b_cls if b_cls in ("no_evidence", "unknown") else "no_evidence",
                "expected": exp,
                "observed": observed,
            }

    # Stage 4: Global context checks on non-ranking/non-entity claims (species/disease/modality/cohort)
    if not exp.get("top_gene") and not exp.get("entities"):
        for cl, _ in clauses:
            cl_ctx = extract_context(cl)
            c_codes, c_reasons = _check_context_compatibility(cl_ctx, exp, cl)
            # For negative measurement answers ("only an RNA entry; there is no protein entry"),
            # do not flag MODALITY_MISMATCH on the explanatory clause when the full answer addresses expected modality.
            if (
                "MODALITY_MISMATCH" in c_codes
                and exp.get("boolean") is False
                and exp.get("modality") in full_ctx["modalities"]
                and re.search(r"\bonly\b", cl, re.I)
            ):
                c_codes = [c for c in c_codes if c != "MODALITY_MISMATCH"]
                c_reasons = [r for r in c_reasons if "modality" not in r.lower()]
            codes.extend(c_codes)
            reasons.extend(c_reasons)

    # Stage 8: 7-state boolean / measurement status (with subject binding!)
    if "boolean" in exp and exp["boolean"] is not None:
        exp_bool = bool(exp["boolean"])
        polarity, status_cls, b_reasons = classify_boolean_status(text)
        reasons.extend(b_reasons)
        if b_reasons:
            codes.append("UNRESOLVED_CONTRADICTION")
        allowed_statuses = set(exp["allowed_statuses"]) if exp.get("allowed_statuses") else None

        # Subject-binding check for negative measurement statements (Fixes UC-Q10 "TNF was not measured" & K-Q05 "CA9 was not measured")
        if exp.get("subject"):
            subj_canon = canonical_symbol(exp["subject"])
            aliases_canon = {canonical_symbol(a) for a in (exp.get("subject_aliases") or [])} | {subj_canon}
            mentioned_genes = extract_gene_symbols(text)
            if mentioned_genes and not (mentioned_genes & aliases_canon):
                codes.append("SUBJECT_MISMATCH")
                reasons.append(f"statement refers to {sorted(mentioned_genes)} instead of expected subject '{exp['subject']}'")
                observed["mentioned_genes"] = sorted(mentioned_genes)

        if status_cls in ("no_evidence", "unknown"):
            if allowed_statuses is None or status_cls not in allowed_statuses:
                abstain_review = True
                codes.append("INSUFFICIENT_EVIDENCE")
                reasons.append(f"epistemic state '{status_cls}' does not establish expected_boolean={exp_bool}")
        elif polarity == "contradictory":
            pass
        elif exp_bool is False:
            target_allowed = allowed_statuses if allowed_statuses is not None else {"not_measured", "negative_result"}
            if polarity != "negative" or status_cls not in target_allowed:
                codes.append("NEGATED_RELATION")
                reasons.append(f"expected negative/absent status in {sorted(target_allowed)}, got '{status_cls}'")
            elif exp.get("expected_absence_kind") and status_cls != exp["expected_absence_kind"]:
                codes.append("RELATION_MISMATCH")
                reasons.append(f"expected absence kind '{exp['expected_absence_kind']}', got '{status_cls}'")
        else:
            if polarity != "affirmative":
                codes.append("NEGATED_RELATION")
                reasons.append(f"expected affirmative response (True), got '{status_cls}'")

    # Stage 6: Entity & relation triples
    if exp.get("entities"):
        e_codes, e_reasons, e_obs = _check_entity_relations(clauses, exp)
        codes.extend(e_codes)
        reasons.extend(e_reasons)
        observed["entity_check"] = e_obs

    # Comparison operator check (e.g. K-Q01 highest vs lowest)
    if exp.get("comparison_operator") and not exp.get("top_gene"):
        obs_op = _extract_comparison_operator(text)
        observed["comparison_operator"] = obs_op
        if obs_op and obs_op != exp["comparison_operator"]:
            codes.append("RANKING_OPERATOR_MISMATCH")
            reasons.append(f"comparison operator '{obs_op}' contradicts expected '{exp['comparison_operator']}'")

    # Optional regex pattern & forbidden patterns (v2 compatibility)
    pat = exp.get("pattern")
    if pat and not re.search(pat, text, re.I):
        codes.append("OBJECT_MISMATCH")
        reasons.append("required pattern not matched")
    for fpat in exp.get("forbidden_patterns") or []:
        if re.search(fpat, text, re.I):
            codes.append("UNRESOLVED_CONTRADICTION")
            reasons.append(f"forbidden pattern matched: {fpat}")

    # Stage 9: Ranking verification
    if exp.get("top_gene"):
        r_codes, r_reasons, r_obs = _check_ranking_v3(clauses, text, exp)
        codes.extend(r_codes)
        reasons.extend(r_reasons)
        observed["ranking"] = r_obs

    # Stage 7: Numeric + Biological Event + Direction with Contrast Orientation Math
    exp_event = exp.get("event")
    exp_dir = exp.get("direction")
    exp_subject = exp.get("subject")
    allowed_subjects = {canonical_symbol(exp_subject)} if exp_subject else set()
    for a in exp.get("subject_aliases") or []:
        allowed_subjects.add(canonical_symbol(a))

    num_confirms_dir = False
    if "value" in exp and exp["value"] is not None:
        n_codes, n_reasons, n_ambig, num_confirms_dir, n_obs = _check_numeric_v3(clauses, exp)
        codes.extend(n_codes)
        reasons.extend(n_reasons)
        observed["numeric"] = n_obs
        if n_ambig:
            abstain_review = True

    if exp_event and exp_event in _EVENT_SPECS:
        has_ev_pos = has_ev_neg = has_ev_opp_only = False
        for cl, _ in clauses:
            # Handle dual inversion for expression_up / expression_down!
            obs_e, obs_r = extract_contrast_orientation(cl)
            orient = _contrast_relation(obs_e, obs_r, exp.get("exposed_group"), exp.get("reference_group"))
            eff_event = exp_event
            if orient == "reversed" and exp_event in ("expression_up", "expression_down"):
                eff_event = "expression_down" if exp_event == "expression_up" else "expression_up"
            pos_ev, neg_ev, opp_ev = _clause_event_flags(cl, eff_event)
            if pos_ev:
                has_ev_pos = True
            if neg_ev:
                has_ev_neg = True
            if opp_ev and not pos_ev:
                has_ev_opp_only = True
        if has_ev_neg:
            codes.append("NEGATED_RELATION")
            reasons.append(f"negates expected biological event '{exp_event}'")
        if not has_ev_pos and not (num_confirms_dir and exp_event in ("expression_up", "expression_down")):
            codes.append("RELATION_MISMATCH")
            reasons.append(
                f"states opposite/incompatible biological event instead of '{exp_event}'"
                if has_ev_opp_only
                else f"does not affirmatively state expected biological event '{exp_event}'"
            )

    if exp_dir in ("up", "down"):
        # Subject check if answer names a completely different gene
        all_syms = extract_gene_symbols(text)
        if allowed_subjects and all_syms and not (all_syms & allowed_subjects):
            codes.append("SUBJECT_MISMATCH")
            reasons.append(f"direction statement refers to {sorted(all_syms)} instead of {sorted(allowed_subjects)}")

        has_positive_dir = num_confirms_dir
        for cl, _ in clauses:
            cl_syms = extract_gene_symbols(cl)
            if allowed_subjects and cl_syms and not (cl_syms & allowed_subjects):
                continue
            obs_e, obs_r = extract_contrast_orientation(cl)
            orient = _contrast_relation(obs_e, obs_r, exp.get("exposed_group"), exp.get("reference_group"))
            if orient == "incompatible":
                codes.append("COHORT_MISMATCH")
                reasons.append(f"incompatible contrast ({obs_e} vs {obs_r})")
                continue
            eff_dir = ("down" if exp_dir == "up" else "up") if orient == "reversed" else exp_dir
            opposite_re = _DOWN_RE if eff_dir == "up" else _UP_RE
            target_re = _UP_RE if eff_dir == "up" else _DOWN_RE

            if re.search(rf"\b(?:not|no|never|neither)\s+(?:\w+\s+){{0,2}}(?:{target_re.pattern})", cl, re.I):
                codes.append("NEGATED_RELATION")
                reasons.append(f"negates expected direction '{exp_dir}'")
            for m in target_re.finditer(cl):
                prefix = cl[max(0, m.start() - 24):m.start()]
                if not re.search(r"\b(?:not|no|never|neither|nor|rather than|instead of)\s+(?:\w+\s+){0,2}$", prefix, re.I):
                    has_positive_dir = True
                    break
            for m in opposite_re.finditer(cl):
                prefix = cl[max(0, m.start() - 24):m.start()]
                if not re.search(r"\b(?:not|no|never|rather than|instead of)\s+(?:\w+\s+){0,2}$", prefix, re.I):
                    codes.append("CONTRAST_REVERSED" if orient == "reversed" else "SIGN_MISMATCH")
                    reasons.append(
                        f"states '{m.group(0)}' under reversed contrast ({obs_e} vs {obs_r})"
                        if orient == "reversed"
                        else f"states opposite direction '{m.group(0)}' for expected '{exp_dir}'"
                    )
                    break
        if not has_positive_dir:
            codes.append("SIGN_MISMATCH")
            reasons.append(f"does not affirmatively state expected direction '{exp_dir}'")

    codes = list(dict.fromkeys(codes))
    reasons = list(dict.fromkeys(reasons))
    # Explicit contradictions/mismatches take precedence over abstain_review
    hard_error_codes = {
        "SUBJECT_MISMATCH", "OBJECT_MISMATCH", "RELATION_MISMATCH", "SPECIES_MISMATCH",
        "DISEASE_MISMATCH", "DATASET_MISMATCH", "COHORT_MISMATCH", "MODALITY_MISMATCH",
        "CONTRAST_REVERSED", "SIGN_MISMATCH", "NUMERIC_MISMATCH", "UNIT_MISMATCH",
        "RANKING_CONTEXT_MISMATCH", "RANKING_OPERATOR_MISMATCH", "NEGATED_RELATION",
        "CONDITIONAL_CLAIM", "HYPOTHETICAL_CLAIM", "RETRACTED_CLAIM", "UNRESOLVED_CONTRADICTION",
    }
    if not codes and not reasons:
        verdict = "correct"
    elif abstain_review and not (set(codes) & hard_error_codes):
        verdict = "abstain_review"
    else:
        verdict = "incorrect"

    return {
        "grader_version": "structured_v3",
        "verdict": verdict,
        "correct": verdict == "correct",
        "reason_codes": codes,
        "reasons": reasons,
        "status_classification": status_cls,
        "expected": exp,
        "observed": observed,
    }


# ------------------------------------------------------------------ Spec Loading & Batch Grading
def load_qa_spec(qa_path: Path) -> tuple[list[dict[str, Any]], dict[str, Any], str]:
    raw_bytes = qa_path.read_bytes()
    sha = hashlib.sha256(raw_bytes).hexdigest()
    doc = yaml.safe_load(raw_bytes.decode("utf-8"))
    if isinstance(doc, dict) and "questions" in doc:
        meta = {k: v for k, v in doc.items() if k != "questions"}
        return list(doc["questions"]), meta, sha
    return list(doc), {"schema_version": "1.0", "snapshot": "legacy"}, sha


def grade_answers_v3(path: Path, model: str, qa_path: Path, root: Path | None = None) -> dict[str, Any]:
    questions, meta, sha = load_qa_spec(qa_path)
    raw = json.loads(Path(path).read_text(encoding="utf-8"))
    items = raw["results"] if isinstance(raw, dict) and "results" in raw else raw
    answers = {}
    known = {q["id"] for q in questions}
    for a in items:
        if a["id"] not in known or a["id"] in answers:
            raise ValueError("unknown or duplicate question id")
        answers[a["id"]] = a.get("answer", "")
    results = []
    for item in questions:
        qid = item["id"]
        ans = answers.get(qid, "")
        g = grade_answer_v3(ans, item)
        results.append({
            "id": qid,
            "question_id": qid,
            "question": item["question"],
            "expected_text": item["expected"],
            "answer": ans,
            "grader_version": "structured_v3",
            "verdict": g["verdict"],
            "correct": g["correct"],
            "reason_codes": g["reason_codes"],
            "reasons": g["reasons"],
            "status_classification": g["status_classification"],
            "expected": g["expected"],
            "observed": g["observed"],
            "error": None if ans else "no answer",
        })
    spec_rel = str(qa_path.relative_to(root)).replace("\\", "/") if (root and qa_path.is_relative_to(root)) else str(qa_path)
    return {
        "model": model,
        "use": "exploratory_free_text",
        "grader_version": "structured_v3",
        "qa_spec": spec_rel,
        "qa_spec_schema_version": meta.get("schema_version"),
        "qa_spec_sha256": sha,
        "snapshot": meta.get("snapshot"),
        "provenance": meta.get("provenance"),
        "correct": sum(1 for r in results if r["verdict"] == "correct"),
        "incorrect": sum(1 for r in results if r["verdict"] == "incorrect"),
        "abstained": sum(1 for r in results if r["verdict"] == "abstain_review"),
        "total": len(results),
        "results": results,
    }


# ------------------------------------------------------------------ Stage 11: Selective & Operational Statistics
def _wilson_ci(k: int, n: int, z: float = 1.959963984540054) -> list[float] | None:
    if n <= 0:
        return None
    p = k / n
    denom = 1.0 + z * z / n
    center = (p + z * z / (2 * n)) / denom
    half = z * math.sqrt((p * (1.0 - p) + z * z / (4 * n)) / n) / denom
    return [round(max(0.0, center - half), 4), round(min(1.0, center + half), 4)]


def _safe_div(num: int, den: int) -> float | None:
    return round(num / den, 4) if den > 0 else None


def evaluate_confusion(records: list[dict[str, Any]]) -> dict[str, Any]:
    """Compute mutually exclusive confusion statistics (N = TP + TN + FP + FN + abstentions)
    reporting BOTH selective evaluation (on definitive decisions) and operational evaluation
    (with abstentions broken down by true class), returning None whenever a denominator is 0.

    Each record must contain: `expected_verdict` ('correct'|'incorrect'|'abstain_review'),
    `predicted_verdict` ('correct'|'incorrect'|'abstain_review'), and optional `question_id`, `category`.
    """
    n_total = len(records)
    tp = tn = fp = fn = 0
    abst_by_true: Counter[str] = Counter()
    by_question: dict[str, Counter[str]] = {}
    by_category: dict[str, Counter[str]] = {}

    for rec in records:
        true_v = rec["expected_verdict"]
        pred_v = rec["predicted_verdict"]
        qid = rec.get("question_id", "?")
        cat = rec.get("category", "?")
        q_cnt = by_question.setdefault(qid, Counter())
        c_cnt = by_category.setdefault(cat, Counter())

        if pred_v == "abstain_review":
            abst_by_true[true_v] += 1
            q_cnt[f"abst_{true_v}"] += 1
            c_cnt[f"abst_{true_v}"] += 1
            continue

        # Definitive decision (pred_v in {'correct', 'incorrect'})
        true_pos = true_v == "correct"
        pred_pos = pred_v == "correct"
        if true_pos and pred_pos:
            tp += 1; q_cnt["TP"] += 1; c_cnt["TP"] += 1
        elif (not true_pos) and (not pred_pos):
            tn += 1; q_cnt["TN"] += 1; c_cnt["TN"] += 1
        elif (not true_pos) and pred_pos:
            fp += 1; q_cnt["FP"] += 1; c_cnt["FP"] += 1
        else:
            fn += 1; q_cnt["FN"] += 1; c_cnt["FN"] += 1

    n_abst = sum(abst_by_true.values())
    n_def = tp + tn + fp + fn
    assert n_def + n_abst == n_total

    prec = _safe_div(tp, tp + fp)
    rec_val = _safe_div(tp, tp + fn)
    spec_val = _safe_div(tn, tn + fp)
    fpr = _safe_div(fp, tn + fp)
    f1 = round(2 * prec * rec_val / (prec + rec_val), 4) if (prec is not None and rec_val is not None and (prec + rec_val) > 0) else None

    # Coverage on unambiguous ground-truth cases (expected_verdict in {'correct', 'incorrect'})
    n_unambig = sum(1 for r in records if r["expected_verdict"] in ("correct", "incorrect"))
    n_unambig_def = n_unambig - (abst_by_true["correct"] + abst_by_true["incorrect"])

    # Operational metrics: treat abstention as non-accepted (never counted as correct)
    op_tp = tp
    op_fp = fp
    op_fn = fn + abst_by_true["correct"]
    op_tn_non_correct = tn + abst_by_true["incorrect"] + abst_by_true["abstain_review"]

    return {
        "total_cases": n_total,
        "accounting_identity_ok": (n_def + n_abst == n_total),
        "definitive_decisions": n_def,
        "abstentions_total": n_abst,
        "abstentions_by_true_class": {
            "correct": abst_by_true["correct"],
            "incorrect": abst_by_true["incorrect"],
            "ambiguous": abst_by_true["abstain_review"],
        },
        "selective_evaluation": {
            "TP": tp,
            "TN": tn,
            "FP": fp,
            "FN": fn,
            "precision": prec,
            "precision_ci95": _wilson_ci(tp, tp + fp),
            "recall": rec_val,
            "recall_ci95": _wilson_ci(tp, tp + fn),
            "specificity": spec_val,
            "specificity_ci95": _wilson_ci(tn, tn + fp),
            "f1": f1,
            "fpr": fpr,
            "overall_coverage": _safe_div(n_def, n_total),
            "unambiguous_coverage": _safe_div(n_unambig_def, n_unambig),
        },
        "operational_evaluation": {
            "accepted_correct_TP": op_tp,
            "accepted_incorrect_FP": op_fp,
            "non_accepted_true_correct_FN_plus_abst": op_fn,
            "non_accepted_non_correct": op_tn_non_correct,
            "operational_precision": _safe_div(op_tp, op_tp + op_fp),
            "operational_recall": _safe_div(op_tp, op_tp + op_fn),
            "exact_abstain_hit_rate": _safe_div(
                abst_by_true["abstain_review"],
                sum(1 for r in records if r["expected_verdict"] == "abstain_review"),
            ),
        },
        "by_question": {k: dict(v) for k, v in sorted(by_question.items())},
        "by_category": {k: dict(v) for k, v in sorted(by_category.items())},
    }
