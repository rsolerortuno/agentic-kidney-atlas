"""Narrow sign checks. A compatible summary alone never certifies a literature claim."""
import math
import re


def _has(text, symbol):
    return bool(symbol and re.search(r"(?<![\w-])" + re.escape(symbol) + r"(?![\w-])", text, re.I))


def _agree(values):
    values = list(values)
    if not values or any(type(v) not in (int, float) or not math.isfinite(v) or not v for v in values):
        return None
    signs = {1 if v > 0 else -1 for v in values}
    return next(iter(signs)) if len(signs) == 1 else None


def _sign(word):
    return 1 if word.lower() in ("higher", "up", "increased", "upregulated", "overexpressed", "elevated") else -1


_ACTION = re.compile(r"\b(silencing|knockdown|knocking down|small interfering RNA|blockade|blocking|agonists?|antibody)\b", re.I)
_ENDPOINT = re.compile(
    r"\b(reduced|increased|decreased|elevated|inhibited|repressed)\s+(?:the\s+)?(?:ccRCC\s+)?"
    r"(cell numbers?|proliferation|migration|invasion|(?:tumou?r )?growth|(?:T-cell )?(?:lysis|killing))\b", re.I)
_EXPRESSION = re.compile(r"\b(upregulated|downregulated|overexpressed|underexpressed)\b", re.I)
_NEG = re.compile(r"\b(?:not|no|never|neither|without|failed to|unlikely)\b", re.I)


def _events(text):
    for match in _ENDPOINT.finditer(text):
        before = text[max(0, match.start()-115):match.start()]
        actions = _ACTION.findall(before)
        if not actions or _NEG.search(before):
            continue
        action = actions[-1].lower()
        if action in ("silencing", "knocking down", "knockdown", "small interfering rna"):
            action = "suppression"
        target = match[2].lower().replace("tumor", "tumour").replace("cell numbers", "cell number")
        yield (action, target), _sign(match[1])
    for match in re.finditer(r"\b(increased|decreased) (?:expression|in ccRCC versus normal)\b", text, re.I):
        yield ("expression", ""), _sign(match[1])
    for match in _EXPRESSION.finditer(text):
        before = text[max(0, match.start()-65):match.start()]
        if not _NEG.search(before) and not _ACTION.search(before):
            yield ("expression", ""), _sign(match[1])


def literature(sentence, gene, evidence):
    """Match only signed events in verbatim material, with a named gene and source."""
    # A matched intervention cannot settle a separate expression claim.
    if len(re.findall(r"\b(?:repressed|inhibited|reduced|increased|decreased|elevated|"
                      r"higher|lower|upregulated|downregulated|overexpressed|underexpressed|up|down)\b",
                      sentence, re.I)) != 1:
        return None
    events = list(_events(sentence))
    if not gene or len(events) != 1 or _NEG.search(sentence.split(" but ")[0]):
        return None
    event, said = events[0]
    pmids = set(re.findall(r"\bPMID\s*:?\s*(\d+)", sentence, re.I))
    if len(pmids) > 1:
        return None
    signs = []
    if not _has(sentence, gene) and not re.search(r"\b(?:it|its)\b", sentence, re.I):
        return None
    for e in evidence:
        if e.get("gene") and e.get("gene") != gene:
            continue
        if e.get("type") == "literature_relation":
            passages = [(str(e.get("pmid")), e.get("sentence"))]
        elif e.get("gene") == gene and "literature" in str(e.get("type")):
            passages = [(str(p.get("pmid")), p.get("quote")) for p in e.get("key_papers") or []]
        else:
            continue
        for pmid, quote in passages:
            if not isinstance(quote, str) or not _has(quote, gene) or (pmids and pmid not in pmids):
                continue
            if any(re.search(pat, sentence, re.I) and not re.search(pat, quote, re.I)
                   for pat in (r"\bmouse\b", r"\bhuman\b", r"\bUC\b", r"\bDSS\b")):
                continue
            if _NEG.search(quote.split(" but ")[0]):
                continue
            # A different disease, tissue or model cannot establish the same direction.
            shared_tissue = (event[0] == "expression"
                             and _has(sentence, gene)
                             and all(re.search(r"\bin tumou?r tissues?\b", part, re.I)
                                     for part in (quote, sentence)))
            if not pmids and not _has(sentence, gene):
                continue
            if not pmids and not shared_tissue and not any(re.search(p, sentence, re.I) and re.search(p, quote, re.I)
                                     for p in (r"\bccRCC\b", r"\bUC\b", r"\bDSS\b")):
                continue
            if event[0] == "expression" and not pmids and not shared_tissue and not (
                    re.search(r"primary tumou?rs? and metastases", quote, re.I)
                    and re.search(r"primary tumou?rs? and metastases", sentence, re.I)):
                continue
            # A matching intervention in another named cell line is not enough.
            lines = re.findall(r"\b(?:Caki-\d|HEK\d+|ACHN|RenCa|786-O)\b", sentence, re.I)
            if any(not _has(quote, line) for line in lines):
                continue
            for key, sign in _events(quote):
                if key == event:
                    signs.append(sign)
    expected = _agree(signs)
    if expected is not None:
        return said == expected
    return None


def compare(sentence, gene, evidence):
    """True for matched direction, False for a signed conflict, None for insufficient context."""
    prediction = re.search(r"\brisk allele is predicted to (higher|lower|raise|increase|decrease) "
                           r"expression in ([\w -]+)(?=[,;.]|$)", sentence, re.I)
    if prediction and gene and _has(sentence, gene) and not _NEG.search(sentence[:prediction.end()]):
        sign = _agree(e.get("effect_of_risk_allele") for e in evidence
                      if e.get("type") == "genetic_target" and e.get("gene") == gene
                      and str(e.get("context", "")).casefold() == prediction[2].strip().casefold())
        if sign:
            return sign == (1 if prediction[1].lower() in {"higher", "raise", "increase"} else -1)
    # Do not let a later negation of another endpoint veto the measured contrast.
    sentence = re.split(r"; (?:the sender|this) |, (?:whereas|and (?:neither|no)|that high)|; this | but (?:not |with )", sentence, flags=re.I)[0]
    if _NEG.search(sentence):
        return None
    m = re.search(r"\b(up|down) in UC by pooled log2FC\b", sentence, re.I)
    if m and gene:
        sign = _agree(e.get("meta_log2fc") for e in evidence if e.get("type") == "rank_context"
                      and e.get("gene") == gene and e.get("set") in ("meta_up", "meta_down"))
        if sign:
            return sign == _sign(m[1])
    m = re.search(r"\b(higher|lower) score in (?:the )?tumou?r\b", sentence, re.I)
    if m and re.search(r"\bthan in (?:adjacent )?normal\b", sentence, re.I):
        scores = [e for e in evidence if e.get("type") == "cell_communication"
                  and all(_has(sentence, e.get(k)) for k in ("ligand", "receptor", "sender"))]
        if len(scores) == 1:
            e = scores[0]
            if re.search(r"\b" + re.escape(str(e.get("receiver"))) + r"s?\b", sentence, re.I):
                sign = _agree([e.get("log2_change")])
                if sign:
                    return sign == _sign(m[1])
    m = re.search(r"\b(higher|lower|up|down) in (?:the tumou?r in )?(both cohorts|CPTAC|TCGA)\b", sentence, re.I)
    if m and re.search(r"\bregulon", sentence, re.I):
        segment = re.split(r"\band so is\b", sentence[:m.start()], flags=re.I)[-1]
        records = [e for e in evidence if e.get("type") == "tf_activity" and _has(segment, e.get("name"))]
        requested = set(re.findall(r"\b[A-Z][A-Z0-9-]+\b", segment)) - {"TF", "CPTAC", "TCGA", "TCGA-KIRC"}
        if not requested.issubset({e.get("name") for e in records}):
            return None
        cohorts = {"cptac": ["CPTAC"], "tcga": ["TCGA-KIRC"]}.get(m[2].lower(), ["CPTAC", "TCGA-KIRC"])
        sign = _agree(e.get("per_cohort", {}).get(k, {}).get("t") for e in records for k in cohorts)
        if sign:
            return sign == _sign(m[1])
    if re.search(r"\b(?:single-cell|donor-paired)\b", sentence, re.I) and re.search(
            r"\bproximal.tubule\b", sentence, re.I):
        m = re.search(r"\btumou?r-specific (up|down)-regulation\b", sentence, re.I)
        sign = _agree(e.get("log2fc") for e in evidence if e.get("type") == "sc_tumor_vs_pt"
                      and e.get("gene") == gene)
        if m and sign:
            return sign == _sign(m[1])
    pair = re.search(r"\b([A-Z][A-Z0-9-]+) and ([A-Z][A-Z0-9-]+)\b[^.!?;]{0,80}?"
                     r"(?:tumour-(up|down)|\b(up|down) in tumour)", sentence)
    if pair and re.search(r"\breplicat\w* in TCGA", sentence, re.I):
        wanted = {pair[1], pair[2]}
        records = [e for e in evidence if e.get("type") == "tcga_de" and e.get("gene") in wanted]
        if {e["gene"] for e in records} == wanted:
            sign = _agree(e.get("log2fc") for e in records)
            if sign:
                return sign == _sign(pair[3] or pair[4])
    if re.search(r"\bconfirmatory cohort\b", sentence, re.I) and re.search(r"\bprotein\b", sentence, re.I):
        m = re.search(r"\b(higher|lower) in tumour\) loses protein significance", sentence, re.I)
        if m:
            sign = _agree(e.get("protein_discovery_log2fc") for e in evidence
                          if e.get("gene") == gene and e.get("type") == "confirmatory_replication")
            if sign:
                return sign == _sign(m[1])
    return literature(sentence, gene, evidence)
