"""Conservative English assertion checks shared by QA and evidence verification."""
import math
import re

_DISAVOW = re.compile(
    r"\b(?:I|we)\s+(?:hereby\s+)?(?:withdraw|retract|disavow|rescind|revoke|no longer (?:endorse|support|stand by))\s+"
    r"(?:(?:my|our|the|this|that|previous|last|entire|above|earlier|prior)\s+)*"
    r"(?:answer|claim|response|statement|conclusion|estimate|result|ranking|assertion)\b"
    r"|\b(?:the\s+)?(?:opposite|reverse|converse)\s+(?:is|was)\s+(?:actually\s+)?(?:true|correct)\b"
    r"|\b(?:that|this|the\s+(?:above|preceding|previous|following)|the)\s+"
    r"(?:statement|answer|claim|response|conclusion|result|assertion|estimate|ranking)"
    r"(?:\s+(?:above|below))?\s+(?:is|was|has been|had been)\s+(?:entirely\s+)?"
    r"(?:wrong|incorrect|false|erroneous|invalid|withdrawn|retracted|refuted|revoked|rescinded|unsupported|unsubstantiated)\b"
    r"|\b(?:false|invalid|incorrect|withdrawn|retracted|unsupported)\s+(?:answer|claim|response|estimate)\s*:"
     r"|\b(?:fictional|fabricated|invented|hypothetical|imaginary)\s+(?:counter)?example\b"
    r"|\bnot\s+the\s+(?:actual|real|observed)\s+(?:answer|result|finding)\b", re.I)


def disavowed(text: str) -> bool:
    return bool(_DISAVOW.search(text))


_LEVEL = re.compile(r"\b(higher|lower|increased|decreased|elevated|reduced)\b", re.I)
_RISK = re.compile(r"\b(lowers?|raises?|increases?|decreases?|higher|lower|reduced|elevated)"
                   r"\s+(?:\w+\s+){0,2}risk\b", re.I)
_SURVIVAL = re.compile(r"\b(worse|better|poorer|longer|shorter)\s+(?:overall\s+)?survival\b", re.I)
_NEG = re.compile(r"\b(?:not|neither|never|no|without|unrelated|uncertain)\b", re.I)


def _sign(word):
    return 1 if word.lower() in {"higher", "increased", "elevated", "raises", "raise",
                                 "increases", "increase", "worse", "poorer", "shorter"} else -1


def _consensus(records, field):
    values = [r.get(field) for r in records]
    if not values or any(type(x) not in (int, float) or not math.isfinite(x) or x == 0 for x in values):
        return None
    signs = {1 if x > 0 else -1 for x in values}
    return next(iter(signs)) if len(signs) == 1 else None


def assess(text, gene, evidence, *, coverage=None):
    """Return a contradiction and a separate review reason. Never infer sign from a p-value."""
    if disavowed(text):
        return "assertion explicitly disavowed or presented as fictional", None
    review = None
    covered = 0
    plain = re.sub(r"\[[^\]]*\]", " ", text)
    for clause in re.split(r"(?<=[.!?])\s+|;|\b(?:whereas|but)\b", plain, flags=re.I):
        # Negation of significance does not negate an explicitly reported signed estimate.
        clause = re.sub(r"\bnot significant\b(?= and the sign is)", "nonsignificant", clause, flags=re.I)
        if re.search(r"\b(?:gut|colon[- ]tissue) MR\b", clause, re.I):
            clause = re.split(r",\s+(?=(?:gut|colon[- ]tissue) MR\b)", clause, flags=re.I)[-1]
        # A separate, negated subgroup or treatment interaction is not a denied main effect.
        if len(_DIRECTION.findall(clause)) == 1:
            clause = re.split(r"\band (?:is not a subgroup|no difference between)\b", clause, flags=re.I)[0]
        records = [e for e in evidence if e.get("gene")]
        named = {e["gene"].upper() for e in records
                 if re.search(r"(?<![\w-])" + re.escape(e["gene"]) + r"(?![\w-])", clause, re.I)}
        if not named:
            named = {gene.upper()} if gene else {e["gene"].upper() for e in records}
        if gene and named != {gene.upper()}:
            named = set()
        focused = [e for e in records if e["gene"].upper() in named]
        risk, survival = _RISK.search(clause), _SURVIVAL.search(clause)
        expected = actual = None
        if risk or survival:
            outcome = risk or survival
            exposure = clause[:outcome.start()] + " " + clause[outcome.end():]
            levels = _LEVEL.findall(exposure)
            if not levels and not (risk and re.search(r"\b(?:higher|lower)\b", clause, re.I)):
                continue
            if len(levels) != 1 or len(named) != 1 or _NEG.search(clause[:outcome.end()]) or (risk and survival):
                review = "unresolved exposure or endpoint"
                continue
            if risk:
                records = [e for e in focused if e.get("type") in {
                    "mendelian_randomization", "mendelian_randomization_gut", "germline_etiology_mr"}]
                if not records:
                    continue
                if re.search(r"\bplasma\b", clause, re.I):
                    records = [e for e in records if e.get("layer") == "plasma"
                               or e.get("type") == "mendelian_randomization"]
                if re.search(r"\b(?:gut|colon|intestinal)\b", clause, re.I):
                    records = [e for e in records if e.get("type") == "mendelian_randomization_gut"]
                expected = _consensus(records, "beta")
            else:
                records = [e for e in focused if e.get("type") == "tcga_survival"]
                if not records:
                    continue
                expected = _consensus(records, "log_hr_per_sd")
            actual = _sign(levels[0]) * _sign(outcome.group(1))
        elif re.search(r"\b(?:higher|lower)\s+protein\s+levels?\b", clause, re.I):
            records = [e for e in focused if e.get("type") == "proteomics_de"]
            if not records or len(_LEVEL.findall(clause)) != 1 or _NEG.search(clause):
                continue
            if re.search(r"\bin\s+inflamed\b", clause, re.I) and not re.search(
                    r"\b(?:response|survival)\b", clause, re.I):
                expected = _consensus(records, "log2_ratio")
                actual = _sign(_LEVEL.search(clause).group())
        else:
            relation = re.search(
                r"\b(higher|lower|up|down|increased|decreased)\s+(?:in\s+)?(?:the\s+)?"
                r"(ccB|ccA|(?:VHL|PBRM1|SETD2|BAP1)[- ]mutant|tumou?rs?)\b"
                r"|\btumou?r[- ](up|down)\b", clause, re.I)
            benefit = re.search(r"\b(longer benefit|earlier progression)\b", clause, re.I)
            if not (relation or benefit):
                continue
            if _NEG.search(clause) or len(named) != 1 or len(_LEVEL.findall(clause)) > 1:
                review = "multiple subjects, directions or negation"
                continue
            if benefit:
                levels = _LEVEL.findall(clause)
                if len(levels) != 1:
                    continue
                names = re.findall(r"\b(nivolumab|everolimus|sunitinib|atezolizumab)\b", clause, re.I)
                arms = [arm for e in focused if e.get("type") == "treatment_response"
                        for label, arm in (e.get("arms") or {}).items()
                        if any(label.lower().startswith(n.lower()) for n in names)]
                # A partially supported list of arms cannot certify the whole contrast.
                labels = [label.lower() for e in focused if e.get("type") == "treatment_response"
                          for label in (e.get("arms") or {})]
                represented = all(any(k.startswith(n.lower()) for k in labels) for n in names)
                expected = _consensus(arms, "log_hr_per_sd") if represented else None
                actual = _sign(levels[0]) * (-1 if benefit.group().lower() == "longer benefit" else 1)
            else:
                word, group, compound = relation.groups()
                group = (group or "tumour").lower()
                actual = 1 if (word or compound).lower() in {"higher", "up", "increased"} else -1
                if group in {"cca", "ccb"} or group.endswith("mutant"):
                    split = group in {"cca", "ccb"}
                    key = "ccA_ccB" if split else re.split("[- ]", group)[0].upper()
                    field = "ccB_minus_ccA_log2" if split else "mutant_minus_wildtype_log2"
                    if group == "cca":
                        actual *= -1
                    if re.search(r"\b(?:protein|proteomic\w*|phospho\w*)\b", clause, re.I):
                        review = "subtype RNA cannot establish a protein contrast"
                        continue
                    cohorts = set(re.findall(r"\b(tcga|cptac)\b", clause.lower()))
                    if re.search(r"\bboth\b", clause, re.I):
                        cohorts.update(("tcga", "cptac"))
                    estimates = [(k.split("_")[0], value) for e in focused
                                 if e.get("type") == "subtype_profile"
                                 for k, value in (e.get(key) or {}).items()
                                 if k.endswith("_rna") and (not cohorts or k.split("_")[0] in cohorts)]
                    if not cohorts.issubset({name for name, _ in estimates}):
                        review = "missing subtype cohort"
                        continue
                    expected = _consensus([value for _, value in estimates], field)
                elif re.search(r"\bconfirmatory\b", clause, re.I) and re.search(r"\bprotein\b", clause, re.I):
                    field = "protein_conf_log2fc"
                    if relation.start() < clause.lower().index("confirmatory"):
                        review = "discovery and confirmation contrast ambiguous"
                        continue
                    expected = _consensus([e for e in focused if e.get("type") == "confirmatory_replication"], field)
                elif (compound and re.search(r"\bTCGA\b", clause, re.I)
                      and not re.search(r"\b(?:protein|phospho|CPTAC)\b", clause, re.I)):
                    expected = _consensus([e for e in focused if e.get("type") == "tcga_de"], "log2fc")
                else:
                    continue
        if actual is not None:
            if expected is None:
                review = "missing or conflicting signed evidence"
            elif expected != actual:
                return "direction conflicts with the cited signed estimate", None
            elif risk and len(_DIRECTION.findall(clause)) == 2 and _DIRECTION.search(risk.group()):
                covered += 2
            elif len(_DIRECTION.findall(clause)) == 1:
                covered += 1
    if coverage is not None:
        coverage.append(covered)
    return None, review



_DIRECTION = re.compile(
    r"(?<![-\w])(?:higher|lower|increased|decreased|elevated|reduced|up-?regulated|down-?regulated|"
    r"overexpressed|underexpressed|up|down|gained|depleted)\b|\btumou?r-(?:up|down)\b", re.I)


def needs_review(text, evidence):
    """Route free-text directions outside the signed checks to human review, never count as detections."""
    plain = re.sub(r"\[[^\]]*\]", " ", text)
    if not _DIRECTION.search(plain):
        return None
    if any("literature" in str(e.get("type")) or e.get("type") in {
            "genetic_target", "pubmed_quote", "treatment_response", "cell_communication", "tf_activity",
            "pathway_activity", "sc_replication", "sc_tumor_vs_pt", "subtype_profile",
            "rank_context", "confirmatory_replication", "discovery_profile",
            "germline_etiology_mr", "tcga_survival", "tcga_de",
            "mendelian_randomization", "mendelian_randomization_gut"} for e in evidence):
        return "direction in contextual evidence requires independent review"
    if re.search(r"\b(?:rank\w*|track|regulon|score|literature|knockdown|knockout)\b", plain, re.I):
        return "direction outside simple expression contrast"
    return None


def evaluate(text, gene, evidence):
    """Only clear a blanket review when all direction cues have a signed check."""
    from .signed_context import compare

    coverage = []
    error, review = assess(text, gene, evidence, coverage=coverage)
    if error:
        return error, None
    plain = re.sub(r"\[[^\]]*\]", " ", text)
    total = len(_DIRECTION.findall(plain))
    covered = coverage[0]
    # Do not sum two checks for the same token. Extra checks may clear a
    # single-cue statement only, never a compound with another unresolved cue.
    for sentence in re.split(r"(?<=[.!?])\s+|\bwhile\b", plain, flags=re.I):
        if not _DIRECTION.search(sentence):
            continue
        result = compare(sentence, gene, evidence)
        if result is False:
            return "direction conflicts with cited context-specific evidence", None
        if result is True and total == 1:
            covered = 1
    if total and covered == total and not review and not re.search(
            r"\b(?:possibly|uncertain|speculative|hypothetical|might|may|could)\b", plain, re.I):
        return None, None
    return None, review or needs_review(text, evidence)
