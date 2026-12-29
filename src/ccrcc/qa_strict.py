"""Score canonical JSON claims against the local, versioned key. Never infer claims from prose."""
import argparse
import hashlib
import json
import math
from pathlib import Path

import yaml


def _unique(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError(f"duplicate JSON key: {key}")
        result[key] = value
    return result


def compare(claim, reference):
    """Require one complete, unambiguous assertion. No arbitrary commentary."""
    if claim is None:
        return "abstain_review"
    if not isinstance(claim, dict):
        return "incorrect"
    expected = dict(reference)
    expected.pop("subject_aliases", None)
    tol = expected.pop("tol", 0)
    entities = expected.pop("entities", None)
    if entities is not None:
        if claim.get("entity") not in entities:
            return "incorrect"
        expected["entity"] = claim["entity"]
    if "allowed_statuses" in expected:
        expected.pop("allowed_statuses")
        expected["status"] = "not_measured"
    if set(expected) != set(claim):
        return "incorrect"
    for field, value in expected.items():
        actual = claim[field]
        if field == "value":
            if type(actual) not in (int, float) or abs(actual) > 1e12 or not math.isfinite(actual):
                return "incorrect"
            if expected.get("metric") == "count" and type(actual) is not int:
                return "incorrect"
            if expected.get("metric") == "fraction" and not 0 <= actual <= 1:
                return "incorrect"
            if not math.isclose(actual, value, rel_tol=0, abs_tol=tol):
                return "incorrect"
        elif type(actual) is not type(value) or actual != value:
            return "incorrect"
    return "correct"


def score(path):
    key = Path(__file__).resolve().parents[2] / "evals/qa_v3.yaml"
    data = key.read_bytes()
    spec = yaml.safe_load(data.decode("utf8"))
    digest = hashlib.sha256(data.replace(b"\r\n", b"\n")).hexdigest()
    raw = Path(path).read_bytes()
    answers = json.loads(raw.decode("utf8"), object_pairs_hook=_unique)
    if not isinstance(answers, dict) or set(answers) != {"snapshot", "claims"}:
        raise ValueError("expected snapshot and claims")
    if answers["snapshot"] != spec["snapshot"]:
        raise ValueError("snapshot mismatch")
    claims = answers["claims"]
    ids = {q["id"] for q in spec["questions"]}
    if not isinstance(claims, dict) or set(claims) - ids:
        raise ValueError("unknown question or invalid claims")
    verdicts = {q["id"]: compare(claims.get(q["id"]), q["expected_claim"]) for q in spec["questions"]}
    return dict(grader="canonical_json_v1", snapshot=spec["snapshot"], spec_sha256_lf=digest,
                answers_sha256=hashlib.sha256(raw).hexdigest(), verdicts=verdicts, total=len(verdicts),
                **{v: list(verdicts.values()).count(v) for v in ("correct", "incorrect", "abstain_review")})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("answers", type=Path)
    print(json.dumps(score(parser.parse_args().answers), indent=2))
