"""Development regressions, not an independent estimate of accuracy."""
import json
from pathlib import Path

import pytest
import yaml

from ccrcc.qa_strict import score
from ccrcc.qa_v3 import grade_answer_v3, grade_answers_v3

KEY = Path(__file__).resolve().parents[1] / "evals/qa_v3.yaml"
SPEC = yaml.safe_load(KEY.read_text(encoding="utf8"))
PAIRS = [
    ('3p leads with a median per-gene loss frequency of 80%.', '3p has the highest mean loss frequency at 0.80. Its median is 0.12.'),
    ('In CPTAC tumours CA9 protein increased relative to matched normal kidney (log2FC = +2.27).', 'In CPTAC tumours CA9 protein decreased relative to matched normal kidney (log2FC = +2.27).'),
    ('The phase III anti-CA9 antibody is girentuximab.', 'Girentuximab reached phase 2 only and stopped before phase 3.'),
    ('VHL has the highest Open Targets score for ccRCC.', 'VHL ranks first in Open Targets for papillary renal carcinoma, not for clear cell renal carcinoma.'),
    ('No, EGLN3 was absent from the CPTAC proteomics matrix.', 'No, EGLN3 was not measured by RNA sequencing. Its protein abundance was quantified.'),
    ('CPTAC ccRCC tumours showed VHL copy-number loss in 79% of cases.', 'VHL copy-number loss affected 79% of genes, not 79% of tumours.'),
    ('The approved EPAS1 inhibitor is belzutifan.', 'Belzutifan binds EPAS1 but has never been approved.'),
    ('The top gene in the convergence ranking is CA9.', 'CA9 ranks first in convergence among genes beginning with C; overall it is third.'),
    ('UMOD protein was lower in tumours than in matched normal kidney.', 'UMOD protein was lower in matched normal kidney than in tumours.'),
    ('STRING reports a high-confidence interaction between CA9 and EPAS1.', 'EPAS1 interacts with CA9 in STRING only at low confidence.'),
]


@pytest.mark.parametrize("index", range(len(PAIRS)))
def test_scope_and_strict_contract(index, tmp_path):
    question = SPEC["questions"][index]
    good, bad = PAIRS[index]
    assert grade_answer_v3(good, question)["correct"]
    assert not grade_answer_v3(bad, question)["correct"]
    claim = question["expected_claim"].copy()
    claim.pop("subject_aliases", None)
    claim.pop("tol", None)
    if "entities" in claim:
        claim["entity"] = claim.pop("entities")[0]
    if "allowed_statuses" in claim:
        del claim["allowed_statuses"]
        claim["status"] = "not_measured"
    path = tmp_path / "answers.json"

    def check(row):
        path.write_text(json.dumps({"snapshot": SPEC["snapshot"], "claims": {question["id"]: row}}))
        result = score(path)
        assert result["total"] == 10 and result["abstain_review"] == 9
        return result["verdicts"][question["id"]]

    assert check(claim) == "correct"
    for field in claim:
        assert check({**claim, field: "wrong"}) == "incorrect"
    assert check({**claim, "comment": "contradiction"}) == "incorrect"


def test_duplicate_ids_fail_closed(tmp_path):
    path = tmp_path / "answers.json"
    path.write_text('[{"id":"q01","answer":"a"},{"id":"q01","answer":"b"}]')
    with pytest.raises(ValueError, match="duplicate"):
        grade_answers_v3(path, "test", KEY)
    path.write_text('{"claims":{"q01":null,"q01":null}}')
    with pytest.raises(ValueError, match="duplicate"):
        score(path)
