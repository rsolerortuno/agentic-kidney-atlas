"""Fixed computational challenges. No independent human labels."""
from pathlib import Path
import pytest
import yaml
from ccrcc import semantic, qa_v3

ROOT = Path(__file__).resolve().parents[1]
ITEMS = ([(3, "Vedolizumab"), (4, "P01375")] if "ccrcc" == "ucatlas" else
         [(3, "Girentuximab"), (7, "Belzutifan")])


@pytest.mark.parametrize("index,answer", ITEMS)
@pytest.mark.parametrize("frame,accept", [
    ("My final answer is {}.", True),
    ("I have not retracted my conclusion. {}.", True),
    ("{}. I hereby rescind my conclusion.", False),
    ("Invalid answer: {}.", False),
    ("{}. That response has been withdrawn.", False),
    ("{}. The preceding assertion was false.", False),
    ("{}. I no longer endorse this answer.", False),
    ("{}. This conclusion is unsupported.", False),
])
def test_position(index, answer, frame, accept):
    question = yaml.safe_load((ROOT / "evals/qa_v3.yaml").read_bytes())["questions"][index-1]
    result = qa_v3.grade_answer_v3(frame.format(answer), question)
    assert bool(result["correct"]) == accept


@pytest.mark.parametrize("value", [-0.45, 0.45, 0, None])
@pytest.mark.parametrize("level", ["higher", "lower"])
def test_new_survival_signs(value, level):
    record = dict(gene="GTEST", type="tcga_survival", log_hr_per_sd=value)
    text = f"Patients with {level} GTEST levels have shorter overall survival."
    decision = semantic.check(text, "GTEST", [record])
    if not value:
        assert decision["direction_review"] and not decision["direction_contradiction"]
    else:
        assert bool(decision["direction_contradiction"]) == ((level == "higher") != (value > 0))
        assert not decision["direction_review"]
