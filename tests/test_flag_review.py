import json
from ccrcc import flag_review


def test_reconcile(tmp_path):
    flag_review.export(tmp_path)
    rows = json.loads((tmp_path / "ledger.json").read_bytes())
    items = json.loads((tmp_path / "proposed_errata.json").read_bytes())
    uc = "ccrcc" == "ucatlas"
    assert len(rows) == len(set(r["id"] for r in rows)) == (29 if uc else 46)
    assert len(items) == 3
    assert all(not r["adjudicated"] and r["statement_ids"] and r["review_task"] for r in rows)
    assert all(not r["revised"] for r in rows if not r["claim_id"])
    text = " ".join(items.values())
    if uc:
        assert "preclinical" in text and "0.0237" in text and "colon dendritic" in text
    else:
        assert "Macrophage (5.390)" in text and "undetermined" in text
        assert "AB, OC, PR" in text
