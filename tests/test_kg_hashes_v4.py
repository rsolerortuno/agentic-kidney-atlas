"""B13-M70: the recorded graph hashes keep the v3 hash next to the v4 one, and what was added is what the loaders report."""
import json

from ccrcc.paths import ROOT

R = json.loads((ROOT / "evals" / "block13" / "m70_kg_hashes_ccrcc.json").read_text(encoding="utf-8"))


def test_the_v3_hash_is_the_published_one_and_differs_from_v4():
    assert R["v3"]["sha256"] == "70AA58EE91E25ACA76239954743757BBA33020AC3A66C2233EE0BB6F2FD29977"
    assert R["v4"]["sha256"] != R["v3"]["sha256"] and len(R["v4"]["sha256"]) == 64


def test_every_loaded_record_is_one_new_evidence_and_claims_include_the_gene_links_of_tf_and_communication():
    n = sum(R["loaders"].values())
    assert sum(R["evidence_added_by_type"].values()) == n
    # one claim per evidence, plus the links of a TF activity to its gene and of a communication to its ligand and receptor genes
    assert R["claims_added"] == R["v4"]["claims"] - R["v3"]["claims"] and R["claims_added"] >= n
