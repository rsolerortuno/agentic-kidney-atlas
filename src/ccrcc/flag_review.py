"""Reconcile archived flags without rewriting any historical finding."""
import json
from pathlib import Path
from . import provenance, verify, sabotage

ROOT = Path(__file__).resolve().parents[2]
RUN = "2026-12-26_v2decision1" + ("c" if __package__ == "ucatlas" else "")


def replacement(e):
    gene = e.get("gene") or e.get("subject_text")
    if gene == "CFB" and e["significant_by_authors"] is False:
        return (f"CFB protein log2 ratio {e['log2_ratio']:+g}, atlas adjusted p={e['padj']}. "
                "The source authors did not classify it as significant.")
    if gene == "MMP10" and "preclinical ulcerative colitis compared with controls" in e["sentence"]:
        return f"PMID {e['pmid']} reports higher MMP10 in preclinical ulcerative colitis versus controls."
    if gene == "CEBPB":
        return f"The predicted context for CEBPB is {e['context']}."
    if gene == "CD74":
        top = sorted(e["groups"], key=lambda g: -g["mean_lognorm"])[:4]
        return "Top four tumor groups by CD74 mean log-normalized expression: " + ", ".join(
            f"{g['cell_group']} ({g['mean_lognorm']:.3f})" for g in top) + "."
    if gene == "COL23A1":
        return (f"The reported COL23A1 cavity {e['cavity']} ranks {e['rank']} "
                f"with volume {e['volume_a3']} Å³. The total cavity count is undetermined.")
    if gene == "CD70":
        return "CD70 recorded tractability codes: " + ", ".join(e["tractable_modalities"]) + "."
    return None


def reconcile():
    run = ROOT / "runs" / RUN
    rows = json.loads((ROOT / "evals/flag_actions.json").read_bytes())
    reader = json.loads((ROOT / f"evals/block13/{RUN}_claim_check.json").read_bytes())
    statements = dict(verify._statements(json.loads((run / "findings.json").read_bytes())))
    store = provenance.run_store(run)
    flags = {(loc, f["claim"]): f for loc, group in reader["flagged"].items() for f in group}
    if reader["run"] != RUN or len(flags) != sum(map(len, reader["flagged"].values())):
        raise ValueError("Flag identity changed")
    for row in rows:
        loc = row["location"]
        flag = flags.pop((loc, row["claim"]))
        s = statements[loc]
        ids = s["evidence_ids"]
        evidence = {e["evidence_id"]: e for e in store.get_evidence(ids)}
        ref = flag.get("evidence_id")
        if not ids or set(ids) != set(evidence) or (ref and ref not in ids):
            raise ValueError(loc)
        change = replacement(evidence[ref]) if ref else None
        row.update(source_text=s[sabotage._text_key(s)], statement_ids=ids,
                   claim_id=ref, reader_label=flag["verdict"], revised=change,
                   action="narrow" if change else "withhold", adjudicated=False)
    if flags:
        raise ValueError("Missing dispositions")
    return rows


def export(directory):
    directory.mkdir(parents=True, exist_ok=True)
    rows = reconcile()
    # This is an erratum, never a re-publication of the unreviewed narrative.
    items = {r["claim_id"]: r["revised"] for r in rows if r["revised"]}
    for name, value in [("ledger", rows), ("proposed_errata", items)]:
        with (directory / f"{name}.json").open("x", encoding="utf8") as f:
            json.dump(value, f, ensure_ascii=False, allow_nan=False, indent=2)


if __name__ == "__main__":
    import sys
    export(Path(sys.argv[1]))
