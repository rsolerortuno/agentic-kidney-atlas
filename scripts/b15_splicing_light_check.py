"""B15: the splicing rule moves nothing but the text of the genetics light (rule 3 of the B15 pre-registration in evals/history.md).

usage: python scripts/b15_splicing_light_check.py BEFORE_DIR
BEFORE_DIR holds copies of the tables built by the code of commit df2b418 (before B15): lists_{first,known,repurposing,clinical,genetic}.parquet and lists_pool.json.
The script compares them with data/processed, writes evals/block13/b15_splicing_light_ccrcc.json and exits with 1 when the rule is broken: every column other than
`criteria` identical (scores, ranks, groups, stability), the decision pool identical, every text identical except the genetics light, and the only colour change allowed
amber to grey in the genetics light of a gene whose only tested layers are splicing (both score 0). In the genetics-first list only the `direction` of the rows whose
layer is splicing may differ.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
PROCESSED = ROOT / "data" / "processed"
OUT = ROOT / "evals" / "block13" / "b15_splicing_light_ccrcc.json"
LISTS = ("first", "known", "repurposing")
SPLICING = ("kidney_tissue_sqtl", "kidney_tissue_tuqtl")
BEFORE_COMMIT = "df2b418"


def _col(s: pd.Series) -> list[str]:
    return [json.dumps(v, default=str, sort_keys=True) for v in s.tolist()]


def only_splicing_genes() -> set[str]:
    frames = [pd.read_parquet(f, columns=["gene", "layer"]) for f in sorted(PROCESSED.glob("germline_mr_*.parquet")) if not f.stem.endswith("_instruments")]
    t = pd.concat(frames)
    return set(t.groupby("gene").layer.agg(lambda s: set(s) <= set(SPLICING)).loc[lambda s: s].index)


def compare(before: Path) -> dict:
    out, broken, allowed = {"before_commit": BEFORE_COMMIT, "lists": {}}, [], only_splicing_genes()
    for k in LISTS + ("clinical",):
        a, b = pd.read_parquet(before / f"lists_{k}.parquet"), pd.read_parquet(PROCESSED / f"lists_{k}.parquet")
        e = {"rows": int(len(b))}
        if list(a.columns) != list(b.columns) or a.gene.tolist() != b.gene.tolist():
            broken.append(f"lists_{k}: columns or gene order differ")
            out["lists"][k] = e
            continue
        other = [c for c in a.columns if c != "criteria" and _col(a[c]) != _col(b[c])]
        e["columns_other_than_criteria_that_differ"] = other
        if other:
            broken.append(f"lists_{k}: {other} differ")
        colour, text_outside, note, texts = [], [], [], 0
        if "criteria" in a.columns:
            for g, ca, cb in zip(a.gene, a.criteria, b.criteria):
                ca, cb = json.loads(ca), json.loads(cb)
                for c in ca:
                    if ca[c][0] != cb[c][0]:
                        colour.append({"gene": g, "light": c, "before": ca[c][0], "after": cb[c][0], "allowed": c == "genetics" and (ca[c][0], cb[c][0]) == ("amber", "grey") and g in allowed})
                    if ca[c][1] != cb[c][1]:
                        texts += c == "genetics"
                        if c != "genetics":
                            text_outside.append((g, c))
                        elif "splicing estimate" in cb[c][1]:
                            note.append({"gene": g, "colour": cb[c][0], "text": cb[c][1]})
        e.update(colour_changes=colour, genetics_texts_changed=texts, text_changes_outside_genetics=text_outside, genes_with_a_splicing_sentence=note)
        if any(not c["allowed"] for c in colour):
            broken.append(f"lists_{k}: a colour changed outside the allowed amber-to-grey of a gene tested only in splicing")
        if text_outside:
            broken.append(f"lists_{k}: texts changed outside the genetics light")
        out["lists"][k] = e
    a, b = pd.read_parquet(before / "lists_genetic.parquet"), pd.read_parquet(PROCESSED / "lists_genetic.parquet")
    e = {"rows": int(len(b))}
    if list(a.columns) != list(b.columns) or a.gene.tolist() != b.gene.tolist():
        broken.append("lists_genetic: columns or gene order differ")
    else:
        other = [c for c in a.columns if c != "direction" and _col(a[c]) != _col(b[c])]
        diff = a.direction.ne(b.direction)
        e["columns_other_than_direction_that_differ"] = other
        e["direction_changed_rows"] = int(diff.sum())
        e["direction_changed_only_on_splicing_rows"] = bool(b.layer[diff].isin(SPLICING).all())
        e["splicing_rows_by_layer"] = {k: int(v) for k, v in b.layer[b.layer.isin(SPLICING)].value_counts().items()}
        if other or not e["direction_changed_only_on_splicing_rows"] or int(diff.sum()) != int(b.layer.isin(SPLICING).sum()):
            broken.append("lists_genetic: something other than the direction of the splicing rows differs")
    out["lists"]["genetic"] = e
    same_pool = json.loads((before / "lists_pool.json").read_text(encoding="utf-8")) == json.loads((PROCESSED / "lists_pool.json").read_text(encoding="utf-8"))
    out["decision_pool_identical"] = same_pool
    if not same_pool:
        broken.append("the decision pool differs")
    out["rule_holds"], out["broken"] = not broken, broken
    return out


if __name__ == "__main__":
    res = compare(Path(sys.argv[1]))
    OUT.write_text(json.dumps(res, indent=1, ensure_ascii=False) + "\n", encoding="utf-8", newline="\n")
    print(json.dumps({"rule_holds": res["rule_holds"], "broken": res["broken"], "decision_pool_identical": res["decision_pool_identical"],
                      "colour_changes": {k: v.get("colour_changes") for k, v in res["lists"].items() if v.get("colour_changes")},
                      "genes_with_a_splicing_sentence": {k: [x["gene"] for x in v.get("genes_with_a_splicing_sentence", [])] for k, v in res["lists"].items()}}, indent=1))
    sys.exit(0 if res["rule_holds"] else 1)
