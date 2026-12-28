"""The result file of the literature classifier of the ccRCC target lists (Block 18 v2, L1): the measures that the pre-registration lists, read from the files that retrieve, the classifier calls,
validate and summarize left, and from the displacement and the test-retest of the module. Run it once the three sets are classified and validated.

  uv run python scripts/list_literature_report.py --out evals/block13/b18v2_list_literature_ccrcc.json --preregistered "evals/history.md, commit <sha>"
"""
from __future__ import annotations

import argparse
import json
from datetime import date
from pathlib import Path

import pandas as pd

from ccrcc import shortlist_literature as S
from ccrcc.paths import PROCESSED, ROOT


def one_set(which: str) -> dict:
    cfg = S.SETS[which]
    rec = pd.read_parquet(cfg["dir"] / "records.parquet")
    papers = pd.read_parquet(PROCESSED / f"{cfg['out']}_papers.parquet")
    summ = pd.read_parquet(PROCESSED / f"{cfg['out']}.parquet")
    rejected = json.loads((PROCESSED / f"{cfg['out']}_rejected.json").read_text(encoding="utf-8"))
    log_p = cfg["dir"] / "classified" / "_calls.jsonl"
    calls = [json.loads(l) for l in log_p.read_text(encoding="utf-8").splitlines() if l.strip()] if log_p.exists() else []
    about = papers[papers.kind != "not_about_gene"]
    func = about[about.kind == "functional"]
    return {"genes": len(summ), "records_retrieved": len(rec), "records_readable": int((rec.gene_in_abstract | (rec.fulltext_sentences.map(len) > 0)).sum()),
            "genes_with_a_record": int(rec.gene.nunique()), "lines_kept": len(papers), "lines_rejected": len(rejected),
            "rejected_by_reason": pd.Series([x["reason"] for x in rejected]).value_counts().to_dict() if rejected else {},
            "papers_about_the_gene": len(about), "by_kind": about.kind.value_counts().to_dict(), "by_direction_of_functional_studies": func.direction.value_counts().to_dict(),
            "lights": summ.light.value_counts().to_dict(), "genes_with_a_functional_study": int((summ.functional > 0).sum()),
            "genes_green": summ.gene[summ.light == "green"].tolist(), "genes_red": summ.gene[summ.light == "red"].tolist(),
            "calls": len(calls), "calls_without_output": sum(1 for c in calls if not c.get("output_exists")), "cost_usd": round(sum(c.get("cost_usd") or 0 for c in calls), 2),
            "minutes": round(sum(c.get("minutes") or 0 for c in calls), 1)}


def light_cross_table(which: str) -> dict:
    """The count light of B14 (rows) against the classified light (columns), over the genes of the set."""
    t = pd.read_parquet(PROCESSED / f"{S.SETS[which]['table']}.parquet")
    count = {r.gene: json.loads(r.criteria)["literature"][0] for r in t.itertuples()}
    cls = pd.read_parquet(PROCESSED / f"{S.SETS[which]['out']}.parquet").set_index("gene").light.to_dict()
    ct = pd.crosstab(pd.Series(count, name="count_light"), pd.Series(cls, name="classified_light"))
    return {r: {c: int(v) for c, v in row.items()} for r, row in ct.to_dict("index").items()}


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--out", type=Path, default=ROOT / "evals" / "block13" / "b18v2_list_literature_ccrcc.json")
    ap.add_argument("--preregistered", required=True)
    a = ap.parse_args(argv)
    res = {"milestone": "B18v2-L1", "date": date.today().isoformat(), "atlas": "ccrcc", "preregistered_in": a.preregistered,
           "sets": {w: one_set(w) for w in S.SETS}, "light_cross_table": {w: light_cross_table(w) for w in S.SETS}, "displacement": S.displacement()}
    if (S.DIR / "retest" / "sample.json").exists() and (S.DIR / "retest" / "classified").exists():
        res["retest"] = S.retest_score()
    res["total_cost_usd"] = round(sum(s["cost_usd"] for s in res["sets"].values()), 2)
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(res, indent=1, ensure_ascii=False) + "\n", encoding="utf-8", newline="\n")
    print(json.dumps({w: {k: s[k] for k in ("genes", "records_retrieved", "lines_kept", "lights")} for w, s in res["sets"].items()}, default=str))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
