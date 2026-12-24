"""B13-M70: recall@100 of the ccRCC outcome benchmark as a range wherever a block of tied genes straddles the cut. Writes evals/block13/m70_recall_ties_ccrcc.json.

The published figures (evals/results.json) are single draws of a random tie order; they are kept as they are, with the date of the file, next to the range.
  uv run python scripts/recall_ties.py
"""
import json
import subprocess
from datetime import date

from ccrcc import integrate, outcomes
from ccrcc.paths import ROOT


def main() -> dict:
    t = integrate.compute()
    pub = json.loads((ROOT / "evals" / "results.json").read_text(encoding="utf-8"))["outcomes"]
    when = subprocess.run(["git", "log", "-1", "--format=%cs", "--", "evals/results.json"], capture_output=True, text=True, cwd=ROOT).stdout.strip()
    ties = outcomes.tie_report(t, 100)
    redo = outcomes.run(t)
    rows, same = {}, True
    for key, rankings in ties.items():
        rows[key] = {}
        for label, r in rankings.items():
            p = pub[key].get(label)
            now = redo[key].get(label)
            published = None if p is None else {"recall_at_100": p["recall_at_100"], "found": round(p["recall_at_100"] * p["n_gold"]), "n_gold": p["n_gold"]}
            reproduced = None if now is None or p is None else now["recall_at_100"] == p["recall_at_100"]
            same = same and (reproduced in (True, None))
            rows[key][label] = {**r, "published_single_draw": published, "published_reproduced_now": reproduced,
                                "published_inside_the_range": None if published is None or r["recall_min"] is None else bool(r["gold_found_min"] <= published["found"] <= r["gold_found_max"])}
    straddle = [(k, l) for k, v in rows.items() for l, r in v.items() if r.get("tie_straddles_the_cut")]
    out = {"milestone": "B13-M70", "date": date.today().isoformat(), "published_file": "evals/results.json", "published_file_last_commit_date": when,
           "reading": "where a tie block straddles the cut the published recall@100 is one draw out of a range; the expected value and the 95 % interval assume a uniform random order of the tied genes, "
                      "and the minimum and maximum are the least and most favourable orders",
           "n_predicted_tractable": int((t["c_tractability_predicted"] > 0).sum()), "published_figures_reproduced_by_the_current_code": bool(same),
           "rankings_with_a_tie_at_the_cut": [f"{k}: {l}" for k, l in straddle], "clinical_targets_k100": rows["clinical_targets"], "temporal_holdout_k100": rows["temporal_holdout"],
           "clearcode34_k100": rows["clearcode34"]}
    (ROOT / "evals" / "block13" / "m70_recall_ties_ccrcc.json").write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8", newline="\n")
    return out


if __name__ == "__main__":
    r = main()
    print("published figures reproduced by the current code:", r["published_figures_reproduced_by_the_current_code"], "| n_predicted_tractable:", r["n_predicted_tractable"])
    print("rankings with a tie straddling the cut:", len(r["rankings_with_a_tie_at_the_cut"]))
    for key in ("clinical_targets_k100", "temporal_holdout_k100", "clearcode34_k100"):
        print("==", key)
        for label, x in r[key].items():
            pub = x["published_single_draw"]
            print(f"  {label[:58]:58} published {pub['found'] if pub else '-'}/{x['n_gold']} | range {x['gold_found_min']}-{x['gold_found_max']} | expected {x['recall_expected']} [{x['recall_p025']}-{x['recall_p975']}] | tie {x['tied_genes_at_the_cut']} straddles={x['tie_straddles_the_cut']}")
