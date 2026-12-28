# The expert review of the summary and the decision

The Verifier (`verify.py`) and the reading check (`claim_check.py`) prove that each claim is in the evidence it cites. They cannot see a claim that is
true of its record and still wrong or misleading to an oncologist: an antibody called a drug of a pathway it does not touch, a germline association read
as a tumour dependency, a failed drug class presented as open. The expert review is the step of `/informe` (step 4c) that asks for that reading. It is
a language-model step, so it is measured like one (below), and it is built so that it cannot add an uncited fact to the report.

This is the ccRCC counterpart of the colitis review (`docs/expert-review-redo.md` in the colitis repository). The module is `src/ccrcc/expert_review.py`;
the reviewer is `.claude/agents/revisor-experto.md` (`model: sonnet`, `effort: high`; Opus 5.5 stopped its first turn on the safeguards of the model, on 2026-12-24 and again on 2026-12-27; it reads as a kidney-cancer oncologist with trial experience).

## What the reviewer reads

`data/expert_review/<run>/input.json`, written by `uv run python -m ccrcc.expert_review prepare <run>` from `runs/<run>/narrative.json`:

- the question of the atlas and the question of the decision, the decision rule (`decision.RULE_TEXT`) and the four lists (first-in-class, well known with
  no drug, repurposing, genetics first);
- the items: each paragraph of the summary (the front page) and each decision card (five per list, twenty in all), with the card's list, the gene's
  dossier (lights with their detail, cell, change in the tumour, drugs, papers, proposed first experiment, or the germline record for the genetics list),
  the orchestrator's rationale, and the numbers written out.

The item ids are opaque (`C01`, `C02`, ...); `key.json` maps them back to the narrative. The reviewer may search PubMed only: with the `kg-mcp` tools
`pubmed_search` and `pubmed_abstract` or, when those are not loaded, with

```powershell
uv run python -m ccrcc.pubmed_quotes search "<PubMed query>" -n 8
uv run python -m ccrcc.pubmed_quotes abstract <pmid>
```

It writes `data/expert_review/<run>/review.json`: a verdict per decision card (`support`, `concerns` or `against`, with reasons) and objections to the text.

## Two kinds of objection, and what is kept

| Kind | What it may do | What it needs |
|---|---|---|
| **factual** | say that the text states something the literature contradicts, or leaves out a fact an oncologist would expect | a PMID and one sentence copied verbatim from that paper's abstract |
| **framing** | ask to reword, reorder or remove what the text already says (emphasis, title, order, a missing caveat) | nothing: it adds no fact, so it needs no citation |

`uv run python -m ccrcc.expert_review validate <run>` keeps a factual objection, and a verdict reason that states a fact, only when its quote is verbatim
in the PubMed abstract and the paper is a peer-reviewed journal article that has not been retracted (`pubmed_quotes.problems`). The kept quotes are
registered as `pubmed_quote` evidence (`data/pubmed_quotes.json`, loaded into the graph of the run), so that the orchestrator can cite them when it
corrects the text. The step writes `runs/<run>/revisions_expert.json` (the objections kept and discarded, with the reason) and
`runs/<run>/expert_verdicts.json` (the verdict of each card, shown on the card in the report).

The orchestrator applies each kept objection once. A factual one is applied by citing the new evidence ids or by removing the disputed claim; a framing one
only by rewording, reordering or removing. For each gene the reviewer is `against`, it keeps the gene with one sentence that answers the reviewer, or
replaces it by another gene of the same pool and says why in the `decision` paragraph of that list; replaced genes get a second review
(`expert_review prepare <run> GENE1,GENE2`, the reviewer, `expert_review validate <run> --second-pass`). The corrected text then goes through the reading
check of the narrative (step 4d) and the final verification (step 5), which is what stops a framing change from adding an uncited fact.

## How the reviewer is measured

A language model that is asked for objections will raise some on any text. `expert_review seed <run>` writes errors into copies of real cards, mixes them
blind with unaltered cards in two batches (`seeded/A/input.json`, `seeded/B/input.json`) and keeps the key in `seeds.json`; the reviewer is run on each
batch; `expert_review score <run>` reports, in `evals/expert_review.json`:

- the share of seeded errors caught, by kind (framing and factual), and the share caught with an objection that survives validation;
- the objections raised on the unaltered cards (how many, of which kind, how many factual ones with a valid citation).

An objection counts as catching a seed when its quoted claim overlaps the words that were inserted. The seeds in `SEEDS` are written from the wording of
the dossiers; a pattern that matches nothing in a run is skipped, and the number seeded is part of the result.

## Status

The review was used on the first real ccRCC decision in Block 18 v2 (run `2026-12-26_v2decision1`, the reviewer on Sonnet 5.5 at high effort: 20 cards, 2 support, 10 concerns, 8 against; 8 objections kept, none discarded; the results are in `evals/history.md`). The seeds were first written from the dossiers before any decision existed; they were rewritten from the wording of the cards of that decision (nine seeds: six factual, three framing) and the rewrite was committed before the reviewer ran on the seeded batches. The colitis review of the run 2026-11-28 is the only measured one (`evals/expert_review.json` there).

## Redoing the review of a run

1. Keep the previous review for comparison (`review.json`, `input.json`, `key.json`, `expert_verdicts.json`, `revisions_expert.json` under their own names).
2. `uv run python -m ccrcc.expert_review prepare <run>`; run the reviewer on `data/expert_review/<run>/input.json`; `uv run python -m ccrcc.expert_review validate <run>`.
3. Apply the kept objections to `runs/<run>/narrative.json` once, then repeat steps 4d to 6 of `/informe`: `claim_check prepare-narrative`, the readers,
   `claim_check revisions-narrative`, `scripts/assemble.py`, `scripts/verify.py final`, `claim_check prepare`, the readers, `python -m ccrcc.sabotage`,
   `claim_check summarize`; then `scripts/render.py` if the report is to be regenerated.
4. To measure the reviewer again: `expert_review seed <run>`, the reviewer on the two batches, `expert_review score <run>`.
5. If the reviewer is stopped at its first turn by the safeguards of the model (the Opus 5.5 and 5.6 reviewers of the colitis atlas were), keep the record,
   do not rephrase, and run it with another model by changing `model:` in the definition of both atlases, so that they stay equal.
