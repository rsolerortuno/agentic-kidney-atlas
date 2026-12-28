---
description: Orchestrate the ccRCC multi-agent analysis (6 subagents + deterministic integration + verification) and render the HTML report.
---

You are the orchestrator of the ccRCC GraphRAG analysis. Question:
"What are the candidate therapeutic targets and biomarkers in ccRCC with the strongest convergent evidence?"

The atlas answers it through lists, each answering a sub-question (first-in-class, well known with no drug,
repurposing, genetics first, in clinical validation), and ends in your decision, which answers the sub-question
"From the four lists of targets with no drug tested or approved in ccRCC, which should be tested first?" (the fifth
list, in clinical validation, is reference, not part of the decision)

Follow these steps exactly. All numbers come from tools/scripts; you never compute or invent values.

1. Run `uv run python scripts/integrate.py`. It prints the run directory path (`runs/<date>/convergence.json`).
   Call that directory RUN below. It also records RUN in `runs/.current`, so the later scripts use RUN by default even
   if a step is repeated on another day. Never run this script again in the same analysis: it deletes the agent files.
   Then run `uv run python -m ccrcc.decision <RUN date>`: it writes `RUN/decision_pool.json`, the candidates of the
   decision (group A of each list of targets with no therapy in ccRCC) with a dossier per gene.

2. Launch the six subagents **in parallel** (one message, six Agent/Task calls), each with this prompt
   (replace RUN with the absolute path):
   - `omics-agent`: "Question: <question>. Decision pool: RUN/decision_pool.json. Write your output to RUN/agent_omics.json."
   - `literature-agent`: "Question: <question>. Decision pool: RUN/decision_pool.json. Write your output to RUN/agent_literature.json."
   - `external-agent`: "Question: <question>. Decision pool: RUN/decision_pool.json. Write your output to RUN/agent_external.json."
   - `cell-agent`: "Question: <question>. Decision pool: RUN/decision_pool.json. Write your output to RUN/agent_cells.json."
   - `pathway-agent`: "Question: <question>. Decision pool: RUN/decision_pool.json. Write your output to RUN/agent_pathways.json."
   - `applied-agent`: "Question: <question>. Decision pool: RUN/decision_pool.json. Write your output to RUN/agent_applied.json."

3. Run `uv run python scripts/verify.py agents`. It removes evidence ids that do not exist or are not linked to
   the gene and drops unsupported findings, writing `*.verified.json`.
   It also removes, and records in `duplicates_removed`, the plain copy of a number that stands right before its own annotation (a format slip: the annotation is still checked).

3b. Reading check of the agents (revision loop). Run `uv run python -m ccrcc.claim_check prepare-agents <RUN date>`.
   It writes batches of the verified findings with their cited records to `data/claim_check/<RUN date>/agents/batches/`
   and prints them. Launch `claim-reader` agents in parallel (one per two or three batches; prompt: "Process
   <input> -> <output>" with the outputs in `data/claim_check/<RUN date>/agents/read/`, same file names). Then run
   `uv run python -m ccrcc.claim_check revisions <RUN date>`: it writes `RUN/revisions_<agent>.json` with each
   finding's claims that are contradicted or not in the cited evidence. For each agent with revisions, resume that
   specialist (SendMessage to it, or a new Agent call of the same type if it cannot be resumed) with: "The reading
   check found claims of your findings that the cited records do not support: RUN/revisions_<agent>.json. For each,
   cite the record that supports it (see 'Every claim needs its own record' in your instructions), correct it, or
   remove it. Rewrite RUN/agent_<name>.json." Then re-run step 3. Do this loop twice: the second time run `prepare-agents` and the readers again on the rewritten findings, and resume only the agents that still have claims to fix.

3c. Repair of the dropped findings. `RUN/dropped_first_pass.json` keeps what step 3 dropped at its first pass (written once, by the first `revisions`). If, after 3b,
   `RUN/verification_agents.json` still lists dropped findings, run `uv run python -m ccrcc.claim_check revisions <RUN date>` again (it needs no reader): each
   `RUN/revisions_<agent>.json` lists them under `dropped_by_verifier`, with `how_to_fix`. Resume each such specialist (SendMessage to it, or a new Agent call of the same type)
   with: "The checks dropped these findings of yours: RUN/revisions_<agent>.json, `dropped_by_verifier`. Each has `how_to_fix`: rewrite the finding as it says, or remove it.
   Rewrite RUN/agent_<name>.json keeping every other finding unchanged." Then re-run step 3. Once. What is still dropped stays counted as unsupported in `verify.py final`, as before.

4. Read `RUN/convergence.json` (top 25) and the six `RUN/agent_*.verified.json` files. Integrate them: where do
   omics, literature and external knowledge converge, where do they disagree, which candidates are targets vs.
   biomarkers vs. mechanism. Then write `RUN/narrative.json`:

   ```json
   {"summary":  [{"text": "...", "evidence_ids": ["..."]}],
    "sections": {"omics": [...], "literature": [...], "external": [...], "cells": [...], "pathways": [...], "spatial": [...], "structure": [...], "discovery": [...], "validation": [...], "robustness": [...], "treatment": [...], "subtypes": [...], "adc": [...], "immune": [...], "integration": [...], "decision": [...]},
    "targets":  [{"gene": "CA9", "list": "first|known|repurposing|genetic", "category": "target|biomarker|target_and_biomarker",
                  "rationale": "...", "evidence_ids": ["..."]}],
    "limitations": [{"text": "..."}]}
   ```
   - `cells`, `spatial` and `structure` come from `agent_cells.verified.json`: which cell type expresses each
     candidate (tumor-intrinsic vs stromal / immune), what surrounds it in situ, and which candidates have a
     computationally detected cavity in a predicted monomer. Say explicitly when a bulk-omics candidate is not tumor-intrinsic, and
     present structural-context scores as descriptive heuristics, never as evidence of a degron or degrader. Use only curated experimental degron/ternary references and distinguish their original protein, ligase and compound from candidate-specific evidence.
   - `pathways` (1–2 paragraphs) from the pathway findings of `agent_pathways.verified.json`: the pathways and transcription factors more or less
     active in the tumour in both cohorts (say "in one of the two" when it is one; hypoxia, HIF1A, EPAS1 and the VEGF
     pathway are the known axis and passed their pre-registered controls) and the cell-cell circuits with sender, ligand,
     receptor and receiver, separating axes that are already drugged (VEGF, mTOR, HIF-2 alpha) from untargeted ones. The
     communication layer failed its pre-registered control: present circuits as hypotheses; co-expression is not proof of
     signalling.
   - `external` (1–2 paragraphs) from `agent_external.verified.json`: separate approved ccRCC drug targets from tractable but untested genes, and say
     what germline Mendelian randomisation shows (the risk of developing ccRCC, not the state of the tumour: leads, because
     its plasma control was not met), and what the mouse kidney phenotypes show.
   - `discovery` (2–4 paragraphs): from the `role: "discovery"` findings of `agent_cells.verified.json`. Treat each track
     separately (tumor, stroma, immune: the pool is mostly immune genes). For the leading candidates say what makes them
     novel and what the independent layers show — TCGA replication, whether the change survives extrapolation to a pure tumour
     (immune genes that vanish at purity 1 are infiltration-driven), survival and DepMap dependency — and keep the caveat
     that they are data-ranked hypotheses (no candidate is a selective dependency).
   - `validation` (2–3 paragraphs): what the independent layers say about the candidates — external replication
     in TCGA-KIRC and prognosis, somatic driver status, selective DepMap dependency, PRISM drug response (compounds against the gene's
     product in cell lines; say that 2D culture misses HIF-2 biology), protein-adjusted kinase activity,
     and the purity check (does a bulk change survive extrapolation to a pure tumour or is it infiltration?). Name the
     candidates these layers strengthen and the ones they weaken.
   - `treatment`, `subtypes`, `adc` and `immune` (1-2 paragraphs each) come from `agent_applied.verified.json`. `treatment`: what
     the two trials show for the leading candidates (IMmotion150: atezolizumab + bevacizumab vs sunitinib; CheckMate 025:
     nivolumab vs everolimus; name each trial), always as association with the adjusted p-value, and say that no gene
     separates the arms of either trial. `subtypes`: which candidates change with VHL, PBRM1, BAP1, SETD2 or ccA/ccB and which are
     subgroup candidates, with the infiltration caveat. `adc`: which candidates suit an antibody-drug conjugate or radioligand
     (surface, staining in vital organs, protein in vital organs from the GTEx normal-tissue proteome, homogeneity) and
     which known targets act as controls. `immune`: which candidates are
     immune-cell genes, how they relate to cold and hot tumours, and the controls. Also use `confirmatory_replication` and
     `sc_replication_check` findings in `validation` and `cells`: say which protein calls replicate in the confirmatory cohort
     and which do not (HK2 is an example of a candidate that does not replicate there).
   - `robustness` (1–2 paragraphs): read `profiles.target` and `profiles.biomarker` and every row's
     `rank_interval_90` in `convergence.json`. Separate the candidates whose position survives random re-weighting
     (high `p_top10` / `p_top25`, narrow interval) from those that depend on the chosen weights.
   - **Unexplored candidates are part of the summary, not only of the `discovery` section.** The convergence ranking rewards
     literature and existing drugs, so it can never put a little-studied gene on top. The discovery screen is where those
     genes live. The summary must therefore contain one dedicated paragraph on the best unexplored candidates: two or three
     genes from `role: "discovery"` findings (prefer the tumour-cell track; say when the best ones belong to the stroma or
     immune track), and for each one say in plain sentences what supports it (cell source, replication in TCGA, protein or
     phospho evidence, tractability), what is still missing (accessible surface protein, staining in normal tissues,
     selective dependency, confirmatory-cohort data, heterogeneity across tumour cells) and which kind of study would test
     it. Frame them as "identified and prioritised for experimental validation", never as "discovered" or "proven":
     "novel" here means at most 15 ccRCC papers and no clinical drug, not that nothing was published, and the analysis does
     not show that treating the gene would help a patient. If one of them has earlier preclinical literature, say that the
     analysis reinforces an existing hypothesis; check it with the literature agent's findings and do not cite papers you
     did not see in the evidence.
   - `decision` (one paragraph per list, four paragraphs, each with `"list": "<list key>"`): which genes of the
     list's pool you did not choose and why, one clause per gene, citing that gene's records.
   - `targets` is the decision: exactly five genes from each list of `RUN/decision_pool.json` (20 entries, with
     `list` set to the list's key), in your order of priority inside each list. Read each pool gene's dossier and
     the specialists' findings on it. The `rationale` of each gene answers, in this order and citing records:
     direction (inhibit, or activate/restore: for a gene to activate or restore, say how a drug could do it, or that
     no route is known); the cell that makes it and whether its change is a tumour change or cells arriving
     (tumour-intrinsic, stromal or immune); the drug route (antibody, antibody-drug conjugate, small molecule, the
     existing inhibitor and its stage); safety (what blocking it could harm: the tissue-safety layers); and the first
     experiment (for a genetics-first gene the evidence is germline, about the cause of the tumour: say that no
     experiment in an established tumour is proposed, or which one would test it). Use the target profile for target
     calls and the biomarker profile for biomarker calls to set `category`. A gene of the discovery screen that is in a
     pool starts its `rationale` with "Exploratory:" and names its main limitation. `verify.py final` fails a decision
     that breaks the rule (decision.py).
   - Write the `discovery` section in prose, one paragraph per leading gene (not a list of scores): what the gene is, which
     cell makes it, what the independent layers show, what is missing. Put the numeric annotations at the end of each
     sentence, not in the middle of it.
   - When a fact you need is in no record (what a drug binds, how a trial ended), you may search PubMed
     (`uv run python -m ccrcc.pubmed_quotes search "<query>"`, `... abstract <pmid>`, or the kg-mcp tools
     `pubmed_search` and `pubmed_abstract`) and register the sentence you will rely on:
     `uv run python -m ccrcc.pubmed_quotes add --run <RUN date> --by orchestrator --pmid <pmid> --genes <G1,G2>
     [--drug <name>] --quote "<sentence copied verbatim from the abstract>"`. It refuses quotes that are not verbatim and
     papers that are not peer-reviewed journal articles or are retracted, and prints the evidence ids to cite. Never
     cite a paper you did not register this way or find in a record.
   - 3–5 summary paragraphs, around the decision: what the atlas recommends testing first, from which lists and why,
     and what the decision cannot say (these are hypotheses from public data); 1–3 paragraphs per section. A candidate
     that is robust in its profile (high `p_top10`, narrow `rank_interval_90`) and is not in the decision is named in
     `limitations` with the reason.
   - Read `docs/numeric-claims.md`. Bind every number to its record with the `numeric_annotation` tool (kg-mcp): it
     returns the exact annotation to paste once into the text and the `numeric_claims` entry to add. Copying annotations
     from the verified agent files is fine when the paragraph cites the same evidence id. An annotation replaces its number; do not
     also print the number in plain text. Do not use ranking/global number
     pools. Preserve signs and units. Passing automatic checks is not complete scientific validation.
   - Write `narrative.json` in parts, not in one large write: first create it with `summary` and an empty `sections`
     object, `targets` list and `limitations` list; then add each section, the targets and the limitations with separate
     edits. A single very large write can be refused, and a partial file is easier to resume.
   - Every summary/section paragraph and every target MUST cite evidence ids copied from the verified agent files
     or from `convergence.json`. A paragraph that discusses one specific gene should carry `"gene": "<symbol>"`
     and cite only that gene's evidence. Limitations need no ids.

4b. Run `uv run python scripts/coverage.py <RUN date>`. It lists the specialists' key findings (marked `"key": true`)
   whose evidence the narrative does not cite, and the evidence types the agents cited but the narrative never uses.
   For each key finding listed, add it to the section where it belongs (citing its evidence ids, with its annotations),
   or, if you decide it does not belong in the report, say why in one `limitations` entry naming the gene. Consider each
   missing evidence type the same way. Negative results (no replication, no selective effect, no difference between
   arms) are findings: report them. Re-run the script until no key finding is left uncited without a reason.

4c. Expert review of the summary and the decision. Run `uv run python -m ccrcc.expert_review prepare <RUN date>`, then launch one
   `expert-reviewer` agent with: "Process <input> -> <output>" (the paths it printed). Then run
   `uv run python -m ccrcc.expert_review validate <RUN date>`: it keeps factual objections and factual verdict
   reasons only when their PubMed quote is verbatim and the paper peer-reviewed (and registers the quote as citable
   evidence), keeps framing objections and judgement reasons, and writes `RUN/revisions_expert.json` and
   `RUN/expert_verdicts.json` (a verdict per decision card, shown on the card). Apply each kept objection to
   `narrative.json` once: a factual one by citing its `evidence_ids` or removing the disputed claim, a framing one
   only by rewording, reordering or removing what is already written. Discarded objections are not acted on.
   For each gene the reviewer is `against`, decide: keep it, adding to its `rationale` one sentence that answers the
   reviewer's reason (citing the reviewer's `evidence_ids` when you use its facts), or replace it by another gene of
   the same list's pool and say why in that list's `decision` paragraph. If you replace genes, run
   `uv run python -m ccrcc.expert_review prepare <RUN date> GENE1,GENE2` (the new genes), launch the reviewer on the
   printed paths, and run `uv run python -m ccrcc.expert_review validate <RUN date> --second-pass`. Once.

4d. Reading check of the narrative. Run `uv run python -m ccrcc.claim_check prepare-narrative <RUN date>`, launch
   `claim-reader` agents on its batches as in 3b (outputs in `data/claim_check/<RUN date>/narrative/read/`),
   then `uv run python -m ccrcc.claim_check revisions-narrative <RUN date>`, which writes
   `RUN/revisions_narrative.json`. Fix each listed claim in `narrative.json` (cite the supporting record, correct, or
   remove). Twice: then run `prepare-narrative` and the readers again, and fix what is still listed. Every sentence you add (after the reviewer's objections too) needs a record cited in the same sentence: no background knowledge (what a protein is, a rank, a count, a drug list) without one.

5. Run `uv run python scripts/assemble.py <RUN date>` then `uv run python scripts/verify.py final <RUN date>` (the date is
   RUN's folder name; without it the scripts use `runs/.current`).
   If it reports any unsupported claim, review and correct the original agent/narrative inputs (metric, citation, context or interpretation) and repeat step 5
   and re-run agent verification when its inputs change. Inspect all dropped statements; do not discard substantive results merely to obtain `unsupported claims: 0`.

6. Final reading check, for the report: `uv run python -m ccrcc.claim_check prepare <RUN date>`, launch
   `claim-reader` agents on `data/claim_check/<RUN date>/batches/` (outputs in `.../read/`), then
   `uv run python -m ccrcc.sabotage <RUN date>` and `uv run python -m ccrcc.claim_check summarize <RUN date>`. Claims
   still contradicted or not in the cited evidence are shown in the report, not hidden.

7. Run `uv run python scripts/render.py <RUN date>` and reply with the report path and a 5-line summary.
