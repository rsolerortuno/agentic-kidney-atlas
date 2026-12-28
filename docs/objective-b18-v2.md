# Block 18 v2 on other model families: the common objective

The same file is in both atlas repositories (`agentic-colitis-atlas`, `agentic-kidney-atlas`). Each tool has its own file with what is specific to its environment:
`docs/objective-b18-v2-codex.md` and `docs/objective-b18-v2-gemini.md`. Read this one first and fulfil all of it.

Until now every agent run of the two atlases on structure v2 was made by Claude, with the author's Claude subscription (Block 18 v2, 2026-12-26 to 2026-12-28).
This block repeats the part of it that compares architectures and audits the tools, with **GPT in Codex** and **Gemini in Antigravity**, with the same design, the same MCP
tools, the same verification rules and the same measures, **with models of the same relative power as the Claude ones** (the tier rule below). It adds no data, changes no
ranking, no weight, no threshold and discovers no target. It measures whether what the atlas claims about its architecture and its audits depends on the model family.

Question of the block: **with the same architecture (deterministic ranking, specialists with tools, deterministic verification), do models of different families produce
similar lists, reports and failures, and does the deterministic verification catch the same things in all of them?**

## Where we start (facts and where to see them)

| What | State | Where |
|---|---|---|
| `main` of both atlases | after the English-names merge and the publication of the complete runs of Block 18 v2 (colitis X6c, ccRCC X3) | `git log main` |
| Names | agents `omics-agent`, `cell-agent`, `pathway-agent`, `external-agent`, `literature-agent`, `applied-agent`, `relation-extractor`, `claim-reader`, `expert-reviewer`, `literature-classifier`; commands `/report`, `/report_single`, `/report_k20`, `/report_single_k20`; launchers `scripts/run_report*`; servers `omics-mcp`, `kg-mcp`, `external-mcp`, `cell-mcp`, `pathway-mcp` | `.claude/agents/`, `.claude/commands/`, `.mcp.json` |
| The tier rule | single agent and orchestrator = the strong model; subagents = a weaker model; Claude: `claude-sonnet-5-5` and `claude-haiku-5-5` | `docs/model-tiers.md`, `docs/model-tiers.json` |
| X1, agent arms at k = 20 (Claude) | colitis: team (Haiku subagents) 4, 4, 4 clinical hits of 20 at 2.12 to 2.41 USD a run, single agent 3 at 2.05 USD; ccRCC: team 3, 3, 2 at 2.29 to 2.66 USD, single agent 1 at 1.17 USD; no difference detectable (Wilson intervals overlap) | `evals/block13/b18v2_agent_arms_k20_{uc,ccrcc}.json`, `evals/history.md` |
| X5, blinding (Claude) | no atlas-tool reply carried a real gene symbol (0 of 401 in colitis, 0 of 466 in ccRCC); blinded against normal Jaccard 0.51 (colitis) and 0.56 (ccRCC); clinical hits colitis 4, 4, 4 normal against 4, 5, 4 blinded, ccRCC 5, 5 against 2, 2 (intervals overlap) | `evals/block13/b18v2_blinding_{uc,ccrcc}*.json` |
| X3 and X6, complete runs (Claude) | the whole `/report` with the decision (five genes per list), the claim reader and the expert reviewer: ccRCC 212 statements and 942 claims read, colitis 104 statements and 471 claims | `runs/2026-12-28`, `runs/2026-12-26_v2decision1c`, `evals/block13/*claim_check*` |
| X4, fault pilot (Claude, ccRCC) | the verifier sees a swapped gene (20 of 20) and a stale scope (10 of 20), not a changed size (0 of 21) or significance (1 of 21); sign flips are unstable (0 of 24, then 11 of 22) | `evals/block13/b18v2_fault_pilot_ccrcc*.json` |
| X2, four-option benchmark (Claude) | rules, single agent, specialists, specialists with an orchestrator, on frozen dossiers: all at the ceiling in colitis, 97 to 100 % in ccRCC | `benchmarks/architecture_v2/`, `evals/history.md` |
| Codex and Gemini so far | Block 18 v1 only (structure v1): `b18/codex`, `b18/gemini`, one model for every role, old names | those branches (read only) |

## What enters and what does not

Enters, in this order of priority (A and B are the minimum; the rest only if the quota allows):
- **A. X1 on the new family.** Per atlas: 3 team runs (strong orchestrator, weak subagents) and 1 single-agent run, at k = 20, with the design of B15 and the measures of
  `scripts/arms_k20_agents.py` (colitis) and `scripts/arms_k20_agents_ccrcc.py` (ccRCC). 8 runs in all.
- **B. X5 on the new family.** The paired blinding runs of `scripts/run_b18v2_blinding.py`: colitis 3 normal and 3 blinded, ccRCC 2 and 2, same model and same driver in both
  conditions, with the audit of tool replies (`scripts/audit_tool_replies.py`).
- **C. A complete run (X3, X6 design).** One `/report` run per atlas with the decision, the reading check and the expert review, the team being the product: only to see whether the
  whole chain runs on the family. Not a comparison.
- **D. X4 on the new family** (ccRCC, `scripts/run_fault_pilot.py`): the second pilot design (seed 200, fixed measure by fault reason).
- **E. X2 on the new family** (`benchmarks/architecture_v2/`): needs a provider adapter in `run.py` (see "What to add to the repository"); the frozen cases are never rebuilt.
- **F. Cross-family synthesis** (Claude, GPT, Gemini) with the reading rule of B15: `evals/block13/b18v2_cross_family_{uc,ccrcc}.json`.

Does not enter: changing weights, thresholds, profiles or the decision rule; new data layers or cohorts; the paper (`paper-agentic-multiomics`); DOI or deposits; human
validation; merging or pushing `main`.

## The tier rule, for the new families (`docs/model-tiers.md` is the source)

| Role | Tier |
|---|---|
| single agent | strong |
| orchestrator | strong |
| subagents (specialists, readers) | weak |

Strong is the most capable model the tool runs on the task **without being stopped by a safeguard**; weak is a smaller model of the same family. Write the exact model ids of
the single agent, the orchestrator and the subagents in the pre-registration and in every `session.json`. A team whose subagents are as strong as the single agent is another arm
(`team_equal_power`): report it apart, never as the team arm. For the complete runs (C) and the paired runs (B) the models are those of the agent definitions, as for Claude.

## Constraints (all of them still hold)

- **Files pinned by hash are never edited.** colitis: `src/ucatlas/integrate.py`, `profiles.py`, `evaluate.py`, `config.py`, `config.yaml`, `evals/block13/m55_k_extension_uc.json`,
  `docs/block-12/protocol.json`, `preregistration.json`; ccRCC: `src/ccrcc/integrate.py`, `scores.py`, `outcomes.py`, `config.py`, `config.yaml`, `benchmarks/architecture_v2/frozen/*`;
  and `data/graph/kg.sqlite` of each atlas (SHA-256 in `docs/block-12/` and `reproducibility/`). You can import them. After every run the held-out check must still give 12 of 12.
  A run rewrites some records of the graph file (`integrate.py`, PubMed quotes): the launcher copies the graph before and puts the same bytes back after, and you check the SHA-256.
- **Pre-register before launching.** The whole design is written in `evals/history.md` of each repository and committed **before** the first run (template: the entries
  "B15 pre-registration: the agent arms of colitis at k = 20" and "Block 18 v2 pre-registration" with its amendments). What is decided after seeing a result goes in as a dated
  amendment or is labelled **post hoc**. A difference is detectable only when the 95 % Wilson intervals do not overlap; report **every** run launched, also the failed ones.
- **Numbers from deterministic code.** No number in a document without the command or the JSON it comes from.
- **One run at a time per tool.** Each run in its own `runs/YYYY-MM-DD_<name>` (`^\d{4}-\d{2}-\d{2}_[A-Za-z0-9]+$`, never reused). Run names: `v2k20<family>hteam1..3`,
  `v2k20<family>single`, `v2<family>normal1..`, `v2<family>blind1..`, `v2<family>decision1`, with `<family>` = `codex` or `gemini`.
- **Safeguards of the model are not worked around.** If a run stops by a refusal or a block, keep its record, do not rephrase the instructions, do not change model without a
  written amendment; if it refuses again, stop and tell the user.
- **One retry only if the run died before writing any output** (crash, authentication, quota); both attempts stay in the record. A run is not repeated because its result is disliked.
- **Git.** Branches `b18v2/<tool>` from the current `main` of each repository; one commit per milestone; commit **only with the real exit code of `pytest` at 0** (never
  `pytest | tail && git commit`); no `sed -i` on CRLF files (check `git ls-files --eol`); no home paths in tracked files (`tests/test_no_local_paths.py`; transcripts stay out of git).
  Do not touch other branches or worktrees, the user's own checkout, the paper repository or `docs/objetivo-bloque-*`.
- **Language.** Everything you write is English.

## What to add to the repository (the layer of the new family)

For each tool, in the same shape as the Claude layer:
1. **A launcher per mode** (`scripts/run_report_k20_<tool>.ps1` or the Python equivalent): `team`, `single`, `full`; run folder isolation by `ATLAS_RUN_DIR` / `CCRCC_RUN_DIR`;
   the graph copied and restored; `ATLAS_TARGET_RULE` as in `scripts/run_report_k20.ps1`; the models passed in, never hard-coded; a dry run that prints the calls and starts none.
   The v1 launchers (`scripts/run_informe_k20_codex.ps1`, `scripts/antigravity_k20.py` on `b18/codex` and `b18/gemini`) are the starting point; they use the old names and one model for
   every role, so they must be updated, not copied.
2. **The five specialist MCP servers** exactly as in `.mcp.json` of each atlas (`omics-mcp`, `kg-mcp`, `external-mcp`, `cell-mcp`, `pathway-mcp`; the sixth entry, `agentic-atlas` in colitis and
   `kidney-atlas` in ccRCC, is the read-only package server for outside clients and is not used in these runs), with the environment variable of the run folder (`ATLAS_RUN_DIR` in colitis,
   `CCRCC_RUN_DIR` in ccRCC) declared in the tool's own configuration. The two atlases have a `kg-mcp` each: use a separate profile or configuration file per atlas.
3. **The specialists.** The body of `.claude/agents/<name>.md` is the specialist's instructions and its `tools:` line the only tools it may call; the orchestrator follows
   `.claude/commands/report_k20.md` step by step (`report_single_k20.md` for the single agent, `report.md` for the complete run). Where the tool has no subagent mechanism a specialist is a
   separate non-interactive session on the weak model; say so in the pre-registration.
4. **Telemetry in `session.json`**: model ids per role, tokens, turns, wall minutes, and the cost split by model when the tool reports it (otherwise say it is subscription quota).
5. **Tests with no model call**: every server of `.mcp.json` is allowed in each launcher (`tests/test_launchers_allow_every_server.py` is the pattern), the models of a team run
   follow the tier rule, the dry run starts nothing, the arms scripts accept the new family's run names.
6. **A provider adapter for X2** (only if you run E): `benchmarks/architecture_v2/run.py` calls `claude -p`; add a `--provider` option that sends the same frozen prompts to the tool in a
   session with no tools, keeping the saved-response format (`model` recorded; a response is reused only for the same prompt and model).
7. **Documents**: `docs/model-tiers.md` and `docs/model-tiers.json` get the exact ids of the family; `PROGRESS.md` a section; `evals/history.md` the pre-registration, every
   run and the results; `GUIDE.md` one line saying the arms exist.

## Order

0. Branches, the pre-registration (design, run names, model ids, caps, measures, the order below) and a commit before any run.
1. The layer above, with its tests; one cheap smoke call per launcher that is not a run of the design.
2. A, then B, then (if the quota allows) C, D, E.
3. The measures: `scripts/arms_k20_agents*.py` for A, the scoring of `scripts/run_b18v2_blinding.py` for B, and the cross-family synthesis F.
4. `PROGRESS.md`, `evals/history.md`, the held-out check (12 of 12), `pytest` green, the graph SHA-256 unchanged.

## Delivery

When the milestones close, or the quota of the subscription ends (then write the state in `PROGRESS.md` and say exactly what is missing): push **the branch**
`b18v2/<tool>` of each repository to `origin` (`git push origin b18v2/<tool>`), never `main`, with a pull request whose description lists the runs (also the failed ones), the
`evals/block13/b18v2_*_<tool>.json` files, the state of `pytest` and the held-out check, what could not be measured and why. **The last paragraph of your answer is a question to
the user: merge the branches into `main`?** Do not merge, and do not push `main`, yourself.
