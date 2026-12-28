# Single agent vs multi-agent: architecture benchmark v2

**Question.** Does splitting the evidence interpretation across specialist agents, with or without an orchestrator,
give better answers than one agent reading everything, and is it worth its cost?

**Answer from this benchmark: no.** On integrated, masked evidence dossiers built from the atlas data, one agent was
right every time (all 7 answers, 144 of 144 dossier-answers across two load levels). The multi-agent arms were never more
accurate, cost 1.3 to 2.9 times as much per case, and lost answers to broken outputs, a failure mode that grows with the
number of calls. The orchestrator was useful only as a corrector of its own specialists.

## Design (decided before running; v1 in PR #10 was replaced because it could not discriminate)

- **24 dossiers** from 12 genes (CA9, CD70, NNMT, SLC16A3, ENPP3, HAVCR1, COL23A1, RAB42, PSAT1, PCK1, CD74, HK2):
  12 native, 12 counterfactual copies with one decisive record changed (`frozen/provenance.json`). Each dossier holds
  13–18 real records of the target over 11 layers (CPTAC RNA/protein, TCGA, confirmatory proteome, purity, single
  cell, surface, normal-tissue staining and proteome, DepMap, treatment, survival) and 12 look-alike records of two
  other masked entities. Gene names are masked.
- **Task:** six yes / no / insufficient sub-questions (protein up, replicated, tumour-intrinsic, surface-accessible,
  vital-organ safety concern, selective dependency) and a verdict (surface target candidate, loss biomarker,
  infiltration signal, needs more data). The definitions (`frozen/protocol.txt`) are given to every arm; the expected
  answers are those definitions applied to the target's records. Traps: transcript share vs share of expressing cells,
  missing vs negative, within-arm vs interaction, other entities' records. Verdict classes 7 / 7 / 6 / 4 (always
  guessing the commonest class: 29 %).
- **Arms** (same model `claude-sonnet-5-5`, effort medium, same 16,000 output-token cap and $2 cap per call, all tools,
  MCP servers, skills and settings disabled):
  - **B, single agent:** one context with the whole dossier answers everything.
  - **C, specialists only:** four contexts (expression; cells; safety; dependency and clinical), each seeing only its
    own record types and answering only its own questions; the verdict is the rule applied to their answers.
  - **D, specialists + orchestrator:** the same four specialist outputs as C, then an orchestrator with the whole
    dossier and the specialists' answers gives the final answers (the atlas's own pattern). C and D share the
    specialist calls; their cost is charged to both.
- **Load:** 4 dossiers per context (main, 3 replicates) and 12 dossiers per context, about 360 records (3 replicates).
  Two variants of one gene never share a context.
- **Failures:** a call whose output is not valid JSON for all its cases is retried once; both views are reported
  (first attempt, and after one retry with the retry's cost added). Missing answers count as wrong.

## Results

Main condition (4 dossiers per context, 3 replicates, 72 dossier-answers per arm):

| Arm | Verdict correct (first attempt) | Verdict correct (after one retry) | Correct among complete answers | Confident errors per dossier | Cost per dossier | Cost per correct verdict | Wall time per dossier | Failed calls (after retry) |
|---|---|---|---|---|---|---|---|---|
| B single agent | **100 %** | **100 %** | 72 / 72 | 0 | **$0.018** | **$0.018** | 5.1 s | 0 / 18 |
| C specialists | 54 % | 82 % | 59 / 60 | 0.03 | $0.026 | $0.032 | 4.7 s | 3 / 72 |
| D specialists + orchestrator | 89 % | 89 % | 64 / 64 | 0 | $0.052 | $0.059 | 11.0 s | 5 / 90 |

Load condition (12 dossiers, about 360 records, per context):

| Arm | Verdict correct (first attempt) | Verdict correct (after one retry) | Correct among complete answers | Confident errors per dossier | Cost per dossier | Cost per correct verdict |
|---|---|---|---|---|---|---|
| B single agent | **100 %** | **100 %** | 72 / 72 | 0 | **$0.015** | **$0.015** |
| C specialists | 61 % | 76 % | 55 / 60 | 0.08 | $0.020 | $0.026 |
| D specialists + orchestrator | 83 % | 83 % | 60 / 60 | 0 | $0.040 | $0.048 |

Paired differences in verdict accuracy (after one retry; bootstrap over the 12 genes, 95 % interval):
C − B −0.18 (−0.26 to −0.11) and D − B −0.11 (−0.17 to −0.06) in the main condition; C − B −0.24 (−0.35 to −0.17) and
D − B −0.17 at 12 dossiers per context. Full tables: `runs*/results.json`.

What the numbers say:

1. **No accuracy gain from splitting.** B made no error. Where C and D answered completely they matched B, never beat
   it, so even the best case for multi-agent is a tie at 1.3–2.9× the cost.
2. **Decomposition alone hurts.** Specialists that see only their slice made real reasoning errors (one in the main
   condition; five under load, with confident wrong yes/no answers), which a fixed combination rule passes straight
   into the verdict.
3. **The orchestrator earns its place only inside a multi-agent design.** D corrected every specialist error it saw
   (64/64 and 60/60 among complete answers), but it is the most expensive arm and a single extra point of failure: a
   broken orchestrator output loses all dossiers of that context (two such batches were still broken after the retry
   in the main condition, and one under load).
4. **More calls, more breakage.** All failures were malformed outputs (a stray `</br>` or `}` inside the JSON, several
   JSON objects, cases left out). B had none in 24 calls; C and D had 11 and 14 first-attempt failures in 96 and 120
   calls. Structured outputs or file writing with validation would remove most of them, but this is the operational
   price of more calls.
5. **Load did not change the picture** up to about 360 records per context: B stayed at 100 %, specialists got worse.

## Fix for broken outputs: structured output (2026-11-04)

All the multi-agent failures above were malformed JSON. The same benchmark was re-run (same frozen cases, model,
batches and replicates) with `--structured`: each call passes a JSON Schema to the CLI (`--json-schema`; case ids,
answer labels and verdicts as enumerations, exactly one entry per case), so the answer is validated before it is
returned. Results in `runs_structured*`.

| Arm | Verdict correct, before (after retry) | Verdict correct, structured | Failed calls, before (first attempt, both conditions) | Failed calls, structured (both conditions) | Cost per dossier, before → structured |
|---|---|---|---|---|---|
| B single agent | 100 % | 100 % | 0 / 24 | 0 / 24 | $0.018 → $0.019 |
| C specialists | 82 % | 97 % | 11 / 96 | 0 / 96 | $0.026 → $0.028 |
| D specialists + orchestrator | 89 % | **100 %** | 14 / 120 | 0 / 120 | $0.052 → $0.048 |
| *12 dossiers per context:* B / C / D | 100 / 76 / 83 % | 100 / 96 / **100 %** | — | 0 / 0 / 0 | $0.015 / 0.020 / 0.040 → $0.016 / 0.019 / 0.036 |

No call needed a retry for format. (Fourteen calls of the 12-dossier condition were stopped by the account's usage
limit before any model output and were simply run again; they cost nothing and are marked `previous_attempt`.)
With structured output the orchestrator design ties the single agent at 100 %, and the specialists-only design makes
fewer confident errors (0.03 per dossier in both conditions, from 0.03 and 0.08). The single agent stays the cheapest
(the orchestrator arm costs 2.2–2.5 times as much), so the recommendation below holds for cost, but the accuracy and
reliability gap was a formatting problem, not a reasoning one.

## Recommendation for the atlas

**Update (pipeline benchmark, `../architecture_pipeline`):** with retrieval included, multi-agent tied on quality and
was about 40 % cheaper and 9 times faster, because parallel specialists on a cheaper model gather the evidence. So:
single agent for interpreting gathered evidence, multi-agent for the tool-heavy pipeline. The text below was written
before that experiment.


For the interpretation and integration step, a single agent with the whole evidence is enough and is cheaper,
faster and more reliable. Keep the multi-agent pipeline only if a benefit is shown where this benchmark did not look:

- **Retrieval, not interpretation.** Here the evidence was handed over. The production agents find their own
  evidence with dozens of MCP calls, where parallel retrieval and separate contexts could matter. The next experiment
  is a single agent with all MCP tools against the current five agents on the real pipeline (quality by the verifier
  and the sabotage test, tokens, time).
- **Larger or messier evidence** than 360 records per context, or questions without an explicit rubric.

## Limits

One model (Sonnet 5.5) at medium effort; 12 genes from one disease; definitions given explicitly, so this measures
integration under stated rules, not open-ended scientific judgment; B reached the ceiling, so the benchmark cannot show
how much better it might be than the others, only that they were not better; counterfactual dossiers are synthetic
variations, not biology; four dossiers per context are not independent observations (the bootstrap pairs by gene).
Model outputs cost about $9 API-equivalent in total (165 calls including retries). Nothing here validates any target.

## Reproduce

```bash
python -m benchmarks.architecture_v2.build            # only if frozen/ is absent (it refuses to overwrite)
python -m benchmarks.architecture_v2.run              # dry run: settings and call count
python -m benchmarks.architecture_v2.run --execute --claude <path to claude.exe> --reps 1 2 3
python -m benchmarks.architecture_v2.run --execute --claude <path> --reps 1 2 3 --batch-size 12
python -m benchmarks.architecture_v2.evaluate main     # or: first_attempt, load12, load12_first_attempt
```

Running `--execute` again retries only failed calls (successful responses with the same prompt are reused).

## Model tiers (2026-12-28): weak specialists, strong single agent and orchestrator
The author's rule of 2026-12-27 (`docs/model-tiers.md`): in a team against a single agent, the single agent and the orchestrator are the same strong model and the subagents a weaker one. The runs above used `claude-sonnet-5-5` for every role. The same suite was run again (`--structured --specialist-model claude-haiku-5-5`; folders `runs_structured_tiered` and `runs_structured_load12_tiered`; pre-registration and result in `evals/history.md`):

| Arm | Verdict correct, 4 per context | 12 per context | Cost per dossier, 4 per context |
|---|---|---|---|
| B single agent (Sonnet 5.5) | 100 % | 100 % | $0.0187 |
| C weak specialists (Haiku 5.5) with the rule | 97.2 % | 98.6 % | $0.0018 |
| D weak specialists and a Sonnet orchestrator | 100 % | 100 % | $0.0214 |

No difference is detectable (the paired intervals contain 0). With weak specialists the orchestrator design costs 1.1 times the single agent, against 2.5 times with strong specialists, and ties it. The same benchmark in colitis (`benchmarks/architecture_v2` of the colitis repository) is at 100 % for every arm.
