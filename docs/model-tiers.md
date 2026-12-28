# Model tiers: the team and the single agent

The same file is in both atlas repositories, with `docs/model-tiers.json`, which a test reads. It is the rule for every comparison of the multi-agent architecture with a single agent, for Claude and, when they are redone on this structure, for the Codex and Gemini arms.

## The rule

The single agent and the orchestrator are the **same model: the strongest that the tool runs on the task without being stopped**. The subagents are a **less powerful model**. The comparison asks whether that combination, a strong orchestrator with cheaper workers, saves time and money against one strong agent without losing quality (the author's rule, 2026-12-27; it is what the colitis runs of November 2026 did with Opus 5.5 and Sonnet 5.5).

| Role | Tier |
|---|---|
| single agent | strong |
| orchestrator | strong |
| subagents (specialists, readers) | weak |

A team whose subagents are as strong as the single agent is a different arm (`team_equal_power`): it is kept and reported apart, and it is never the team arm of the comparison.

## The tiers by family

| Family | Harness | Strong | Weak | State |
|---|---|---|---|---|
| Claude | Claude Code, `claude -p` | `claude-sonnet-5-5` | `claude-haiku-5-5` | fixed |
| Codex | Codex CLI | the strongest GPT the tool offers that day | a smaller GPT | to be fixed when the arm is run |
| Gemini | Antigravity | the strongest Gemini | the lighter Gemini of the installation | to be fixed when the arm is run |

Claude: Opus 5.5 and 5.6, the strong tier of the first runs, are stopped at the first turn by the safeguards of the model (`[bio]`, 2026-12-24) and are not worked around. The strong tier is therefore Sonnet 5.5, the model of the single agent and of the orchestrator of B15 and of Block 18 v2. `scripts/run_informe_k20.ps1` enforces the rule: `-Model` is the strong tier (the orchestrator, the single agent, the complete run) and, in `-Mode team`, every subagent is forced to `-SubagentModel` with `CLAUDE_CODE_SUBAGENT_MODEL` and `CLAUDE_CODE_SUBAGENT_MODEL_FORCE=1`. The first variable alone is not enough: the `model:` written in an agent definition wins (smoke test of 2026-12-27, `runs/2026-12-27_haikusmoke1` and `haikusmoke2` in the ccRCC repository: Sonnet only, then Sonnet 0.211 and Haiku 0.028 USD). The `modelUsage` of each `session.json` shows the models that ran and what each cost.

Codex and Gemini: write the exact model ids of the single agent, the orchestrator and the subagents in the pre-registration of the arm and in every `session.json`, and use the same arms and run names as Claude. Where the tool has no mechanism for subagents, a specialist is a separate non-interactive session on the weak model and the orchestrator is a session on the strong model, as in their Block 18 objective documents; say so as a declared difference.

## What is measured, for every arm

The measures of `scripts/arms_k20_agents.py` (colitis) and `scripts/arms_k20_agents_ccrcc.py` (ccRCC): clinical hits among the 20 targets with the 95 % Wilson interval, the overlap with the deterministic lists and among the runs, the unsupported claims of `verify.py final`, and **cost split by model, wall minutes and turns**, which are the point of the comparison. A difference is detectable only if the Wilson intervals do not overlap; teams and single agents are reported run by run and as a mean. A harness other than Claude Code writes the same `session.json` fields (`total_cost_usd`, `duration_ms`, `duration_api_ms`, `num_turns`, `stop_reason`, `is_error`, `modelUsage`) from its own log, so that the same scripts read it.

## What already satisfies the rule, and what is repeated

| Run | Models | Satisfies | Action |
|---|---|---|---|
| Colitis, 2026-11-09/10, k = 14, structure v1 (`runs/2026-11-10*`) | team: Opus 5.5 orchestrator (2.94 to 3.39 USD) and Sonnet 5.5 subagents (1.60 to 1.67 USD), 4.61 to 4.99 USD a run; single agent Opus 5.5, 6.07 and 7.52 USD | yes | none; it cannot be repeated with Opus; kept as the historical reference |
| Colitis, B15, 2026-12-24, k = 20, structure v1 | Sonnet 5.5 for every role (team 2.73 to 3.57 USD, single 1.98 USD) | the single agent yes; the team no (equal power) | none: superseded by Block 18 v2 |
| Colitis, Block 18 v2 X1, 2026-12-26, `v2k20team1`, `team2`, `team3c` | Sonnet 5.5 orchestrator and subagents (2.88 to 3.09 USD) | no: `team_equal_power` | kept as that arm; the team arm is `v2k20hteam1` to `3` |
| Colitis, Block 18 v2 X1, `v2k20single` | Sonnet 5.5, 2.05 USD | yes | none |
| Colitis, Block 18 v2 X1, `v2k20hteam1`, `hteam2b`, `hteam3` | Sonnet 5.5 orchestrator, Haiku 5.5 subagents (2.12 to 2.41 USD a run) | yes | done: `evals/block13/b18v2_agent_arms_k20_uc.json` |
| ccRCC, Block 18 v2 X1 | `v2k20team1` (Sonnet 5.5 for every role, cut by the usage limit): incomplete, `team_equal_power`; `v2k20hteam1`, `hteam2b`, `hteam3` (2.29 to 2.66 USD a run) and `v2k20single` (1.17 USD) follow the rule | the new runs yes | done: `evals/block13/b18v2_agent_arms_k20_ccrcc.json` (ccRCC repository) |
| ccRCC, four-option benchmark (`benchmarks/architecture_v2`, Experiment 1) | the same model, Sonnet 5.5, for every role (2026-11-04); the version with the tiers: single agent and orchestrator Sonnet 5.5, specialists Haiku 5.5 | the tiered runs yes | done: `evals/history.md` (2026-12-28, X2 ccRCC) and `benchmarks/architecture_v2/README.md` |
| Colitis, four-option benchmark (`benchmarks/architecture_v2`, X2) | both versions: every role Sonnet 5.5, and single agent and orchestrator Sonnet 5.5 with specialists Haiku 5.5 | the tiered version yes | done: `evals/history.md` (2026-12-28, X2 colitis); all arms at 100 % |
| Codex, Block 18 v1 (`b18/codex`) | one GPT model for the orchestrator, the specialists and the single agent | team no | repeat the team arms with weaker specialists on the structure of Block 18 v2 |
| Gemini, Block 18 v1 (`b18/gemini`) | `gemini-4-neon-high` for the orchestrator and every subagent | team no | repeat the team arms with lighter subagents on the structure of Block 18 v2 |

## What the rule does not govern

The complete `/informe` runs (X3, X6 of Block 18 v2), where the team is the product and nothing is compared with a single agent, and the paired normal and blinded runs (X5), where the comparison is the masking: they keep the models of the agent definitions (`sonnet` for the specialists, and for the expert reviewer `sonnet` at `effort: high`: Opus 5.5 refused its first turn, amendment 7). Their entries say so.
