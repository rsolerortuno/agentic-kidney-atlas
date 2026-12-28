# Block 18 v2 for Gemini (Antigravity)

Read `docs/objective-b18-v2.md` (the common document) whole and fulfil all of it: this file only adds what is specific to Gemini in Antigravity. Do not stop until the milestones A and B
of the common document are closed with their checks, or until the quota of the user's subscription ends (then write the state in `PROGRESS.md` and say exactly what is missing).

**What you run, in short.** With the strongest Gemini as the strong model and the lighter Gemini of the installation for the subagents: (A) colitis and ccRCC at k = 20, 3 team runs and 1
single-agent run each; (B) the paired blinding runs (colitis 3 + 3, ccRCC 2 + 2); then, if the quota allows, (C) one complete `/report` run per atlas, (D) the ccRCC fault pilot, (E) the
four-option benchmark and (F) the cross-family synthesis. Everything on the local branch `b18v2/gemini` of each atlas; push **the branch**, never `main`.

## What is specific to Gemini

- **Models.** Strong: the strongest Gemini of the installation for the single agent and the orchestrator. Weak: the lighter Gemini of the same installation for every subagent. Block 18 v1
  used `gemini-4-neon-high` for every role, so it does not satisfy the tier rule for the team arm: the team arm of this block uses a lighter model for the subagents. Write the exact ids
  in the pre-registration and in every `session.json`; if the strong model is not available, say so and stop until the user decides (a different model is a written amendment).
- **Mechanism.** The v1 launcher (`scripts/antigravity_k20.py` on `b18/gemini`) already manages: isolated run folders, a temporary MCP configuration (`~/.gemini/config/mcp_config.json`)
  without the package server (`agentic-atlas` in colitis, `kidney-atlas` in ccRCC), temporary custom specialist profiles (`~/.gemini/config/agents/`), the byte backup and restore of
  `kg.sqlite` with the SHA-256 check, the headless `agentapi` launch, the polling of the conversation, and the extraction of `session.json` and of the tool audit from the transcript logs.
  Update it to the names of structure v2 (`omics-mcp` and the other servers, the agent names, `/report_k20`), to the two model tiers, and to both atlases, and put back every file of
  `~/.gemini/config/` that it changed when a run ends.
- **MCP.** The five specialist servers of `.mcp.json` of each atlas, with the run-folder variable (`ATLAS_RUN_DIR` in colitis, `CCRCC_RUN_DIR` in ccRCC) and `ATLAS_TARGET_RULE`
  as `scripts/run_report_k20.ps1` sets them; one configuration per atlas (both have a `kg-mcp`).
- **Team.** A specialist is a custom Antigravity agent profile on the weak model, with the body of `.claude/agents/<name>.md` as instructions and only the tools of its `tools:` line.
  The orchestrator, on the strong model, follows `.claude/commands/report_k20.md` step by step; the single agent follows `report_single_k20.md` in one conversation. Where a profile cannot
  restrict the tools, the prompt carries the list and you declare it as a limitation.
- **Blinding runs (B).** Use `scripts/run_b18v2_blinding.py` as the driver with the Antigravity call in place of `claude -p`; the audit of tool replies reads the transcripts, which stay out of git.
- **Earlier Gemini work to reuse, not to repeat.** `scripts/b18_block12_gemini.py` and the `evals/block13/b18_*_gemini.json` files of `b18/gemini` are the v1 results on structure v1; they are
  not part of this block and are not overwritten.
- **Usage record.** Tokens, turns and minutes of each conversation from the logs; if there is no dollar cost, say it is subscription quota.

## Delivery

A final list with: the `b18v2/gemini` branches and their SHAs, the `runs/` of every run (also the failed ones), the `evals/block13/b18v2_*_gemini.json` files, the state of `pytest` and of the
held-out check (12 of 12), the SHA-256 of both graphs unchanged, what could not be measured and why. **The last paragraph is a question to the user** about merging the branches into `main`.
