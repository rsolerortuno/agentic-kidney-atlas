# Block 18 v2 for Codex (GPT)

Read `docs/objective-b18-v2.md` (the common document) whole and fulfil all of it: this file only adds what is specific to Codex. Do not stop until the milestones A and B of the common
document are closed with their checks, or until the quota of the user's subscription ends (then write the state in `PROGRESS.md` and say exactly what is missing).

**What you run, in short.** With GPT as the strong model and a smaller GPT for the subagents: (A) colitis and ccRCC at k = 20, 3 team runs and 1 single-agent run each; (B) the paired
blinding runs (colitis 3 + 3, ccRCC 2 + 2); then, if the quota allows, (C) one complete `/report` run per atlas, (D) the ccRCC fault pilot, (E) the four-option benchmark, and (F) the
cross-family synthesis. Everything on the local branch `b18v2/codex` of each atlas; push **the branch**, never `main`.

## What is specific to Codex

- **Models.** Strong: the most capable GPT that Codex offers you that day with the user's subscription, for the single agent and for the orchestrator. Weak: a smaller GPT of the same
  family for every subagent. Write both ids in the pre-registration and in every `session.json`. The last Codex model of Block 18 v1 and of the live cells of Block 12 was
  `gpt-6.3-astra`; the cache of those cells is per model: if that model is gone, using another one is a **written amendment**, not a silent change, and old and new cells are not mixed
  in one number.
- **MCP.** Declare the five specialist servers of `.mcp.json` in `~/.codex/config.toml` as `[mcp_servers.<name>]` with `command` (the `python.exe` of the `.venv` of **your** worktree),
  `args` (the same as `.mcp.json`: `-m ucatlas.mcp_servers.<x>` or `-m ccrcc.mcp_servers.<x>`) and `[mcp_servers.<name>.env]` (colitis: `ATLAS_RUN_DIR`, `ATLAS_TARGET_RULE`; ccRCC:
  `CCRCC_RUN_DIR`), with `startup_timeout_sec = 30`. The two atlases have a `kg-mcp` each: use a separate profile or configuration file per atlas so that they do not collide.
  `uv run colitis-atlas mcp config --client codex` and `uv run ccrcc-atlas mcp config --client codex` print the template for the read-only package server, which is not used in these runs.
- **Team.** If Codex has no mechanism of its own for subagents, a specialist is **one non-interactive `codex exec` session** on the weak model, with the body of
  `.claude/agents/<name>.md` as its instructions and only the tools of its `tools:` line (if the Codex configuration accepts a list of allowed tools per server, use it; if not, the prompt
  carries the list and you declare it as a limitation). The orchestrator is another session on the strong model that follows `.claude/commands/report_k20.md` step by step (step 2
  launches the specialists, 3 is `verify.py agents`, 4b `coverage.py`, 5 `assemble.py` and `verify.py final`). The single agent follows `.claude/commands/report_single_k20.md` in one session.
- **Permissions.** The minimum that lets it write in your worktree and start the MCP servers; no more, and write them in the pre-registration.
- **Blinding runs (B).** Use `scripts/run_b18v2_blinding.py` as the driver and replace its `claude -p` call by the Codex one in your launcher; the prompts and the audit of tool replies
  (`scripts/audit_tool_replies.py` over the transcripts) do not change. The transcripts stay out of git.
- **Live cells and the no-tool sessions.** The adapter `openai_codex` of `src/ucatlas/block12/registry.py` already runs a session with no tools, read-only sandbox and input by stdin; reuse it
  for the provider of the four-option benchmark (E).
- **Usage record.** Tokens, turns and minutes of each session if Codex shows them; if there is no dollar cost, say it is subscription quota.

## Delivery

A final list with: the `b18v2/codex` branches and their SHAs, the `runs/` of every run (also the failed ones), the `evals/block13/b18v2_*_codex.json` files, the state of `pytest` and of the
held-out check (12 of 12), the SHA-256 of both graphs unchanged, what could not be measured and why. **The last paragraph is a question to the user** about merging the branches into `main`.
