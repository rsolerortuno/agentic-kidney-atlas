# One run of Block 18 v2 on ccRCC: an agent arm at k = 20 (the design of the colitis arms of B15) or the complete /informe run (X3 of the pre-registration in evals/history.md).
# Headless, with the Claude Code subscription login, one run at a time (never two claude -p at once):
#   scripts/run_informe_k20.ps1 -Run 2026-12-26_v2k20team1 -Mode team
#   scripts/run_informe_k20.ps1 -Run 2026-12-26_v2k20single -Mode single
#   scripts/run_informe_k20.ps1 -Run 2026-12-26_v2decision1 -Mode full       # the whole /informe with the decision, the reading checks and the expert review, no render step
# CCRCC_RUN_DIR isolates the run in runs/<Run> (the MCP servers of .mcp.json and the scripts read it), so the published run,
# runs/.current and the published report are not touched. Pre-register the design in evals/history.md before the first run.
param(
  [Parameter(Mandatory = $true)][ValidatePattern('^\d{4}-\d{2}-\d{2}_[A-Za-z0-9]+$')][string]$Run,
  [ValidateSet('team', 'single', 'full')][string]$Mode = 'team',
  [string]$Model = 'claude-sonnet-5-5',          # the orchestrator: write the model in the pre-registration, it is not a default of the design
  [double]$MaxBudgetUsd = 0,                     # --max-budget-usd of the call; 0 = the cap of the pre-registration for the mode (team 15, single 10, full 60)
  [string]$SubagentModel = 'claude-haiku-5-5',   # -Mode team: the model every subagent is forced to (amendment 3: less powerful than the single agent); 'inherit' = the earlier variant
  [string]$Prompt = ''                           # test only: replaces the command with a prompt (a smoke test of the permissions); the run is not a run of the design
)
$ErrorActionPreference = "Stop"
Set-Location (Split-Path -Parent $PSScriptRoot)
$env:Path = [Environment]::GetEnvironmentVariable("Path", "User") + ";" + [Environment]::GetEnvironmentVariable("Path", "Machine") + ";" + $env:Path
if (-not (Get-Command uv -ErrorAction SilentlyContinue)) { throw "uv not found on PATH" }
$claude = (Get-Command claude -ErrorAction SilentlyContinue).Source
if (-not $claude) {
  $claude = Get-ChildItem "$env:LOCALAPPDATA\Claude-Data\*\claude-code\*\*\claude.exe" -ErrorAction SilentlyContinue |
            Sort-Object LastWriteTime -Descending | Select-Object -First 1 -ExpandProperty FullName
}
if (-not $claude) { throw "Claude Code CLI not found" }
$runDir = Join-Path "runs" $Run
if (Test-Path $runDir) { throw "$runDir already exists: a run folder is never reused" }
New-Item -ItemType Directory -Path $runDir | Out-Null
$env:CCRCC_RUN_DIR = $Run
if ($Mode -eq "full") { Remove-Item Env:ATLAS_TARGET_RULE -ErrorAction SilentlyContinue }    # the decision rule of decision.py applies to a complete run
else { $env:ATLAS_TARGET_RULE = "front_page" }                                               # verify.py final then also requires exactly 20 distinct target genes
# integrate.py rewrites records of the shared graph (same ids, new date) and the PubMed quote registry adds records, so the graph file would no longer have the audited SHA-256: the isolation by
# CCRCC_RUN_DIR covers the run folder and the MCP servers, not that file. The launcher puts the exact bytes back when the run ends.
$graph = Join-Path (Get-Location) "data/graph/kg.sqlite"
$graphBefore = (Get-FileHash $graph -Algorithm SHA256).Hash
$graphCopy = "$graph.before_$Run"
Copy-Item $graph $graphCopy
# step 6 of /informe runs the sabotage test and the summary of the reading checks, which write published result files: the version of the run is kept under the run's name
# (evals/block13/<Run>_<file>) and the published file is put back, or removed when it did not exist
$protect = @("evals/verifier_sabotage.json", "evals/claim_check.json")
$saved = @{}
if ($Mode -eq "full") {
  foreach ($f in $protect) {
    $p = Join-Path (Get-Location) $f
    if (Test-Path $p) { $saved[$f] = "$p.before_$Run"; Copy-Item $p $saved[$f] } else { $saved[$f] = $null }
  }
}
$tools = "mcp__omics-mcp,mcp__kg-mcp,mcp__external-mcp,mcp__cell-mcp,mcp__pathway-mcp,Bash(uv run python scripts/*),PowerShell(uv run python scripts/*),Read,Write,Edit"
# Amendment 1 of the Block 18 v2 pre-registration (evals/history.md): the orchestrator wants to check that its run folder is isolated and was refused the shell commands that read
# ATLAS_RUN_DIR / CCRCC_RUN_DIR, runs/.current and git (two runs stopped for it before any specialist output). Read-only checks are now allowed; nothing else changes.
$checks = "Bash(echo *),Bash(cat runs/*),Bash(ls *),Bash(head *),Bash(git status*),Bash(git branch*),Bash(date*),PowerShell(Write-Output *),PowerShell(Get-Content runs/*),PowerShell(Get-ChildItem *),PowerShell(Select-Object *)"
$tools = "$tools,$checks"
# Amendment 5 of the Block 18 v2 pre-registration: the orchestrator is told, after the command, what the command already says about its run folder, so that it does not stop to check it
$context = " Launcher context, not a change of the instructions: CCRCC_RUN_DIR is already set to $Run, the folder runs/$Run exists, ATLAS_TARGET_RULE is front_page and the launcher restores the graph file when the run ends; start with step 1."
if ($Mode -eq "team") { $cmd = "/informe_k20$context"; $allowed = "$tools,Agent,Task"; $cap = 15 }
elseif ($Mode -eq "single") { $cmd = "/informe_single_k20$context"; $allowed = $tools; $cap = 10 }
else {
  $fullContext = " Launcher context, not a change of the instructions: CCRCC_RUN_DIR is already set to $Run, the folder runs/$Run exists, the front-page rule is off so that the decision rule applies, and the launcher restores the graph file and the published result files when the run ends; start with step 1."
  $cmd = "/informe Do not run step 7 (rendering): the published report must not be overwritten; after step 6 reply with the run folder path.$fullContext"
  $allowed = "$tools,Bash(uv run python -m ccrcc.*),PowerShell(uv run python -m ccrcc.*),Agent,Task"; $cap = 60
}
if ($Prompt -ne "") { $cmd = $Prompt; $allowed = "$tools,Bash(uv run python -m ccrcc.*),PowerShell(uv run python -m ccrcc.*),Agent,Task" }
if ($MaxBudgetUsd -gt 0) { $cap = $MaxBudgetUsd }
# The author's rule (2026-12-27, amendment 3 of the pre-registration): the subagents of the team arm are less powerful than the single agent. The orchestrator keeps -Model; every subagent is
# forced to -SubagentModel (CLAUDE_CODE_SUBAGENT_MODEL_FORCE makes the variable win over the `model:` of the agent definitions). The single agent and the complete run force nothing.
Remove-Item Env:CLAUDE_CODE_SUBAGENT_MODEL, Env:CLAUDE_CODE_SUBAGENT_MODEL_FORCE -ErrorAction SilentlyContinue
if ($Mode -eq "team" -and $SubagentModel -ne "inherit") { $env:CLAUDE_CODE_SUBAGENT_MODEL = $SubagentModel; $env:CLAUDE_CODE_SUBAGENT_MODEL_FORCE = "1" }
& $claude -p $cmd --model $Model --mcp-config .mcp.json --allowedTools $allowed --max-budget-usd $cap --output-format json | Out-File -Encoding utf8 (Join-Path $runDir "session.json")
$code = $LASTEXITCODE
Copy-Item -Force $graphCopy $graph
Remove-Item $graphCopy
if ((Get-FileHash $graph -Algorithm SHA256).Hash -ne $graphBefore) { throw "the graph file was not restored" }
"graph restored: $graphBefore"
if ($Mode -eq "full") {
  foreach ($f in $protect) {
    $p = Join-Path (Get-Location) $f
    $leaf = Split-Path $f -Leaf
    $changed = $false
    if (Test-Path $p) { $changed = ($null -eq $saved[$f]) -or ((Get-FileHash $p -Algorithm SHA256).Hash -ne (Get-FileHash $saved[$f] -Algorithm SHA256).Hash) }
    if ($changed) { Copy-Item -Force $p (Join-Path (Get-Location) "evals/block13/${Run}_$leaf"); "the $leaf of the run is in evals/block13/${Run}_$leaf" }
    if ($null -ne $saved[$f]) { Copy-Item -Force $saved[$f] $p; Remove-Item $saved[$f] } elseif (Test-Path $p) { Remove-Item $p }
  }
}
"exit=$code"
