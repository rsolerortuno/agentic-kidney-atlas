# One benchmark run of the agent arms at k = 20 on ccRCC (the design of the colitis arms of B15). Headless, with the Claude Code
# subscription login, one run at a time (never two claude -p at once):
#   scripts/run_informe_k20.ps1 -Run 2026-12-27_k20team1 -Mode team
#   scripts/run_informe_k20.ps1 -Run 2026-12-27_k20single -Mode single
# CCRCC_RUN_DIR isolates the run in runs/<Run> (the MCP servers of .mcp.json and the scripts read it), so the published run,
# runs/.current and the published report are not touched. Pre-register the design in evals/history.md before the first run.
param(
  [Parameter(Mandatory = $true)][ValidatePattern('^\d{4}-\d{2}-\d{2}_[A-Za-z0-9]+$')][string]$Run,
  [ValidateSet('team', 'single')][string]$Mode = 'team',
  [string]$Model = 'claude-sonnet-5-5'           # the orchestrator: write the model in the pre-registration, it is not a default of the design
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
$env:ATLAS_TARGET_RULE = "front_page"     # verify.py final then also requires exactly 20 distinct target genes
# integrate.py rewrites records of the shared graph (same ids, new date), so the graph file would no longer have the audited SHA-256: the isolation by
# CCRCC_RUN_DIR covers the run folder and the MCP servers, not that file. The launcher puts the exact bytes back when the run ends.
$graph = Join-Path (Get-Location) "data/graph/kg.sqlite"
$graphBefore = (Get-FileHash $graph -Algorithm SHA256).Hash
$graphCopy = "$graph.before_$Run"
Copy-Item $graph $graphCopy
$tools = "mcp__omics-mcp,mcp__kg-mcp,mcp__external-mcp,mcp__cell-mcp,mcp__pathway-mcp,Bash(uv run python scripts/*),PowerShell(uv run python scripts/*),Read,Write,Edit"
if ($Mode -eq "team") { $cmd = "/informe_k20"; $allowed = "$tools,Agent,Task" } else { $cmd = "/informe_single_k20"; $allowed = $tools }
& $claude -p $cmd --model $Model --mcp-config .mcp.json --allowedTools $allowed --output-format json | Out-File -Encoding utf8 (Join-Path $runDir "session.json")
$code = $LASTEXITCODE
Copy-Item -Force $graphCopy $graph
Remove-Item $graphCopy
if ((Get-FileHash $graph -Algorithm SHA256).Hash -ne $graphBefore) { throw "the graph file was not restored" }
"graph restored: $graphBefore"
"exit=$code"
