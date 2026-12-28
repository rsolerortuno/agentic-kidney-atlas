# Short live test of the ccRCC pathway specialist (pathway-agent): one headless Claude Code run with the subscription login
# (the pattern of run_report.ps1). The orchestrator only delegates to the subagent, which has the tools of its own frontmatter.
# The run folder is a copy of the basis of the published run, CCRCC_RUN_DIR points at it, the graph is read only and its SHA-256
# is compared afterwards. The prompt goes through standard input: Windows PowerShell 5.1 mangles quotes inside a command-line
# argument (attempt 1 in runs/2026-12-26_pathways_smoke1 lost the question and the output path that way).
#   scripts\run_pathway_agent_smoke.ps1 -Name 2026-12-26_pathways_smoke5     # then: uv run python scripts/verify.py agents <Name>
param(
  [Parameter(Mandatory = $true)][string]$Name,      # a run folder name is never reused
  [string]$Model = 'claude-sonnet-5-5'
)
$ErrorActionPreference = 'Stop'
Set-Location (Split-Path -Parent $PSScriptRoot)
$repo = (Get-Location).Path
$env:Path = [Environment]::GetEnvironmentVariable("Path", "User") + ";" + [Environment]::GetEnvironmentVariable("Path", "Machine") + ";" + $env:Path
if (-not (Get-Command uv -ErrorAction SilentlyContinue)) { throw "uv not found on PATH" }
$claude = (Get-Command claude -ErrorAction SilentlyContinue).Source
if (-not $claude) {
  $claude = Get-ChildItem "$env:LOCALAPPDATA\Claude-Data\*\claude-code\*\*\claude.exe" -ErrorAction SilentlyContinue |
            Sort-Object LastWriteTime -Descending | Select-Object -First 1 -ExpandProperty FullName
}
if (-not $claude) { throw "Claude Code CLI not found" }
$run = Join-Path $repo "runs\$Name"
if (Test-Path $run) { throw "$run already exists: a run folder is never reused" }
New-Item -ItemType Directory -Path $run | Out-Null
foreach ($f in 'convergence.json', 'basis.json') { Copy-Item (Join-Path $repo "runs\2026-11-03\$f") $run }
$env:CCRCC_RUN_DIR = $run
$graph = Join-Path $repo 'data\graph\kg.sqlite'
$before = (Get-FileHash $graph -Algorithm SHA256).Hash
$out = ($run -replace '\\', '/') + '/agent_pathways.json'
$question = 'What are the candidate therapeutic targets and biomarkers in ccRCC with the strongest convergent evidence?'
$prompt = "Launch the pathway-agent subagent once. Give it exactly this prompt: Question: $question Write your output to $out . Do nothing else. When it finishes, reply with its one-line summary."
$allowed = "mcp__pathway-mcp,mcp__kg-mcp,mcp__cell-mcp,Read,Write,Agent,Task"
$started = Get-Date
$OutputEncoding = [Text.UTF8Encoding]::new($false)
$prompt | & $claude -p --model $Model --mcp-config .mcp.json --allowedTools $allowed --output-format json | Out-File -Encoding utf8 (Join-Path $run 'session.json')
$after = (Get-FileHash $graph -Algorithm SHA256).Hash
Write-Host "run folder: $run"
Write-Host ("minutes: " + [Math]::Round(((Get-Date) - $started).TotalMinutes, 1))
Write-Host $(if ($before -ne $after) { "PROBLEM: the graph changed" } else { "graph unchanged" })
Write-Host ("agent_pathways.json exists: " + (Test-Path (Join-Path $run 'agent_pathways.json')))
