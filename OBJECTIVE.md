# OBJECTIVE: ccRCC multi-omic GraphRAG

*(This is the project brief, translated from the Spanish original, `OBJETIVO.md`, on 2026-12-28. The milestone numbers are those of `PROGRESS.md`.)*

Build, and leave working from end to end, a multi-omic GraphRAG system for clear cell renal cell carcinoma (ccRCC). From CPTAC bulk data + literature (PubTator3) + external APIs through MCP, an orchestrator and 3 Claude Code subagents must answer "Which are the candidate therapeutic targets and biomarkers in ccRCC with the most convergent evidence?" and produce a traceable HTML report. Single-cell and spatial data are OUT of this objective.

## Constraints
- Windows 11, no Python/Docker/Java. Authorised: `winget install astral-sh.uv` (user only). Do not install anything else at system level.
- Python 3.12 project with uv, in git (one commit per milestone).
- LLM: Claude Code with the Pro subscription only. Nothing paid separately: do not use the Claude API, the `anthropic` SDK, the Claude Agent SDK or ANTHROPIC_API_KEY. All LLM reasoning is done by Claude Code and its subagents:
  - Orchestrator: the main session, Claude Opus 5.5, medium effort.
  - All subagents (omics-agent, literature-agent, external-agent, relation-extractor): `model: sonnet` (Sonnet 5.5).
- Quota saving: relation extraction limited to 100 abstracts; the rest of the literature only with PubTator3 annotations. Never pass matrices or the whole graph in a prompt: the agents query through MCP tools.
- Embedded graph: SQLite + NetworkX behind a `GraphStore` interface, to migrate to Neo4j without touching agents or report.
- Every numerical calculation (DE, convergence score, verification) is deterministic Python code, never an LLM.
- No finding without an evidence_id. No invented values. If something cannot be verified, say so explicitly.
- Progress status in PROGRESS.md (current milestone, checks passed, blockers).

## Milestones (each is closed only when its check passes)

**M0 Environment:** uv + pyproject (pandas, pyarrow, duckdb, scipy, statsmodels, networkx, requests, pydantic, mcp/fastmcp, jinja2, plotly, rank_bm25, pytest).
- ✔ `uv run python -c "import pandas, mcp, networkx"` works; `uv run pytest` runs.

**M1 Data:** download from https://linkedomics.org/data_download/CPTAC-CCRCC/ the 8 files (HS_CPTAC_CCRCC_CLI.tsi, HS_CPTAC_CCRCC_CNV_gene_Tumor.cct, HS_CPTAC_CCRCC_proteome_Tumor.cct, HS_CPTAC_CCRCC_proteome_Normal.cct, HS_CPTAC_CCRCC_phosphoproteome_gene_Tumor.cct, HS_CPTAC_CCRCC_phosphoproteome_gene_Normal.cct, HS_CPTAC_CCRCC_RNAseq_fpkm_log2_Tumor.cct, HS_CPTAC_CCRCC_RNAseq_fpkm_log2_Normal.cct) to data/raw/ + the complete HGNC set. Manifest with URL, date, sha256 and dimensions.
- ✔ ≈110 tumours; 84 normals in proteome and phosphoproteome, 75 in RNA.

**M2 Omic analysis:** map to HGNC/Ensembl; tumour against normal DE (paired by patient when possible; paired t or Wilcoxon + Benjamini-Hochberg) in RNA, proteome and phosphoproteome; frequency of gains and losses in CNV; RNA–protein correlation per gene. Output in data/processed/*.parquet.
- ✔ CA9, NDUFA4L2, ANGPTL4, EGLN3 and VEGFA significantly increased (padj<0.05) in RNA and in protein when measured; frequent 3p loss. tests/test_omics.py green.

**M3 Literature:** PubTator3 API → PMIDs of ccRCC + top 50 genes of M2, with normalised annotations. The relation-extractor subagent processes at most 100 abstracts with a closed schema {subject, relation ∈ [upregulated_in, downregulated_in, biomarker_of, target_of, drives, associated_with, inhibits], object, literal_sentence, pmid, confidence} and writes JSON to data/literature/. BM25 index of fragments.
- ✔ Script that checks that each literal_sentence appears in its abstract; those that do not are discarded; 0 relations without a PMID.

**M4 Knowledge graph:** nodes Gene, Protein, Pathway, Drug, Disease (MONDO:0005005), Dataset, Publication, Chunk, Evidence. Every relation goes through an Evidence node (type, statistic, source, date). Load M2, M3 and the cache of M5.
- ✔ Count report; 100 % of the relations have ≥1 Evidence with a resolvable source.

**M5 MCP servers** (FastMCP, stdio), registered in .mcp.json:
- omics-mcp: get_de_results(gene, layer), top_genes(layer, n), rna_protein_correlation(gene).
- kg-mcp: neighbors(entity), evidence_for(entity), search_literature(query), check_evidence_ids(ids).
- external-mcp: Open Targets GraphQL (target–disease association, tractability, drugs), STRING (interactions), UniProt (function). Responses cached on disk.
- ✔ One pytest test per tool, with real calls and cache.

**M6 Agents (Claude Code):**
- .claude/agents/omics-agent.md (model: sonnet): omics-mcp + kg-mcp only.
- .claude/agents/literature-agent.md (model: sonnet): kg-mcp only.
- .claude/agents/external-agent.md (model: sonnet): external-mcp only.
- .claude/agents/relation-extractor.md (model: sonnet): used in M3.
- .claude/commands/report.md (orchestrator, main session with Opus 5.5 medium): launches the 3 agents in parallel with the question; each writes JSON with evidence_ids in runs/<date>/; then it runs scripts/integrate.py (deterministic convergence score, weights in config.yaml) and scripts/verify.py (discards and records the nonexistent evidence_ids); finally it writes the interpretation paragraphs only from the verified JSON and writes runs/<date>/findings.json.
- ✔ `claude -p "/report" --model claude-opus-5-5` produces findings.json; verify.py reports 0 unsupported claims.

**M7 HTML report:** deterministic Jinja2 template (scripts/render.py) from findings.json. Sections: summary, findings per layer (volcano in Plotly), convergence table (top 25), interactive network (Cytoscape.js), targets with drugs (Open Targets), citations linked to PubMed, provenance (datasets, versions, date, models used) and limitations.
- ✔ A single reports/ccrcc_report.html that opens without a server; a validator checks that every claim links to an existing evidence_id.

**M8 Evaluation:** (a) recall of VHL, PBRM1, SETD2, BAP1, KDM5C, EPAS1, CA9, VEGFA, MTOR, HIF1A + the Open Targets top 20 for MONDO:0005005, measured in the convergence top 100; (b) 10 questions with a known answer in evals/qa.yaml, answered with `claude -p`.
- ✔ Recall ≥ 60 % and ≥ 8/10 correct, or an analysis of why not and what was changed. Results in evals/results.md.

**M9 Reproducibility:** `uv run ccrcc run-all` runs M1→M5 and the render; README with architecture, use, approximate quota consumption, how to move to Neo4j and how to add sc/spatial (Li 2022 Mendeley g67bkbnhhg, GSE175540, GSE156632).
- ✔ A clean run regenerates the report without errors.

**M10 Publication on GitHub:** upload the repository to GitHub (private by default) with `gh`. The README presents it as an analysis / case study of how to build a multi-omic agentic system to identify targets and their relevance (not as a reusable tool): question, design, decisions, results, evaluation and limitations. Raw CPTAC data and PubMed abstracts are not uploaded (they are regenerated with the scripts); code, configuration, agents, validated extracted relations, the HTML report and the evaluation are.
- ✔ `gh repo view` shows the repository with the last commit; no file with abstracts or raw matrices in the history.

## Definition of done
M0–M10 passed, `uv run pytest` green, reports/ccrcc_report.html generated with real data and evaluated in evals/results.md. If the Pro quota runs out half way, save the state in PROGRESS.md, note which milestone it stopped at and continue from there in the next usage window.

## Extension M13 (requested after reviewing v2)
Independent layers (somatic mutations CPTAC + TCGA with length correction, cis effect of copy number, DepMap 26Q1 dependency, replication and survival in TCGA-KIRC, phosphosites with protein-adjusted kinase activity, tumour purity), continuous convergence v3, separate target and biomarker profiles without literature or drug history, sensitivity to the weights (1,000 reweightings), verification of the numbers and direction of each claim against the cited evidence, evaluation against clinical RCC targets with a temporal holdout (first trial ≥ 2016) and ClearCode34, and agentic baselines (LLM without tools, replicates of `/report`).
- ✔ `run-all` reproduces M1–M12 and adds M13; 0 claims without evidence resolvable in the graph; `verify.py final` 0 unsupported claims (including the semantic check); valid report; `evals/results.md` with (a)–(e) and `evals/history.md` with the decisions and corrections.

## Extension M14 (requested after reviewing M13)
Reproducible spatial layer (seed per gene and a fixed marker-exclusion set), guard against stale narratives (`basis.json` with the fingerprint of each citable evidence; the final verification fails if it changed), discovery v2 with the M13 layers (replication, purity, prognosis, dependency) and lists by pathway, summary records per gene for single-cell and spatial, and a new run of `/report`.
- ✔ Identical spatial results with another gene list; `run-all` on the new run gives 0 stale claims; `verify.py final` 0 unsupported; valid report; tests green.

## Review of rigour, reproduction and visualisation (2026-11-01)

1. Verify each figure against its metric, sign and unit; test incorrect
   claims and describe the result as automatic controls, not complete
   scientific validation.
2. Compute the first clinical date among all phases and present the
   evaluation as retrospective as long as there are data after the cutoff.
3. Freeze sources, known versions, URLs and hashes; require those inputs and
   demonstrate a clean rebuild with the saved model answers.
4. Show absent, unfavourable and contradictory evidence per candidate, with
   the proposed purpose and its justification.
5. Separate the structural heuristic from the MGD predictions; incorporate experimental
   degrons and ternary complexes, residues, ligase, compound and sources.
6. Offer a viewer of real coordinates: grey surface, selected region
   in red, focus, transparency/cut and confidence where applicable.
7. **Clean the repository at the end:** review references and consumers of
   the files, remove intermediates and obsolete tests, adjust exclusions to
   prevent their reappearance and check that the run still works. Keep
   original data, frozen inputs and the evidence needed to reproduce
   or audit results. Record what is removed and why.
