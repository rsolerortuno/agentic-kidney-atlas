# The MCP servers of the ccRCC atlas

The six specialist agents, the orchestrator and the reviewer do not read files or call APIs by themselves: they call **tools** of five MCP servers that this
repository starts over stdio. Every number a specialist writes comes back from one of these tools with an evidence id. This page says what the servers are, how a
client starts them, which variables change their behaviour and where the other, read-only server of the atlas lives.

## The five servers

`.mcp.json` (repository root) starts each one with `uv run --quiet python -m ccrcc.mcp_servers.<name>`. Claude Code reads that file when it opens the
repository; a tool is addressed as `mcp__<server>__<tool>` (for example `mcp__omics-mcp__get_de_results`). The agents' own tool lists are in the front matter of
`.claude/agents/*.md`. Every server is a `FastMCP` subclass, `AuditedServer` (`src/ccrcc/mcp_servers/common.py`), which wraps each tool as it is registered.

| Server | Module | Tools | What it answers |
|---|---|---|---|
| `omics-mcp` | `ccrcc.mcp_servers.omics` | 14 | CPTAC tumour-versus-normal RNA, protein and phosphosite change, copy number, somatic recurrence, DepMap dependency, TCGA-KIRC replication, purity, normal tissue, drug response |
| `kg-mcp` | `ccrcc.mcp_servers.kg` | 10 | the evidence graph: neighbours, evidence of a gene, literature search, id checks, numeric annotation, the convergence ranking, PubMed search and abstracts |
| `external-mcp` | `ccrcc.mcp_servers.external` | 8 | Open Targets, STRING, UniProt, germline Mendelian randomisation (plasma, kidney tissue, immune cells), mouse kidney phenotypes |
| `cell-mcp` | `ccrcc.mcp_servers.cell` | 12 | cell type of origin, pseudobulk tumour against proximal tubule, spatial context, structure, discovery screen, treatment response, subtypes, ADC and immune profiles |
| `pathway-mcp` | `ccrcc.mcp_servers.pathway` | 4 | PROGENy pathway activity, transcription-factor activity, the TFs that change most, ligand-receptor communication |

48 tools in all. The tools of each server, with the first sentence of their description:

**`omics-mcp`** (14 tools)

| Tool | What it answers |
|---|---|
| `get_de_results` | Tumor-vs-normal differential expression for one gene in CPTAC ccRCC. |
| `top_genes` | Top differentially expressed genes in one layer ('rna', 'protein', 'phospho'), ranked by /log2FC/ among genes passing padj and fold-change thresholds. |
| `rna_protein_correlation` | Spearman correlation between RNA and protein abundance across CPTAC ccRCC tumors for one gene. |
| `cnv_frequency` | Fraction of CPTAC ccRCC tumors with copy-number loss / gain (/log2 ratio/ > 0.2) for one gene, plus its chromosome arm. |
| `mutation_recurrence` | Somatic nonsynonymous mutation recurrence in ccRCC (CPTAC discovery patients + TCGA-KIRC, 511 tumours), tested against a background rate scaled by the gene's coding length (so long genes such as TTN are not called drivers). |
| `cis_copy_number` | Does the gene's copy-number change move its own RNA / protein in CPTAC tumours? |
| `depmap_dependency` | DepMap Public 26Q1 CRISPR (Chronos) dependency: mean gene effect in clear cell RCC lines vs all other lines (more negative = more essential), fraction of ccRCC lines with effect < -0.5, selectivity (other - ccRCC), Welch BH q-value and whether the gene is a common essential (dependent in >= 90 % of all lines: toxicity risk). |
| `tcga_replication` | External replication in TCGA-KIRC: paired tumour vs adjacent normal RNA (72 pairs; log2FC, BH q) and univariate Cox regression of overall survival on standardized tumour expression (log HR per SD, BH q). |
| `purity_effect` | Tumour purity (ESTIMATE) check: Spearman of tumour expression with purity (negative = comes with stroma / immune cells) and the paired log2FC extrapolated to a pure tumour (purity = 1) with its standard error, for RNA and protein. |
| `normal_tissue_protein` | Protein in vital normal organs (GTEx proteome, Jiang et al. |
| `drug_response` | Do compounds against this gene's product kill ccRCC cell lines more than other lines? |
| `phosphosites` | Site-level tumour vs normal phosphorylation for one gene (CPTAC BCM pipeline, paired t-test, BH), with the site change adjusted for the protein's own change. |
| `kinase_activity` | Inferred kinase activity in tumours vs normal (KSEA on protein-adjusted phosphosite changes, OmniPath kinase-substrate relations). |
| `confirmatory_replication` | Does the protein (and phosphosite) change replicate in the confirmatory CPTAC cohort? |

**`kg-mcp`** (10 tools)

| Tool | What it answers |
|---|---|
| `neighbors` | Neighbors of a graph entity (gene symbol, node id such as 'MONDO:0005005', 'PMID:123', drug name). |
| `evidence_for` | All evidence records attached to an entity's relations (omics statistics, literature sentences with PMID, Open Targets scores, drugs, STRING, UniProt). |
| `search_literature` | BM25 search over sentences of the ingested ccRCC abstracts. |
| `check_evidence_ids` | Check which evidence ids exist in the graph. |
| `get_evidence` | Full records for a list of evidence ids (max 50). |
| `numeric_annotation` | Build the exact annotation a number needs to pass verification (docs/numeric-claims.md). |
| `convergence_ranking` | Deterministic ranking from the latest scripts/integrate.py run. |
| `gene_scores` | Where one gene sits in the convergence ranking and in the target / biomarker profiles (rank, score, components, robustness interval). |
| `pubmed_search` | Search PubMed (NCBI E-utilities) for papers outside the local corpus: PMID, title, journal, year, publication types, whether it is citable (a peer-reviewed journal article, not retracted) and the abstract. |
| `pubmed_abstract` | One PubMed record with its full abstract, publication types and whether it is citable. |

**`external-mcp`** (8 tools)

| Tool | What it answers |
|---|---|
| `open_targets_association` | Open Targets Platform overall association score between a gene and clear cell renal carcinoma (MONDO_0005005), its rank among associated targets, and the evidence_id. |
| `open_targets_target` | Open Targets target profile: tractability (small molecule, antibody, PROTAC), known drugs with maximum clinical stage, and Reactome pathways. |
| `string_interactions` | High-confidence (score >= 0.7) STRING protein interaction partners for a gene. |
| `uniprot_entry` | UniProtKB/Swiss-Prot entry for the human gene: accession, protein name, function, subcellular location. |
| `disease_top_targets` | Top Open Targets associated targets for ccRCC (MONDO_0005005), with scores. |
| `mendelian_randomization` | Germline Mendelian randomisation of a gene's level on the risk of DEVELOPING ccRCC (outcome GWAS GCST90320058, Purdue 2024). |
| `mr_hits` | Genes with the strongest germline Mendelian-randomisation evidence for the risk of developing ccRCC in one layer (layer: plasma, kidney_tissue_eqtl, kidney_tissue_sqtl, kidney_tissue_tuqtl or immune_cell), ordered by p: odds ratio per SD, p, BH q, instruments, direction and colocalisation. |
| `mouse_phenotype` | Mouse models (MGI): single-gene genotypes (conditional knockouts included) with a kidney phenotype, and among them kidney tumour terms. |

**`cell-mcp`** (12 tools)

| Tool | What it answers |
|---|---|
| `celltype_expression` | Which cell types express a gene in ccRCC (Li et al. |
| `tumor_cell_vs_proximal_tubule` | Pseudobulk differential expression of a gene between ccRCC tumor cells and normal proximal tubule cells (the cell of origin), paired by donor. |
| `spatial_context` | In situ context of a gene (Li et al. |
| `structure_pockets` | AlphaFold model quality and detected cavities with a descriptive structural-context heuristic in [0, 1]. |
| `structural_context_ranking` | Candidate genes ranked by their best structural-context score, with the cell type that expresses them in the tumor. |
| `novel_targets` | Under-studied, undrugged target candidates from the discovery screen, ranked by novelty score. |
| `discovery_profile` | Discovery-screen profile of one gene: literature volume (ccRCC and overall), clinical drugs, tractability, location, vital-organ expression (Human Protein Atlas), grade association, novelty score and status. |
| `treatment_response` | Does the gene predict response to treatment in kidney cancer trials? |
| `subtype_profile` | Does the gene differ between tumour subgroups? |
| `adc_profile` | Suitability as an antibody-drug conjugate or radioligand target: surface topology (UniProt), tumour increase, staining in vital normal tissues (Human Protein Atlas immunohistochemistry, levels 0 none to 3 high), kidney staining, share of tumour cells expressing it in the weakest quarter of donors, the 0-1 suitability score and its rank. |
| `immune_profile` | Immune-target profile: share of the gene's tumour transcripts made by immune cells, Spearman correlation across CPTAC tumours with CD8 T cells, regulatory T cells, M2 macrophages and the xCell immune score, log hazard ratio on atezolizumab + bevacizumab, and the immune-target score and rank. |
| `sc_replication_check` | Is the cell-type attribution the same in a second single-cell dataset (Zhang 2021, 7 ccRCC donors)? |

**`pathway-mcp`** (4 tools)

| Tool | What it answers |
|---|---|
| `pathway_activity` | PROGENy pathway activity (Androgen, EGFR, Estrogen, Hypoxia, JAK-STAT, MAPK, NFkB, PI3K, TGFb, TNFa, Trail, VEGF, WNT, p53), tumour vs normal in each of two cohorts (CPTAC and TCGA-KIRC: t and BH padj) and the number of cohorts with a significant increase or decrease. |
| `tf_activity` | Transcription-factor activity (CollecTRI regulons, decoupler ulm) of one TF, tumour vs normal in CPTAC and TCGA-KIRC. |
| `top_tfs` | TFs whose inferred activity changes in the most cohorts (then by mean t), up or down in the tumour. |
| `communication` | Ligand-receptor pairs that involve a gene (as ligand or receptor subunit) between the cell groups of the ccRCC single cell data: sender and receiver groups, score (ligand pseudobulk CPM/100 in the sender x receptor in the receiver) in tumour and in adjacent normal, and log2 change. |

## Using them from Claude Code

- **Interactive:** open the repository in Claude Code and approve the project servers. The six specialists and the reviewer each have the tools of their own
  front matter; the orchestrator calls the specialists with `Agent`.
- **Headless:** the launchers (`scripts/run_informe.ps1` and `.sh` for the complete command, `scripts/run_informe_k20.ps1` for the k = 20 benchmark runs and the
  complete run of Block 18 v2) call `claude -p` with `--mcp-config .mcp.json` and an allow-list. A server missing from the allow-list has its tools denied in
  headless mode, so the specialists that need it cannot work; `tests/test_launchers_allow_every_server.py` fails when a launcher forgets one.
- **By hand:** `uv run python -m ccrcc.mcp_servers.omics` starts a server on standard input and output; it is meant for a client, not for a person.

## Variables the servers read

| Variable | Effect | Default |
|---|---|---|
| `CCRCC_RUN_DIR` | the run folder the tools read (`convergence.json`, the basis of the run); set in `.mcp.json` from the shell's variable, so a benchmark run is isolated in `runs/<name>` | the published run |
| `ATLAS_BLINDING_MAP` | path to a seeded map: every gene symbol, alias and protein name in a reply becomes an opaque id (`GENE_00017`), and the opaque ids in a request are decoded (`docs/epistemic-blinding.md`) | off: the reply is exactly what the tool returned |
| `ATLAS_FAULT_SPEC` | path to a fault specification: the tool returns a corrupted record in one of six modes (`docs/fault-injection.md`) | off: the reply is the same object |

The two audits are applied at the server boundary, once per call, whatever path built the reply.

## What they read and what they write

The servers read the local data (`data/processed`, the graph `data/graph/kg.sqlite`) and write no analysis result to the graph or to a run. Two things reach outside:
the PubMed tools of `kg-mcp` (`pubmed_search`, `pubmed_abstract`) ask NCBI's E-utilities, and `external-mcp` asks Open Targets, STRING and UniProt; the answers of
`external-mcp` are cached under `data/cache_agent/`, never in the frozen input tree `data/cache/`. A quote that the reviewer brings from PubMed is checked and registered by
`src/ccrcc/pubmed_quotes.py` (`docs/expert-review.md`), not by the server.

## Other clients: the read-only atlas package (`ccrcc-atlas`)

Claude Desktop, Claude Code, Codex CLI, Antigravity and any other MCP client can query the frozen atlas through `kidney-atlas`, a small read-only server of this repository
(`src/ccrcc/atlas_app`). It is independent: it needs no other repository, no Docker, no FastAPI and no LangGraph, makes no network call and no paid API call, and reads
only an installed package, never `data/raw` and never the working graph.

**0. Without the graph: the published package.** The evidence graph is not in this repository (`data/graph/` is git-ignored: it is rebuilt from the public sources). The clean package built from it is a release asset, so anyone can install it without rebuilding:

1. **Download the evidence package** (35 MB): [ccrcc-atlas-package-2026.11.03.zip](https://github.com/rsolerortuno/agentic-kidney-atlas/releases/download/atlas-package-2026.11.03/ccrcc-atlas-package-2026.11.03.zip). Check it before you use it: `Get-FileHash .\ccrcc-atlas-package-2026.11.03.zip -Algorithm SHA256` must print `07d053842a4740f877474da3d7d243c5063fc3ed284c96e55ab75ad7f3e5cb63`. The package holds the evidence graph of this atlas, the same records the report cites, without the verbatim PubMed sentences (publisher licences) and without the raw matrices or images.
2. **Install it.** Nothing leaves your machine: `uv run ccrcc-atlas install ccrcc --source .\ccrcc-atlas-package-2026.11.03.zip`, then `uv run ccrcc-atlas doctor` (it re-checks the SHA-256 of every file).
3. **Connect your app.** `uv run ccrcc-atlas mcp config --client claude-desktop` prints the block to paste into its configuration file (Claude Desktop: Settings, Developer, Edit config; then restart it). For Claude Code use `--client claude-code-command`; for Codex `--client codex`; for Antigravity `--client antigravity`. The Microsoft Store version of Claude Desktop keeps its file in another folder: see [docs/mcp-setup.md](docs/mcp-setup.md).

The asset, its size and its SHA-256 are also in `reproducibility/atlas_package_release.json`. Questions to try once it is connected:

| You ask | The atlas returns (real records of the installed package) |
| --- | --- |
| "With kidney-atlas, what does the atlas hold for CA9 in clear cell renal carcinoma? Cite the evidence ids." | RNA up in the CPTAC discovery tumours (log2FC 6.31, adjusted p 1.7e-49) and in TCGA-KIRC (log2FC 9.71); no survival association in TCGA-KIRC (hazard ratio per SD 0.99, adjusted p 0.93); not a DepMap dependency (mean effect 0.05) |
| "Is ENPP3 up in more than one cohort?" | CPTAC RNA log2FC 3.90 (adjusted p 5.7e-33), TCGA-KIRC RNA log2FC 5.56, and the confirmatory CPTAC proteome +1.90 |
| "Check this sentence against the atlas: CA9 RNA is lower in tumour than in normal kidney (log2FC 6.31)." | Rejected: the text says down next to a log2FC of the opposite sign. With "higher" the same sentence passes; with log2FC 9.99 it fails as an unmatched number |

**1. Install a package** (it lives outside the repository, in `%LOCALAPPDATA%\agentic-kidney-atlas`, or in `ATLAS_HOME`, or in `--home`):

```powershell
uv run ccrcc-atlas install demo                 # a synthetic package of about 50 KB, redistributable
uv run ccrcc-atlas install ccrcc                # exported from this repository's data/graph/kg.sqlite, opened read-only
uv run ccrcc-atlas install ccrcc --local-full   # private local research only: keeps the verbatim PubMed text, marked redistributable=false
uv run ccrcc-atlas install ccrcc --source <dir-or-zip> # a package folder (manifest.json and its files) or the downloaded .zip
uv run ccrcc-atlas doctor                       # SHA-256 of every file, read-only opening, schema
uv run ccrcc-atlas update ccrcc                 # atomic: the active version stays if the new one fails its checks
uv run ccrcc-atlas rollback ccrcc
uv run ccrcc-atlas remove ccrcc
uv run ccrcc-atlas explore --atlas ccrcc --gene CA9     # offline, no model
```

The clean export leaves out the evidence types that hold verbatim PubMed text (`literature_relation`, `literature_review`, `pubmed_quote`, `chunk`: mixed publisher
licences); the graph file is never written and its SHA-256 is the same after an export.

**2. Print the configuration of your client** (the absolute path of the Python that prints it is in the block, so run it from this repository's `.venv`):

```powershell
uv run ccrcc-atlas mcp config --client claude-desktop   # JSON
uv run ccrcc-atlas mcp config --client claude-code      # JSON for .mcp.json
uv run ccrcc-atlas mcp config --client claude-code-command   # the one-line `claude mcp add`
uv run ccrcc-atlas mcp config --client codex            # TOML for ~/.codex/config.toml, with startup_timeout_sec = 30
uv run ccrcc-atlas mcp config --client antigravity      # JSON
```

Claude Desktop reads `%APPDATA%\Claude\claude_desktop_config.json`; the Microsoft Store (MSIX) installation reads the copy under
`%LOCALAPPDATA%\Packages\Claude_<package id>\LocalCache\Roaming\Claude\claude_desktop_config.json` (the folder name ends with the id of your installation). Paste the block, restart the client.
Nothing in this repository edits a client's own configuration.

**3. The eight tools and two prompts.** `list_atlases`, `list_cohorts`, `explore_gene` (the evidence of a gene in the order the atlas reads it: tumour against normal in RNA
and protein, replication, purity, dependency, mutation and copy number, cells, surface and safety, genetics, drugs), `search_evidence`, `get_evidence`, `plot_data_gene`
(series of verified values for a chart), `numeric_annotation` and `verify_claims` (the native verifier of this repository, `ccrcc.verify`: cited ids exist and belong to the
gene, numbers and direction agree with the record, the cohort named in the sentence is the cohort of the record); prompts `verified_atlas_answer` and `atlas_with_literature`.
A client decides when to call `verify_claims`; it does not replace independent scientific review.

It exposes the graph and the verifier, not the analysis tools of the five servers above.
