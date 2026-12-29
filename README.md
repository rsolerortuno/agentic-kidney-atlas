# Clear Cell Kidney Cancer Target Atlas

[Manuscript validation, corrections and limits of automated checks](docs/manuscript-validation.md)

[![tests](https://github.com/rsolerortuno/agentic-kidney-atlas/actions/workflows/tests.yml/badge.svg)](https://github.com/rsolerortuno/agentic-kidney-atlas/actions/workflows/tests.yml)

**Which proteins are worth testing first as clear cell renal cell carcinoma (ccRCC) targets or biomarkers? This atlas ranks them by combining every public omic layer, from tumour RNA, protein and phosphorylation to single cells, tissue sections, cell-line screens and human genetics, and checks each sentence it writes against the evidence behind it.**

[**Explore the interactive atlas →**](https://rsolerortuno.github.io/agentic-kidney-atlas/) · [Guided tour](https://rsolerortuno.github.io/projects/agentic-kidney-atlas.html) · [Methods and results](GUIDE.md) · [Rebuild the atlas](docs/reproduction.md) · [Ulcerative colitis atlas, same engine](https://github.com/rsolerortuno/agentic-colitis-atlas)

## Why combine every omic

Each omic answers one question and has one blind spot. RNA is not protein, tumour tissue mixes cancer cells with immune and stromal cells, a surface marker does not say whether the cancer cell needs the protein, and drug databases only know what has already been tried. A target picked from one layer inherits that layer's blind spot.

**CA9 shows the problem.** It stayed in the top ten in **89% of 1,000 runs** that varied the weights given to the types of evidence. Yet none of the expression-based target picks met the atlas criteria for a cancer-cell dependency. A protein can mark a tumour even when the cancer cells can survive without it, and the cell-line screens are the layer that tells the two apart. That decides whether to study a protein as a surface marker or as a possible vulnerability.

So the atlas asks every layer its own question about the same gene, puts the answers on one scale, and ranks a gene highly when several layers agree.

## How the omics add up

Every layer has one of three roles, defined under the table, so none is left out.

| Omic layer | Question it asks | Role |
| --- | --- | --- |
| Tumour against matched normal: RNA, protein, phosphorylation (CPTAC, 110 tumours) | Is the gene higher in tumours, and is the protein, where drugs act, higher too? | **Score**: omics (one stream, so RNA alone cannot dominate), kinase activity · **Lights**: reproducible, protein |
| Copy number and somatic mutations | Does a gain or loss explain it, and is the gene a recurrent driver? | **Score**: copy number, genetics · **Light**: causal genetics |
| Replication and outcome: TCGA-KIRC, four GEO cohorts, survival, grade and subtypes | Does it replicate, and does it track outcome? | **Score**: replication, biomarker profile · **Light**: reproducible |
| Cell-line CRISPR screens (DepMap) | Do cancer cells need the gene? | **Score**: dependency |
| Tumour purity and immune estimates | Do tumour cells make the signal, or infiltrating cells? | **Score**: target profile · **Light**: tissue change |
| Single cells, 2 atlases | Which cell makes it? | **Light**: cell source |
| Tissue sections (16 Visium) | Where does it sit, and next to which cells? | **Context** |
| Human genetics: Open Targets, Mendelian randomisation (plasma, kidney tissue, immune cells) | Does the gene change the risk of the cancer? | **Score**: genetics (Open Targets, somatic recurrence) · **Light**: causal genetics |
| Treatment response, pathways, cell-to-cell signalling | Which circuits drive the tumour, and who responds to which drug? | **Context** |
| Literature | What is published, checked word for word? | **Score**: literature · **Light**: literature |
| Drugs, tractability, surface proteins, normal-organ proteome, mouse models | Can a drug or antibody reach it, would it harm vital organs, what does the mouse knockout show? | **Score**: tractability · **Lights**: druggable, safety, mouse kidney |

- **Score** adds points to the scores that rank every gene: the convergence score (seven streams) and the target and biomarker profiles, which use measurements only. Each stream is scaled from 0 to 1 and multiplied by a weight fixed in [`config.yaml`](config.yaml) before the results were examined. In the convergence score no stream can supply more than 2 of the 8 points.
- **Light** is a green, amber, red or grey check that each listed gene gets for each question. Green adds 2 points, amber 1 and red takes away 1. Grey means no data and adds nothing, so a gene never gains from a missing measurement. The mouse light is shown but not scored. Mendelian randomisation sets a light but is in no score, because it measures inherited risk, not the state of the tumour.
- **Context** appears in the report and is read by the specialist agents, but changes no number.
- **Declared gaps.** A layer that cannot be built is declared, not dropped: no public kidney cell-type eQTL or population-scale survival GWAS exists, IMmotion151 and the TCGA-KIRC controlled tier need controlled access, and the host microbiome is not built ([coverage standard](https://github.com/rsolerortuno/agentic-colitis-atlas/blob/main/docs/coverage-standard.md)).

## How it works, step by step

1. **Measure.** Python runs every statistic on public data: tumour against matched normal, copy number, mutations, second cohorts, clinical trials, single cells, tissue sections, cell-line screens and drug databases. No language model sees raw data or computes a number.
2. **Store with receipts.** Each result enters a knowledge graph as a claim attached to an evidence record that holds the value, the dataset and the date. The database refuses a claim without a record.
3. **Score.** Fixed rules turn the layers into a ranking of about 19,000 genes, with an interval from 1,000 random re-weightings, and into nine lights for every listed gene.
4. **Interpret.** Six specialist agents read the graph through five MCP servers, each with its own limited tools, and write short findings: omics, cells, pathways and cell-to-cell signalling, external genetics and drugs (germline Mendelian randomisation included), literature, and translational questions (treatment response, subtypes, antibody conjugates, immune environment, replication). An orchestrator chooses five targets to test first from each of four lists and writes the summary.
5. **Verify.** A checker tests every sentence. The cited record must exist and belong to the same gene, each number must match its field with the right sign and unit, the up or down wording must agree with the data, and the record must not have changed since the agent read it. Sentences that fail are removed. A reader agent then splits every claim and checks it against the record it cites (its quote must be verbatim), and an oncologist agent reviews the decision, with a PubMed citation for every fact it adds. The published report is the complete run of Block 18 v2 (`runs/2026-12-28`, a copy of `2026-12-26_v2decision1` under a dated name): 20 decision slots, 212 statements with none unsupported, 942 claims read, a review of 20 cards on Sonnet 5.5; the earlier published run (2026-11-03) had no decision, reading check or review (results in `evals/history.md`) ([what the two atlases share and where they differ](docs/agentic-layer-parity.md)).
6. **Render.** Python builds the interactive report. No language model writes a number or the HTML.

![Architecture of the atlas: public data layers, deterministic analysis, evidence graph, MCP servers, agents, checks and the interactive report](assets/architecture.png)

## Explore it

| Question | Where to look in the atlas |
| --- | --- |
| Does the signal replicate? | Compare RNA and protein in 110 discovery tumours with protein measurements from 111 additional tumours. Check survival associations in TCGA-KIRC. |
| Which cells carry it? | Compare single-cell data with 38,836 Visium spots across 16 tissue sections. Check normal tissues before interpreting tumour specificity. |
| What kind of target might it be? | Compare surface-protein evidence, DepMap CRISPR screens and PRISM drug responses. Rotate the 3D model to inspect predicted pockets and structural confidence. |

For a second route through the data, compare **CD70** and **ENPP3** with the biomarker candidates **PSAT1** and **PCK1**, then inspect the treatment-response evidence from IMmotion150 and CheckMate 025.


## Ask it from your own AI app

You can put this atlas inside Claude Desktop, Claude Code, Codex or Antigravity and ask it questions in plain words. The server (`kidney-atlas`) is read-only and offline: it opens a local copy of the evidence graph, never writes to it and makes no network call. Four steps, about five minutes:

1. **Get the code and its environment** (you need [uv](https://docs.astral.sh/uv/)): `git clone https://github.com/rsolerortuno/agentic-kidney-atlas` then, inside the folder, `uv sync --frozen`.
2. **Download the evidence package** (35 MB): [ccrcc-atlas-package-2026.12.29.zip](https://github.com/rsolerortuno/agentic-kidney-atlas/releases/download/atlas-package-2026.12.29/ccrcc-atlas-package-2026.12.29.zip). Check it before you use it: `Get-FileHash .\ccrcc-atlas-package-2026.12.29.zip -Algorithm SHA256` must print `c0b1949939c959814b3b2a63cad66f03b102f217f2f69d02b058401c261e98fe`. The package holds the evidence graph of this atlas, the same records the report cites, with the HGNC alias and previous symbols (`aliases.json`), so that it resolves a gene by an old name with no repository. It leaves out, because of publisher licences, the verbatim PubMed sentences and the registry of PubMed quotes (`pubmed_quotes.json`), and it holds no raw matrices or images.
3. **Install it.** Nothing leaves your machine: `uv run ccrcc-atlas install ccrcc --source .\ccrcc-atlas-package-2026.12.29.zip`, then `uv run ccrcc-atlas doctor` (it re-checks the SHA-256 of every file).
4. **Connect your app.** `uv run ccrcc-atlas mcp config --client claude-desktop` prints the block to paste into its configuration file (Claude Desktop: Settings, Developer, Edit config; then restart it). For Claude Code use `--client claude-code-command`; for Codex `--client codex`; for Antigravity `--client antigravity`. The Microsoft Store version of Claude Desktop keeps its file in another folder: see [docs/mcp-setup.md](docs/mcp-setup.md).

Then ask. Three questions to start with; the tools return records with their evidence ids and the app writes the answer:

| You ask | The atlas returns (real records of the installed package) |
| --- | --- |
| "With kidney-atlas, what does the atlas hold for CA9 in clear cell renal carcinoma? Cite the evidence ids." | RNA up in the CPTAC discovery tumours (log2FC 6.31, adjusted p 1.7e-49) and in TCGA-KIRC (log2FC 9.71); no survival association in TCGA-KIRC (hazard ratio per SD 0.99, adjusted p 0.93); not a DepMap dependency (mean effect 0.05) |
| "Is ENPP3 up in more than one cohort?" | CPTAC RNA log2FC 3.90 (adjusted p 5.7e-33), TCGA-KIRC RNA log2FC 5.56, and the confirmatory CPTAC proteome +1.90 |
| "Check this sentence against the atlas: CA9 RNA is lower in tumour than in normal kidney (log2FC 6.31)." | Rejected: the text says down next to a log2FC of the opposite sign. With "higher" the same sentence passes; with log2FC 9.99 it fails as an unmatched number |

Every figure the app writes can be checked with the tool `verify_claims`, which is the same verifier the atlas uses on its own agents. The answers stand on the frozen evidence (each record names its cohort and date); this is a research tool, not clinical advice. Other commands, the eight tools and the two guided prompts are in [docs/mcp-setup.md](docs/mcp-setup.md).

## How far to trust it

| Question | What we measured |
| --- | --- |
| Does it recover known targets? | Across 75 clinical kidney cancer targets the target profile scored **0.90 AUROC** against **0.86** for predicted tractability alone. Only 1 of 6 targets first trialled from 2016 onwards reached the top 100, and removing ligand history lowered AUROC from 0.89 to 0.67; three of the six are PARP family genes ([full evaluation](evals/results.md)). |
| Does every layer pull its weight? | In the target profile only predicted tractability is detectably needed. Leaving one stream out at a time, the AUROC falls from 0.90 to 0.72 without it and does not move detectably without any other stream ([ablation, post hoc](evals/block13/b16_ablation_ccrcc.json)). The overall Open Targets association scores 0.83, but it contains the known-drug evidence that defines the labels. The other layers stay because each asks a question the benchmark cannot, such as whether the cancer cell needs the gene. |
| Does it hold on data it never saw? | Public tumour-normal cohorts that played no part in building the atlas agree with its tumour effects (Spearman rho 0.86, 0.81 and 0.68 in three cohorts, and 0.66 against an independent renal proteome; [held-out validation](https://github.com/rsolerortuno/agentic-colitis-atlas/tree/main/evals/heldout_v4)). The plasma Mendelian-randomisation control is not met (1 of 3 known proteins recovered), so that layer is read as leads. |
| Are the written findings right? | Automated rules flagged none of the 212 statements of the published run, and a reader agent found 46 of its 942 claims unsupported (1 contradicted, 45 not in the cited record). When we deliberately reversed directions in the 118 statements of the earlier run, the verifier caught 74% of the changes in sentences that cite expression evidence (14 of 19) but only 28% of all reversals (15 of 54), because literature and treatment sentences are not direction-checked ([limits of the checks](docs/numeric-claims.md)). |
| What happens when a check fails? | The check against a silently swapped cohort, built for the colitis atlas, caught 0 of 19 swapped-cohort statements here until it was ported; after the port it caught 19 of 19 and flagged none of the 19 honest citations. |

See also: [single agent against a team](benchmarks/architecture_pipeline/README.md).

## Run it yourself

You need [uv](https://docs.astral.sh/uv/).

```bash
uv sync --frozen
uv run pytest -q -m "not network"    # the tests that need no downloaded data
```

The full rebuild, `uv run ccrcc run-all`, runs offline from a retained snapshot of the inputs that is not uploaded here, and refuses to run if any file differs from its recorded hash ([step-by-step guide](docs/reproduction.md)). To query the frozen evidence from your own AI client through MCP, see the [setup guide in the colitis repository](https://github.com/rsolerortuno/agentic-colitis-atlas/blob/main/docs/mcp-setup.md).

## Where things are

| Path | What it holds |
| --- | --- |
| `config.yaml` | every threshold and weight, fixed before the results were examined |
| `src/ccrcc/` | the code: statistics, graph, scoring, verifier, report |
| `.claude/agents/` | the specialist agents and their tools |
| `runs/` | saved agent outputs and their verification |
| `evals/` | benchmarks, validations and the [history of every change](evals/history.md) |
| `benchmarks/` | single agent against team, interpretation and full pipeline |
| `docs/` | reproduction, limits of the checks and audits |
| `reports/` | the interactive HTML report |

## Limits, licence and citation

**Research limits.** These public-data analyses generate hypotheses. The project has not tested its candidates in the laboratory or in patients. A gene missing from a layer, such as CA9 and CD70 in the confirmatory proteome, is untested, not unreplicated.

[Licence: MIT for code](LICENSE), [CC BY 4.0 for reports and documents](THIRD_PARTY_NOTICES.md#licence-of-the-original-material) · [Third-party notices](THIRD_PARTY_NOTICES.md) · [How to cite](CITATION.cff)
