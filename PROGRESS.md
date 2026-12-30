# PROGRESS

Spec: [OBJECTIVE.md](OBJECTIVE.md). A milestone is closed only when its check passes; evidence is recorded below.

**Current milestone:** Block 18 v2 (Claude arm), standalone read-only MCP package (`kidney-atlas`), and scientific integrity audit branch `audit/validate-t00-t03-20261229` (2026-12-29). M0-M16 are the first table below; the sections after it follow in date order through Block 18 v2 and repair readiness.

| Milestone | Status | Evidence |
|---|---|---|
| M0 Environment | ✅ passed | uv 0.13.6 (winget, user scope); Python 3.12.16 managed by uv; `uv run python -c "import pandas, mcp, networkx"` → ok; `uv run pytest` → 1 passed |
| M1 Data | ✅ passed | `data/raw/manifest.json` (URL, UTC date, sha256, dims). 110 tumors in every tumor matrix; normals: proteome 84, phospho 84, RNA 75. HGNC 45,289 rows. `tests/test_data.py` green |
| M2 Omics analysis | ✅ passed | `data/processed/*.parquet`. Paired t-test (matched cases) + BH. RNA: CA9 log2FC 6.31, NDUFA4L2 6.75, ANGPTL4 5.57, EGLN3 4.41, VEGFA 2.92 (all padj < 1e-32). Protein: CA9 2.27, NDUFA4L2 3.77, ANGPTL4 1.73 (padj < 1e-35). EGLN3 is not in the CPTAC proteome; VEGFA protein has 14 tumor / 4 normal values (not testable). 3p is the top arm loss (median loss frequency 0.80). ID mapping: 18,304 approved, 980 via previous/alias symbol, 684 unmapped. `tests/test_omics.py` green |
| M3 Literature | ✅ passed | PubTator3: 319 publications (top 100 disease hits + 5 per top-50 omics gene, searched with the literature-era symbol, e.g. NDUFA4L2 for HGNC COXFA4L2), 7,270 normalized annotations, 3,487 sentence chunks with a BM25 index (`ccrcc.search`). 100 abstracts in 4 batches processed by 4 `relation-extractor` subagents (Sonnet 5.5): 198 relations, 198 kept / 0 rejected by the verbatim validator (82 PMIDs). Validator negative tests (paraphrase, out-of-schema relation, foreign PMID, bad confidence, invalid JSON) pass. `tests/test_literature.py` green |
| M4 Knowledge graph | ✅ passed | `data/graph/kg.sqlite` via `GraphStore` (SQLite + NetworkX view). Nodes: 18,964 Gene, 300 Protein, 634 Pathway (Reactome), 365 Drug (ChEMBL), 1 Disease (MONDO:0005005), 4 Dataset, 318 Publication, 3,487 Chunk, 81 Concept. 91,304 claims, each through an Evidence record (omics_de 35,721; omics_cnv 1,510; RNA–protein 7,130; literature_relation 198; Open Targets association 1,990 / drug 401 / tractability 300; STRING 2,367; Reactome 953; UniProt 300; PubTator 976; provenance 3,487). **claims_without_resolvable_evidence = 0**; schema enforces `evidence_id NOT NULL` + FK. `tests/test_graph.py` green |
| M5 MCP servers | ✅ passed | FastMCP (mcp 1.30, pinned <2 because 2.x renamed FastMCP) stdio servers registered in `.mcp.json`: omics-mcp (get_de_results, top_genes, rna_protein_correlation, cnv_frequency), kg-mcp (neighbors, evidence_for, search_literature, check_evidence_ids, get_evidence, convergence_ranking), external-mcp (open_targets_association, open_targets_target, string_interactions, uniprot_entry, disease_top_targets). External responses cached in `data/cache/`. One test per tool + stdio `list_tools` smoke test per server: `tests/test_mcp.py` green (28/28 total) |
| M6 Agents | ✅ passed | `.claude/agents/` (omics-agent, literature-agent, external-agent, relation-extractor; all `model: sonnet`), `.claude/commands/report.md` (orchestrator), `scripts/integrate.py` (convergence v2), `scripts/verify.py` (existence + **gene-linked** evidence), `scripts/assemble.py`. **Official check:** `claude -p "/report" --model claude-opus-5-5` (via `scripts/run_report.ps1`, which adds `--mcp-config .mcp.json --allowedTools ...` and reloads PATH) generated `runs/2026-10-31/findings.json`: agents 15/12/14 findings → verify kept 15/11/14; **`verify.py final`: 64 statements, unsupported claims: 0**. Log: `runs/2026-10-31/report_headless.log`. The earlier session-orchestrated run is archived in `runs/archive/`. Fixes needed on the way: PowerShell permission rule (Windows), PATH reload for `uv`, no concurrent `claude -p` runs (MCP startup contention), run-folder selection restricted to dated folders |
| M7 HTML report | ✅ passed | `reports/ccrcc_report.html` (6.4 MB, self-contained: inline Plotly + Cytoscape.js, opens without server or network). Sections: summary, prioritized candidates, convergence table (top 25), omics with RNA/protein volcanoes, literature, druggability, integration, interactive network, provenance (sha256, models, verification), limitations, evidence appendix. `scripts/validate_report.py`: 84 claims, 282 distinct evidence ids (all in graph, all with anchors), 391 citation links, 0 broken, 0 external resources → **report valid**. Visually checked in the browser, no console errors |
| M8 Evaluation | ✅ passed (recall via analysis clause; QA 10/10) | `evals/results.md`, `evals/history.md`. (a) Recall of 23 known genes in top 100: **22 %** (< 60 %). v1 13 % → v1.1 22 % (bug fix: druggability fetched with stale weights) → v2 22 % (one change decided before measuring: Open Targets overall score → genetics datatypes; literature also uses OT text mining). Analysis: known genes are mostly mutational drivers with unchanged bulk expression, mutation data are out of spec, OT has a uniform pan-cancer somatic score; still 42× random, median rank 309/19,161, recall@1000 74 %. No further tuning. (b) Known-answer questions with **`claude -p` (Sonnet 5.5) + MCP servers: 10/10** (answers cite evidence ids; q08 key updated to the v2 ranking, documented) |
| M9 Reproducibility | ✅ passed | `uv run ccrcc run-all` from scratch (deletes processed data, graph and literature tables): download (sha256) → omics (71 s) → literature (frozen PMID lists in `query_log.json`, deterministic batches, 198/198 relations re-validated) → enrichment (cache) → graph → convergence → verify agents (12/13/10) → assemble → **verify final 59 statements / 0 unsupported** → render → **report valid**; exit 0 in 1 min 26 s with identical counts. README written as a case study (architecture, decisions, data, results, reproduce, Neo4j path, single-cell/spatial path, limitations) |
| M10 GitHub publication | ✅ passed | Private repo https://github.com/rsolerortuno/ccrcc-agentic-multiomics-graphrag (`gh repo view`: PRIVATE, branch main, last commit pushed). README framed as a case study. History rewritten before the first push so no file with PubMed titles/abstracts or raw CPTAC matrices exists in any commit (`git log --all` check: 0); they are regenerated by the scripts |
| M11 Cell, spatial, structure (extension, requested after M10) | ✅ passed | scRNA (Li 2022, CELLxGENE): 178,817 cells / 12 donors, 17 cell groups, pseudobulk by donor. CA9 97.6 % tumour-cell transcripts, log2FC 7.7 vs proximal tubule (padj 0.019); KDR 95 % endothelial; CD74/CXCR4/PTPRC immune; EPAS1 5 % tumour cells. Visium: 38,836 spots / 23 sections, NNLS deconvolution with targets excluded from markers (held-out checks rho 0.28 / 0.22 / 0.33 / 0.17), abundance-weighted neighbour enrichment with 1000 permutations. Structure: 29/29 AlphaFold models, pyKVFinder cavities, MGD score; validation vs PDBe-KB ligand sites (23 proteins): detector median recall 44 %, best-matching cavity ranked 1st in 11/23, top-3 pockets median 10 % (weak, documented). Graph: +CellType, +Pocket nodes, 0 claims without resolvable evidence; `cell-mcp` registered; report has 3 new sections (valid: 175 claims, 582 evidence ids). Design flaw fixed: lysine component saturated in 80 % of pockets (now saturation 8, 22 %). `uv run pytest`: 43 passed. **Official headless run:** `claude -p "/report"` (Opus 5.5 + 4 Sonnet 5.5 agents incl. `cell-agent`, `scripts/run_report.ps1`, log `runs/2026-10-31/report_headless_m11.log`): agents 15/14/13/18 submitted, 15/13/13/18 kept; `verify.py final`: **95 statements, 0 unsupported**; report valid (188 claims, 602 evidence ids). Spot checks done by hand: EPAS1 RNA/protein log2FC 0.306/1.162, EGFR pocket residues 718–855 all inside the kinase domain (712–979) |
| M12 Target discovery + tabbed report (extension, requested after M11) | ✅ passed (discovery narrative written by the M13 headless run) | `discovery.py`: 410 genes concordant up in CPTAC RNA + protein with a dominant scRNA cell type (tumor 63, stroma 34, immune 313); Europe PMC literature volume, Open Targets drugs/tractability, UniProt location, HPA vital-organ expression, grade/stage association (CPTAC clinical file, unused before). 204 novel (no clinical drug, <= 15 ccRCC papers); 66 first-in-class (also SM/AB tractable and <= 50 nTPM in vital organs). Shortlist (22) gets spatial + AlphaFold analysis; 5 known glue substrates added as controls: GSPT1 rank 3/54, CSNK1A1 10, SALL4 36, ZFP91 47, IKZF3 48 (hairpin degrons score well, zinc-finger substrates do not). Bugs found by tests/review and fixed: OT tractability codes (SM/AB/PR) misread, vital-organ expression not in status, omics component negative for negative fold changes. `cell-mcp` + `novel_targets`, `discovery_profile`; report rebuilt as 9-tab atlas (~20 new figures, light/dark, filters). Report valid: 368 claims, 1,081 evidence ids. `uv run pytest`: 55 passed |
| M13 Independent layers, scores, verification, evaluation (extension, requested after M12) | ✅ passed | Run in a Linux cloud workspace from a fresh clone: `uv run ccrcc run-all` reproduced M1–M12 exactly (same discovery counts 410 / 204 / 66, same cell, spatial and MGD values). New `run-all` steps: extra downloads (manifest with sha256), HPA + clinical (the step was missing from `run-all`, so a clean run failed at M12), `layers.run`, `kg_layers.load_layers` (+59k claims: somatic 5,911, cis dosage 7,499, DepMap 1,829, TCGA DE 16,639, survival 7,577, kinases 187, phosphosites 2,202, purity 18,283; 0 without resolvable evidence). Convergence v3 recall@100 **39 %** (v2 22 %), median rank 171. Target profile vs 75 RCC clinical targets AUROC 0.90, temporal holdout (13, first trial ≥ 2016) 0.91; tractability-only control 0.85. Headless `/report` (Opus 5.5 + 4 Sonnet 5.5): **91 statements, 0 unsupported**, 3 dropped by the numeric check; replicates 93 / 87 statements, 0 unsupported; Jaccard 0.94. Report valid (414 claims, 1,364 evidence ids), 10 tabs, no console errors, no horizontal scroll at 390 px. `uv run pytest`: 71 passed (16 new in `tests/test_m13.py`; the vectorized Cox model is checked against statsmodels, paired DE against scipy). Corrections after looking at results (no weight changed): clinical precedence removed from the target profile (leak), numeric-check pool restricted to integer counts and whole-word exemptions (it had passed a wrong number and never checked p / q values) |
| M14 Reproducibility, stale-narrative guard, discovery v2 (extension, requested after M13) | ✅ passed | Spatial: per-gene seeded generator + fixed marker-exclusion set; CA9 neighbourhood identical with a different target list (max diff 0); held-out deconvolution checks 0.277 / 0.205 / 0.304 / 0.123. Guard: `basis.json` (1,124 evidence fingerprints) written by `scripts/integrate.py` and `verify.py agents`; `verify.py final` fails statements citing changed evidence; full `run-all` afterwards: 0 stale. Discovery v2: +replication, purity, prognosis, dependency; first-in-class 60 (immune 54, tumour 3: COL23A1, RAB42, COL8A1; stroma 3); per-track cards and table; 131 immune genes flagged infiltration-driven. Gene-level `sc_summary` / `spatial_summary` records. Headless `/report` (third run): **98 statements, 0 unsupported, 0 stale**, all narrative sections filled. Report valid, no console errors. `uv run pytest`: 79 passed |
| M15 Unified update (maintenance + new analyses + report redesign) | passed | Treatment response (IMmotion150, Choueiri 2016; both published signatures reproduce), genetic and ccA/ccB subtypes (ccB HR 2.30 in TCGA), ADC suitability, immune profile, second single-cell dataset (Zhang 2021), disambiguated literature counts and ChEMBL chemical matter in discovery (58 first-in-class), selective dependency needs 3 lines (post-hoc, logged). Report: light matte page, a ? button on every panel, plain-language text, Tissue viewer with H&E. Headless `/report`: 97 statements, 0 unsupported, 0 stale; replicates 101 and 97 statements, 0 unsupported; Jaccard 0.84. Report valid (429 claims, 1,570 evidence ids). `uv run pytest`: 95 passed. Not done: confirmatory-cohort replication (PDC returned 503), pocket-score extension, agent narration of the new tabs |
| M16 Closing the gaps (confirmatory cohort, fifth agent, independent repeats, explanatory report) | passed | Confirmatory CPTAC cohort from the PDC (PDC000411 supplementary matrices): 79 % of discovery protein changes and 73 % of phosphosite changes replicate (rho 0.89 and 0.83); HK2 does not replicate, CA9 is not testable. New `applied-agent` (treatment, subtypes, ADC, immune, cell and confirmatory replication) with 6 new MCP tools and 6 new evidence types loaded by `kg_applied.py`. Repeat runs are independent: the run folder is cleaned at the start and `.mcp.json` passes `CCRCC_RUN_DIR` to the tool servers. Headless `/report`: 118 statements, 0 unsupported, 0 stale; repeats 127 and 128; Jaccard 0.94, identical top four. Report: real Overview with guided tour and glossary, plain-words intro on every tab, help text on every panel. `uv run pytest`: 101 passed. Not done: pocket-score extension |

## Block 13: completing both atlases (2026-12-24)
Merged into `main` and pushed on 2026-12-24 with the author's approval (merge `6c2aaf0`); the published run of 2026-11-03 is v3 and is frozen.

| Milestone | Commit | Status | Notes |
|---|---|---|---|
| M58 cohort-scope check in the verifier | `3060c76` | ✅ passed | Stale substitutions caught 0 of 19 to 19 of 19; other modes unchanged. |
| M59, M66 coverage declarations in the report | `38a7aa9`, `ec173e4` | ✅ passed | Seven declarations; the germline kidney and immune slots moved to `functional_real` after M65. |
| M60 licence | `12a4b46` | ✅ passed | MIT, copied unchanged from the colitis atlas. |
| M61 pathway and TF activity | `c71561e` (pre-registration), `aff4bee` | ✅ passed | 3 of 3 controls met (HIF1A, EPAS1, Hypoxia, VEGF). |
| M62 ligand-receptor communication | `1f99d29`, `479a41f` | ⚠️ control not met | VEGFA to KDR at rank 2,309 of 11,320 (20 %) against a 5 % rule; 15 of 17 cell groups take part. |
| M65 germline aetiology slot | `fd1395c`, `aff5130`, `03142e4`, `7f7c715`, `6920197` | ⚠️ controls not met | Plasma 1 of 3 (TYMP); K2 not met twice; K3 not testable twice; 8,164 estimates in five layers. |
| M67 replication cohorts | `89caf04`, `83a970a`, `ddf0cb4`, `21d000a` | ⚠️ control met in 3 of 4 | GSE105261 (9 against 8) has no gene at BH p < 0.05. |
| M68 mouse kidney phenotype | `10f7828`, `d04b679` | ✅ passed | Vhl control met (4 kidney genotypes). |
| M69 parity table | `7860fad`, `29a6d67` | ✅ passed | Six controls not met and two not testable listed. |
| M70 v4, ties and graph rebuild | `d186d5d`, `72e00c9` (pre-registration), `ad552cb`, `190e999` | ✅ passed | v3 reproduced exactly; v4 does not improve the benchmark; the 1 of 75 is exact, the tie artifact is in the binary tractability baselines. Graph v3 `70AA58EE...` kept, v4 `1C5A4E92...`. |
| M71 report | `26d774a` | ✅ passed | Six new tabs; 554 claims, 0 external resources, 247 tests pass. |
| M72 tags, merge, push | `6c2aaf0` (merge), tag `archive/v3-frozen` (`38e1fe4`) | ✅ passed | Done on 2026-12-24 with the author's approval: tag, merge, push, and pruning of the `origin` branches (3 old ones remained until Block 15; `origin` has `main` only now). |

## Blockers / notes
- M13 was run on Linux (cloud workspace). `.python-version` relaxed from 3.12.16 to 3.12 so any 3.12 patch release works; `scripts/run_report.sh` and a `Makefile` added next to the PowerShell runner.
- `CCRCC_RUN_DIR` redirects a whole `/report` run (convergence, agents, verification, assembly, report) for replicate runs.
- The original session folder path exceeded the Windows 260-character limit inside `.venv` (networkx import failures). The project was moved to `~\Documents\ccrcc-graphrag`. Enabling long paths is a system setting and was not touched.
- ~~Blocker: headless Claude Code CLI not logged in~~ — resolved by the user (`/login`), 2026-10-31.

## Block 14: report parity with the colitis atlas (2026-12-24)
Merged into `main` and pushed on 2026-12-24 (merge `df2b418`).

| Milestone | Commit | Status | Notes |
|---|---|---|---|
| Licence | `4993fd0` | ✅ passed | MIT code, CC BY 4.0 original outputs, `THIRD_PARTY_NOTICES.md`, `CITATION.cff`. |
| Target lists and decision pool | `469369c`, `00d32bf` | ✅ passed | Five lists with nine lights and a pool of twenty genes, rules pre-registered before they were computed. No orchestrator or reviewer agent was run for ccRCC. |
| Report restructured | `6f7a1a0`, `af01b53` | ✅ passed | The menu, 23 tabs, stylesheet and macros of the colitis report; 853 claims, 0 external resources. |
| Corrected controls | `b2d8ab0`, `bf76864` | ⚠️ not independent | A corrected proteome control (4 of 4) and a specificity-weighted communication score (control met), both designed after the original controls failed; the original verdicts stay "not met". |
| Deterministic arm at k = 20 | `50a98a1` | ✅ passed | 1 of 20 clinical targets; the ccRCC repository has no agent arm to extend. |

## Block 15: review of the project (2026-12-24)
Merged into `main` and pushed on 2026-12-25 with the author's approval (merge commit "Merge Block 15 into main"); developed on the branch `b15/work`.

| Milestone | Commit | Status | Notes |
|---|---|---|---|
| Splicing and the colour of the genetics light | `abdaa50` (pre-registration), `5c9e344` | ✅ passed | Splicing is a sentence in the text of the light, never its colour; scores, ranks, groups and the decision pool identical (`scripts/b15_splicing_light_check.py`). |
| Second outcome for the plasma control | `5f247fb` (pre-registration), `bb5b74b`, `f819c56` | ⚠️ not met again | All renal cell carcinoma (GCST90320057): 1 of 3, as expected; shown beside the original verdict. |
| Decision pool correction | | ✅ passed | A tie of tier and q is broken by a plain symbol before a hyphenated one: PMF1 replaces its read-through PMF1-BGLAP in the genetics pool, nothing else changes. |
| Old branches | | ✅ passed | `codex/architecture-benchmark`, `feat/m47-coverage-declaration` and `m13-validation-robustness` deleted from `origin` after annotated `archive/...` tags were pushed. |
| Review fixes | `5bc9d39`, `b1dfef7` (pre-registration), `e0c6096`, `9c063da`, `4da3ae0`, `e414438` | ⚠️ finding | Plasma layer fragile to heterogeneity (2 of 14 significant proteins stay at q < 0.05 with random effects); sample overlap and the colocalisation rule written in the report; deterministic figure ids. |

## Block 16: a public comparator (2026-12-25)
Merged into `main` and pushed on 2026-12-25 with the author's approval (merge commit "Merge Block 16 into main"); developed on the branch `b16/work`.

| Milestone | Commit | Status | Notes |
|---|---|---|---|
| Open Targets comparator | `1cf2f32` (pre-registration), `cd6238b` (amendment), `9dba259` | ⚠️ finding | The circular overall score has AUROC 0.833; the components of the genetics stream reach 0.517 and 0.609, against 0.797 for the profile without ligand history; no average precision in this repository. |
| Ablation of the target profile | `d351e01` (pre-registration), `dbe2778` | ✅ passed | Only predicted tractability carries the AUROC (0.895 to 0.717 without it); no average precision in this repository. |
| Hygiene and portability | `a62f252`, `54d65d8` | ✅ passed | Three unused variables removed and a test against mutable defaults; the frozen suite of the v2 architecture benchmark is marked `-text`, because a fresh clone on Windows with `core.autocrlf=true` changed its bytes and failed the hash test. |
| Tests asked for by a mutation probe | `6b4d7bf`, `c659ff6`, `a60d1da`, `8876565`, `74f18c4`, `ccf500a`, `3c343f2`, `26cecf2`, `fe78cf5` | ✅ passed | `scripts/mutation_probe.py`; the run functions of the comparator and the ablation, the MR-Egger and weighted-median code and the shared engine are tested against worked answers (eight renal modules or function groups: 354 of 394 single changes caught, among them the engine 90/90, the cohort-scope guard 14/17, the tumour-versus-normal statistics 21/29, the replication summary 18/18 and the layer statistics 92/110); no result moved. |
| README and reproduction guide | `456f318`, `3a233ef` | ✅ passed | The README gives the verifier detection rate for all reversed directions (28%) beside the 74% of expression sentences and says that the cohort guard had to be ported; the reproduction guide describes the Block 16 analyses. |

## Block 17: the plasma layer against a published list (2026-12-25)
Merged into `main` and pushed on 2026-12-25 with the author's approval (merge commit "Merge Block 17 into main"); developed on the branch `b17/work`.

| Milestone | Commit | Status | Notes |
|---|---|---|---|
| The plasma layer against the 33 proteins of a published two-step Mendelian randomisation (post hoc) | `27e95df` (rule, written after an informal first look), `7793dbe` | ⚠️ finding | The atlas has an estimate for 29 of the 33 proteins (no estimate: EDA2R, PDCD6, SCGN, USP28) and the published sign for 18 (62%, one-sided exact binomial p 0.13), with the ccRCC outcome and with the all-RCC one alike; for the 17 proteins whose published cis-only P is below 0.05 it has 15 estimates and 11 signs (p 0.059). The published proteins that the atlas finds at q < 0.05 are CDA, CRELD1, TYMP, all with the published sign; OBP2B, PILRA, PILRB, TNFRSF6B, whose published cis effect is significant, come out with the opposite sign (in the ccRCC outcome TNFRSF6B at p 0.021 with 8 instruments, OBP2B at p 0.045 with 2). Post hoc and not a validation. |

## Agentic parity pass (2026-12-26)
Merged into `main` and pushed on 2026-12-26 with the author's approval; developed on the branch `arch/parity-2026-12-26` (commits `7b3fe2f` to `1d4adb1`). Structure only: the agentic layer of the colitis and ccRCC atlases is the same, slot by slot, in a contract that a test checks against the code of each repository (`docs/agentic-layer-parity.md`). No score, list, graph or published number changed (held-out check 12 of 12); the only run with a language model was one short test of the pathway specialist.

| Step | Commit | Status | Notes |
|---|---|---|---|
| Agentic contract, parity script, generated page and test | `7b3fe2f` | ✅ passed | Every agent, server, tool, command, pipeline step and audit module of both atlases; an undeclared one fails the test. |
| Pathway specialist and server | `8a0ab3c`, `3709d04`, `5c1e3de` | ✅ passed | `pathway-agent` and `pathway-mcp`; the short live test passed at the fourth attempt (9 findings, 8 kept, the one dropped by the cohort-scope guard; the three earlier attempts are archived in `runs/`). |
| Mendelian-randomisation and mouse tools for the external agent | `f2a2a51` | ✅ passed | `mendelian_randomization`, `mr_hits` over the 7,337 germline records of the v4 graph. |
| k = 20 commands, launcher, front-page rule and arms measurement | `aaa06bd`, `8cf4e98` | ✅ passed | Written from the colitis ones; no agent run. |
| Tool fault injection and epistemic blinding | `376f333`, `093fb26` | ✅ passed | Applied at the server boundary; 31 of 33 tools would have shown the real symbol of a gene without data under the colitis design. Not run with agents. |
| Claim reader | `01124f6` | ⚠️ not measured | Built and tested on a copy of the published run with a synthetic reader. |
| Decision pool and rule | `9b3cbb9` | ⚠️ not measured | Five genes per list; the published run is unchanged byte for byte. |
| Expert reviewer and PubMed quote registry | `759c0fc` | ⚠️ not measured | Built and tested with no network and no model; the seeds of the measurement wait for the first decision. |
| README, guide, architecture picture, history | `b691c40`, `592ba17`, `1d4adb1` | ✅ passed | `assets/architecture.svg` is generated from the code and a test keeps it current. |

## Block 18 v2: the Claude arm on structure v2 (2026-12-26 to 2026-12-28)
Developed on the branch `b18v2/work` and merged into `main` and pushed on 2026-12-28 with the author's approval. Everything was pre-registered in `evals/history.md` before the runs it covers, with nine amendments (the model tiers of the author's rule of 2026-12-27, a launcher context sentence, the usage limit, a fault of my queue scripts that let two calls overlap for half an hour, the reviewer's model). The single agent and the orchestrator are `claude-sonnet-5-5`, the subagents of the team arms `claude-haiku-5-5` (`docs/model-tiers.md`; Codex and Gemini have to repeat their arms with the same rule).

| Step | Status | Notes |
|---|---|---|
| X1, the agent arms at k = 20 (real pipeline) | ✅ measured | Team with Haiku subagents 3, 3, 2 clinical hits of 20 (mean 2.7), single agent 1, deterministic lists 1; none detectable. Team 2.29 to 2.66 USD a run, single agent 1.17 USD. |
| X3, the first complete run with decision, reading checks and review | ✅ run | 17.95 USD, 37 minutes, no manual repair: 20 slots, 212 statements none unsupported, 942 claims read (1 contradicted, 45 not in the evidence), sabotage: the reader caught 89 of 94 direction flips (the checks 7), the reviewer (Sonnet 5.5, high effort) gave 2 support, 10 concerns, 8 against. |
| Seeded measurement of the reviewer | ✅ measured | 7 of 9 seeded errors caught; 35 framing objections on 42 unaltered items. |
| L1, the literature classifier of the three lists | ✅ run | 3,396 lines kept, 3 rejected by the verbatim check, 21.47 USD; test-retest 90, 85 and 98 of 100. Not adopted into the lists. |
| X4, the live tool-fault pilot (two pilots) | ✅ measured, after the measure was fixed | The first pilot's measure (any dropped finding) did not hold: a clean pass lost every finding to a format failure. The second pilot, with the measure fixed before it (drops for a reason that names a fault): a reply for another gene 20 of 20 (11 of 20 in the first), a stale scope 10 of 20 (10 of 20), a sign flip 11 of 22 (0 of 24), a changed size 0 of 21 (0), a changed significance 1 of 21 (1). |
| X5, the paired blinding experiment | ✅ measured | None of 466 replies of the atlas tools carried a real symbol; blinded against normal Jaccard 0.56 (colitis 0.51); clinical hits 5 and 5 normal against 2 and 2 blinded (intervals overlap); the zero-tool reader 10 of 40 (colitis 16 of 60). `v2normal2` was repeated clean as `v2normal2b`. |
| X2, the four-option benchmark with the model tiers | ✅ measured | Weak specialists with the rule 97 to 99 %, with an orchestrator 100 %, the single agent 100 %; the team costs 1.1 times the single agent (strong specialists: 2.5 times). |
| Model tiers, the reviewer fallback, the exposure audit and the fault harness | ✅ tested | Offline tests for each; the suite passes at every commit. |

## Read-only MCP package server for outside clients (2026-12-28)
The atlas has its own independent read-only package and MCP server, `kidney-atlas` (`ccrcc-atlas`, `src/ccrcc/atlas_app`): install, update, roll back, remove and check (SHA-256) a package outside the repository, explore it offline, and print the configuration for Claude Desktop, Claude Code, Codex and Antigravity (`docs/mcp-setup.md`). No Docker, no FastAPI, no LangGraph, no new dependency, no network call; the claim check is the repository's own verifier with its cohort-scope guard. Measured by tests only (no model call): the stdio server in a clean subprocess, the eight tools and two prompts, altered values, reversed directions, wrong genes and cohort-scope violations rejected, the real graph exported clean (CA9, ENPP3 and HK2 explored and verified) with its SHA-256 unchanged.

## The published ccRCC report is the complete run of Block 18 v2 (2026-12-28)
`reports/ccrcc_report.html` is now rendered from `runs/2026-12-28`, a byte-for-byte copy of `runs/2026-12-26_v2decision1` (X3: the orchestrator's decision, the claim reader and the expert reviewer in one run), so the four "run once, not in this report" tags of the picture are gone and the report carries the decision tab, the reading check (942 claims, 1 contradicted, 45 not in the cited record) and the reviewer's verdicts. `evals/claim_check.json` is the summary of that reading under the new folder name (`source_run` names the original). The run's working-graph-only records (the classified literature of the lists, the PubMed quotes) are written again from their tracked registries into an in-memory copy of the pinned graph by `provenance.run_store`, used by the render, by `verify.py final` and by `validate_report.py`; the graph file is not touched (SHA-256 unchanged). `render()` now resets the figure ids, so a report no longer depends on how many were rendered before it in the same process. The picture of both atlases is `assets/architecture.svg`, made by one generator, and both reports embed it; the old PNG is removed. The earlier published run, `runs/2026-11-03`, stays in the repository: the sabotage replay and other tests are pinned to it.

## The package can be installed without the graph (2026-12-28)
`ccrcc-atlas install <atlas> --source <file.zip>` now accepts a downloaded package archive (three files at its root, plain names only, nothing extracted outside the staging folder; the SHA-256 of every file is checked against the manifest as for a folder). The clean package of this atlas is published as the GitHub release asset `ccrcc-atlas-package-2026.11.03.zip` (registry and SHA-256: `reproducibility/atlas_package_release.json`, checked against the README and the setup guide by a test), and the README has a section with the four steps and three real questions with the records they return (the verification example was run on the installed package: the direction and value alterations are rejected). Measured by tests and by installing the real archive into a temporary home (doctor OK, explore returns the records); no model call.

## Every name in English, the same in both atlases (2026-12-28)
Renamed in both repositories (the old name is what the saved runs and the registry of `evals/history.md` still say): the agents `agente-omico` → `omics-agent` (one name for the omics specialist of both atlases), `agente-celular` → `cell-agent`, `agente-vias` → `pathway-agent`, `agente-externo` → `external-agent`, `agente-literatura` → `literature-agent`, `agente-aplicado` → `applied-agent`, `extractor-relaciones` → `relation-extractor`, `lector-afirmaciones` → `claim-reader`, `revisor-experto` → `expert-reviewer`, `clasificador-literatura` → `literature-classifier`; the commands `/informe`, `/informe_single`, `/informe_k20`, `/informe_single_k20` → `/report`, `/report_single`, `/report_k20`, `/report_single_k20`; the launchers `scripts/run_informe*` → `scripts/run_report*`; the project brief `OBJETIVO.md` → `OBJECTIVE.md` (translated). The shared contract and the parity page were updated (the slot ids are `agent.omics`, `command.report`...). Not renamed, on purpose: the data files the agents write (`agent_expression.json` in colitis, `agent_omics.json` in ccRCC, ...), the saved runs and records (`runs/`, `evals/`, `data/`, `benchmarks/architecture_pipeline/runs/`), and, in ccRCC, one docstring of the hash-pinned `src/ccrcc/integrate.py` that still says `/informe`. The README, the guide and both reports now show the illustrated `assets/architecture.png`; `assets/architecture.svg` stays as the checked drawing of what it must say.

## The decision tab is organised like the colitis one (2026-12-28)
When a run has an orchestrator decision, the decision tab shows one set of cards, one per chosen gene (the values its list measured, the orchestrator's reasons, the proposed first experiment and the reviewer's verdict with its citations), as the colitis tab does; the earlier pool cards, which repeated the same twenty genes, are shown only for a run without a decision. The tab, the front-page card and the menu are called "Orchestrator decision", and the plain-words text no longer says that no orchestrator or reviewer was run for ccRCC. `reports/ccrcc_report.html` is rendered again (the same run, `runs/2026-12-28`).

The published ccRCC report now shows the reviewer's verdict on each of the 20 cards (2 support, 10 concerns, 8 against; `Reviewer (Claude Sonnet 5.5)`): the renderer handed the whole verdict file to the decision view instead of its `verdicts` entry, so the report published on 2026-12-28 showed the orchestrator's reasons but no verdict. The label comes from the verdict file when it names the reviewer and otherwise from the model of the run's session when it used one model only (`render.reviewer_label`).

## Inputs for Codex and Gemini: Block 18 v2 on other model families (2026-12-28)
Three documents, the same in both atlas repositories: `docs/objective-b18-v2.md` (the common objective: what to replicate of Block 18 v2 with the tier rule, the order, the constraints, what to add to the repository and how to deliver), `docs/objective-b18-v2-codex.md` and `docs/objective-b18-v2-gemini.md` (what is specific to each tool). They ask for branches `b18v2/<tool>` pushed to origin, never `main`. Nothing has been run on these families yet.

## Repair of what the checks drop and flag, ready to run (ccRCC, 2026-12-28)
The deterministic part is built and tested (no model call): `semantic.strip_adjacent_duplicates` in `verify.py agents`, the fix hints and the kept first pass in `claim_check revisions`, `scripts/replay_dropped.py` and `scripts/analyse_flagged_claims.py`, the steps 3b (twice), 3c and 4d (twice) of `/report`, the lessons in the agents, the contract slot `step.agents_repair`. The pre-registration is amendment 11 of `evals/history.md`. The complete run `2026-12-28_v2decision2` has not been launched.

## The ccRCC run of the repair, v2decision2 (2026-12-29)
One complete run, 213 statements, 1 finding still dropped (10 at the first pass), 12 of 983 claims flagged by the final reading check (46 of 942 in X3; 44 against 113 at the first loops), 23.32 USD. Results in `evals/history.md` (amendment 11, result). Not published: the report is still the one of X3.
The run re-registered five PubMed quotes of X3 with its own run and date, which changed the records of X3 (their fingerprints): the registry keeps the entries as X3 saw them, and `runs/2026-12-29_v2decision2/pubmed_quotes_at_run.json` is the registry as this run saw it; `provenance.run_store` reads that snapshot for the run and the registry for the others.

## The public ccRCC package is rebuilt, version 2026.12.29 (2026-12-29)
The clean package is exported again from the consolidated `main`: `ccrcc-atlas-package-2026.12.29.zip`, 35,009,236 bytes, SHA-256 `c0b1949939c959814b3b2a63cad66f03b102f217f2f69d02b058401c261e98fe`, with `aliases.json` (the unambiguous HGNC alias and previous symbols of its genes, written by `packages.hgnc_aliases`), so that a standalone zip resolves an old gene name with no repository (checked with the repository table disabled: NGAL gives LCN2). It still leaves out the verbatim PubMed sentences and the registry `pubmed_quotes.json` (publisher licences). `reproducibility/atlas_package_release.json`, the README and `docs/mcp-setup.md` give the new asset, size and hash. Not published: no tag and no release yet (the earlier release `atlas-package-2026.11.03` stays online). The CI workflow checks out the other atlas and runs the audit, contract and package tests.

## 2026-12-30 | ccRCC Codex A

Pre-registration 7cadc1f. Baseline python -X utf8 -m pytest -q -rs --tb=short returned
0 with 714 passes, one peer skip and 8 subtests. Three smoke calls returned OK outside
the design. See evals/block13/b18v2_agent_arms_k20_ccrcc_codex.json from
scripts/arms_k20_agents_ccrcc.py, and session.json in each runs/2026-12-30_v2k20codex*
folder. hteam1 and hteam2 produced 3/20 and 4/20 clinical hits, mean 3.5, pairwise
Jaccard 0.7391. hteam3 stopped at quota after five specialist outputs, missing the
cell file. No retry. single yielded 6/20 hits. All three scored runs had zero unsupported
statements (137, 136 and 141 checked respectively). Intervals overlap. No detectable
difference, no equivalence claim. All four launchers verified graph restoration.
Subscription billing, internal turn counts and dollar amounts unavailable.
Standalone CLI 0.180.0 and b18v2ccrcc profile, Windows elevated sandbox, frozen local
copy environment. Read and Write equivalents were restricted by prompt. Transcripts
and the seed key are kept local.

## 2026-12-30 | ccRCC X5 results and closure

Source: evals/block13/b18v2_blinding_ccrcc_codex.json from scripts/b18v2_blinding_score.py.
The four runs under runs/2026-12-30_v2codex* all yielded 20 distinct targets.
normal1 and normal2 hit 5/20 each, with 5/80 and 4/82 unsupported statements.
blind1 and blind2 hit 3/20 each, with 9/66 and 3/65 unsupported. No detectable
difference under the Wilson rule. Mean across-condition Jaccard 0.3924, within
each condition 0.6. These are exploratory observations. Model claims require review.
The audit flagged 0/1186 blinded atlas replies and 10/22 shell and file replies.
Normal controls yielded 1382/1456 and 20/20 respectively. This tests reply masking
and cannot exclude model knowledge. All sessions used gpt-6.3-astra low.

Graph verified after all runs, final SHA-256 by Python hashlib.file_digest
1C5A4E92537223ADFCAA998E19F8ED1B3CDD6B69BFD06F911A2B1DDAB257030E.
No pinned source differences from c2c39bf. Full python -X utf8 -m pytest -q -rs
--tb=short with ATLAS_PEER_REPO passed 718 tests and 8 subtests after restoring
the deterministic-only zero cost. Subscription prices remain null. No test
assertions changed. External held-out 12-check program unavailable in this
worktree. No external pass claimed. X1 hteam3 cannot be repeated under the
registered rule. Do not merge.

## 2026-12-30 | Supplemental ccRCC closure
Pre-registration 95e4f47. New runs/2026-12-30_v2k20codexhteam4 produced all six
specialist files and 20 genes, 4 clinical hits, 138 statements and zero unsupported.
See b18v2_agent_arms_k20_ccrcc_{supplement,exploratory}_codex.json in evals/block13.
Exploratory teams 1, 2 and 4 had 3, 4 and 4 hits versus 6 for the single, with mean
team Jaccard 0.7413. Wilson intervals overlap. No detectable architecture effect.
The original third team failure stays in the ledger. X5 unchanged (two pairs).
Full pytest with ATLAS_PEER_REPO passed 718 tests and 8 subtests. Graph restoration
confirmed. The original signed-off verifier was located after the initial report.
Its joint repos() checks passed 12/12 after the new run (b18v2_external_ccrcc_codex.json).
The literal worktree redirection yields 11/12 because UC lacks two historic untracked
directories. Under the separately registered empty inventory 12/12 pass. This does
not rerun the entire historical 32-check analysis. No merge.
