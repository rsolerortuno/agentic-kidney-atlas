# Clear cell renal cell carcinoma atlas — methods and results

[Back to the atlas overview](README.md)

## Contents

1. [Scientific background](#1-scientific-background)
2. [How the method works](#2-how-the-method-works)
3. [Data sources](#3-data-sources)
4. [Methods in brief](#4-methods-in-brief)
5. [Main results](#5-main-results)
6. [How the results were checked](#6-how-the-results-were-checked)
7. [Reproducing the analysis](#7-reproducing-the-analysis)
8. [Limits and open issues](#8-limits-and-open-issues)
9. [Repository map](#9-repository-map)
10. [Glossary](#10-glossary)

## 1. Scientific background

Almost every ccRCC tumour has lost a gene called *VHL*. Without it the cell behaves as if it were short of oxygen, and a
protein called HIF-2α stays switched on. One approved drug, belzutifan, blocks HIF-2α. Other approved drugs block blood
vessel growth (for example sunitinib) or release the immune system (for example nivolumab).

Two kinds of discovery matter here:

- A **target** is something a drug can act on. A good target is higher in tumours than in healthy tissue, made by the
  cells you want to hit, reachable by a drug, and not needed by vital organs.
- A **biomarker** is something you can measure to tell patients apart, for example to predict who will do better.

A target and a biomarker need different evidence, so the project scores them separately.

## 2. How the method works

![Architecture of the atlas: public data layers, deterministic analysis, evidence graph, MCP servers, agents, checks and the interactive report](assets/architecture.png)

*To change this picture:* the figure of the README, of this guide and of the overview of both interactive reports is the illustrated `assets/architecture.png`. `assets/architecture.svg`, made by `scripts/make_architecture_svg.py` (the same file in both atlas repositories), is the checked drawing of what it must say (agents, servers, tools, tabs and numbers). When the SVG changes, redraw the PNG, then **render the report again** (`scripts/render.py`) and do the same in the other atlas: a test fails when the report holds an older PNG.

The idea is **convergence**. Any single test can mislead, so a gene is ranked highly only when independent kinds of
evidence point to it. There are four stages.

1. **Measure (code only).** Python scripts run the statistics: tumour against matched healthy kidney, copy number,
   mutations, other cohorts, clinical trials, single cells, tissue slices, cell-line screens and drug databases. No
   language model sees raw data or computes a number.
2. **Store with receipts.** Every result is saved in a knowledge graph as a *claim* attached to an *evidence record*
   that holds the value, the dataset and the date. The database refuses a claim without an evidence record.
3. **Interpret (AI agents).** Six agents with limited tools read the graph through five MCP servers and write short
   findings: omics, cells, pathways and cell-to-cell signalling, external genetics and drugs (germline Mendelian
   randomisation included), literature and translational questions (treatment response, subtypes, antibody
   conjugates, immune environment, replication). An orchestrator chooses five targets to test first from each of four
   lists and writes the summary.
4. **Verify.** A checker tests each sentence: the cited record must exist and belong to the same gene, each number must
   match one specific field of that record with its sign and unit, the up or down wording must agree with the data,
   and the record must not have changed since the agent read it. Sentences that fail are removed. A reader agent then
   splits every claim and checks it against the record it cites (the quote must be verbatim), and an oncologist agent
   reviews the decision with PubMed citations. The published report is the complete run of Block 18 v2 (`runs/2026-12-28`, a copy of
   `runs/2026-12-26_v2decision1` under a dated name), so it carries the decision, the reading check and the review; the earlier
   published run, `runs/2026-11-03`, had none of the three (results in `evals/history.md`)
   ([docs/agentic-layer-parity.md](docs/agentic-layer-parity.md)).

The checker reports "no failures detected by the automatic checks". That is not proof that every interpretation is
correct; see [docs/numeric-claims.md](docs/numeric-claims.md).

## 3. Data sources

All data are public. Files are listed with checksums in [reproducibility/inputs.json](reproducibility/inputs.json).

| Evidence | Source | Size or scope |
|---|---|---|
| Tumour vs normal: RNA, protein, phosphorylation, copy number | CPTAC ccRCC discovery cohort (LinkedOmics) | 110 tumours; matched normals: 75 (RNA), 84 (protein, phospho) |
| Replication of protein and phosphosites | CPTAC ccRCC confirmatory cohort, label-free mass spectrometry (Proteomic Data Commons, PDC000411) | 111 further tumours, about 86 matched pairs |
| Somatic mutations | cBioPortal: CPTAC and TCGA-KIRC | 511 tumours |
| RNA and survival in a second cohort | TCGA-KIRC (UCSC Xena) | 72 tumour-normal pairs; 533 patients with survival |
| Cell-line dependency | DepMap 26Q1 CRISPR screens | 24 ccRCC lines against 1,184 others |
| Tumour purity, immune cell estimates | CPTAC ESTIMATE, CIBERSORT, xCell (cptac Zenodo record) | 110 tumours |
| Phosphosite and kinase activity | CPTAC phosphosites, OmniPath kinase-substrate links | Site-level tumour vs normal, turned into inferred kinase activity |
| Single cells | Li et al. 2022 and Zhang et al. 2021 (CZ CELLxGENE) | 178,817 and 20,509 tumour cells |
| Tissue slices | Li et al. 2022, 10x Visium | 16 sections, 38,836 spots; four sections with the microscope image |
| Treatment response | IMmotion150 (263 patients) and Choueiri 2016 (16 patients), cBioPortal datahub; CheckMate 025 (Braun et al. 2020, 250 patients, nivolumab vs everolimus) | RNA before treatment, progression, response |
| Literature | PubTator3, Europe PMC | 319 abstracts; 198 relations that were checked word for word |
| Drugs and druggability | Open Targets 26.09, ChEMBL, UniProt, Human Protein Atlas | Clinical stage, tractability, surface location, normal-tissue staining |
| Cell-surface proteins | SURFY (in-silico surfaceome) and the Cell Surface Protein Atlas (mass spectrometry) | Whether a protein is really on the cell surface |
| Protein in normal organs | GTEx proteome (Jiang et al. 2020) | 32 tissues, 12,627 proteins; enrichment in vital organs |
| Drug response of cell lines | PRISM Repurposing 20Q2 (DepMap) | 10-14 ccRCC lines against about 550 others, 5,274 compound treatments |
| Protein structures | AlphaFold DB, PDBe-KB, curated experimental references | Used for descriptive context only |

## 4. Methods in brief

- **Tumour vs normal.** Paired t-test on matched samples, with Benjamini-Hochberg correction for multiple testing.
- **Convergence score.** Seven evidence streams (omics, copy number with its effect on the gene product, literature,
  genetics, tractability, cell-line dependency and replication in a second cohort), each scaled from 0 to 1 and
  multiplied by a weight set in [config.yaml](config.yaml) before the results were examined.
- **Two profiles.** A *target* profile and a *biomarker* profile use measurements only, without literature or drug
  history, so they can be tested against clinical outcomes without circularity.
- **Stability.** Each rank comes with a 5th to 95th percentile interval from 1,000 random re-weightings.
- **Cell context.** Pseudobulk comparison of tumour cells with proximal tubule, per-donor; tissue spots deconvolved
  against the study's own cell profiles; neighbour enrichment tested by permutation.
- **Treatment response.** Cox regression of progression on expression per trial arm, and the difference between arms
  on one expression scale (equivalent to an arm x gene term with arm-stratified baselines), with two published
  signatures as positive controls (each must be in the published direction with p < 0.05).
- **Subtypes.** Mutant against wild type for VHL, PBRM1, BAP1 and SETD2, and ccA against ccB from the ClearCode34 genes.
- **Antibody and radioligand suitability.** Surface topology, increase in tumour, staining in vital normal tissues and
  how evenly tumour cells express the gene.
- **Structure.** Descriptive features of predicted pockets, plus curated experimental references. The pocket score is
  not a prediction of whether a protein can be degraded.

## 5. Main results

Numbers come from the saved, reviewed analysis (`runs/2026-12-28`, the complete run of Block 18 v2; the deterministic numbers are those of `runs/2026-11-03`). The report gives the detail and the caveats.

**Known biology is recovered.**
HIF target genes (CA9, NDUFA4L2, ANGPTL4, VEGFA) are strongly up and replicate in the second cohort. (NDUFA4L2's current
HGNC symbol is COXFA4L2; before 2026-11-03 the pipeline missed its TCGA replication because TCGA uses the old symbol, see
`docs/reproduction.md`.) Loss of
chromosome arm 3p is the most frequent copy-number change. The mutation test calls VHL, PBRM1, BAP1, SETD2, KDM5C,
MTOR, PTEN and TP53.

**Candidates.**
CA9 and NDUFA4L2 (COXFA4L2) are the only genes that stay in the top ten in at least 80 % of 1,000 random re-weightings
(89 % and 88 %); no gene stays there under every weighting. The main target calls are CD70, NNMT, ENPP3, SCARB1 and
SLC16A3. The main biomarker calls are PSAT1 and PCK1, with ALDOB and other kidney genes that the tumour loses. No expression-based target is a gene the cancer cells depend on, so these are handles for antibodies, conjugates
or radioligands, not weak spots of the cell.

**Unexplored candidates.**
The ranking above favours genes that are already well studied. A separate discovery screen looks for the opposite: genes
that rise in tumours, are made mainly by one cell type, have few ccRCC papers and no clinical drug. The best tumour-cell
candidates are COL23A1 and RAB42. For each one the report says what supports it (higher in tumour in two cohorts, made by
tumour cells, still present at full tumour purity) and what is missing (staining in normal tissue, a selective dependency,
confirmatory proteomics). They are hypotheses prioritised for experimental validation, not discoveries: earlier preclinical
work may exist, because "novel" here only means at most 15 ccRCC papers and no clinical drug.

**Replication.**
In the confirmatory cohort, 79 % of the protein changes and 73 % of the phosphosite changes found in the discovery
cohort appear again in the same direction (fold changes correlate at 0.89 and 0.83). Some genes cannot be tested there:
CA9 and CD70 are too sparse in normal kidney in the label-free data. HK2 does not replicate.

**Treatment response.**
Two published signatures reproduce in IMmotion150, which shows the data are usable. Many genes associate with
progression inside one arm, but no gene separates immunotherapy from sunitinib after correcting for 20,000 tests, and no
gene separates nivolumab from everolimus in CheckMate 025 either.

**Subtypes.**
PBRM1 and BAP1 mutations change far more genes than VHL. ccB tumours carry a hazard ratio of about 2.3 for death in
TCGA.

**Antibody and radioligand targets.**
Known targets CD70, HAVCR1, CA9 and ENPP3 rank 2, 4, 13 and 39 among 2,017 tumour-up genes.

**Immune environment.**
PDCD1 ranks 10th in the immune-target profile, but only 1 of 7 checkpoint controls reaches the top 100, so this profile
lists candidates and is not a validated ranking.

## 6. How the results were checked

| Check | Result |
|---|---|
| Recall of 23 known ccRCC genes in the top 100 | 39 % (median rank 176 of 19,161 genes) |
| Target profile against 75 clinical RCC targets | AUROC 0.90; predicted tractability alone gives 0.86, so the gain is in early enrichment. Without Open Targets' "High-Quality Ligand" bucket (ChEMBL chemistry, i.e. drug-discovery history) the profile gives 0.80, so much of the headline is known chemistry |
| Retrospective test on 6 targets first trialled in 2016 or later | AUROC 0.89 (0.67 without the ligand bucket); 1 of the 6 in the top 100. Three of the six are PARP1/2/3 (one drug class), so this is about four independent targets and the interval is optimistic. Features are not frozen before 2016, so this is retrospective, not prospective |
| Biomarker profile against ClearCode34 genes | AUROC 0.74 |
| Known-answer questions answered with the project's tools | 10 of 10 |
| Agent text against its evidence | 212 statements checked, no failures detected by the automatic checks; a reader agent found 46 of 942 claims unsupported (1 contradicted, 45 not in the cited record) |
| Deliberately corrupted copies of the 118 statements of the earlier run | Caught: 100 % of changed numbers, other-gene attributions and swapped evidence; 74 % of flipped directions where the sentence cites expression evidence, 28 % of all flipped directions (literature and treatment sentences are not direction-checked) |
| Report validator | 927 claims, 2,089 evidence records, 2,554 citation links, all resolvable, no external resources (23 tabs, checked against the v4 graph; the report of the complete run X3) |
| Agents against a model answering from memory | The memory-only model gives the textbook list (60 % clinical targets, nothing citable); the pipeline gives data-backed candidates |
| Repeat agent runs | Mean overlap (Jaccard) 0.86 between the final target lists of three runs. The overlap mostly reflects the shared deterministic ranking |
| Agents against a list taken straight from the rankings | Overlap 0.53 with a same-length list alternating target profile, biomarker profile and discovery screen; the agents add ENPP3, EPAS1, COXFA4L2 and ALDOB and leave out ALDH6A1, TNFAIP6, SLC6A19 and FABP6 |
| Single agent against multi-agent ([interpretation](benchmarks/architecture_v2/README.md), [full pipeline](benchmarks/architecture_pipeline/README.md)) | Interpreting given evidence (24 masked dossiers): one agent answered everything correctly; specialists with or without an orchestrator were never more accurate and cost 1.3–2.9 times as much. Full pipeline with MCP retrieval (2 runs per arm): same quality (0 unsupported statements, 10–12 of 13 checklist facts in both), but the multi-agent pipeline cost about 40 % less ($3.60 vs $5.95) and took 5 instead of 45 minutes. Optimization: validated structured output removed every broken answer (the orchestrator design then also scored 100 %), and a coverage step that keeps the specialists' key findings in the report raised the multi-agent checklist to 13 and 12, matching the single agent, at $4.35 and 8 minutes per run |

A control is a known case scored the same way as the candidates. Known antibody targets rank near the top. Known
immune checkpoints rank unevenly, and the report says so.

## 7. Reproducing the analysis

You need [uv](https://docs.astral.sh/uv/). The agent step also needs Claude Code logged in with a subscription (no API key).

```bash
uv sync --frozen
uv run python -m ccrcc.reproducibility   # check the retained input snapshot against its hashes
uv run ccrcc run-all                     # rebuild everything deterministic, offline, from frozen inputs
uv run pytest                            # automated tests
uv run ccrcc eval                        # evaluation against clinical targets, robustness, baselines
```

By default the rebuild runs offline from the frozen snapshot, and refuses to run if an input file has changed. A fresh
download from the original sources is not guaranteed to give the same bytes, because providers update their releases.
Language-model outputs are saved as inputs and are not regenerated by this rebuild. The step-by-step guide, and the
evidence from a clean-machine run in which 43 result tables matched exactly, are in
[docs/reproduction.md](docs/reproduction.md).

To regenerate the agent findings and the summary (about half an hour, uses a Claude subscription):

```bash
./scripts/run_report.sh        # Windows: ./scripts/run_report.ps1
```

The online report is published automatically from `reports/ccrcc_report.html` by
[.github/workflows/pages.yml](.github/workflows/pages.yml).

## 8. Limits and open issues

- **Public data from a few cohorts.** Nothing here was validated in the laboratory or in patients.
- **Bulk tissue mixes cells.** Single-cell data and purity corrections help, but they come from other patients than the
  CPTAC cohorts and from few donors, and tissue dissociation favours immune cells.
- **Cell-line dependency** uses 24 ccRCC lines grown in normal oxygen, so it understates the biology of low oxygen.
- **Treatment-response tests are weak.** One adequately sized trial, about 90 patients per arm, and no gene that separates
  the two main arms.
- **Gaps are not failures.** A gene missing from the confirmatory proteome (CA9, CD70) is untested, not unreplicated.
- **The structure layer is descriptive.** The pocket score describes features of a single predicted protein. It does not
  predict degradability, and recovering known ligand sites only tests cavity detection.
- **Clinical gold sets are small**, and clinical targets are mostly druggable by construction.
- **Agent text is not bit-for-bit repeatable.** Its outputs are saved and checked, and the checks have limits described in
  [docs/numeric-claims.md](docs/numeric-claims.md).
- **Licence.** Code under MIT; original report text and documentation under CC BY 4.0, excluding third-party images and verbatim article extracts ([LICENSE](LICENSE) for the code; [the CC BY terms and the exclusions](THIRD_PARTY_NOTICES.md#licence-of-the-original-material)); third-party data keep their providers' terms.

**Block 13 (2026-12-24): layers added, asymmetries with the colitis atlas, and controls that were not met.** Each atlas received the layers the other had, built and checked the same way (`docs/universal-core-parity.md`, slot by slot, with the number beside every asymmetry). The published run of 2026-11-03 is frozen as **v3** (graph `70AA58EE...`, tag `archive/v3-frozen`, kept locally as `data/graph/kg_v3_frozen.sqlite`); the new layers are **v4** (graph `1C5A4E92...`, `evals/block13/m70_kg_hashes_ccrcc.json`).

- **Added, each with its pre-registered control:** pathway and transcription-factor activity (3 of 3 controls met); ligand-receptor communication (control **not met**, read as unvalidated); a germline aetiology slot with five exposures (plasma positive control **1 of 3, not met**; sign agreement with the plasma layer **not met** in the kidney and immune layers; splicing against expression **not testable**); four independent replication cohorts (CA9 and COXFA4L2 control met in 3 of 4); mouse kidney phenotype (Vhl control met); and the cohort-scope check ported to the verifier (stale substitutions caught 0 of 19 to 19 of 19).
- **Not a target slot.** Germline Mendelian randomisation estimates the inherited risk of *developing* ccRCC, not the state of an established VHL-inactivated tumour, so it never enters the target ranking; the somatic target slot stays `not_applicable_construct`.
- **Power asymmetry.** The kidney layers have about one seventeenth of the gene-level tissue eQTL studies of the colon layer (851 against 14,534), 106 donors against 497, and returned an estimate for 571 genes against 5,852; the absence of a gene must not be read as absence of causal genes. The outcome GWAS has 14,627 cases, about half of the all-RCC study that the positive controls come from.
- **Convergence v4** (only the replication component recomputed from five cohorts, decided before looking) did **not** improve the outcome benchmark (AUROC 0.886 to 0.858 on 75 clinical targets); v3 stays the headline ranking. The benchmark is now reported with its tie range: the published 1 of 75 is exact, whereas the two binary tractability baselines (published 0 of 75, 5,301 and 3,968 genes tied at the cut) could have scored anywhere from 0 to 72 or 53, with an expected value near 1.4 (`evals/block13/m70_recall_ties_ccrcc.json`).
- **Declared, not built:** kidney cell-type single-cell eQTL and a population-scale survival GWAS (`unavailable_data`); IMmotion151 and the TCGA-KIRC controlled tier (`blocked_permissions`); the host microbiome (`not_implemented`).

**Block 14 (2026-12-24): report parity with the colitis atlas, target lists and maintenance.**

- **The report has the structure of the colitis report:** the same five menu categories, 14 sub-groups and 23 tabs (`tests/test_m15.py::test_section_menu_is_the_one_of_the_colitis_report` pins the menu), the same stylesheet, macros, question box, traffic-light table and dossier cards, the overview with eight KPI tiles and the architecture picture, and figures for the Pathways and Genetics tabs. Omics became Expression, ADC & immune became Biologics & immune, Discovery sits inside the First-in-class shortlist, communication inside Pathways, the germline tab is split into Genetics and Splicing genetics, and v4, the tie-corrected recall and the mouse kidney phenotype sit in Convergence score and Validation. The measured comparison is in the colitis repository ([`docs/report-comparison.md`](https://github.com/rsolerortuno/agentic-colitis-atlas/blob/main/docs/report-comparison.md), section 12).
- **New target lists** (`src/ccrcc/lists.py`, rules pre-registered in `evals/history.md` before any list was computed; summary `evals/block13/b14_lists_ccrcc.json`): first-in-class 55 genes (groups A 19, B 16, C 20), well known with no drug 12, repurposing 63, genetics first 57 germline Mendelian-randomisation genes plus 7 somatic drivers, and 75 genes with a ccRCC trial (15 approved) with their rank on the data-only score. Nine traffic lights per gene (reproducible, protein, tissue change, cell source, causal genetics, druggable, safety, ccRCC literature, mouse kidney), six scorings and a stability group. **The decision pool takes five genes from each of the four lists by a fixed rule (k = 20); that is the data side of the decision. The orchestrator that chooses from the pools, the reading check and the expert reviewer (`src/ccrcc/decision.py`, `claim_check.py`, `expert_review.py`) are steps of the command that have not been run on this atlas**, and the tab says so.
- **Surface & tissue safety** tab for the twenty pool genes (surfaceome, GTEx proteome, HPA vital-organ RNA). Its two checks were not pre-registered. A corrected control 2 of the proteome layer (CPS1, CYP2E1, SFTPB, TNNT2: 4 of 4), designed after the first one failed, is shown as such and does not replace it.
- **Reproducibility of v4:** `python -m ccrcc.reproducibility` exits 0 (v3 inventory plus `reproducibility/inputs_v4.json`), and both v4 graphs rebuild byte for byte from a fixed build date (`scripts/rebuild_graph_v4.py`).
- **Licence:** MIT for the code and CC BY 4.0 for the original structured outputs; third-party inputs keep the terms of their providers (`THIRD_PARTY_NOTICES.md`, `CITATION.cff`); the app registry no longer marks the atlas as not redistributable.
- **Controls still not met, unchanged:** ligand-receptor communication, plasma Mendelian randomisation (1 of 3), replication in 3 of 4 cohorts and the K2 sign agreement of the kidney and immune layers. They are power-limited by the available public data (B15 downloaded the public all-renal-cell-carcinoma GWAS, 25,890 cases, and the plasma control stayed at 1 of 3; further replication cohorts would need new downloads, not made without the author's approval).

**Block 15 (2026-12-24): splicing and the colour of the light, a second outcome for the plasma control, and old branches.**

- **Splicing never sets the colour of the causal-genetics light.** The kidney sQTL and tuQTL layers measure the use of an intron or a transcript, and their sign does not say whether inhibiting the gene helps. The colour now comes from plasma, kidney-tissue and immune-cell estimates only; a splicing estimate at q < 0.05 is a sentence in the text of the light, and an amber light names the layers that were tested. The genetics-first list keeps its B14 rule (any of the five layers: membership means that there is genetic support, which needs no direction) and its tiers; its direction column says "direction not interpretable" for the 20 rows whose lead layer is splicing. Rule pre-registered in `evals/history.md` before the lists were recomputed; the before and after check (`scripts/b15_splicing_light_check.py`, `evals/block13/b15_splicing_light_ccrcc.json`) found every score, rank, group and stability and the decision pool identical; the only colour change is amber to grey for MYOF and MTFP1, tested only in splicing layers (both score 0).
- **A second outcome for the plasma positive control, not independent of the failure.** Against all renal cell carcinoma (GCST90320057, 25,890 cases against 14,627 of the subtype; `src/ccrcc/second_outcome.py`, specification in its `SECOND_OUTCOME`) the control is **still not met, 1 of 3**: TYMP recovered (OR 0.481, p 6.4e-09), UMOD has the published sign without significance (OR 1.081, p 0.088), USP28 has no instrument. The pre-registration expected this (a p of about 0.41 if the effect were the one of the subtype); 31 proteins are significant at q < 0.05 against 14, and the 14 of the first outcome keep their sign. The original verdict stays and the result is shown beside it. The GWAS of the paper behind the controls (29,020 cases) is still not what the public file offers.
- **Found by a review of the methods, and added to the report.** (1) *Heterogeneity.* The engine combines instruments with a fixed-effect estimate. In the plasma layer 7 of the 14 significant proteins (CD70, CRELD1, F2, NID1, PIGR, TNFRSF10B, TYMP) have heterogeneity p < 0.05, and with a multiplicative random-effects standard error only 2 (APOBR, LRP11) stay at q < 0.05; TYMP, the recovered positive control, keeps a nominal p of 1.7e-03 (7.3e-08 before) and a q of 0.16. The other layers hold: 9 of 10 (kidney eQTL), 21 of 21 (sQTL), 9 of 9 (tuQTL), 18 of 19 (immune cell). The published estimates do not change; read the plasma layer as leads (`src/ccrcc/qtl_sensitivity.py`, `evals/block13/b15_mr_sensitivity_ccrcc.json`; rule pre-registered before it was computed, but not part of the Block 13 pre-registration). (2) *Sample overlap.* The plasma exposure (UKB-PPP, up to 34,090 participants per protein) and the outcome meta-analysis both contain UK Biobank participants, by at most 4.5 % of the outcome sample; not measured or corrected. (3) The rule of the colocalising column (coloc H4 of at least 0.8, or CLPP of at least 0.01) was not written in the report and now is. (4) Every figure of the report had a random id, so rendering twice gave two different files; the id is now a hash of the figure and two renders have the same SHA-256. (5) The genetics lights of TYMP (red, repurposing list) and CD70 (amber) rest on plasma estimates that are fragile to heterogeneity; their text and the Heterogeneity column of the genetics-first table now say so, and the colours do not change.
- **A correction to the decision pool.** Genes of one locus can tie on tier and q (PMF1 and its read-through transcript PMF1-BGLAP share their instrument) and the B14 rule did not say how to break the tie, so the read-through represented the locus. Ties are now broken by a plain symbol before a hyphenated one, then alphabetically (`order_genetic`); exactly one gene of the twenty changes, PMF1 for PMF1-BGLAP, and nothing else (`evals/history.md`, B15 correction).
- **Old branches.** `codex/architecture-benchmark`, `feat/m47-coverage-declaration` and `m13-validation-robustness` were deleted from origin after annotated tags `archive/<branch>` were pushed at their tips; origin has `main` only.

**Block 16 (2026-12-25): an Open Targets comparator.**

- **Open Targets association as a comparator of the target profile (post hoc).** The overall score is circular (it contains the known-drug datatype that defines the clinical labels): AUROC 0.833 and 16 of 75 clinical targets in the top 100, against 0.895 and 13 for the target profile. The two datatypes that are not circular, which are the components of the genetics stream, reach AUROC 0.517 (germline) and 0.609 (somatic), far below the profile without ligand history (0.797). The average precision is not computed in this repository (`evals/block13/b16_open_targets_comparator_ccrcc.json`, `evals/history.md`).
- **Which stream carries the target profile (ablation, post hoc).** Without predicted tractability the AUROC of the profile falls from 0.895 to 0.717; no other stream lowers it below the interval of the full profile (`evals/block13/b16_ablation_ccrcc.json`).

**Block 17 (2026-12-25, post hoc): the plasma layer against a published list.**

- **Does the plasma layer agree with another team's analysis of the same GWAS?** (`src/ccrcc/published_plasma.py`, `evals/block13/b17_published_plasma_ccrcc.json`; the rule is in `evals/history.md`, written after an informal first look.) Table 2 of Sajal et al. 2026 (JNCI Cancer Spectrum, the paper behind the TYMP, UMOD and USP28 controls) lists the 33 plasma proteins with a significant overall effect on renal cell carcinoma. The atlas has an estimate for 29 of the 33 proteins (no estimate: EDA2R, PDCD6, SCGN, USP28) and the published sign for 18 (62%, one-sided exact binomial p 0.13), with the ccRCC outcome and with the all-RCC one alike; for the 17 proteins whose published cis-only P is below 0.05 it has 15 estimates and 11 signs (p 0.059). The published proteins that the atlas finds at q < 0.05 are CDA, CRELD1, TYMP, all with the published sign; OBP2B, PILRA, PILRB, TNFRSF6B, whose published cis effect is significant, come out with the opposite sign (in the ccRCC outcome TNFRSF6B at p 0.021 with 8 instruments, OBP2B at p 0.045 with 2). It is not a validation: the same outcome GWAS, the same family of exposure data, different instrument sets, and a list that is conditioned on association with a risk factor.

**Decisions made after seeing data** (not pre-registered, logged with their effect in
[evals/history.md](evals/history.md)):

- A selective dependency needs at least three dependent ccRCC cell lines out of 24.
- Literature counts use only gene names that belong to a single gene, and potent compounds or patents in ChEMBL halve
  the "undrugged" credit.
- A clinical-precedence term was removed from the target profile because it leaked the answer into the evaluation.
- The number check was made stricter after it let a wrong number through.
- Repeat agent runs start from a clean folder and read the same folder as the main run.

## 9. Repository map

```
config.yaml          thresholds and weights, set before looking at results
src/ccrcc/           the code
scripts/             commands used by the agent step
.claude/agents/      the six agents, the literature extractor, the claim reader and the expert reviewer
.claude/commands/    the orchestrator command
data/                downloaded data and results (not in git)
reproducibility/     frozen input list, hashes and clean-run evidence
runs/                saved agent outputs and their verification
evals/               evaluation results and the history of changes
docs/                reproduction, verification limits, audit
reports/             the final HTML report
tests/               automated tests
```

| Code in `src/ccrcc/` | What it does |
|---|---|
| `omics.py`, `layers.py`, `confirmatory.py` | Tumour-vs-normal statistics; mutations, copy-number effects, dependency, TCGA, phosphosites, purity; the confirmatory cohort |
| `treatment.py`, `subtypes.py`, `adc.py`, `immune.py` | Treatment response, subtypes, antibody-conjugate suitability, immune environment |
| `singlecell.py`, `sc_replication.py`, `spatial.py`, `spatial_viewer.py` | Cell types, the second single-cell dataset, tissue neighbourhoods, tissue viewer data |
| `structure.py`, `degradation.py`, `protein_viewer.py` | Descriptive pocket features, curated experimental references, 3D viewer |
| `discovery.py`, `safety_clinical.py`, `external.py` | Discovery screen, vital-organ expression, Open Targets, ChEMBL, Europe PMC |
| `m16.py`, `xlsx.py` | Surfaceome, normal-tissue proteome, CheckMate 025 and PRISM; a small reader for supplementary spreadsheets |
| `literature.py`, `literature_entities.py` | PubMed ingestion and checked relation extraction |
| `graph.py`, `kg_*.py` | The knowledge graph and its loaders |
| `scores.py`, `integrate.py` | Convergence score, target and biomarker profiles, weight sensitivity |
| `verify.py`, `semantic.py`, `provenance.py`, `assemble.py` | Sentence checks and the stale-text guard |
| `mcp_servers/` | The tools the agents use |
| `atlas_app/` | The read-only package of the atlas and its MCP server `kidney-atlas` (`ccrcc-atlas`) for Claude Desktop, Claude Code and Codex |
| `outcomes.py`, `baselines.py`, `evaluate.py`, `sabotage.py` | Tests against clinical targets, a memory-only model and a no-agent list; how often the verifier catches corrupted statements |
| `render.py`, `report_*.py`, `report_assets/` | The HTML report |
| `download.py`, `extra_download.py`, `reproducibility.py` | Downloads and the frozen-input check |

## 10. Glossary

| Term | Meaning |
|---|---|
| ccRCC | Clear cell renal cell carcinoma, the most common kidney cancer |
| Matched normal | Healthy kidney tissue from the same patient as the tumour |
| log2 fold change | Change between two groups on a doubling scale: +1 is twice as high, -1 is half |
| Adjusted p-value (q) | Probability-based reliability measure, corrected for testing many genes. Below 0.05 is the usual cut |
| Convergence | Agreement between independent kinds of evidence |
| Tractable | Looks reachable by a drug, either a small molecule or an antibody |
| ADC, radioligand | Drugs that carry a toxin or radiation to cells that show a given surface protein |
| Hazard ratio | How much faster an event such as progression happens in one group: 1 is no difference, 2 is twice the rate |
| AUROC | How well a score separates true cases from the rest: 0.5 is chance, 1.0 is perfect |
| Control | A known case scored the same way as the candidates, to test the score |
| Knowledge graph | A database of claims, each linked to the evidence behind it |

Codex X1 and X5: scripts/b18_codex.py --dry-run RUN, scripts/b18_codex_x5.py RUN. See PROGRESS.md for failed runs. Never reuse a folder.
