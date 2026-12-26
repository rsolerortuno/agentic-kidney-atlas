# The agentic layer, slot by slot

Colitis and ccRCC run the same engine (deterministic integration, an evidence graph, claim verification) with specialist agents that read the graph through MCP servers. This page compares the two atlases on that layer: which specialist agents and support roles exist, which MCP servers and tools the agents can call, which commands and pipeline steps run them and which audit modules test them.

*Equal* means the same role in the same slot wherever both atlases have the data. Where one atlas lacks a slot, the page says so with a state and a reason (the states of the [coverage standard](https://github.com/rsolerortuno/agentic-colitis-atlas/blob/main/docs/coverage-standard.md)): `functional_real`, `not_implemented`, `not_applicable_construct`, `unavailable_data`, `blocked_permissions`, `fixture_only`, `pending_review`.

The page is generated from `docs/agentic-layer-contract.json` by `scripts/agentic_parity.py`; do not edit it by hand. `tests/test_agentic_parity.py` checks the column of this repository against its code and fails when an agent, a tool or a command is missing from the contract, so a difference cannot go undeclared. Both repositories carry the same contract file. The page compares what each atlas can do, not how well; for results see the evaluations.

## Summary

| | Colitis | ccRCC |
|---|---|---|
| Analysis agents | 6 | 6 |
| Support roles | 4 | 1 |
| Specialist MCP servers | 5 | 5 |
| MCP tools | 42 | 46 |
| Commands | 4 | 2 |
| Pipeline steps built | 14 of 14 | 6 of 14 |
| Audit modules built | 10 of 10 | 2 of 10 |

## Specialist agents and support roles

The analysis agents each write one `agent_*.json` of findings; the support roles read or classify text for the checks.

| Slot | Colitis | ccRCC | Why they differ |
|---|---|---|---|
| Bulk expression / omics specialist | `agente-expresion` | `agente-omico` | Same slot: bulk biopsy expression in colitis; tumour omics (RNA, protein, phosphorylation, copy number) in ccRCC. |
| Cell and tissue-section specialist | `agente-celular` | `agente-celular` | same |
| Literature specialist | `agente-literatura` | `agente-literatura` | same |
| External knowledge specialist (Open Targets, STRING, UniProt, genetics) | `agente-externo` | `agente-externo` | The colitis agent also reads target safety (see the tools). |
| Pathway and cell-signalling specialist | `agente-vias` | `agente-vias` | ccRCC reads two cohorts (CPTAC, TCGA-KIRC) against eight in colitis, and its communication layer is unvalidated. |
| Translational specialist (treatment response, biomarkers, new targets) | `agente-aplicado` | `agente-aplicado` | In ccRCC it also reads tumour subtypes, antibody-drug-conjugate suitability and the immune environment. |
| Literature relation extractor | `extractor-relaciones` | `extractor-relaciones` | same |
| Claim reader (checks each claim against the evidence it cites) | `lector-afirmaciones` | `not_implemented` | ccRCC: The reading check of claims is built only for colitis (claim_check.py). |
| Expert reviewer of the summary and the decision | `revisor-experto` | `not_implemented` | ccRCC: ccRCC has no language-model decision or reviewer: its decision tab takes five genes per list by a fixed rule. |
| Literature classifier for the shortlist | `clasificador-literatura` | `not_implemented` | ccRCC: The ccRCC literature light counts verbatim-validated relations and papers; no classifier agent. |

## MCP servers

| Slot | Colitis | ccRCC | Why they differ |
|---|---|---|---|
| Expression / omics server | `expression-mcp` | `omics-mcp` | Same slot under another name. |
| Cell, tissue-section and discovery server | `cell-mcp` | `cell-mcp` | same |
| Pathway and signalling server | `pathway-mcp` | `pathway-mcp` | same |
| Knowledge-graph server | `kg-mcp` | `kg-mcp` | same |
| External knowledge server | `external-mcp` | `external-mcp` | same |
| General Ask the Atlas server (for outside clients) | `agentic-atlas` | `not_applicable_construct` | ccRCC: The general server lives in the colitis repository (atlas_app), which packages both atlases. |

## MCP tools

Each row is a question the agents can ask; a cell lists the tools and their server. Tools with the same names in both atlases are grouped in one row.

| Slot | Colitis | ccRCC | Why they differ |
|---|---|---|---|
| Differential expression and ranking | `get_de_results`, `top_genes` · `expression-mcp` | `get_de_results`, `top_genes` · `omics-mcp` | Same tools on the expression server in colitis and the omics server in ccRCC. |
| Pooled meta-analysis across cohorts | `meta_analysis` · `expression-mcp` | `not_implemented` | ccRCC: ccRCC reports each replication cohort on its own (TCGA-KIRC, four GEO cohorts, the confirmatory proteome); it does not pool them. |
| Replication in other cohorts | `replication` · `expression-mcp` | `tcga_replication`, `confirmatory_replication` · `omics-mcp` | Colitis replicates across its eight cohorts; ccRCC against TCGA-KIRC and the confirmatory proteome. |
| Protein-level evidence | `protein_level` · `expression-mcp` | `rna_protein_correlation` · `omics-mcp` | Mucosal proteomics in colitis; CPTAC RNA-protein concordance in ccRCC. |
| Adjustment for cell mix or tumour purity | `adjusted_change`, `composition_effect` · `cell-mcp`, `expression-mcp` | `purity_effect` · `omics-mcp` | Cell composition of the biopsy in colitis; tumour purity in ccRCC. |
| Copy number (frequency and cis effect) | `not_applicable_construct` | `cnv_frequency`, `cis_copy_number` · `omics-mcp` | Colitis: Copy-number layers describe tumours. |
| Somatic mutation recurrence | `not_applicable_construct` | `mutation_recurrence` · `omics-mcp` | Colitis: Somatic mutations describe tumours. |
| Cancer-cell-line dependency (DepMap CRISPR) | `not_applicable_construct` | `depmap_dependency` · `omics-mcp` | Colitis: Cancer-cell-line screens do not model colitis. |
| Cell-line drug response (PRISM) | `not_applicable_construct` | `drug_response` · `omics-mcp` | Colitis: Cell-line drug screens describe cancer cells. |
| Phosphorylation and kinase activity | `unavailable_data` | `phosphosites`, `kinase_activity` · `omics-mcp` | Colitis: No public UC mucosal phosphoproteome exists (a declared gap). |
| Protein in normal organs (safety) | `not_implemented` | `normal_tissue_protein` · `omics-mcp` | Colitis: The graph holds normal_tissue_proteome records (12,485) but no tool exposes them. |
| Cell type, spatial context and discovery screen | `celltype_expression`, `spatial_context`, `discovery_profile`, `novel_targets` · `cell-mcp` | `celltype_expression`, `spatial_context`, `discovery_profile`, `novel_targets` · `cell-mcp` | same |
| Neutrophil genes | `neutrophil_genes` · `cell-mcp` | `not_applicable_construct` | ccRCC: Neutrophil influx is a feature of inflamed mucosa. |
| Tumour cell against normal proximal tubule | `not_applicable_construct` | `tumor_cell_vs_proximal_tubule` · `cell-mcp` | Colitis: A tumour-cell contrast. |
| Protein structure and pockets | `structure_pockets` · `cell-mcp` | `structure_pockets`, `structural_context_ranking` · `cell-mcp` | ccRCC also ranks candidates by a structural-context heuristic for molecular-glue feasibility (structural_context_ranking); colitis returns the AlphaFold pockets only. |
| Tumour molecular subtypes | `not_applicable_construct` | `subtype_profile` · `cell-mcp` | Colitis: Tumour molecular subtypes (VHL, PBRM1, BAP1, SETD2, ccA/ccB). |
| Antibody and antibody-drug-conjugate suitability | `not_implemented` | `adc_profile` · `cell-mcp` | Colitis: The antibody-modality analysis of the colitis report (biologics tab) has no tool. |
| Tumour immune classes | `not_applicable_construct` | `immune_profile` · `cell-mcp` | Colitis: Tumour immune-microenvironment classes. |
| Replication of the cell attribution in other single-cell datasets | `celltype_expression` · `cell-mcp` | `sc_replication_check` · `cell-mcp` | Colitis returns the replication across its four atlases inside celltype_expression; ccRCC has a separate tool for its second dataset. |
| Treatment response | `treatment_response` · `pathway-mcp` | `treatment_response` · `cell-mcp` | Colitis: four biologics with placebo arms. ccRCC: immunotherapy and sunitinib trial arms, no placebo. |
| Pathway and transcription-factor activity | `pathway_activity`, `tf_activity`, `top_tfs` · `pathway-mcp` | `pathway_activity`, `tf_activity`, `top_tfs` · `pathway-mcp` | Colitis infers activity in eight cohorts, ccRCC in two (CPTAC and TCGA-KIRC). |
| Ligand-receptor communication | `communication` · `pathway-mcp` | `communication` · `pathway-mcp` | The ccRCC layer failed its pre-registered control, so it is read as unvalidated. |
| Pathway activity in responders and non-responders | `response_pathways` · `pathway-mcp` | `not_implemented` | ccRCC: No pathway-level response analysis is built for the kidney trial arms. |
| Anti-TNF single-cell atlas | `antitnf_singlecell` · `pathway-mcp` | `not_applicable_construct` | ccRCC: Anti-TNF is a colitis treatment; ccRCC has no single-cell atlas of treated patients. |
| Open Targets, STRING, UniProt, top disease targets and mouse phenotypes | `open_targets_association`, `open_targets_target`, `string_interactions`, `uniprot_entry`, `disease_top_targets`, `mouse_phenotype` · `external-mcp` | `open_targets_association`, `open_targets_target`, `string_interactions`, `uniprot_entry`, `disease_top_targets`, `mouse_phenotype` · `external-mcp` | same |
| Mendelian randomisation | `mendelian_randomization`, `mr_hits`, `mr_gut_hits` · `external-mcp` | `mendelian_randomization`, `mr_hits` · `external-mcp` | Colitis tests plasma, colon tissue and gut cell types against UC, with a FinnGen replication; ccRCC tests plasma, kidney tissue expression, splicing and transcript usage and circulating immune cells against ccRCC, and its plasma control was not met. |
| Target safety | `target_safety` · `external-mcp` | `not_implemented` | ccRCC: The kidney graph has no safety-liability records. |
| Graph access, evidence, ranking and literature search | `neighbors`, `evidence_for`, `search_literature`, `check_evidence_ids`, `get_evidence`, `numeric_annotation`, `convergence_ranking`, `gene_scores` · `kg-mcp` | `neighbors`, `evidence_for`, `search_literature`, `check_evidence_ids`, `get_evidence`, `numeric_annotation`, `convergence_ranking`, `gene_scores` · `kg-mcp` | same |
| PubTator relations | `pubtator_relations` · `kg-mcp` | `not_implemented` | ccRCC: The kidney graph has no pubtator_relations records. |
| Live PubMed search and abstracts | `pubmed_search`, `pubmed_abstract` · `kg-mcp` | `not_implemented` | ccRCC: Live PubMed search goes with the orchestrator decision and the expert reviewer, which ccRCC does not have yet. |

## Commands

| Slot | Colitis | ccRCC | Why they differ |
|---|---|---|---|
| Team analysis command | `informe` | `informe` | same |
| Single-agent analysis command | `informe_single` | `informe_single` | same |
| Team command with a front page of exactly 20 targets | `informe_k20` | `not_implemented` | ccRCC: The k = 20 front-page commands exist for colitis; ccRCC has only the published-run design. |
| Single-agent command with a front page of exactly 20 targets | `informe_single_k20` | `not_implemented` | ccRCC: The k = 20 front-page commands exist for colitis; ccRCC has only the published-run design. |

## Steps of the analysis command

Read from `.claude/commands/informe.md`; a step is present when the command runs it.

| Slot | Colitis | ccRCC | Why they differ |
|---|---|---|---|
| Deterministic integration | `scripts/integrate.py` | `scripts/integrate.py` | same |
| Decision pool of the targets to test first | `-m <pkg>.decision` | `not_implemented` | ccRCC: No orchestrator decision in ccRCC: the decision tab takes five genes per list by a fixed rule. |
| First-pass capture of every output before any repair | `docs/first-pass.md` | `not_implemented` | ccRCC: The first-pass capture protocol is a colitis document; ccRCC has no counterpart. |
| Verification of the specialists' findings | `scripts/verify.py agents` | `scripts/verify.py agents` | same |
| Reading check of the specialists' findings | `claim_check prepare-agents` | `not_implemented` | ccRCC: No claim reader for ccRCC. |
| Coverage of the specialists' key findings | `scripts/coverage.py` | `scripts/coverage.py` | same |
| Expert review of the summary and the decision | `expert_review prepare` | `not_implemented` | ccRCC: No expert reviewer for ccRCC. |
| Registration of verbatim PubMed quotes | `pubmed_quotes` | `not_implemented` | ccRCC: No PubMed quote registry for ccRCC. |
| Reading check of the narrative | `claim_check prepare-narrative` | `not_implemented` | ccRCC: No claim reader for ccRCC. |
| Assembly of the run | `scripts/assemble.py` | `scripts/assemble.py` | same |
| Final verification | `scripts/verify.py final` | `scripts/verify.py final` | same |
| Final reading check for the report | `claim_check summarize` | `not_implemented` | ccRCC: No claim reader for ccRCC. |
| Verifier sabotage test on the run | `-m <pkg>.sabotage` | `not_implemented` | ccRCC: The ccRCC sabotage test (sabotage.py) runs as an evaluation, not as a step of the command. |
| Rendering of the report | `scripts/render.py` | `scripts/render.py` | same |

## Audit modules

| Slot | Colitis | ccRCC | Why they differ |
|---|---|---|---|
| Deterministic semantic checks (numbers, direction, gene, cohort scope) | `semantic` | `semantic` | same |
| Verifier sabotage test | `sabotage` | `sabotage` | same |
| Six-mode tool fault injection | `fault_injection` | `not_implemented` | ccRCC: The colitis audit was run on ccRCC from the colitis repository (Block 12, M52) but is not built into the ccRCC code. |
| Epistemic blinding of gene and drug names | `blinding` | `not_implemented` | ccRCC: Not built for ccRCC. |
| Claim reading check and its measurement | `claim_check` | `not_implemented` | ccRCC: Not built for ccRCC. |
| Expert review and its measurement | `expert_review` | `not_implemented` | ccRCC: Not built for ccRCC. |
| Verbatim PubMed quote registry | `pubmed_quotes` | `not_implemented` | ccRCC: Not built for ccRCC. |
| Decision rule checked by the final verification | `decision` | `not_implemented` | ccRCC: Not built for ccRCC. |
| Rank context records for comparative claims | `rank_context` | `not_implemented` | ccRCC: Not built for ccRCC. |
| Literature classification of the shortlist | `shortlist_literature` | `not_implemented` | ccRCC: The ccRCC literature light counts verbatim-validated relations and papers. |
