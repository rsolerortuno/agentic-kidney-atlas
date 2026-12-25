# Two atlases, slot by slot (B13-M69)

**Date:** `2026-12-24`. Colitis (ulcerative colitis, a mucosal inflammatory disease) and ccRCC (clear cell renal cell carcinoma, a solid tumour) are two
instances of one engine: deterministic integration, an evidence graph with traceable records, and claim verification. This document says where the two are built the
same way, where they differ and why, and what each number rests on. **It makes no claim that the engine transfers by itself to another disease**: moving to a third
disease would need its own data, its own controls and its own review rounds, as each of these two did (`evals/results.md`, rounds a to z).

*Comparable* here means the same method, the same thresholds and the same verification, with every asymmetry written next to its number. States are those of
`docs/coverage-standard.md`: `functional_real`, `not_implemented`, `unavailable_data`, `blocked_permissions`, `fixture_only`, `pending_review` and, for slots that do not
apply to a disease class, `not_applicable_construct`.

## 1. Built in both atlases

| Slot | Colitis | ccRCC | What differs |
|---|---|---|---|
| Tissue expression, discovery | `functional_real`: 8 bulk cohorts (GSE193677, GSE206285, GSE92415, GSE16879, GSE73661, GSE109142, GSE117993, GSE165512); 26,537 genes with a meta-analysis estimate | `functional_real`: CPTAC, 110 tumours and 75 normals (75 pairs); 19,022 genes tested at RNA | 8 cohorts against 1 discovery cohort |
| Independent replication | the 8 cohorts are meta-analysed together | TCGA-KIRC (533 tumour, 72 normal) plus 4 GEO cohorts: GSE53757 (72 / 72), GSE40435 (101 pairs), GSE36895 (29 / 23), GSE105261 (9 / 8) | **pre-registered control met in 3 of 4 GEO cohorts** (`evals/block13/m67_replication_ccrcc.json`); GSE105261 has no gene at BH p < 0.05 |
| Protein level | `functional_real`: Schniers 2019, 7,416 proteins mapped, 6,119 quantified, 76.9 % of RNA changes replicated | `functional_real`: CPTAC proteome 11,244 genes (84 pairs), phosphoproteome 6,127, plus a confirmatory cohort of 111 tumours (79.4 % replicated) | different cohorts and sizes |
| Single cell | `functional_real`: Thomas 2024, 694,801 typed cells, 25 patients, 60 clusters (+ further datasets) | `functional_real`: 178,817 cells, 12 donors, 17 cell groups (tumour 146,558, interface 20,443, normal 11,816) | |
| Spatial | `functional_real`: Visium 16,699 spots, 9 sections (+ CosMx) | `functional_real`: Visium 38,836 spots, 16 sections, 8 donors | |
| Treatment response | `functional_real`: anti-TNF single cell, 20 patients (6 remission, 14 non-remission); trial cohorts UNIFI, PURSUIT, PROTECT, ACT1, EUCALYPTUS | `functional_real`: IMmotion150 (263), CheckMate 025 (250), Choueiri 2016 (16); IMmotion151 is `blocked_permissions` (see section 2) | |
| Pathway and TF activity (PROGENy 14 + CollecTRI) | `functional_real`: 8 cohorts | `functional_real`: 2 cohorts (CPTAC, TCGA-KIRC), 771 TFs; **3 of 3 pre-registered controls met** (HIF1A, EPAS1, Hypoxia, VEGF) | 2 cohorts against 8; layer not yet in the graph (`B13-M70`) |
| Ligand-receptor communication | `functional_real`: Gubatan 2026, inflamed against non-inflamed | `functional_real` (built, **control not met**): 4,135 curated pairs, 13,877 combinations; VEGFA to KDR (RCC to Endothelial) is rank 2,309 of 11,320 (20 %), the pre-registered threshold was 5 %; 15 of 17 cell groups take part | tumour against adjacent normal; donor-averaged pseudobulk instead of per-cell mean; **the control failed, read the layer as unvalidated** |
| Curated surfaceome (SURFY, CSPA) | `functional_real` (B13-M63): 2,922 surface genes; 72.3 % of the 26,551-gene universe has an entry | `functional_real`: 20,195 protein entries; 571 of 2,017 ADC candidates called surface | colitis does not use UniProt locations |
| Normal-tissue proteome (GTEx tissue specificity) | `functional_real` (B13-M63): 12,619 genes, 14 vital organs (colon excluded) | `functional_real`: 12,612 genes (kidney is not in the proteome) | **a colitis control failed**: ALB and APOA1 are plasma proteins and are not tissue-enriched in this table (2 of 4 controls met) |
| Antibody-modality suitability | `functional_real`: `biologics`, 1,152 candidates | `functional_real`: ADC and radioligand suitability, 2,017 candidates | same four weights (0.30, 0.25, 0.25, 0.20); the cytotoxic-payload ADC is `not_applicable_construct` for colitis (decision of the author, 2026-12-24) and `biologics` is its natural biological counterpart |
| Mouse phenotype (MGI) | `functional_real`: colitis terms | `functional_real` (B13-M68): kidney terms, 1,552 of 19,366 genes; **Vhl control met** (4 genotypes) | the term set is the only disease-specific part; it is in `config.yaml` |
| Germline MR, plasma pQTL (UKB-PPP) | `functional_real`: outcome de Lange 2017 (12,366 cases); 1,693 proteins | `functional_real` (B13-M65), **aetiology slot, not target slot**: outcome GCST90320058 (14,627 cases); 1,705 proteins, 14 at q < 0.05; **1 of 3 positive controls met** (TYMP; UMOD without significance; USP28 without instrument) | same engine, file identical byte for byte; the control failed, read as unvalidated |
| Germline MR, tissue eQTL | `functional_real`: colon (GTEx v10 and CEDAR), 5,852 genes with an estimate | `functional_real` (B13-M65), aetiology slot: kidney cortex, 106 donors; 571 genes with an estimate, 10 at q < 0.05, 2 colocalising; **K2 not met** (sign agreement with the plasma layer 7 of 11, p = 0.27) | same engine; about one tenth of the genes reach an estimate in the kidney |
| Germline MR, splicing (sQTL, tuQTL) | `functional_real` (B13-M64): sQTL 4,814 genes, 157 at q < 0.05, 31 colocalising; tuQTL 4,500 genes, 133 at q < 0.05, 34 colocalising; **S1 met** (overlap with expression, odds ratio 131 and 146) | `functional_real` (B13-M65): sQTL 874 genes, 21 at q < 0.05, 2 colocalising; tuQTL 717 genes, 9 at q < 0.05, 3 colocalising; **K3 not testable** (2 and 1 significant genes among those tested in both layers, 5 required) | the colocalising genes of colitis stand for 22 and 21 genomic windows of 1 Mb (post-hoc, `evals/block13/m64_loci_context_colitis.json`) |
| Germline MR, cell-type eQTL | `functional_real`: gut cell types (IBDverse), 6,895 genes with an estimate | `functional_real` (B13-M65): **circulating** immune cells, not the tumour microenvironment; 4,297 genes, 19 at q < 0.05, 11 colocalising; **K2 not met** (32 of 56, p = 0.18) | different cells: gut mucosa against blood |
| Sensitivity of the Mendelian-randomisation layers (heterogeneity, MR-Egger, weighted median, Steiger direction, random-effects IVW) | `functional_real`: the v3 layers had Q, MR-Egger, weighted median and Steiger; from B15 all five layers also have the random-effects q: **plasma 23 of 64 significant proteins stay at q < 0.05** (23 had heterogeneity p < 0.05), colon tissue 127 of 135, gut cells 160 of 161, colon sQTL 150 of 157, tuQTL 125 of 133 (`evals/block13/b15_mr_sensitivity_colitis.json`) | `functional_real` (B15): the five layers; **the plasma layer is fragile**: 7 of its 14 significant proteins have heterogeneity p < 0.05 and only 2 (APOBR, LRP11) stay at q < 0.05 with random effects, TYMP among those that lose it (q 0.16); kidney eQTL 9 of 10, sQTL 21 of 21, tuQTL 9 of 9, immune cell 18 of 19 (`evals/block13/b15_mr_sensitivity_ccrcc.json`) | same code in both repositories (`qtl_sensitivity.py`); added after a review, written down before it was computed, and not part of the Block 13 pre-registration |
| Knowledge graph | v4 (B13-M70): 619,031 claims, 50 evidence types; v3: 592,211 claims, 48 types | v4 (B13-M70): 266,332 claims, 47 evidence types; v3: 230,646 claims, 40 types | an earlier version of this table gave 221,861 claims and 23 types for ccRCC, read from `graph_stats.json` before the applied layers were loaded; the two hashes of each atlas are in `evals/block13/m70_kg_hashes_*.json` |

## 2. Slots that exist in one atlas because of the disease class

| Slot | Colitis | ccRCC | Declaration |
|---|---|---|---|
| Tumour somatic layers (mutation recurrence, copy-number cis effects, DepMap CRISPR dependency, kinase activity, purity) | `not_applicable_construct` | `functional_real`: VHL mutated in 247 of 511 tumours; 24 ccRCC lines against 1,184 others | colitis `EV:coverage_declaration:5e6e07a18e6f` |
| Germline MR as a **somatic therapeutic-target** slot | built (UC is a germline-risk disease) | `not_applicable_construct`: it measures inherited tumour risk, not the state of a VHL-inactivated tumour | ccRCC `EV:coverage_declaration:61eeb7ae4f89` |
| Germline **aetiology** slot, plasma pQTL | (the colitis layer above) | `functional_real` | ccRCC `EV:coverage_declaration:f9eaa5eebd68` |
| Germline aetiology, kidney-cortex eQTL, sQTL, tuQTL | colon equivalents: tissue eQTL, sQTL and tuQTL all `functional_real` | `functional_real` (B13-M65), under-powered, see section 3 | ccRCC `EV:coverage_declaration:6d61ac6f04b4` |
| Germline aetiology, immune-cell sc-eQTL (circulating cells, not tumour microenvironment) | gut cell types (IBDverse), `functional_real` | `functional_real` (B13-M65) | ccRCC `EV:coverage_declaration:49e5a52424fe` |
| Kidney cell-type single-cell eQTL | n/a | `unavailable_data`: no kidney sc-eQTL in the 7 Open Targets projects or in peer-reviewed sources checked | ccRCC `EV:coverage_declaration:d73206fd6740` |
| Population-scale ccRCC survival or progression GWAS | n/a | `unavailable_data`: one small drug-specific GWAS exists (754 patients), not in the catalog | ccRCC `EV:coverage_declaration:9669f3baa95c` |
| Primary immune-cell CRISPR screens | `not_implemented` | DepMap cancer-line CRISPR is `functional_real` instead; the immune-cell screen is a different slot | colitis `EV:coverage_declaration:06fd26a4046c` |
| Host-associated microbiome | `not_implemented` | `not_implemented` | colitis `EV:coverage_declaration:5d6480e0ff9c`; ccRCC `EV:coverage_declaration:cf9f72f9d743` |
| Controlled-access tiers | `blocked_permissions`: NIDDK IBDGC, `phs000345.v1.p1` | `blocked_permissions`: TCGA-KIRC controlled tier `phs000178.v11.p8`; IMmotion151 `EGAS00001004353` | `docs/coverage-terminal-states.md` (no registry record yet) |
| Cytotoxic-payload ADC suitability | `not_applicable_construct`: killing the cell that carries the target is not a therapeutic aim in a non-neoplastic disease; `biologics` (antibody-modality suitability, 1,152 candidates) is its natural biological counterpart | `functional_real`: ADC and radioligand suitability, 2,017 candidates | colitis `EV:coverage_declaration:6b13490e59b7` |

## 3. Power asymmetry, number against number

| Quantity | Colitis | ccRCC |
|---|---|---|
| Outcome GWAS cases | 12,366 (de Lange 2017) | 14,627 (GCST90320058 is the ccRCC subtype; the source of the positive controls used 29,020 all-RCC cases) |
| Plasma proteins with an estimate | 1,693 | 1,705 |
| Tissue donors for eQTL | 497 (GTEx colon) and 286 (CEDAR) | 106 (GTEx kidney cortex) |
| Gene-level tissue eQTL studies in Open Targets 26.09 | 14,534 (colon, GTEx and CEDAR) | 851 (kidney cortex) |
| sQTL / tuQTL studies | 31,891 / 16,313 | 2,689 / 1,415 |
| Genes with an estimate, tissue eQTL | 5,852 | 571 |
| Genes with an estimate, sQTL / tuQTL | 4,814 / 4,500 | 874 / 717 |
| Genes with an estimate, cell-type eQTL | 6,895 (gut cells) | 4,297 (circulating immune cells) |
| Cell-type eQTL studies | IBDverse gut cells, 57,922 | circulating immune cells, 41,102 |
| Bulk tissue cohorts | 8 | 1 discovery + 5 replication |

The kidney tissue layer has about one seventeenth of the gene-level studies of the colon layer and about a fifth of its donors, and it returned an estimate for 571 genes
against 5,852 in the colon. The absence of a gene from a kidney layer must not be read as absence of causal genes.

## 4. Layers whose pre-registered control was not met

A reader must not take these six as validated. The controls were fixed before the layers were computed and were not changed afterwards.

| Layer | Control | Result |
|---|---|---|
| ccRCC ligand-receptor (`B13-M62`) | VEGFA to KDR within the top 5 %; every cell group takes part | rank 20 %; 15 of 17 groups (Epi_other has 18 cells and PT 39, below the 50-cell rule) |
| Colitis normal-tissue proteome (`B13-M63`) | at least 3 of ALB, APOA1, TNNT2, MYH7 tissue-enriched | 2 of 4; ALB and APOA1 are plasma proteins |
| ccRCC germline plasma MR (`B13-M65`) | at least 2 of TYMP, UMOD, USP28 with the published sign and p < 0.05 | 1 of 3 |
| ccRCC replication cohorts (`B13-M67`) | CA9 and NDUFA4L2 (now COXFA4L2) up in every accepted cohort | 3 of 4 cohorts |
| ccRCC kidney-cortex eQTL (`B13-M65`, K2) | share of genes with the same sign as in the plasma layer above 50 % (one-sided exact p < 0.05, at least 10 genes) | 7 of 11 (64 %), p = 0.27 |
| ccRCC circulating immune-cell eQTL (`B13-M65`, K2) | same rule | 32 of 56 (57 %), p = 0.18 |

Neither met nor failed, because the pre-registered rule says "not testable" and that is not a pass: ccRCC kidney sQTL and tuQTL against expression (`B13-M65`, K3), with 2 and 1 significant genes among
those tested in both layers and 5 required.

Met: ccRCC pathway and TF activity (`B13-M61`), colitis ITGA4 and ITGB7 as surface targets with an approved drug (`B13-M63`), colitis sQTL and tuQTL overlap with expression (`B13-M64`, S1),
ccRCC mouse Vhl kidney phenotype (`B13-M68`),
and the six-mode verifier audit on ccRCC after the cohort-scope port (`B13-M58`: stale 0 of 19 to 19 of 19).

## 5. Where every number comes from

Colitis: `data/processed/` (`meta`, `convergence_table`, `biologics`, `surface_genes`, `normal_proteome`, `proteomics_summary.json`, `sc4_summary.json`,
`spatial_visium_summary.json`, `antitnf_summary.json`, `graph_stats.json`), `evals/block13/m63_surface_colitis.json`, `evals/block13/m64_qtl_regression_colitis.json`, `m64_qtl_colitis.json`, `m64_loci_context_colitis.json`, `m70_displacement_colitis.json`, `m70_kg_hashes_colitis.json`,
`reproducibility/coverage_declarations.json`. ccRCC: `data/processed/` (`omics_summary.json`, `sc_summary.json`, `spatial_summary.json`, `treatment_summary.json`,
`layers_summary.json`, `adc_summary.json`, `confirmatory_summary.json`, `graph_stats.json`), `evals/block13/m61_pathways_ccrcc.json`, `m62_communication_ccrcc.json`,
`m65_germline_ccrcc.json`, `m65_loci_context_ccrcc.json`, `m67_replication_ccrcc.json`, `m70_convergence_v4_ccrcc.json`, `m70_recall_ties_ccrcc.json`, `m70_kg_hashes_ccrcc.json`, `m68_mouse_ccrcc.json`, `reproducibility/coverage_declarations.json` and `reproducibility/block13_inputs.json`.
The Mendelian-randomisation engine is `src/ucatlas/qtl_mr.py` and `src/ccrcc/qtl_mr.py`, byte-identical (sha256 `7174fe0a905edacf...`).
