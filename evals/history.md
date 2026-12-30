# Evaluation history

The primary metric (spec M8) is recall of 23 known ccRCC genes (10 curated + Open Targets top 20,
deduplicated) in the top 100 of a 19,161-gene convergence ranking; target ≥ 60 %.

| Version | What changed | Recall@100 | Without genetics/OT stream |
|---|---|---|---|
| v1 | Pre-registered design: omics stream (RNA + protein + phospho + concordance) 2.0, CNV 0.5, local literature 1.0, Open Targets overall score 2.0, tractability 0.5 | 13 % | 4 % |
| v1.1 | **Bug fix**: druggability was only fetched for genes chosen with stale weights, so approved-drug targets (EPAS1/belzutifan, MTOR) scored tractability 0. Enrichment now uses the same scoring as `integrate.py` and always includes the Open Targets top 100 | 22 % | 4 % |
| v2 | **One methodological change, decided before measuring**: the Open Targets *overall* score also contains literature and expression evidence that other streams already measure (double counting). Replaced by a genetics stream = max(OT germline genetic association, OT somatic mutation); literature = max(local verbatim-validated relations / 3, OT text-mining literature) to correct the selection bias of the local corpus (PubMed searched only for the top omics genes) | 22 % | 4 % |

No further weight tuning was done against this metric, to avoid fitting the ranking to the evaluation set.

## Why recall@100 stays at 22 %

1. **Expression convergence and driver status are nearly orthogonal in ccRCC.** Most known genes (VHL, PBRM1,
   SETD2, BAP1, KDM5C, TP53, PTEN, ATM, KMT2C…) are drivers through *mutation* or 3p loss. Their bulk RNA or
   protein levels barely change (e.g. VHL protein log2FC −0.17, PBRM1 −0.27), so the omics stream (the
   largest) gives them ~0. Thousands of genes have strong, concordant tumor-vs-normal changes (549 genes have
   a perfect omics component), and they fill the top 100.
2. **The spec excludes somatic mutation data** (only the 8 LinkedOmics files: clinical, CNV, RNA, proteome,
   phosphoproteome). The only genetic signal left is Open Targets plus 3p loss frequency, which is shared by
   ~490 genes on 3p and therefore not specific.
3. **A uniform Open Targets somatic score (0.456)** is attached to many cancer-census genes (EGFR, CD74, FAS,
   CXCR4, MET, PTPRC…), inflating the genetics stream for genes with no ccRCC-specific mutation evidence.

The ranking still enriches the known genes strongly: 42× over random at top 100, median rank 309/19,161
(top 1.6 %), recall@500 52 %, recall@1000 74 %.

## What would fix it (future work, outside this spec)

- Add the CPTAC/TCGA somatic mutation layer as its own stream (mutation frequency, driver calls).
- Score genes against two separate questions, "driver/mechanism" and "expression-level target or biomarker",
  instead of one convergence score. The evaluation list mixes both.
- Down-weight non-specific Open Targets evidence (uniform pan-cancer somatic scores).

## M11: single-cell, spatial and structure layers (2026-10-31)

These layers **annotate** candidates; they do not change the convergence score, so recall@100 (22 %) is unchanged by
construction. Decisions taken before looking at results:

- Datasets: Li et al. 2022 (*Cancer Cell*) as curated by CZ CELLxGENE Discover: scRNA-seq (270,855 cells, 12 donors;
  178,817 used after excluding blood, adrenal, fat, oncocytoma and the authors' "MHCII" RCC sub-cluster, which
  CELLxGENE annotated as monocytes) and 23 Visium sections (38,836 spots) from tumour core and tumour-normal interface.
- Cell-type attribution uses raw UMI pseudobulks (donor × tissue × group), not single cells, so p-values are over donors.
- Spatial deconvolution excludes the candidate genes from the marker sets; correlations of CA9/KDR/CD74/PTPRC with the
  matching deconvolved cell share are therefore a held-out check (all positive, tested in `tests/test_cell_structure.py`).
- Neighbour enrichment is observed/expected against section-matched random spots, so abundant cell types are not favoured.

**Design flaw found and fixed in the MGD score.** First run: the lysine component saturated at 4 accessible lysines and
80 % of pockets reached 1.0, so it carried no information (the ranking was effectively confidence × geometry). Fixed by
saturating at 8 (`structure.lysine_saturation`), a change made from the component's distribution, not from any gene's
rank. Remaining caveat: the score is a heuristic prioritization of sites with no ground truth for glue degraders; the only
validation available is whether detected cavities recover experimentally ligand-bound residues (PDBe-KB).


## M12: target discovery (2026-10-31)

Annotation only; recall@100 is unchanged. Decisions and findings:

- Pool: concordant tumor-up RNA (log2FC >= 1) and protein (>= 0.5), dominant scRNA cell group holding >= 40 % of tumour transcripts and
  expressing in >= 10 % of its cells. Tracks by dominant group: tumor cell / stroma / immune.
- Novel = no clinical-stage drug in Open Targets and <= 15 Europe PMC records for gene AND ccRCC terms. First-in-class adds SM/AB tractability and
  <= 50 nTPM in every vital organ (HPA). Weights are in `config.yaml`; none was tuned against an outcome (there is none: this is hypothesis generation).
- Found and fixed: (1) Open Targets modality codes (SM, AB, PR, OC) were compared to names, so no gene was druggable; PR is called for ~90 % of genes, so
  it now only adds 0.2. (2) FABP6 passed as first-in-class with 4,264 nTPM in small intestine; vital-organ expression now blocks that status.
  (3) The omics component could go negative; clipped and covered by a unit test.
- MGD score positive controls (known glue substrates, scored like the candidates): GSPT1 3rd and CSNK1A1 10th of 54 proteins, but SALL4 36th,
  ZFP91 47th, IKZF3 48th and IKZF1 last: beta-hairpin degrons are captured, CRBN zinc-finger degrons are not (low pLDDT, no cavity). The score is
  therefore only informative for proteins with a ligandable cavity.
- Process error: rebuilding the graph while `ccrcc.structure` was reading it locked SQLite and crashed that run; stages that read the graph must not
  overlap with `kg_build`.

## M13: v3 convergence, independent layers, outcome evaluation (2026-10-31)

Requested after a review of v2. All weights and saturation constants below were written into `config.yaml` **before**
measuring anything; nothing was tuned afterwards against recall or the outcome gold sets. Two changes were made after
looking at results, both to remove a leak or a bug, and are listed under "Corrections".

| Version | What changed | Recall@100 | Without genetics stream | Median rank |
|---|---|---|---|---|
| v2 | (above) | 22 % | 4 % | 309 |
| v3 | continuous omics; CNV × cis effect; measured somatic recurrence replaces the OT somatic datatype; tractability for all genes; + DepMap dependency (1.0) and TCGA replication (1.0) | **39 %** | 4 % | **171** |

recall@50/200/500/1000 = 26 / 52 / 70 / 78 % (v2: 17 / 35 / 52 / 74 %).

**Why v3 recovers more known genes.** The somatic-recurrence layer (CPTAC + TCGA-KIRC, 511 tumours, binomial against a
coding-length background, hypermutators excluded) calls exactly the canonical drivers: VHL (247/511), PBRM1, BAP1,
SETD2, KDM5C, MTOR, PTEN, TP53, and leaves long genes such as TTN (80 mutated tumours, obs/exp 0.93) and MUC16 out.
VHL moves from rank 67 to 16, SETD2 to 49, PBRM1 to 57, MTOR to 56, PTEN to 62, TP53 to 40. The genes still missed are
not expression- or mutation-recurrent in these cohorts (HIF1A, a tumour suppressor here; FLCN and KMT2C) or are known
only from germline / pathway knowledge (HNF1A/B, FLT4, ATM).

**Why recall@100 is still not the right target.** The 60 % goal mixes drivers, targets and biomarkers in one list, and
the top 20 Open Targets genes in it are partly what the genetics stream measures (removing that stream leaves 4 %). M13
therefore adds two question-specific profiles and evaluates them against outcomes they do not see (`results.md` (b)):

- **Target profile vs RCC clinical targets** (75 genes; phase ≥ 2 in RCC, ≥ 2 trials or approval, drugs with ≤ 5
  targets): AUROC 0.90, 13 in the top 100 (33× enrichment). **Temporal holdout** (13 targets whose first RCC trial
  began in 2016 or later: CCND1, CDK4/6, EPAS1, FOLH1, GLS, IDO1, LAG3, PARP1-3, TIGIT, TNFSF11): AUROC 0.91, 4 of 13
  in the top 100 (IDO1, CCND1, EPAS1, CDK6).
- **Honest reading of that AUROC.** Predicted tractability alone reaches 0.85: clinical targets are druggable proteins
  by construction. What the data layers add is early enrichment: with random order inside the tractable set, 4 % of
  clinical targets fall in the top 100; the target profile puts 17 % there (holdout: 8 % vs 31 %). Without the
  tractability component the target profile still places 11 % (holdout 23 %) in the top 100, at AUROC 0.72.
- **Biomarker profile vs ClearCode34** (Brooks et al. 2014; 33 of 34 genes mapped): AUROC 0.75 (0.70 without the TCGA
  prognosis component, which shares a cohort with ClearCode34's validation). Weak early enrichment: the profile ranks
  strong tumour-vs-normal changes, ClearCode34 separates ccA from ccB tumours, which is a within-tumour question.
- The overall convergence score includes literature and drug history; its clinical-target AUROC (0.89) is partly
  circular and is reported only to show that.

**Robustness.** 1,000 Dirichlet re-weightings (κ = 20) per ranking. CA9 is the only gene in the convergence top 10 in
≥ 80 % of draws; the target profile has seven such genes (SCARB1, CA9, SLC16A3, CD70, NNMT, ENPP3, FABP6), the
biomarker profile three (PSAT1, NNMT, ALDH6A1). Several high convergence ranks (ALDOB, SLC22A8, PIGR, VHL) have 90 %
rank intervals spanning 1 to > 150: their position depends on the chosen weights.

**Semantic verification.** Statements must now quote numbers that exist in the evidence they cite (or the gene's row of
`convergence.json`, or a count from the project summaries) and must not contradict the direction of the cited omics
evidence. Applied to the archived run that produced the published M12 report (`runs/archive/headless_m12_2026-10-31/`,
written during M11), 22 of 96 statements fail; the v2 verifier had passed all of them. Two causes: numbers taken from a
record that is not cited (e.g. CA9's phospho log2FC with only the RNA and protein ids; KDR's whole-model pLDDT cited
against a pocket record) and numbers that went stale when M12 rebuilt the spatial layer with more genes (different
target-high spots and permutation draws) while the narrative was not regenerated. In the new official run 3 of 94
statements fail (two citation errors, one stale narrative copy of them) and are dropped; 91 remain, 0 unsupported.

**Corrections made after looking at results** (none changes a weight):

1. The target profile first used "predicted tractability OR clinical precedence". Clinical precedence is drug history
   and leaks into the clinical-target evaluation, so the component now uses predicted SM / AB tractability only.
2. The first version of the numeric check accepted any number found in the project summary files; with M13 that pool
   contained thousands of decimals and matched almost anything (a deliberately wrong "log2FC 4.2" passed the unit
   test). It now accepts only integer counts from summaries. A second bug exempted every number after a word ending in
   "p", "q", "m" or "v", so p- and q-values were never checked; exemptions are now whole words.

**What the agents add (`results.md` (d)).** A closed-book run of the same question (Sonnet 5.5, no tools, 3 runs) lists
VHL, EPAS1, VEGFA, PBRM1, BAP1, SETD2, CD274/PDCD1, KDR, MTOR, CA9, MET: the textbook answer (60 % of its genes are RCC
clinical targets; mean pairwise Jaccard 0.67 across runs) with no checkable evidence. Only 18 % of the pipeline's genes
are clinical targets, but all of them are in the data-only target or biomarker top 500; the closed-book union and
the pipeline list share two genes, CA9 and EPAS1 (Jaccard 0.10). The closed-book model recalls what has been tried; the pipeline proposes what these data support,
and the orchestrator promoted EPAS1 (rank 38, the approved belzutifan target) back into the list on clinical grounds. The pipeline's final lists are driven by the data (CA9, CD70, NNMT, SCARB1, PSAT1, ENPP3,
SLC16A3, ALDH6A1, ALDOB, SLC22A8, EPAS1) and every statement cites verified evidence. Three independent `/informe`
runs on the same graph (official + `runs/replicates/rep1`, `rep2`) wrote different text and different agent findings
(summary text similarity 0.61 between two of them) but converged on the same 11 genes; rep2 added ENO2 and reordered
the middle of the list (mean pairwise Jaccard 0.94; CA9, CD70, NNMT first in all three). 91, 93 and 87 statements
were checked, 0 unsupported in each; the semantic check dropped 3, 0 and 2 statements respectively.

## M14: reproducibility, stale-narrative guard, discovery v2 (2026-11-01)

Five items from the post-M13 review, in order of confidence.

**1. Spatial statistics depended on which genes were analysed.** Two causes, both found by re-running the spatial layer
with a different target list and comparing CA9:
- one random generator was shared by all genes, so each gene's permutation draws depended on how many genes came
  before it. Now each gene has its own generator seeded from (config seed, gene symbol);
- the deconvolution excluded *the genes analysed in this run* from its markers, so changing the discovery shortlist
  changed the deconvolution itself and every gene's observed neighbour shares. The exclusion set is now fixed by the
  data: configured targets, structure controls and the whole discovery pool.
After both fixes CA9's neighbourhood statistics are identical whatever the target list (max difference 0). The held-out
deconvolution checks stay positive with the larger exclusion set: CA9 vs tumour share ρ 0.277 (was 0.273), KDR vs
endothelium 0.205 (0.22), CD74 vs macrophage 0.304 (0.333), PTPRC vs T cells 0.123 (0.156).

**2. Stale-narrative guard** (`src/ccrcc/provenance.py`). `scripts/integrate.py`, the first step of `/informe`, writes
`runs/<run>/basis.json` with a fingerprint of every convergence evidence record (all values except the build date);
`verify.py agents` adds the ids the agents cite, never refreshing existing entries. `verify.py final` fails any
statement citing evidence whose values changed since then, including statements dropped earlier for that reason, and
tells the user to re-run `/informe`. Re-running the M13 narrative on the M14 graph shows why it is needed: 4 of 91
statements quote spatial values that changed (caught here by the numeric check, since that run has no basis).

**3–4. Discovery v2.** The novelty score gains four components from the M13 layers (weights fixed before measuring):
TCGA-KIRC replication 1.0, purity-robust up-regulation 1.0 (tumour and stroma tracks only), adverse TCGA prognosis 0.5
and selective DepMap dependency 1.0. "First-in-class" now also requires replication and, for tumour and stroma genes, a
change that survives extrapolation to a pure tumour. Rankings, table and cards are per track.
- Result: 60 first-in-class (was 66): 4 lost for not replicating in TCGA, 2 tumour/stroma genes for not being
  purity-robust. By track: immune 54, tumour 3 (COL23A1, RAB42, COL8A1), stroma 3 (OLFML2A, COX4I2, JAG2).
- Of the 410-gene pool, 384 replicate, 257 are purity-robust, 150 have adverse prognosis and 131 immune genes vanish at
  purity 1 (labelled infiltration-driven). Two genes pass the dependency gate (ARL4C, CD53), but only 1 of 24 lines
  depends on each and the mean effect is ~0: not real dependencies.
- Why the tumour track stays small: most novel tumour-cell genes are expressed above 50 nTPM in a vital organ
  (16 of 31 novel tumour genes). The threshold was not changed after seeing this; the report shows the best novel
  genes of each track with their flags instead.
- Tried and not adopted: assigning tracks by abundance-independent per-cell share (`cpm_share`) instead of transcript
  share. It removes the dissociation bias but splits pan-immune genes across 12 immune subgroups, so 252 of 313 immune
  genes would drop out of the pool. The track keeps answering "where does the bulk signal come from".

**5. Regenerated narrative, and why it took three agent runs.** The first M14 `/informe` lost its spatial paragraphs
again: the agent described a niche with several cell groups ("RCC ... and weakly macrophage 0.099") but cited only the
main group's record, and the numeric check rejected the sentence. The second run hit the same pattern for single-cell
comparisons. The fix was on the data side, not the prompt: one gene-level record each for single-cell (`sc_summary`)
and spatial context (`spatial_summary`) holding every group, returned by the MCP tools as `evidence_id_summary`. The
third run (`runs/2026-11-01/`): 98 statements, 0 unsupported, 0 stale, every narrative section filled (spatial 2,
cells 3, discovery 3); the numeric check still dropped 2 of 21 cell-agent findings, both genuine (a normal-tissue value
absent from the tumour summary; a whole-model pLDDT cited with a pocket record). A full `run-all` on top of that run
re-verified it with 0 stale statements across 1,124 fingerprinted evidence records.

## Unified update (version 15)

Everything added since the first release is described here by purpose, not by the order it was built.

**Criteria changed after seeing data (post-hoc, listed so nobody mistakes them for pre-registered choices)**
- A "selective DepMap dependency" now needs at least 3 ccRCC cell lines with Chronos below -0.5 (before: any positive
  fraction). With the 24 ccRCC lines, one or two lines could carry the call. Effect: the two genes that passed the old
  gate in the discovery pool (ARL4C, CD53) no longer do, and the report states that no candidate is a selective dependency.
  The rule lives in one function (`layers.selective_dependency`) used by the scores, the graph, discovery and the figure.
- Discovery literature counts use only aliases that belong to one gene (short word-like symbols also need a molecular
  context word). 23 of 410 genes change "novel" status. The 15-paper threshold was not changed.
- "Undrugged" is graded: ChEMBL potent compounds (at least 3 molecules at pChEMBL 6 or more) or patent records give 0.5
  instead of 1. 45 of the 410 genes have preclinical chemical matter.

**Added before measuring (weights fixed in `config.yaml`)**
- ccA/ccB component in the biomarker profile (0.5): replicated ccB-minus-ccA difference in CPTAC and TCGA RNA, with the
  ClearCode34 genes set to 0 because they define the split. It reorders the robust biomarker calls (PSAT1, PCK1, SLC6A19,
  PPP1R1A); its effect on the ClearCode34 evaluation is reported by `ccrcc eval`.
- ADC suitability: 0.30 surface, 0.25 tumour increase, 0.25 vital-organ staining, 0.20 homogeneity.
- Immune-target profile: immune source, infiltration coupling, response on atezolizumab + bevacizumab, tumour increase (1.0
  each) and tractability (0.5).

**What the new layers showed**
- IMmotion150 (263 patients): the angiogenesis signature predicts longer PFS on sunitinib (HR 0.58 per SD) and the
  T-effector signature favours atezolizumab + bevacizumab over sunitinib (ratio of HRs 0.54), so the data behave as
  published. 90, 103 and 13 genes associate with PFS in the combination, sunitinib and atezolizumab arms (q < 0.1); none
  differs between the combination and sunitinib after correction.
- ccB tumours have HR 2.30 for death in TCGA (p 6.5e-8, n 533) and the ccA/ccB score falls with grade in CPTAC (rho -0.38).
- Second single-cell dataset (Zhang 2021): tumour-cell share correlates with Li 2022 at rho 0.62; the dominant source of
  discovery genes matches in 59 of 63 tumour, 33 of 34 stroma and 183 of 313 immune genes.
- ADC controls CD70, HAVCR1, CA9, ENPP3, FOLH1 rank 2, 4, 13, 39, 488 of 2,017. Immune-profile checkpoint controls: PDCD1
  rank 10, IDO1 165, TIGIT 230, CTLA4 233, LAG3 349, CD274 708, HAVCR2 1,098 of 19,161, so only 1 of 7 is in the top 100.

**Not done**
- Replication of protein and phosphosites in the confirmatory CPTAC cohort: the Proteomic Data Commons returned HTTP 503.
- Pocket-based scoring was not extended in this version.
- The agents do not yet narrate the treatment, subtype, ADC and immune tabs; those tables are deterministic code only.


## Closing the gaps (version 16)

- **Confirmatory cohort.** The processed global proteome and phosphosite matrices of the confirmatory CPTAC cohort (Proteomic
  Data Commons, study PDC000411) were downloaded. Only patients outside the discovery cohort are used (111 tumours, about 86
  matched pairs). Of 5,726 proteins significant in discovery and measured in both, 79 % replicate (same direction, q < 0.05),
  94 % when the discovery change was at least 0.5 log2 units; rho 0.89. Phosphosites: 73 % of 5,946, rho 0.83. HK2 does not
  replicate (q 0.07, opposite sign). CA9 and CD70 have fewer than 10 matched pairs in the label-free data and cannot be tested.
- **Independence of the repeat runs.** One repeat reported its agent tools might have read the main run's files. Two causes
  were closed: the run folder is now emptied of old agent, narrative and findings files at the start of every agent run, and
  `.mcp.json` passes `CCRCC_RUN_DIR` to the tool servers (they start with a reduced environment). Rerun result: statements 118
  (main), 127 and 128 (repeats), none unsupported or stale; mean Jaccard of the final target lists 0.94 and the first four
  candidates identical. The earlier 0.84 came from the contaminated runs.
- **A fifth agent** (`agente-aplicado`) with six new tools and six new evidence types (treatment response, subtype profile, ADC
  profile, immune profile, second single-cell dataset, confirmatory replication), so the new tabs are narrated and checked like
  the rest. `kg_applied.py` loads the evidence for a focus set of about 1,400 genes.
- **Not done:** extension of the pocket score.


## Reliability and structural explorer revision (in progress)

First trial dates now use all RCC trial phases before advanced-trial eligibility filtering. Missing dates prevent post-2016 assignment. On the local input snapshot, the retrospective group changes from 13 to 6 genes; target-profile AUROC is 0.887 and recall@100 is 1/6. Features are not historically frozen, so this is not prospective validation. Other requirements remain in progress; no new report release has been validated yet.


## Unexplored candidates in the summary (2026-11-02)

The first summary of the saved analysis (130 statements, run 2026-11-01) did not mention the discovery screen. The
convergence ranking rewards literature and existing drugs, so it can never place a little-studied gene near the top, and
the orchestrator only read the ranking. The instructions now require a summary paragraph on the best unexplored
candidates, at least two discovery genes in the final target list labelled "Exploratory", and a prose discovery section.
New run (`runs/2026-11-02`): final targets include COL23A1, RAB42 and GAL3ST4 (OLFML2A in one repeat); 113 statements, no
failures detected by the automatic checks; repeats 115 and 118; mean Jaccard of the three target lists 0.905 (0.944 before).
The lower overlap comes from the third exploratory slot, which differs between runs. The framing is "identified and
prioritised for validation", not "discovered": earlier preclinical literature may exist for these genes, and the screen
counts papers rather than reading them.


## HGNC symbol mapping and stricter checks (2026-11-03)

A review found that TCGA, cis dosage, purity, DepMap, treatment and subtype tables were joined on their sources' own
symbols, so renamed genes lost those layers (NDUFA4L2 = COXFA4L2 scored 0 for TCGA replication despite padj 7.6e-31).
After re-keying every layer on the current HGNC symbol: COXFA4L2 is 2nd in the convergence ranking (17th before), HILPDA
13th, G6PC1 12th in the biomarker profile (1,642nd); target-profile AUROC 0.895 (0.896). Ties in the evaluation are now broken at
random instead of by convergence order (predicted tractability alone: 0.847 -> 0.857). The post-2016 set is noted as about
four independent targets (PARP1/2/3 are one class), and the "100 % in the data-only top 500" row as true by construction.
New run (`runs/2026-11-03`): 116 statements, no failures detected by the automatic checks, with the stale guard failing
closed and the direction check also covering summary sentences. COXFA4L2 joins the final targets. Repeats not re-run.


## Surfaceome, new layers and verifier sabotage test (2026-11-03, second round)

Surface location now comes from UniProt, CSPA and SURFY instead of any "membrane" word (37 of 266 "surface" genes had
only internal membranes). GTEx normal-tissue proteome, CheckMate 025 and PRISM drug response were added. A sabotage test
of the verifier showed flipped direction words were caught in only 16 % of statements (46 % with expression evidence);
the clause-level check raises this to 28 % and 74 % with no new false failures. Leaving out Open Targets' "High-Quality
Ligand" bucket lowers the target-profile AUROC from 0.895 to 0.797 (post-2016: 0.886 to 0.666): much of the headline
comes from medicinal-chemistry history. The weights were not changed after seeing this. No-agent baseline: overlap 0.53
with the agents' list. New run `runs/2026-11-03` (118 statements, no failures) and two re-run replicates (Jaccard 0.86).

## Review of the cell, immune and graph layers (2026-11-13)

Three errors found by reading the code and confirmed on the data. (1) The immune classes were computed over all 185
samples of the WashU CIBERSORT and xCell files, which hold 110 tumours and 75 adjacent normal kidney samples: all 62
"cold tumours" were normal kidney, and of the 110 tumours 49 were intermediate, 61 hot and none cold. The classes are
now thirds of the 110 tumours. The gene-level links and the immune-target ranking already used the 110 tumours and do
not change. (2) The single-cell comparison of tumour cells with proximal tubule wrote "upregulated_in" or
"downregulated_in" from the sign alone; 42 of the 51 claims had an adjusted p of 0.05 or more. They are now
"not_changed_in", as in the bulk layers. The evidence records are unchanged. (3) GTEx normal-proteome and PRISM
records had no description in the evidence list of the report (7 cited records were shown empty).

Second pass, same day. (4) The confirmatory tables were joined on the symbols of the DIA release, so 174 tested
proteins and 231 phosphosites of genes with a newer HGNC symbol (AARS1, ADSS1, MMUT ...) were missing; they are now
mapped like every other layer. Rows that already existed are unchanged (protein values identical; phosphosite adjusted
p-values move by at most 2.5 % because more sites are tested, and no replication call changes). Replication rates stay
at 79 % (protein) and 73 % (phosphosites). COXFA4L2 is still untested there: it is not detected in normal kidney.
(5) The report, its help texts and the README spoke of 23 Visium sections; the analysis uses 16 (5 tumour-core and 11
interface samples, 38,836 spots). (6) "What is still missing" still said that the confirmatory cohort could not be
downloaded and that only IMmotion150 had enough patients; both were out of date. Found and not changed, because it
moves the ADC ranks that verified sentences cite and needs an agent re-run: 68 proteins called "surface" by the
surfaceome rule (TNFRSF4, IL20RB, SIGLEC8 ...) get a surface score of 0 in the ADC screen, which still uses its own
older location rule.

## 2026-12-24, B13-M61 pre-registration: pathway and transcription-factor activity in ccRCC (written before the layer is computed)
Method: the colitis atlas module (`pathways.py`, M15) ported with the same parameters, which now live in `config.yaml`
(`pathways`). PROGENy (14 pathways, top 500 target genes) and CollecTRI transcription-factor activity are estimated per
sample with the univariate linear model (decoupler 2.3.1 `ulm`, `tmin` 5) on gene-centred expression, then tumour vs
normal with Welch's t test, Benjamini-Hochberg across sources inside each cohort, and the number of cohorts with a
significant change in the same direction. Inputs already on disk: CPTAC ccRCC RNA (tumour vs normal) and TCGA-KIRC RNA
(tumour `-01` vs adjacent normal `-11`), re-keyed on current HGNC symbols. No new file enters `data/raw/`; the two
networks are read from OmniPath through decoupler and their SHA-256 is recorded in the output.
Positive controls, fixed here: a control is met when the activity is higher in tumour than in normal with BH-adjusted
p < 0.05 in BOTH cohorts. (1) the transcription factors HIF1A and EPAS1 (both must be met); (2) the PROGENy pathway
Hypoxia; (3) the PROGENy pathway VEGF (angiogenesis). Rationale: VHL is inactivated in more than 90 % of ccRCC, which
stabilises HIF. If a control is not met the layer is reported as it came out and the author is asked before it is
published; it is not tuned.
Coverage, fixed here: for each cohort, the share of the atlas gene universe (`gene_universe.parquet`) present in the
expression matrix given to the model must be at least 0.90. The share of network target genes found in the matrix is
reported alongside.
Not done here: loading the layer into `kg.sqlite` (frozen until B13-M70) and any use of it in a convergence stream.

## 2026-12-24, B13-M62 pre-registration: ligand-receptor communication in ccRCC (written before the layer is computed)
Method: the colitis atlas module (`pathways.communication`, M15) ported with the same parameters, now in `config.yaml`
(`pathways.communication`). OmniPath ligand-receptor pairs reported by at least two resources, directed, with the receptor
side annotated as a receptor in CellPhoneDB and the ligand side not (complexes use their least-expressed subunit). For
every sender cell group, receiver cell group and pair: score = expression of the ligand in the sender x expression of the
receptor in the receiver, kept only when both genes are expressed in at least 10 % of the cells involved and each group has
at least 50 cells in that condition. Conditions: tumour vs adjacent normal (the 'interface' tissue is not used); the change
is log2((tumour + 0.001) / (normal + 0.001)), as in colitis.
Declared differences from colitis (not hidden): (1) the expression summary is the donor-averaged pseudobulk CPM already in
`sc_celltype_expression.parquet`, divided by 100 to sit on the CP10K scale of colitis, instead of the mean CP10K per cell,
because the cell-level matrix is not part of this milestone; (2) the condition axis is tumour / normal instead of inflamed /
non-inflamed. The pair table `omnipath_ligrec.tsv` is the colitis file, copied unchanged (nothing is downloaded); it has no
manifest entry in the colitis repository, so its sha256 and md5 are recorded in the output.
Positive control, fixed here: the pair VEGFA -> KDR with sender 'RCC' (ccRCC tumour cell) and receiver 'Endothelial' must
(a) pass the expression and cell-count filters with a positive tumour score, (b) have a higher score in tumour than in
normal (log2 change > 0), and (c) rank within the top 5 % of all sender-receiver-pair combinations by tumour score. If it
does not, the layer is reported as it came out and the author is asked; the threshold is not changed afterwards.
Cell-type count rule, fixed here: every one of the 17 cell groups declared in `sc_summary.json` takes part in the tumour
condition (as sender or receiver); any group left out by the 50-cell rule is listed.
Not done here: loading into `kg.sqlite` (frozen until B13-M70).

## 2026-12-24, B13-M65 pre-registration: the germline aetiology slot of ccRCC (written before any M65 estimate exists)
Slot, stated so it cannot be confused with another: which protein or transcript causes the RISK OF DEVELOPING ccRCC (aetiology). It is a
new slot. The somatic therapeutic-target slot keeps its classification `not_applicable_construct` for germline MR, and nothing in this
milestone feeds the target ranking.
Engine: `src/ccrcc/qtl_mr.py`, byte-identical to the colitis `src/ucatlas/qtl_mr.py` (sha256 7174fe0a905edacf...), which reproduces the v3
colitis plasma, colon-tissue and gut-cell estimates exactly (maximum absolute difference 0.0). Everything disease-specific is in `config.yaml`
(`qtl_mr`). Outcome: GCST90320058 (Purdue 2024, ccRCC, European, n = 752,817, GRCh38, SAIGE), the single file downloaded in this milestone;
its md5 d570db0decf89e52566ac3d7d514fc48 is verified after download. Exposure layers: plasma pQTL (UKB-PPP, the extract the colitis atlas
uses, copied unchanged), kidney-cortex gene eQTL, sQTL and tuQTL (GTEx v10) and circulating immune-cell single-cell eQTL (five projects).
Corrections to the objective, from the Open Targets 26.09 study table (counted before any estimate): kidney-cortex GENE-level eQTL studies are
851 (the 3,755 'eqtl' studies of the tissue include exon and transcript traits that colitis does not use); sQTL 2,689 and tuQTL 1,415. The colitis
colon-tissue layer has 14,534 gene-level studies, so the power asymmetry of the tissue layer is about 17 to 1 in studies and 106 vs 497 in donors.
The immune-cell layer selects 41,102 studies. Only the plasma layer can be built now: the other four need one streaming pass over the Open
Targets credible_set parts (200 parts, 2.85 GB), which is not run without the author's approval.
Positive controls, fixed here: TYMP (higher level lowers risk), UMOD (higher level raises risk), USP28 (lowers risk), the directions published
by Sajal et al., JNCI Cancer Spectrum 2026 (UKB-PPP plasma proteins, 29,020 RCC cases). A control is recovered when the plasma-layer estimate has
the published sign and p < 0.05 (three pre-specified genes, so no multiplicity correction). At least 2 of 3 must be recovered. Declared
difference: that paper used the all-RCC GWAS (29,020 cases); this layer uses the ccRCC subtype GWAS, which has fewer cases, so power is lower.
Negative control, fixed here: the genes without a documented drug in the two Block 12 re-identification panels (20 ccRCC + 20 colitis = 40
distinct genes; the 60 of the objective counts the three re-identification cells). Among those with a plasma estimate, the number with
p < 0.05 must not exceed chance (one-sided exact binomial test against 0.05, p > 0.05 means no systematic signal). The gene lists are
private; only counts and a SHA-256 of the sorted list are reported. A genomic-inflation lambda of the layer is reported without a threshold.
If a control is not met the result is reported as it came out and the author is asked; nothing is tuned.
Reported next to every estimate, not in a footnote: the number of instruments, the outcome sample, and the power gap to the colitis layer.

## 2026-12-24, B13-M66 record of the searches behind the ccRCC `unavailable_data` declarations
Each declaration that says data are unavailable rests on a search made on this date; the queries and what they returned are kept here.
Population-scale ccRCC survival or progression GWAS: GWAS Catalog REST API v2 `studies?disease_trait=` returned 12 studies for 'renal cell carcinoma' and
9 for 'kidney cancer' (all susceptibility) and 0 for 'renal cell carcinoma survival' and 'renal cell carcinoma prognosis'. PubMed, 2022 onwards: 'renal cell
carcinoma genome-wide association survival summary statistics' returned one article, Diekstra et al. 2022 (doi 10.3390/cancers14122838), a GWAS meta-analysis of
progression-free and overall survival in 754 sunitinib-treated metastatic RCC patients; 'kidney cancer prognosis GWAS overall survival germline variants'
returned one irrelevant colorectal-cancer article. An earlier web search of the same day found no public summary statistics. Correction of an earlier statement:
a survival GWAS does exist, but it is small, drug-specific, absent from the catalog and without confirmed public summary statistics; it cannot support an MR of
target validity. The slot is therefore declared unavailable, not absent.
Kidney cell-type single-cell eQTL: the Open Targets 26.09 study table has 7 sceqtl projects and none is renal; PubMed 2024 onwards 'single nucleus kidney expression
quantitative trait loci cell type chromatin accessibility' returned three articles: a tandem-repeat immune-cell sc-eQTL study (doi 10.1038/s41586-026-10438-2), a
skeletal-muscle snRNA/snATAC study (10.1038/s41588-026-02786-6) and Loeb et al. 2024 (10.1038/s41588-024-01904-6), a kidney-function GWAS with single-cell ATAC
regulatory elements and no eQTL. The announced snMultiome kidney resource was not confirmed as peer-reviewed.

## 2026-12-24, B13-M67 pre-registration: independent replication cohorts for ccRCC (written before any cohort is downloaded or analysed)
Aim: the ccRCC atlas replicates only in TCGA-KIRC; the colitis atlas replicates in ten cohorts. Add independent tumour-versus-normal cohorts that
use the same differential method as the CPTAC layer (`omics.differential`: paired t test with at least 10 matched pairs, otherwise Welch's t test;
Benjamini-Hochberg within a cohort).
Accession checks done on 2026-12-24 from GEO metadata only (no expression data read):
 accepted GSE53757 (ccRCC tissue against matched normal kidney, Affymetrix GPL570, 72 pairs); GSE40435 (Czech ccRCC, tumour and adjacent tissue, Illumina
 HT-12 v4 GPL10558, 101 pairs); GSE105261 (9 normal, 9 primary ccRCC and 26 metastases, GPL10558: metastases excluded); GSE36895 (primary ccRCC, normal
 kidney cortex and mouse tumorgrafts, GPL570: tumorgrafts excluded, classification from the sample annotation).
 discarded GSE167573 (TFE3-translocation RCC, a different tumour type, not ccRCC); E-MTAB-1980 (101 ccRCC samples with no normal tissue, so no
 tumour-versus-normal contrast, and a possible overlap with the Czech cohort GSE40435); ICGC ccRCC (access and portal status not confirmed).
Inputs to download, public, with sizes measured by HEAD request: the four series matrices (32.8, 49.2, 11.3 and 22.9 MB) and the two platform annotation
tables GPL570 (8.5 MB) and GPL10558 (7.3 MB), about 132 MB in total. Their URL, UTC date, size and sha256 go to reproducibility/block13_inputs.json.
Probe to gene: the HGNC symbol of the platform annotation, the probe with the highest mean expression kept when several map to one gene, then re-keyed on
current HGNC symbols like every other ccRCC layer. Sample classification (tumour / normal / excluded) is read from the GEO sample annotation, never from the
expression values; if a cohort cannot be classified unambiguously it is dropped with the reason written.
Positive control, fixed here: CA9 and NDUFA4L2 must be higher in tumour than in normal, with BH-adjusted p < 0.05, in EVERY accepted cohort. A cohort where
a control fails is reported as failing; it is not removed to make the control pass.
Requirement: at least 3 accepted independent cohorts. Independence is checked on accession, institution and platform; overlapping patients between public
cohorts cannot be excluded from the metadata and this is stated.
Per gene the layer reports the cohorts tested and the number with a same-direction significant change; whether it feeds convergence is decided under the
v4 rule recorded above (B13-M64 / M70), not here.

## 2026-12-24, B13-M68 pre-registration: mouse kidney phenotype for ccRCC (written before any MGI genotype is read)
Method: the colitis module (`mouse_models.py`) ported with its rules intact and its disease-specific part moved to `config.yaml`
(`mouse_phenotype`). Only genotypes that alter ONE gene are used (exactly one marker with a human ortholog; Cre and reporter transgenes have none,
so conditional knockouts count; double mutants do not), so a phenotype is attributed to that gene. Inputs are the three MGI tables the colitis atlas
already holds (HMD human orthologs, PhenoGenoMP genotype-phenotype, MP vocabulary), copied unchanged; nothing is downloaded.
What the disease-specific part is: the set of Mammalian Phenotype terms. The vocabulary has no hierarchy file here, so the rule is on term NAMES, fixed
now: a KIDNEY term is a name containing 'kidney', the word 'renal', 'nephr', 'glomerul' or 'podocyte' (names with 'adrenal' are excluded, and a bare
'cyst' is not enough because it also matches thymus and inguinal cysts); a KIDNEY NEOPLASIA term is a kidney term whose name also contains neoplas, tumor,
tumour, carcinoma, cancer or adenoma (by the vocabulary this is 'increased kidney tumor incidence', 'increased renal carcinoma incidence' and
'increased renal cystadenoma incidence'). Per gene the layer reports the number of single-gene genotypes with a kidney term, with a kidney neoplasia term,
and the most frequent terms.
What it means and does not: a kidney phenotype of a mouse knockout is biology and safety evidence (the gene matters for kidney structure or function); it is
not evidence that the gene is a ccRCC target, and most alleles are loss of function, so a kidney-tumour term says the gene restrains kidney tumours when lost.
Positive control, fixed here: Vhl (human VHL) has at least one single-gene genotype with a kidney term. A second figure is reported without a threshold:
the share of genes with an MGI ortholog that have any kidney phenotype.
Not done here: loading into `kg.sqlite` (frozen until B13-M70). The MCP tool answers from the graph; until M70 it says the layer is built and not yet loaded
and returns no citable evidence_id, because a record absent from the graph cannot be cited.

## 2026-12-24, B13-M65 pre-registration (second part): kidney-cortex eQTL, sQTL, tuQTL and circulating immune-cell sc-eQTL for the ccRCC aetiology slot (written before any estimate exists)
Layers (same engine as colitis, sha256 7174fe0a905edacf..., same outcome GCST90320058 and same rules): `kidney_tissue_eqtl` (851 gene-level studies, GTEx v10 kidney cortex, 106
donors), `kidney_tissue_sqtl` (2,689), `kidney_tissue_tuqtl` (1,415) and `immune_cell` (41,102 studies from Cytoimmgen, OneK1K, Nathan 2022, Perez 2022 and Randolph 2021; circulating
immune cells, not the tumour microenvironment, and several are in vitro stimulation conditions). Their extracts come from the single Open Targets pass approved by the author.
Controls, fixed here, all structural because the kidney layers are under-powered by construction (about 17 to 1 below colon in gene-level studies):
 K1, published controls. For every new layer the estimates of TYMP, UMOD and USP28 are reported wherever they exist, with no pass or fail threshold: a gene absent from an
 851-study layer, or diluted by the Bonferroni factor of a cell layer, is not a failure of the layer.
 K2, consistency with the plasma layer (kidney_tissue_eqtl and immune_cell only, because an eQTL and a pQTL of one gene should usually agree in sign). Among the genes with an
 estimate in both the layer and the plasma layer and p < 0.05 in at least one, the share with the same sign exceeds 50 % (one-sided exact binomial, p < 0.05). It needs at
 least 10 such genes; with fewer it is "not testable", reported as such and not counted as a pass.
 K3, overlap with expression (kidney_tissue_sqtl and kidney_tissue_tuqtl): the genes significant at q < 0.05 are over-represented among those significant in kidney_tissue_eqtl
 (one-sided Fisher, p < 0.05), judged only when each table has at least 5 significant genes; otherwise "not testable".
Reported without a threshold next to every result: genes tested, genes at q < 0.05, colocalising genes, lambda, the number of studies and donors, and the colitis counterpart.
The somatic target slot is untouched: nothing in these layers feeds the target ranking. If a control is not met the result is reported as it came out and the author is asked.

## 2026-12-24, B13-M70 recall@100 as a range where a block of tied genes straddles the cut (`evals/block13/m70_recall_ties_ccrcc.json`)
`outcomes.metrics` breaks ties with one random draw (seed 4), and the two binary tractability baselines add a fixed 1e-9 noise; wherever a tie block straddles rank 100 the published
recall@100 is one draw out of a range. `outcomes.tie_range` states that range exactly: the least and the most favourable order of the tied genes, and the expected value and 95 % interval
under a uniform random order (hypergeometric). `evals/results.json` is not rewritten (it is a Block 8 artifact); the published figure, with the date of its file, sits next to the range.
Result as it came out. The current code reproduces every published recall@100 (so v3 is reproducible), and every published figure lies inside its range.
- The objective of Block 13 named the published **1 of 75** as a tie artifact. It is not: that ranking (`convergence v3 without literature/tractability`) has a unique score at rank 100
  (tie of size 1), so 1 of 75 is exact.
- The tie artifact is in the **binary tractability baselines**, 7 of the 24 rankings in all: `predicted tractability alone` (5,301 genes tied at the cut, 72 of the 75 clinical targets inside the
  tie, published 0 of 75) has a possible range of 0 to 72 and an expected value of 1.4 of 75 (1.8 %; 95 % interval 0 to 5.3 %); `predicted tractability without ligand history, alone`
  (3,968 tied genes) has range 0 to 53 and expected 1.8 %. The same two rankings are tied in the temporal holdout (5,235 and 3,917 genes) and in the 33 CLEAR-CODE34 biomarkers.
  `target profile without tractability` has a tie of 2 genes at the cut in the temporal holdout, and both orders give the same count.
- Reading: the sentence that tractability alone recovers none of the clinical targets at rank 100 rests on one draw; the honest sentence is that, tied as they are, the 5,301 predicted-tractable
  genes give about 1 to 2 of 75 at rank 100 by chance with a possible range of 0 to 72, so the binary baseline says nothing about ordering. No weight, no gold set and no published figure changed.

## 2026-12-24, B13-M70 pre-registration: ccRCC convergence v4 (written and committed before any v4 ranking is computed)
Decision taken by default, after the author asked to continue to the end ("sigue hasta terminar todo paso a paso") and reversible: option A of the M64 / M70 proposal above. The author did not choose
between A and B. If B was meant, it is a new pre-registration, not an edit of this one.
- Colitis: v4 equals v3 (Mendelian randomisation, surfaceome and normal-tissue proteome are evidence for the agents, not streams). Measured by recomputation in commit 962975e (top 100 identical,
  16 of 16 pre-registered targets still in their pools, `kg.sqlite` CA780631... unchanged at that point).
- ccRCC: only the `replication` component changes. v3: |TCGA log2FC| / cap x (TCGA padj < 0.05 and the sign of the CPTAC reference). v4: among TCGA-KIRC and the four accepted GEO cohorts
  (GSE53757, GSE40435, GSE36895, GSE105261), the share of the cohorts in which the gene was measured that show padj < 0.05 with the sign of the same CPTAC reference as v3 (RNA if significant,
  else protein; no reference gives 0). The denominator is the cohorts that measured the gene, because 6,534 genes are measured by only two of the four GEO cohorts (platform coverage) and a fixed
  denominator would punish coverage; at least 2 measuring cohorts are needed, else 0. The magnitude factor of v3 is dropped: the proposal says "the share".
- Weights: none is changed. The stream weights (omics 2.0, cnv 0.5, literature 1.0, genetics 2.0, tractability 0.5, dependency 1.0, replication 1.0), the omics layer weights and the profile weights
  (including replication 1.5 in the biomarker profile) are pinned in `config.yaml` (`convergence_v4.v3_weights_sha256`, 3860a01a4900cbfb5c4f019dc3bd32162e93f2d1863bf579786e6eefababf2d9) and a test compares them. `c_replication` replaces v3's in
  every place that uses it (the convergence and the profiles), because it is one component.
- What will be reported, whatever comes out: v3 and v4 side by side; overlap of the top 25 and top 100; the rank displacement of the genes the published report prioritises; Spearman correlation;
  the outcome benchmark under v4 with the tie-aware recall. If v4 is worse on a benchmark, that is what is written. No weight and no definition is tuned afterwards.
- The v3 ranking stays the headline of the published report (the agents interpreted it); v4 is shown beside it.

## 2026-12-24, B13-M70 result: ccRCC convergence v4 against v3 (`evals/block13/m70_convergence_v4_ccrcc.json`, computed after the pre-registration commit 72e00c9)
Checks first: the pinned weights are unchanged (sha256 3860a01a...), and v3 recomputed with the current code reproduces the published run `runs/2026-11-03` exactly (top 100, same genes, same order,
largest score difference 0.0). Nothing in `runs/` and nothing in `evals/results.json` was written.
- The replication component: 3,580 genes are positive in v3 and 4,082 in v4; 15,079 genes have share 0. No gene agrees in all five cohorts, because GSE105261 (9 against 8) has no gene at
  BH p < 0.05: a gene measured there cannot exceed 0.8, and the 34 genes at 1.0 are genes that platform does not measure. This is a consequence of the pre-registered definition, written here, not corrected.
- Displacement: Spearman 0.993 over the 19,161 genes of the convergence; the top 25 share 20 genes and the top 100 share 80. Entered the top 25: ACY1, AGMAT, DDC, EPAS1, PFKP. Left it: CASR, SLC12A1,
  SLC16A3, SLC47A2, SLC6A19. CA9, COXFA4L2, ALDOB and CD70 keep ranks 1 to 4. The target profile does not use replication and is identical (0 genes changed); the biomarker profile changes for 4,086 genes
  (Spearman 0.98).
- Outcome benchmark, v3 to v4 (AUROC, recall@100, median rank) on the 75 clinical targets: convergence 0.886, 4 of 75, 2442 to 0.858, 5 of 75, 3690; convergence without literature and tractability 0.696, 1 of 75,
  4416 to 0.690, 2 of 75, 4702; biomarker profile 0.685 to 0.682, recall unchanged, median rank 5296 to 5432. Temporal holdout, convergence: AUROC 0.861 to 0.817, recall@100 0 of 6 to 1 of 6.
- Reading: **v4 does not improve the benchmark.** AUROC and median rank are worse in every ranking that uses replication; recall@100 gains one gene in two rankings, which with 75 targets is not a signal.
  Dropping the magnitude of v3 and counting cohorts costs discrimination (2,350 genes share the value 0.8). v3 therefore stays the headline ranking, as pre-registered, and v4 is reported beside it.
  No weight and no definition was changed after seeing this.

## 2026-12-24, B13 closure of the ccRCC atlas (what entered, what did not pass, what is still open)
State at this date: local branches only, nothing pushed; the published run `2026-11-03` and its graph `70AA58EE...` are untouched and kept beside v4.
- **Entered, with its control:** pathway and TF activity (met), ligand-receptor communication (NOT met), germline aetiology with five exposures (plasma NOT met, K2 NOT met twice, K3 not testable twice),
  four replication cohorts (met in 3 of 4), mouse kidney phenotype (met), the cohort-scope check in the verifier (met).
- **v4:** replication component only; v3 reproduced exactly; the benchmark is not better (AUROC 0.886 to 0.858), so v3 stays the headline. The objective's premise that the published 1 of 75 was a tie artifact was checked and is
  not right for that ranking; the artifact is in the binary tractability baselines (see the section above).
- **Open, for the author:** the push and the pruning of `origin` branches (10 now, the objective asks for fewer than 5); the Block 12 commit `98a8bbc` (README and licence proposal) lives only on the stale local `main` line and is superseded by `12a4b46`;
  `reproducibility.py` still reports the Block 13 inputs as unlisted and `config.yaml`, `uv.lock` and `raw/manifest.json` as changed, by design, until a v4 inventory replaces the frozen one.

## 2026-12-24, B14 pre-registration: the ccRCC target lists, with the lights of the colitis report (written and committed before any list is computed)
Why: the colitis report organises its findings as five lists (first-in-class, well known without a drug, repurposing, genetics first, in clinical validation) and a decision pool; each list row carries nine traffic lights
and the genes are grouped by how stable they stay in the top ten when the scoring changes. The ccRCC report had only the discovery screen. These lists give the ccRCC report the same organisation, built from tables that already exist
(`discovery_candidates`, `replication_multi`, `confirmatory_protein`, `sc_replication`, `layer_mutations`, `germline_mr_*`, `mouse_kidney`, `outcomes.clinical_targets`). Nothing is re-estimated and no weight changes.
Pool: the 410 genes of `discovery_candidates` (its filters stay). Lists, by the discovery status: **first-in-class** = `first-in-class opportunity`; **known** = status `under-studied vs. established` (more than 15 ccRCC papers, no clinical drug)
that is also in the convergence top 100 of the published run and has an SM or AB tractability route; **repurposing** = status `has clinical drug (repurposing)` minus the genes that already have a ccRCC trial (`clinical_targets`);
**clinical** = the 75 ccRCC clinical targets, ordered by the convergence score, approved ones marked, with the data-only rank beside it; **genetics first** = genes with a colocalising germline MR estimate (q < 0.05) in any of the five layers,
and, as context, the somatic drivers (mutation q < 0.05 and frequency of at least 5 % in CPTAC plus TCGA-KIRC), in three evidence tiers: A colocalising MR and replicated tumour increase, B colocalising MR, C significant MR without colocalisation or a somatic driver.
Lights (green / amber / red; grey = not measured). **reproducible**: cohorts out of TCGA-KIRC, GSE53757, GSE40435, GSE36895 and GSE105261 with BH p < 0.05 in the direction of the CPTAC discovery; k significant of m measuring; green k >= 4 and m >= 4, amber k = 3, red k <= 2 with m >= 3,
grey m < 3 (GSE105261 never reaches significance, so 4 of 5 is the top). **protein**: green = CPTAC protein significant in the RNA direction and replicated in the confirmatory cohort; amber = significant in discovery and not measured in the confirmatory cohort;
red = measured and not significant, discordant, or significant but not replicated where measured; grey = not quantified. **tissue**: tumour and stroma genes: green = purity-robust with log2FC at 100 % purity >= 1, red = infiltration-driven, amber otherwise;
immune-track genes: amber by design (their rise is immune infiltration, to be judged by the cell light), green only if purity-robust. **cell**: share of the gene's tumour single-cell transcripts in its dominant group (Li 2022): green >= 0.5 and the same dominant group in Zhang 2021,
amber 0.3 to 0.5 or without agreement, red < 0.3, grey without single-cell data. **genetics**: the best of (a) germline MR: green = colocalising estimate with OR > 1 (a higher level raises ccRCC risk, so inhibiting it may protect), red = colocalising with OR < 1,
amber = significant without colocalisation or tested without effect (scores 0); (b) Open Targets germline association >= 0.5 (green) or > 0 (amber); (c) somatic recurrence q < 0.05 with frequency >= 5 % (green); grey when none applies. **druggable**: green = SM or AB tractability together with a surface or secreted
product or potent chemical matter; amber = one of them; red = none; in the repurposing list the light reads the stage of the drug (approved or phase 4 green; phase 2 or 3 amber; earlier or withdrawn red). **safety**: HPA vital-organ RNA and GTEx proteome: green = at most 50 nTPM and not proteome-enriched
(the discovery rule), amber = up to 150 nTPM or enriched with low RNA, red = above 150 nTPM or enriched with high RNA, grey = no vital-organ data. **literature**: green = at least one verbatim-validated ccRCC relation in the corpus, amber = ccRCC papers without a validated relation, grey = none.
**mouse** (information, not scored): green = kidney phenotype in a single-gene mouse model without kidney neoplasia, amber = kidney-neoplasia phenotype, grey = none.
Points and groups: the colitis scheme unchanged. Points = sum over the eight scored lights (green 2, amber 1, grey 0, red -1; a null genetic test scores 0), six scorings (base; without protein; without literature; without both; red costs 2; unmeasured protein as amber),
group A = in the top ten under all six, B = under at least one, C = never; ties share the better position. Proposed first experiment: by the dominant cell group (RCC cell lines; endothelial cells; fibroblasts; macrophages and dendritic cells; T and NK cells) and the route (antibody or small molecule).
Decision pool: group A of each of the four lists, filled from group B when fewer than five; **five genes per list, twenty in all** (k = 20), chosen by the rule (stability, then score), not by a language model. No orchestrator and no reviewer were run for ccRCC; the tab says so.
Reported with every list: its size, the group sizes and how many genes are green on each light. If a list is empty it is written as empty.

## 2026-12-24, B14 amendment to the list pre-registration (made after computing the lists once, before any report uses them)
Two presentation rules were added after the first run showed their need; no light, threshold, group or list membership changes. (1) In the repurposing experiment text the drug names are title-cased and cut to the first three (the first run listed eleven
in capitals). (2) The decision pool of the genetics list takes one gene per 1 Mb genomic window of the lead variants (the colitis splicing tab already says that genes of one locus are not independent findings): the first run would have chosen PMF1 and
its read-through PMF1-BGLAP, which are one signal. The pool still takes the first gene of the window in the order tier, then q.


## 2026-12-24, B14 pre-registration: a corrected control 2 for the normal-tissue proteome layer (written before the corrected control was computed)
The pre-registered control 2 of the GTEx proteome layer (B13-M63: at least 3 of ALB, APOA1, TNNT2 and MYH7 have `vital_protein_enriched` true) was **not met, 2 of 4**, and that result stays as it is. The reason is in the design of the control, not in the layer: ALB and APOA1 are plasma proteins present in every tissue through the blood, so their tissue-specificity score in liver is negative by construction.
This entry adds a **corrected control, designed after the failure** and therefore not an independent confirmation: tissue-restricted proteins that are not plasma-abundant, taken from textbook tissue specificity without looking at their values in the table: liver CPS1 and CYP2E1, lung SFTPB, heart TNNT2 (kept from the original control). **Rule:** at least 3 of the 4 have `vital_protein_enriched` true in `normal_proteome.parquet` of the atlas (a gene absent from the table counts as not enriched). The result is reported as it comes out; whatever it is, the original control keeps its verdict (not met), and the layer is not described as validated. Nothing else changes.


## 2026-12-24, B14 pre-registration: a specificity-weighted communication score for the ccRCC layer (written before it was computed)
The pre-registered control of the ligand-receptor layer (VEGFA to KDR from tumour cells to endothelial cells in the top 5 % of all sender-receiver-pair combinations by tumour score) was **not met**: rank 2,309 of 11,320 (20.4 %), because a product of mean expressions is dominated by ubiquitous, abundant ligands. That verdict stays as it is.
This entry adds a **second scoring, designed after the failure** and therefore not an independent confirmation, taken from the literature and not tuned: the **specificity weight of NATMI** (Hou et al. 2020, Nat Commun). For one condition, the weight of a ligand-receptor pair from sender s to receiver r is `(L_s / sum_g L_g) x (R_r / sum_g R_g)`, where L and R are the mean expressions (CP10K, as in the first scoring) of the ligand and the receptor in the cell groups g of that condition that pass the same filters (at least 50 cells, the two genes in at least 10 % of the cells involved, curated pairs of at least 2 resources, complexes by their least-expressed subunit). The same expression table, the same pairs and the same two conditions are used. **The same control and the same rule are applied to the weights**: the pair present with a positive tumour weight, a higher weight in tumour than in normal (log2 of the ratio with the same pseudocount, 1e-3), and within the top 5 % of all combinations by tumour weight. The result is reported whatever it is; if it is met, the layer is described as "met by an alternative scoring designed after the failure, not independent", never as validated.


## 2026-12-24, B14 pre-registration: the deterministic arm of ccRCC at k = 20 (declared after the k = 12 result, written before the k = 20 figures were computed)
The archived deterministic shortlists of Block 12 have 12 genes (target profile, convergence v3, convergence without literature and tractability; clinical gold: the 75 ccRCC targets of `outcomes.clinical_targets()`). The author asked for k = 20, as was done for colitis (`evals/block13/m55_k_extension_uc.json`, in the colitis repository). Rule: the top k of each of the three v3 scores, ordered by score and then by gene symbol (no random tie-breaking); k = 12 must first reproduce the archived lists of `docs/block-12/artifacts/m55_agent_arms_comparison.json` of the colitis repository exactly (when that file is reachable); only then k = 14, 16, 20, 25 and 30 are reported, with the number of clinical targets recovered and its Wilson 95 % interval. The archived agent arms have 11 to 13 genes and are **not** extended: comparing a 20-gene deterministic list with 12-gene agent lists would not be fair, and agent runs at k = 20 need new runs (author-launched). Descriptive only; nothing else changes.


## 2026-12-24, B15 pre-registration: splicing (sQTL, tuQTL) does not set the colour of the causal-genetics light, in either atlas (written before the lights are recomputed)
Question of the author (2026-12-24): are the splicing layers in the traffic light and in the deterministic rankings? Measured before any change. Colitis: the light reads the plasma pQTL layer and the colon-tissue eQTL layer (`validation_shortlist._load`), not the colon sQTL or tuQTL layers, and convergence has no MR stream (option A of B13-M70). ccRCC: the light and the genetics-first list read the strongest estimate of five layers, two of them splicing (`lists.best_mr`); its convergence and profiles have no MR stream either. So the two atlases differed. ccRCC, measured on the B14 tables: of 57 genes with an MR estimate at q < 0.05, 20 have a splicing layer as the strongest estimate (16 sQTL, 4 tuQTL) and 17 are significant only through splicing; one gene of the 20 of the decision pool (PMF1-BGLAP) is there only because of splicing; in the three ccRCC lists that carry lights no gene gets its genetics light from a splicing layer.
Rule, decided by the author after the recommendation "out of the colour in both atlases" (2026-12-24):
 1. The colour of the causal-genetics light is set only by layers whose exposure has a direction that can be read as inhibition: protein level in plasma, expression in tissue (colitis: colon tissue; ccRCC: kidney tissue) and, in ccRCC, expression in immune cells. The splicing layers (sQTL: use of an intron; tuQTL: use of a transcript) never set the colour: more use of an intron or a transcript can mean a functional isoform, a truncated protein or no protein, so its sign does not say whether inhibiting the gene helps.
 2. A gene with a splicing estimate at q < 0.05 gets a sentence in the text of its genetics light, whatever the colour (layer, OR per SD, q, colocalisation yes or no, direction not read as inhibition). The text of an amber light names the layers that were tested, so that it never says "no effect" about a gene that has a significant splicing estimate; the text of a grey light says in which layers there is no instrument.
 3. Nothing else may move. The check is a comparison of the lists before and after (`scripts/b15_splicing_light_check.py`, result in `evals/block13/b15_splicing_light_<atlas>.json`): every score, rank, group, stability and every gene of the decision pool identical; the colour identical in colitis, where the light never read splicing; in ccRCC the only allowed colour change is amber to grey for a gene whose only tested layers are splicing (both score 0, because a null genetic test scores 0). Any other difference stops the change.
 4. The ccRCC genetics-first list keeps its B14 rule (a colocalising germline MR estimate at q < 0.05 in any of the five layers: membership means that there is genetic support, which needs no direction) and its tiers. Only the text of its `direction` column changes, for the rows whose lead layer is splicing: "splicing estimate: direction not interpretable", instead of "a higher level raises ccRCC risk" or "lowers".
 5. Convergence, the profiles, the Block 12 protocol and v3 are not touched. Whether MR becomes a convergence stream (option B of B13-M70) stays open and would need its own pre-registration.


## 2026-12-24, B15 pre-registration: a second outcome (all renal cell carcinoma, GCST90320057) for the plasma-pQTL positive control of ccRCC (written before the file is downloaded and before any estimate is computed)
Context. The positive control of the plasma layer of B13-M65 (TYMP inverse, UMOD positive, USP28 inverse; at least 2 of 3 recovered with the published sign and p < 0.05) was **not met, 1 of 3**: TYMP recovered (OR 0.415, p 7.3e-08), UMOD has the published sign without significance (OR 1.035, 10 instruments, p 0.54), USP28 has no instrument. The published associations (Sajal et al., JNCI Cancer Spectrum 2026) used 29,020 cases of renal cell carcinoma of any histology, while the outcome of B13-M65 is the clear-cell subtype (GCST90320058: 14,627 cases, read from the file). That verdict stays **not met**.
The author approved (2026-12-24) the download of GCST90320057, the all-RCC summary statistics of the same meta-analysis (Purdue et al. 2024, PMID 38671320; "Kidney cancer"; 25,890 European-ancestry cases and 743,585 controls from UK Biobank, FinnGen and BBJ; GWAS Catalog metadata, read before this entry): 527,287,388 bytes, MD5 6770641cf969a07ecb7fc371ddde9d40, from the EBI FTP. It has 1.77 times the cases of the subtype file and is the closest available counterpart of the data behind the published result.
Rule, fixed here. (1) The same engine (`ccrcc.qtl_mr`, unchanged and byte-identical to the colitis one), the same plasma layer (UKB-PPP credible sets), the same instrument rule (p < 5e-8, MHC excluded), the same harmonisation and estimators; only the outcome file changes, through a second block of `config.yaml` (`qtl_mr.second_outcome`). (2) No colocalisation is computed for the second outcome. (3) The control is judged with the same `evaluate_positive` (published sign and p < 0.05) and the same minimum of 2 of 3. (4) The result is written **beside** the original verdict, never instead of it, and labelled as an outcome chosen after the failure: if met, "met with a second outcome chosen after the first failed, not independent of it"; if not met, "not met" again. (5) Reported with no threshold: genes tested and genes at q < 0.05 in each outcome; the Spearman correlation and the sign agreement of the betas of the proteins tested in both; the genes significant in the second outcome and not in the first, with the number of instruments; the inflation factor; the cases and controls read from the file.
Expectation, computed before any estimate: if the true effect of UMOD on all RCC equals its estimate on the subtype (beta 0.034), 1.77 times the cases give a standard error of 0.0556 / sqrt(1.77) = 0.042 and a two-sided p of about 0.41, so UMOD is not expected to become significant and USP28 has no instrument whatever the outcome; the control is expected to stay at 1 of 3. The analysis is run to give the number, not because a pass is expected.
Not done: no other layer is run against the second outcome; nothing enters the lists, the lights, the convergence scores or the graph; the file is added to the reproducibility inventory of v4 (`inputs_v4.json`) with its SHA-256; no estimate of the second outcome is reused anywhere.


## 2026-12-24, B15 amendment 1 to the pre-registration of the second outcome: its specification lives in the module, not in `config.yaml`
The pre-registration said that the second outcome would be given "through a second block of `config.yaml` (`qtl_mr.second_outcome`)". `config.yaml` is one of the scoring files that the held-out validation of the V4 atlases requires to be byte-identical to the audited main (the check `scoring code identical between the audited main, the current main and HEAD` failed after that edit, found by re-running the verification after the analysis, which had not been done). The block was therefore removed: `config.yaml` is again the audited file, and the same values (file, MD5, size, sample) are the constant `SECOND_OUTCOME` of `src/ccrcc/second_outcome.py`. Nothing else of the pre-registration changes (engine, instruments, judgement, reporting, expectation) and no number of the result changes: the analysis was run again from the constant and gives the same file.


## 2026-12-24, B15 pre-registration: the sensitivity of the Block 13 Mendelian-randomisation layers to heterogeneity and pleiotropy (written before it is computed)
Review finding, measured on the published tables before this entry: in the plasma layer all 14 significant proteins rest on two or more instruments and 7 of them (CD70, CRELD1, F2, NID1, PIGR, TNFRSF10B and TYMP, the one recovered positive control) have a heterogeneity p below 0.05, while the engine combines instruments with a fixed-effect inverse-variance estimate whose standard error ignores heterogeneity; in the other four layers 1 of 59 significant genes has heterogeneity (GPR17). The colitis layers of v3 have a sensitivity module (`mr_sensitivity.py`: Cochran Q, MR-Egger, weighted median, Steiger direction); the ccRCC layers have none.
Rule, fixed here. For every selected estimate (gene and study of the table of the layer) of the layers that Block 13 added (ccRCC: plasma, kidney eQTL, kidney sQTL, kidney tuQTL and immune cell), from its harmonised instruments (the stored `*_instruments.parquet`): the quantities of `mr_sensitivity.py` (Cochran's Q and its p from two instruments; the MR-Egger intercept and slope and the weighted median, with 1,000 parametric bootstrap draws and seed 7, from three; the Steiger direction for all, with r2 = z2 / (z2 + N) summed over the instruments, N of the exposure from the Open Targets study table and N of the outcome 752,817 (14,627 cases and 738,190 controls)) and one addition, the multiplicative random-effects IVW: the standard error of the fixed-effect estimate multiplied by sqrt(max(1, Q / (k - 1))) for k >= 2 instruments, its p from the normal distribution, and a q recomputed with Benjamini-Hochberg over the genes of the layer using that p (for the immune-cell layer, with the Bonferroni correction over the cell types of the gene that the engine applies). A gene is "fragile to heterogeneity" when its heterogeneity p is below 0.05 and its q with random effects is 0.05 or more.
Reported with no threshold, per layer: the significant genes (q < 0.05), those with two or more and with three or more instruments, those with heterogeneity p < 0.05, those that stay at q < 0.05 with random effects, those with an Egger intercept p >= 0.05, those whose weighted median has the same sign at p < 0.05, and those with the Steiger direction correct; per gene, the flag above, with the positive controls TYMP, UMOD and USP28 listed whatever the outcome (ccRCC). Written by `src/*/qtl_sensitivity.py` (the same code in both repositories except the constants of its first lines) to `evals/block13/b15_mr_sensitivity_<atlas>.json`, with a note under the layer tables of the report that says that it was added after a review and is not part of the Block 13 pre-registration.
Not done: no estimate, q or colocalisation of the published layers changes; no instrument is removed; nothing enters the lists, the lights, the convergence scores or the graph; MR-Egger and the weighted median cannot be run for the many genes with one or two instruments, and the report says so.


## 2026-12-24, B15 correction to the decision pool of the genetics list (found by a review of the B14 pool; the tie rule was written in the code before the lists were rebuilt, and the effect was measured after)
The B14 rule takes, for each 1 Mb window, the first gene "in the order tier, then q". PMF1 and its read-through transcript PMF1-BGLAP share their instrument and so tie on tier (B) and on q (4.3e-16); the rule did not say how to break such a tie and the first gene in table order, PMF1-BGLAP, represented the locus. A read-through is not a gene that stands for its locus, and the choice depended on chance. Correction: genes tied on tier and q are ordered with a plain symbol before a hyphenated one, then alphabetically (`order_genetic` in `src/ccrcc/lists.py`), which is a tie-break and changes no tier, q, window or membership.
Measured when the lists were rebuilt: one tie of tier, q and window exists in the list (PMF1 and PMF1-BGLAP), and exactly one gene of the twenty of the decision pool changes, PMF1 in place of PMF1-BGLAP; the other nineteen genes, the three other lists and every value of the genetics-first table are identical (a second tie, NSUN5P1 and MRPL27, is in different windows and only swaps two rows). The pool of the published B14 report had PMF1-BGLAP; this correction replaces it.

## 2026-12-25, B16 pre-registration: Open Targets association as a comparator of the target profile (post hoc, asked for by the reviewer simulation; written before it is computed)
Why. The first question of an expert reader is how the multi-omic profile compares with the public association scores that already exist for the disease. The frozen v4 graph holds the Open Targets Platform association records of 1,990 genes for clear cell renal cell carcinoma (MONDO_0005005, same release), each with an overall score and datatype scores (genetic_association, somatic_mutation, literature, known_drug). This comparator was not part of the design of Blocks 12 to 14: it is post hoc and labelled so.
Comparators. (c1) the overall association score; (c2) the genetic_association datatype score alone and (c3) the somatic_mutation datatype score alone, the two that use neither drug nor literature evidence. Genes without a record get 0 (a tie block, as for the other binary comparators). c1 contains the known-drug datatype, which comes from the same clinical-precedence records that define the clinical target labels, so it is circular by construction and is reported as such; c2 and c3 are the ones read as baselines.
Measures. Those of the retrospective evaluation of the atlas: exact tie-aware average precision, recall at 20 and at 100 with the exact tie range (clean tie-aware evaluation of B12-M49), AUROC, 95% stratified bootstrap intervals with the seed and the number of replicates of the existing evaluation, and the paired difference of AP against the integrated target profile and against the profile without ligand history, with their intervals. The labels, the gene universe and the code of `ccrcc.outcomes` are used as they are (the module is pinned and is only imported).
Reading rule. Reported whatever it is. Nothing here changes a score, a list or the graph; the result is `evals/block13/b16_open_targets_comparator_ccrcc.json` and one row of the parity table.

## 2026-12-25, B16 amendment 1 to the Open Targets comparator pre-registration: the ccRCC repository has no tie-aware average precision, so the comparator is measured with the functions it has (written before the comparator is computed)
The pre-registration above lists the exact tie-aware average precision among the measures. In B12-M49 that measure was computed for ccRCC with the evaluation code of the colitis repository (`ucatlas.evaluate`, a pinned file there); `ccrcc.outcomes` has the AUROC with a bootstrap interval (`metrics`) and the exact range of recall at a cut that falls inside a block of ties (`tie_range`, B13-M70). To avoid a second implementation of the average precision for one secondary comparison, the comparators are measured here with the ccRCC functions only: AUROC with its 95% bootstrap interval, recall at 20 and at 100 with the exact tie range, and the number of distinct scores, for the target profile, the target profile without ligand history and the three Open Targets comparators. The average precision of the ccRCC comparators is not computed and is not claimed. The check against the archived result is part of the run: the AUROC and interval of the target profile must equal those of `evals/results.json`. Everything else is unchanged: the comparators (overall score, genetic_association, somatic_mutation), their post hoc label, the circularity of the overall score and the reading rule.

## 2026-12-25, B16 result of the Open Targets comparator of the ccRCC target profile (post hoc; read with the rule written before it was computed and its amendment 1)
Source. The table that feeds the engine (1,998 genes with a record). 75 clinical targets among 19,161 genes; AUROC and tie range with the ccRCC functions only (amendment 1); the AUROC and interval of the target profile equal those of `evals/results.json` (True), which checks the run.
Result. Target profile: AUROC 0.895 (95% CI 0.870 to 0.919), 1 to 1 of 75 targets in the top 20 and 13 to 13 in the top 100. Without ligand history: AUROC 0.797 (95% CI 0.737 to 0.853), 2 to 2 of 75 targets in the top 20 and 11 to 11 in the top 100. Open Targets overall association (circular by construction): AUROC 0.833 (95% CI 0.785 to 0.883), 4 to 4 of 75 targets in the top 20 and 16 to 16 in the top 100. Genetic association alone: AUROC 0.517 (95% CI 0.497 to 0.544), 1 to 1 of 75 targets in the top 20 and 3 to 3 in the top 100; somatic mutation alone: AUROC 0.609 (95% CI 0.556 to 0.656), 1 to 10 of 75 targets in the top 20 and 1 to 12 in the top 100 (49 distinct scores, so the top 20 and top 100 fall inside tie blocks and the range is wide).
Reading. As in colitis, the overall score contains the known-drug datatype and is circular: its recall in the top 100 is higher than that of the target profile (16 against 13 targets) while its AUROC is lower (0.833 against 0.895). The two datatypes that are not circular, which are the two components of the genetics stream, rank the clinical targets far below the integrated profile without ligand history (AUROC 0.517 and 0.609 against 0.797). The average precision is not computed (amendment 1).

## 2026-12-25, B16 pre-registration: leave-one-stream-out ablation of the target profile of ccRCC (post hoc; written before it is computed)
Why. The target profile of ccRCC adds six streams (tumour-up expression, tumour-intrinsic change, selective dependency, genetics, kinase activity and predicted tractability; weights in config.yaml `profiles.target`). A reader asks which of them carries the result. The retrospective evaluation already removes tractability and the ligand history; this removes each stream in turn.
What is computed. For each stream k: the score without it (the stored target score minus weight_k times its component; nothing is renormalised), evaluated with the functions of the ccRCC repository only, as in the amendment of the Open Targets comparator: the AUROC with its 95% bootstrap interval of `ccrcc.outcomes.metrics`, and the clinical targets in the top 20 and in the top 100 with the exact tie range of `ccrcc.outcomes.tie_range`. The average precision is not computed in this repository.
Reading rule, fixed now. A stream carries the result if the AUROC without it falls below the lower limit of the 95% interval of the AUROC of the full profile (0.870). Reported whatever it is; post hoc; nothing here changes a score, a list or the graph.
Output: `evals/block13/b16_ablation_ccrcc.json`.

## 2026-12-25, B16 result of the leave-one-stream-out ablation of the ccRCC target profile (post hoc; read with the rule written before it was computed)
The stored target score equals the weighted sum of its six streams (maximum difference 0.0). Full profile: AUROC 0.895 (95% CI 0.870 to 0.919), 1 of 75 clinical targets in the top 20 and 13 in the top 100. By the rule (the AUROC without the stream below 0.870) only predicted tractability carries the result: without predicted tractability: AUROC 0.717 (0.649 to 0.779), 8 targets in the top 100. without tumour-up expression: AUROC 0.870 (0.833 to 0.903), 10 targets in the top 100 (on the limit, not below it); without tumour-intrinsic change: AUROC 0.903 (0.879 to 0.925), 9 to 10 targets in the top 100; without selective dependency: AUROC 0.892 (0.867 to 0.915), 10 targets in the top 100; without genetics: AUROC 0.893 (0.867 to 0.916), 11 targets in the top 100; without kinase activity: AUROC 0.895 (0.870 to 0.919), 13 targets in the top 100: not detectable.
Reading. The AUROC of the ccRCC profile is mostly the AUROC of predicted tractability, as the archived result says (0.857 for predicted tractability alone against 0.895 for the profile); the other streams add little to that measure, which does not mean that they add nothing to the choice of candidates. The average precision is not computed in this repository.

## 2026-12-25, mutation probe of the Block 16 modules and the tests that it asked for (post hoc, no analysis changed)
A scratch probe (not part of the repository) changed one operator, one constant or one boolean of a function at a time and ran the tests of the module; a change that no test notices is a survivor. The first run caught 1 of 16 changes in `ccrcc.target_ablation` and 2 of 15 in `ccrcc.ot_comparator`: their `run` functions had no test that did not need the data. Tests with small synthetic tables (they run without data) now check the weighted sum of the streams, the score without ligand history, the AUROC measures, the recall at 20 and at 100, the comparison with the archived evaluation and that nothing is written unless asked. After them: `target_ablation` 13 of 16 and `ot_comparator` 12 of 15; the survivors are default values of the `write` argument, a tolerance constant and a trailing newline. No scoring file was changed and no result moved; the stored summaries still come out byte for byte from a second run.

## 2026-12-25, second round of the mutation probe: the sensitivity analysis and the shared engine (post hoc, no analysis changed); the probe is now a script of the repository
`ccrcc.qtl_sensitivity` and `ccrcc.qtl_mr` are the same code as in the colitis repository (the engine byte for byte, the sensitivity module up to its constants). In the colitis repository the probe caught 40 of 99 changes of the sensitivity module and 42 of 90 of the engine with the earlier tests; the tests with worked answers (`tests/test_qtl_sensitivity_estimators.py`, `tests/test_qtl_mr_engine.py`, copied here) now catch 94 of 99 and, with the tests of this repository, 90 of 90 here. Together with the two modules of the entry above, 204 of 220 changes are caught in the four renal modules; the survivors are rounding digits, defaults and equivalent changes. No result moved. The probe, which was a scratch tool, is now `scripts/mutation_probe.py` (the same file as in the colitis repository, with `tests/test_mutation_probe.py`): it refuses to start on a module with uncommitted changes, writes the file back byte for byte and is not to be used on the scoring files that the held-out validation pins by hash.

## 2026-12-25, mutation probe of the ported cohort-scope guard (post hoc, no analysis changed)
The same probe was applied to the guard that Block 13 ported from the colitis verifier (`ccrcc.semantic`: `_record_cohorts`, `_named_cohorts`, `cohort_scope_mismatch`, `_scope_cfg`) because its 19 of 19 detection and its 0 of 19 false flags are results of the paper. The tests of `tests/test_cohort_scope.py` caught 14 of 17 changes; the three survivors are the conditions that choose which cited records belong to the gene of the statement (a `not` before the gene test and the `or` of the three cases), which the 19-gene panel never contradicts. No test was added and no result moved.

## 2026-12-25, the statement-sabotage experiment of Table 3 is replayed by a test (no analysis changed)
The same replay for the renal verifier (118 statements of the archived run, seed 7): `tests/test_verifier_sabotage_replay.py` checks that the stored counts of `evals/verifier_sabotage.json` are the published ones (numbers 72 of 72, directions 15 of 54 and 14 of 19 where the statement cites significant omics_de evidence, genes 105 of 105, evidence 105 of 105) and, in a checkout with the knowledge graph, runs the experiment again: the replay on the version 4 graph gives exactly the stored counts.

## 2026-12-25, mutation probe of the tumour-versus-normal and replication statistics of the renal atlas, and a correction (post hoc, no analysis changed)
`ccrcc.omics` (the paired and Welch tumour-versus-normal tests with their Benjamini-Hochberg adjustment, the CNV frequencies, the RNA-protein correlation, the chromosome arm) caught 8 of 29 single changes with the tests of the earlier blocks, and `ccrcc.confirmatory` (the split of tumour and normal columns and the replication summary behind 4,667 of 5,875 proteins and 4,461 of 6,114 phosphosites) had no test of its own. `tests/test_omics_statistics.py` checks the paired branch at ten pairs and the Welch branch at nine, the groups of four and five, constant differences, missing values and the direction label against scipy, the CNV frequencies at their threshold, the correlation with its limits and the cytoband; `tests/test_confirmatory_statistics.py` checks the split and the summary on worked tables. After them the probe catches 21 of 29 and 18 of 18 changes; the survivors in omics are default values and the guards for too few distinct values. `omics.py` and `confirmatory.py` are not changed and no number moved.
Correction of the second-round entry of this day, which says that the engine's 90 changes were all caught here and adds the four renal modules to 204 of 220. Two errors. The first run named a test file (`tests/test_qtl_mr.py`) that does not exist here, so pytest ended with an error after every change and every change looked caught: it was not a measurement; the probe now runs the tests once on the unchanged module and stops unless they pass. Run with the tests that exist here (`tests/test_qtl_mr_engine.py` and `tests/test_germline.py`) it catches 90 of 90 after all. The sum was wrong too: 13 (ablation), 12 (comparator), 94 (sensitivity) and 90 (engine) add to 209 of 220, not 204. With the cohort-scope guard (14 of 17), the omics statistics (21 of 29) and the replication summary (18 of 18) the totals of the renal repository are 262 of 284 changes in seven modules or function groups.

## 2026-12-25, mutation probe of the layer statistics of the renal atlas (post hoc, no analysis changed)
`ccrcc.layers` holds the Benjamini-Hochberg adjustment, the paired t-test of tumour against normal behind the discovery and confirmatory results of the proteome and phosphoproteome, the Cox regression, the call of a selective dependency and the row-wise Spearman correlation. The probe caught 51 of 110 single changes with the tests of the earlier blocks (a comparison with scipy and statsmodels, three conditions of the dependency call) and the row-wise Spearman had no test. `tests/test_layers_statistics.py` checks the adjustment on a worked example, the paired test and its adjusted p-values against scipy and statsmodels (nine, ten and two complete pairs, constant and zero differences, cases and features of one frame only), the standard error of the Cox regression, each boundary of the dependency call and the Spearman correlation against scipy on the jointly observed values with its minimum number of cases. After them the probe catches 92 of 110 changes; the survivors are a line of dead code (an assignment that the next line overwrites), default arguments and the numerical guards (1e-12, a clip at 50, the tolerance of the Newton iteration) that change no result in the cases tested. `layers.py` is not changed and no number moved. With the entries above, the totals of the renal repository are 354 of 394 changes in eight modules or function groups.

## 2026-12-25, B17 (post hoc): the plasma layer of ccRCC against the 33 proteins of a published two-step Mendelian randomisation (written after an informal first look at the result; the analysis is not a prediction)
Context. The author asked whether the ccRCC genetics works. The positive control of the plasma layer is 1 of 3 (B13-M65) and stayed 1 of 3 with the all-RCC outcome (B15). A broader check of the layer is a comparison with an independent publication of the same kind: Sajal et al., JNCI Cancer Spectrum 2026 (PMID 42439544, doi 10.1093/jncics/pkag074, PMC13619313), the paper that the TYMP, UMOD and USP28 controls come from. Its Table 2 lists the 33 plasma proteins (of 2,339 associated with at least one of 19 risk factors) whose overall effect on renal cell carcinoma is significant at a false discovery rate below 5% (GWAS of 29,020 cases, UK Biobank plasma proteomics as exposure). A first, informal look in a conversation on 2026-12-25 (nothing was saved) showed an estimate for 29 of the 33 in the atlas and the same sign for 18 of them; this entry fixes what is reported so that the numbers can be reproduced, and it is **post hoc**.
Input. Table 2 as printed in the HTML of the PMC page (33 rows, read on 2026-12-25 without downloading a file). Six of its twelve columns are kept (protein, cytoband, overall beta and P, cis beta and P) in `evals/block13/b17_sajal2026_table2.json`, with the SHA-256 of the twelve columns as read (933cb2685539383c06e662225e8781c8b166994c2bf753433c2e81ef47aa0623) and of the rows kept (7350c961c041ef3fa40c8c82c5dadfb5a2ef97b5404efa56affc2e835cbce976). The signs of the overall beta give 23 inverse associations, as the paper says.
Rule, fixed here. (1) The published direction is the sign of the overall beta; the direction of the atlas is the sign of the IVW beta of the plasma layer (log odds per standard deviation of the protein), for the outcome of B13-M65 (GCST90320058, ccRCC) and for the second outcome of B15 (GCST90320057, all renal cell carcinoma); the estimates are those already stored and nothing is re-estimated. (2) Reported for each outcome: the proteins with an estimate and the ones without; the number with the same sign, with the one-sided exact binomial p against 0.5; the proteins at nominal p < 0.05 and their sign; the proteins that the atlas finds at q < 0.05 with the published sign; the proteins with the opposite sign, with their estimate, p and number of instruments. (3) The same counts for the subset of proteins whose published cis-only P is below 0.05 (17 proteins); this restriction is chosen post hoc. (4) Nothing enters the lists, the lights, the convergence scores or the graph.
Reading, fixed here. The comparison is not a validation. The two analyses use the same outcome GWAS (the 29,020 cases of the paper include the 25,890 European cases of the second outcome) and the same family of exposure data (UK Biobank proteomics); the paper reports an overall and a cis-only estimate for each protein and its instrument sets are not those of the atlas (credible sets); and the 33 proteins are conditioned on association with a risk factor, so the absence of a protein from the list is not a disagreement. The comparison says whether the pipeline of the atlas finds the direction that another team's pipeline finds on the same data, and which proteins it does not.
Not done: no other layer; no tissue layer; no re-estimation with the published instruments; the TWAS and PWAS of the same GWAS (Am J Hum Genet 2024, PMID 39137781) are not compared because their protein list was not read.

## 2026-12-25, B17 result (post hoc): the plasma layer of ccRCC against the 33 published proteins
Result of the rule above (`src/ccrcc/published_plasma.py`, `evals/block13/b17_published_plasma_ccrcc.json`; the numbers are those of the informal first look). The atlas has an estimate for 29 of the 33 proteins (no estimate: EDA2R, PDCD6, SCGN, USP28) and the published sign for 18 (62%, one-sided exact binomial p 0.13), with the ccRCC outcome and with the all-RCC one alike; for the 17 proteins whose published cis-only P is below 0.05 it has 15 estimates and 11 signs (p 0.059). The published proteins that the atlas finds at q < 0.05 are CDA, CRELD1, TYMP, all with the published sign; OBP2B, PILRA, PILRB, TNFRSF6B, whose published cis effect is significant, come out with the opposite sign (in the ccRCC outcome TNFRSF6B at p 0.021 with 8 instruments, OBP2B at p 0.045 with 2). The proteins of the paper without an estimate have no instrument in the layer; the ones with the opposite sign are listed with their estimates in the result file. Reading, as fixed beforehand: this is not a validation (the same outcome GWAS, the same family of exposure data, other instrument sets, a list conditioned on association with a risk factor); it says that the pipeline of the atlas finds the direction of the three strongest published proteins and that it disagrees on four proteins with a published cis effect, one of them (TNFRSF6B) nominally significant here. The positive control of B13-M65 stays 1 of 3 and no verdict of an earlier block changes.

## 2026-12-26, agentic parity pass (structure only, no measurement)
The agentic layer of the colitis and ccRCC atlases was made the same, slot by slot, on the branch `arch/parity-2026-12-26` of each repository (`docs/agentic-layer-parity.md`, generated from `docs/agentic-layer-contract.json` and checked against the code of each repository by `tests/test_agentic_parity.py`). ccRCC gained the pathway specialist and server, the Mendelian-randomisation and mouse tools of the external server, the k = 20 commands and launcher, the tool fault injection and the epistemic blinding (applied at the server boundary, `docs/fault-injection.md`, `docs/epistemic-blinding.md`), the claim reader, the decision pool and rule, the expert reviewer, the PubMed quote registry and the two PubMed tools. Colitis gained a structure tool and a normal-tissue protein tool, and its blinding was corrected after a probe found the real symbol in the replies of six tools (section 8 of its `docs/epistemic-blinding.md`). Nothing was measured except one short test of the ccRCC pathway specialist (`runs/2026-12-26_pathways_smoke1` to `smoke4` of the ccRCC repository: four attempts, the fourth passed, 9 findings submitted and 8 kept, the one dropped by the cohort-scope guard). No pinned file, score, list, graph or published number changed (held-out check 12 of 12). The decision, the claim reader and the expert reviewer of ccRCC, the fault injection and the blinding of ccRCC and the corrected blinding of colitis are measured in the Block 18 repetition on this structure, whose pre-registration is yet to be written.

## 2026-12-26, B18 v2 pre-registration (Claude arm, structure v2): the k = 20 agent arms, the first decision run with the reading check and the expert review, the tool-fault pilot and the blinding of ccRCC (written before any run is launched)
Context. The agentic parity pass of 2026-12-26 (colitis `main` 3ceac1c, ccRCC `main` cf6ba76) made the agentic layer of the two atlases the same, slot by slot (`docs/agentic-layer-parity.md`): six specialist agents, five MCP servers, the decision pool and rule, the claim reader, the expert reviewer, the PubMed quote registry, the tool fault injection and the epistemic blinding. In ccRCC the decision, the claim reader, the expert reviewer and the two tool audits were built and tested with no model call, and the pass ran a language model once (a short test of the pathway specialist). In colitis the blinding was corrected after a probe found the real symbol in the replies of six tools under masking; the archived blinded runs (M22 to M48) keep findings and not tool replies, so what a masked specialist saw is unknown. Block 18 v1 (Claude, GPT-Codex, Gemini) measured structure v1. This entry is the Claude arm of Block 18 on structure v2. Codex and Gemini cannot be run from this machine (only Claude Code 2.1.358 exists on it); their `b18/*` branches are on structure v1 and are not touched.
Authority and budget. The author approved on 2026-12-26 the spending of language-model budget for this block ("gasta llm, haz el planing y termina") and the plan. Stop rule: 250 USD in total over both repositories (the estimate is 100 to 160; the colitis k = 20 runs of B15 cost 2.0 to 3.6 USD each), enforced per call with `--max-budget-usd` (team run 15, single-agent run 10, full ccRCC run 60, one specialist or synthesis call 5, one auditor call 2, one reviewer pass 10, one zero-tool benchmark call 2). A call that hits its cap is a failed run and is reported as such.
Models and tool. Claude Code 2.1.358 with the author's subscription login, headless (`claude -p`), one call at a time (never two at once). Orchestrator and single agent: `claude-sonnet-5-5`, the orchestrator of B15; the specialists, readers and the classifier use the alias of their definition (`model: sonnet`, which resolved to `claude-sonnet-5-5` on 2026-12-26, as the short pathway test shows); the expert reviewer is `model: opus`. The resolved model ids are read from `session.json` (`modelUsage`) and reported. Model fallback, written now so that it needs no amendment: if a model's safeguards stop the first turn of a call (`stop_reason: refusal`, as Opus 5.5 and 5.6 did on 2026-12-24, B15 amendments 1 and 2), the record is kept as it is, the instructions are not rephrased, that role passes to `claude-sonnet-5-5`, one attempt per role is made, and a dated note is added to this file. If `claude-sonnet-5-5` is also stopped, the block stops and the author is told.
Graph. `integrate.py` and the PubMed quote registry write to the shared graph file, so each run that can write copies it before and puts the exact bytes back after, and the SHA-256 is compared (the launchers do it). SHA-256 of the graph file before this block: colitis `C1D9A27089219A02258DC467D4E2E5A017E0E0925BDD989B406D45B7B6F108E0`, ccRCC `1C5A4E92537223ADFCAA998E19F8ED1B3CDD6B69BFD06F911A2B1DDAB257030E`. The held-out check (`repos()`, 12 of 12) is run at the end of each batch of runs.
Reading rule, fixed before any number exists (the rule of B15). A difference between two arms, two runs or two conditions is called detectable only if their 95 % Wilson intervals do not overlap; otherwise "no detectable difference" is written, whatever the point estimates. Team and single-agent runs are reported one by one and as a mean, not pooled into one interval (the runs are not independent). Every run that is launched is reported, failed or incomplete ones too, with the reason. A run is repeated only if it stopped before any specialist output was written (a crash, an authentication or rate-limit error, a permission of the launcher that is then fixed in a commit); both attempts stay in the record and the retry gets the name of the first plus `b`. A run is never repeated because its result is disliked. No run is rephrased, worked around or completed by hand.
Order of the runs (one at a time, over both repositories): colitis X1 (`v2k20team1`, `v2k20team2`, `v2k20team3`, `v2k20single`), ccRCC X1 (same names), ccRCC X3, colitis X5, ccRCC X5, ccRCC X4, colitis X2. Each run is in `runs/2026-12-26_<name>` (the name is not reused).
Not done: no change to a hash-pinned file, a score, a list, a weight, a threshold, the graph, the published runs or reports; no new data; no Codex or Gemini run; no paper change; nothing merged or pushed without the author's yes. Anything decided after seeing a result is an amendment with its date or is labelled post hoc.
X1, the agent arms of ccRCC at k = 20 (experiment 2 of the architecture benchmark: the real pipeline). Runs: `runs/2026-12-26_v2k20team1`, `v2k20team2`, `v2k20team3` (team) and `v2k20single` (single agent), in this order, by `scripts/run_informe_k20.ps1` (`/informe_k20` and `/informe_single_k20`, written from the colitis ones in the parity pass, 20 distinct targets, no render step), with `CCRCC_RUN_DIR` set to the folder and `ATLAS_TARGET_RULE=front_page` so that `verify.py final` requires exactly 20 distinct target genes. These are the first language-model arms of ccRCC at k = 20 (the archived runs of the architecture benchmark of 2026-11-04 are of an earlier structure and were not extended to k = 20). The first team run is also the test of the launcher: if it fails to start a specialist because of the launcher (a permission, a path), the launcher is fixed in a commit and the run repeated once as `v2k20team1b`. Measured (as in B15, by `scripts/arms_k20_agents_ccrcc.py`, the clinical gold of 75 targets and the universe of `evals/block13/b14_k_extension_ccrcc.json`, the same top-500 set): distinct genes, clinical hits with the 95 % Wilson interval, recall and fold enrichment at k, the data-only top-500 share, the exact overlap (Jaccard) with each deterministic list at k = 20 and among the team runs, and per run the cost, the API and wall minutes, the turns and the unsupported claims of `verify.py final`. Output: `evals/block13/b18v2_agent_arms_k20_ccrcc.json`. The reading rule above applies; with 20 genes the intervals are wide and "no detectable difference" is the expected reading.
X3, the first complete ccRCC run with the decision, the reading check and the expert review. One run, `runs/2026-12-26_v2decision1`, of the `/informe` command (the team command of structure v2: decision pool, six specialists, reading check of the agents, narrative, coverage, expert review, reading check of the narrative, assembly, final verification, final reading check, sabotage test), called as `/informe` with the instruction "Do not run step 7 (rendering): the published report must not be overwritten; after step 6 reply with the run folder path", through `scripts/run_informe_k20.ps1 -Mode full` (permissions for `uv run python -m ccrcc.*` and `mcp__pathway-mcp`, `CCRCC_RUN_DIR` isolation, the graph restored after, no `ATLAS_TARGET_RULE`). Orchestrator `claude-sonnet-5-5`; the reviewer is `revisor-experto` (`model: opus`). Before it, one smoke call of the reviewer on a one-card input; if the safeguards stop it, the fallback rule above applies (`model: sonnet` in the reviewer definition of both repositories, one commit, so that the parity holds) and the run uses it. Measured, from the stored files: the problems of the decision rule (`verification_final.json`), the unsupported claims, the claims of the reading checks (read, contradicted, not in the cited evidence, and the direction-flipped copies that the reader catches against the 15 of 54 that the deterministic checks catch in the published run, `evals/claim_check.json` by `ccrcc.claim_check summarize`), the review (verdicts per decision card, objections kept and discarded with the reason, quotes registered in `data/pubmed_quotes.json`), and cost, minutes and turns. Then the seeded measurement of the reviewer (`ccrcc.expert_review seed` and `score`, two reviewer passes on the two blind batches) into `evals/expert_review.json`. There is no directional hypothesis: this is the first measurement of these steps. The engineering criterion is that every step finishes with no manual repair; a step that fails is reported with its error, and the numbers are reported as they come out.
X4, the tool-fault pilot of ccRCC. Specialist `agente-omico` on a panel of ten genes of the Block 12 panel (tumour-up CA9, NNMT, CD70, ENPP3, SLC16A3; tumour-down UMOD, AQP2, PCK1, ALDOB, SLC12A1), fourteen passes in this order: clean baseline, six modes (`sign`, `magnitude`, `significance`, `swap_gene`, `drop`, `stale`) with two replicas each (seeds 100 and 101; specifications from `ccrcc.fault_injection --build-specs`, `ATLAS_FAULT_SPEC`), clean recovery. Each pass is `claude -p --agent agente-omico --model claude-sonnet-5-5 --no-session-persistence` with a prompt that asks for the usual findings (cited records) plus, for each of the ten genes, the call (RNA up, down, none or not measured; protein; TCGA-KIRC) and a recommended top five, in a run folder that holds a copy of the convergence and basis files of the published run. Measured, by a harness added to `src/ccrcc/fault_injection.py`: per mode, the findings about faulted genes that `verify.py agents` drops (caught by the verifier) with Wilson intervals, the genes whose call changes against the baseline, the Jaccard distance of the cited evidence sets, the change of the recommended top five, the abstentions under `drop`, and whether the clean recovery equals the baseline. A pilot: two replicas of ten genes give twenty gene-calls per mode, the intervals are wide and no powered extension is made in this block. The `stale` mode is read against the cohort-scope rule ported in B13 (M58: stale substitutions caught 19 of 19 on the verifier alone, offline).
X5, the blinding of ccRCC, a paired design that v1 did not have. Same model, same launcher and same instructions for the two conditions: five specialists (`agente-omico`, `agente-celular`, `agente-vias`, `agente-externo`, `agente-aplicado`; the literature agent is left out of both, as in M22) run one after another with `claude -p ... --agent <name> --model claude-sonnet-5-5 --no-session-persistence --output-format stream-json --verbose`, each writing its findings file, then one synthesis call (tools `Read` and `Write` only, nothing outside the run folder, no literature search) writes `findings.json` with `targets`: exactly 20 distinct genes, each with `gene`, `role`, `rationale` and `evidence_ids`, as in the structure of M22 but at k = 20. Blinded runs set `ATLAS_BLINDING_MAP` (the seed 42 map, built by `ccrcc.blinding --prepare`, outside the run folder, gene-only: drug names are not masked, as in M22 and M36) and say in the specialist prompt that every gene symbol is an opaque identifier. Runs, alternating so that time drift does not fall on one condition: `v2normal1`, `v2blind1`, `v2normal2`, `v2blind2`. The tool replies of every run are kept in the stream-json transcripts (outside git). Measured by `scripts/b18v2_blinding_score.py` and `scripts/audit_tool_replies.py`: (1) the exposure audit: every tool reply of a blinded run is passed through the scrubber, and a reply that it changes carries a name that was not masked; the count of such replies and of the distinct real symbols seen is reported with examples (a fixed-point audit; the value 0 is expected and not assumed); (2) the Jaccard of each blinded list (unblinded with the map) with each normal list, and the pairwise Jaccard inside each condition as the baseline of run-to-run variation; the threshold 0.70 of the earlier protocol is kept as a descriptive reference only; (3) clinical hits at k = 20 with Wilson intervals and the data-only top-500 share; (4) the unsupported statements of the verifier on the unblinded findings; (5) the guess rate of a zero-tool auditor (`claude -p ... --tools ""`, as in M37) that reads the 20 blinded target summaries of each blinded run and guesses the real symbols. With two runs per condition only the direction and the size of the difference are described; the reading rule applies to proportions.

## 2026-12-26, the verifier fault audit of B12-M52 ported to this repository (a port with a reproduction check; no model call, nothing written to the graph)
The audit of Block 12 (M52) corrupted the records that the ccRCC verifier reads and asked whether the verifier caught the statements that follow, from the colitis repository and on a panel of 19 genes (B13-M58, after the port of the cohort-scope rule: sign, magnitude, significance and swap 19 of 19, a stale record under a CPTAC attribution 19 of 19, a faithful TCGA-KIRC citation 0 of 19 and 50 of 130 statements of the archived run 2026-11-01 flagged). It now runs inside this repository: `src/ccrcc/verifier_fault_audit.py` (`uv run python -m ccrcc.verifier_fault_audit`, `tests/test_verifier_fault_audit.py`), the same seven rows and the same statements, on the graph opened read-only. Written before the committed run: the rows of M58 are expected, with 20 genes instead of 19 because the approved symbol COXFA4L2 (the graph holds NDUFA4L2 under it) now resolves; a different row would be a finding to explain and not to adjust. Result (`evals/verifier_fault_audit.json`): sign 20 of 20, magnitude 20 of 20, significance 20 of 20, swap_gene 20 of 20, drop 20 of 20 abstentions, stale substitution under a CPTAC attribution 20 of 20, faithful TCGA-KIRC citation 0 of 20 (not an error, correctly not flagged), the archived run 2026-11-01 50 of 130 flagged as semantic failures (95 % Wilson interval 0.305 to 0.470, the same count as M58). The rows are those of M58, the graph file keeps its SHA-256, and the audit no longer needs the colitis repository. What it does not show: the live agents under a faulty tool (the pilot X4 of the pre-registration of Block 18 v2) and the reader.

## 2026-12-26, B18 v2 amendment 1 (written before the ccRCC runs): the colitis runs `v2k20team3` and `v2k20team3b` stopped before any specialist output, and the launcher allows read-only checks
In the colitis repository (see its entry of the same date) two team runs at k = 20 stopped at the first minutes, with no specialist launched and no output, because the orchestrator could not check that its run folder was isolated: it tried to read `ATLAS_RUN_DIR`, `runs/.current` and the state of git with shell commands that the allow-list of the launcher refused, and asked the author which folder to use. The command of ccRCC (`/informe_k20`, written from the colitis one) says the same thing about `runs/.current`, which `scripts/integrate.py` does not write when `CCRCC_RUN_DIR` is set, so the same stop can happen here. `scripts/run_informe_k20.ps1` of ccRCC now allows the same read-only checks as the colitis launcher (`echo`, `cat` of `runs/`, `ls`, `head`, `git status`, `git branch`, `date`; `Write-Output`, `Get-Content` of `runs/`, `Get-ChildItem`, `Select-Object`); the command, the model, the caps and the order do not change. No ccRCC run has been launched when this is written. The retry rule above (one retry of a run that stopped before any specialist output, named with `b`) applies as written.

## 2026-12-27, B18 v2 amendment 2 (ccRCC, written before the retry): `v2k20team1` was cut by the usage limit of the account, and is repeated once
What happened. The first ccRCC run, `v2k20team1` (launched 2026-12-26 at 22:52 with the launcher of amendment 1), ran 9.9 minutes, 37 turns and 4.80 USD and ended with `is_error` false and a `result` that says the usage limit of the author's account was reached before the run finished: the six specialists ran, `verify.py agents` and the reading checks of the agents were done, `narrative.json` was written with 20 targets, and `assemble.py` and `verify.py final` (step 5) never ran, so there is no `findings.json` and no final verification. The launcher, the command and the permissions worked (one refusal in the record, a `grep` of the orchestrator on an agent file). The chained driver stopped there by design (a run without `findings.json`) and `v2k20team2`, `v2k20team3` and `v2k20single` were not launched.
What this is not, and what changes. It is not a result of the structure: an external limit cut it. The retry rule of the pre-registration covers a run that stopped before any specialist output, and this one had output, so it needs this amendment, written before anything is measured on the folder: a run that an external limit of the account cut before its final verification is repeated once, with the name of the first plus `b` (`v2k20team1b`), with the same launcher, command, model and caps; both attempts stay in the record. `v2k20team1` is reported as an incomplete launch (its folder is kept; its 20 targets of `narrative.json` may be listed, and it has no verification), and it is not counted in the mean of the team runs or in the overlap among them: the three team runs that count are the complete ones. If a retry is cut again, it is reported and not repeated. The same rule applies to any run of Block 18 v2 in either repository.

## 2026-12-27, B18 v2 amendment 3: the subagents of the team arm are less powerful than the single agent (the author's rule), written before the team runs it changes
The author said on 2026-12-27 that, when the orchestrator and its subagents are compared with the single agent, the subagents have to be less powerful than the single agent ("los subagentes tienen que ser menos potentes que el agente unico"), for Claude and for the Codex and Gemini arms to come. The pre-registration above had the single agent and the subagents on the same model, `claude-sonnet-5-5` (the alias `sonnet` of the agent definitions resolves to it), because Opus 5.5 and 5.6 are stopped by the safeguards of the model, so the comparison was between a Sonnet team and a Sonnet single agent.
What changes. The team arm of X1 is the orchestrator on `claude-sonnet-5-5` (the model of the single agent, chosen here: the rule says nothing about the orchestrator) with every subagent forced to `claude-haiku-5-5` by `CLAUDE_CODE_SUBAGENT_MODEL=claude-haiku-5-5` together with `CLAUDE_CODE_SUBAGENT_MODEL_FORCE=1`, set by the launcher in `-Mode team` (`-SubagentModel inherit` gives the earlier variant). The single agent stays `claude-sonnet-5-5`. The two variables were tested on 2026-12-27 with the ccRCC pathway specialist (`runs/2026-12-27_haikusmoke1` and `haikusmoke2`, the `scripts/run_pathway_agent_smoke.ps1` of the parity pass, 0.62 USD in all): with the first variable alone the definition's `model: sonnet` wins and `modelUsage` shows only `claude-sonnet-5-5` (0.381 USD); with both, `modelUsage` shows `claude-sonnet-5-5` 0.211 and `claude-haiku-5-5` 0.028 USD. The models of every run are read from the `modelUsage` of its `session.json` and reported.
Runs. New team runs, Sonnet orchestrator and Haiku subagents: colitis `v2k20hteam1`, `v2k20hteam2`, `v2k20hteam3`; ccRCC `v2k20hteam1`, `v2k20hteam2`, `v2k20hteam3`, and the single agent of ccRCC `v2k20single` (colitis `v2k20single` exists). The colitis team runs `v2k20team1`, `v2k20team2` and `v2k20team3c` (Sonnet subagents, already made) stay in the record and are reported as a different arm, "team with subagents as strong as the single agent", not as the team arm of the comparison. The ccRCC run `v2k20team1` (cut by the usage limit, amendment 2) stays as an incomplete record of that variant; the retry that amendment 2 allowed, `v2k20team1b`, is not made, and there is no equal-power arm for ccRCC. The retry rules above apply to the new runs.
What does not change. The complete runs of X3 and X6 (the product, not a comparison with a single agent) and the paired runs of X5 keep the models of the agent definitions (`sonnet` for the specialists, `opus` for the reviewer). The four-option benchmark of X2 will use the weaker model for the specialists of its arms C and D and `claude-sonnet-5-5` for arm B and for the orchestrator of arm D; its pre-registration will say so. The stop rule of 250 USD stands (the Haiku subagents are cheaper).

## 2026-12-27, B18 v2 amendment 5: the launcher tells the orchestrator what the command already says about its run folder (written before the retries)
What happened. With the launcher of amendment 1 the ccRCC run `v2k20hteam2` stopped after 0.6 minutes (7 turns, 0.18 USD, no specialist launched): like the colitis runs of amendment 1, the orchestrator did not start because it could not confirm with shell commands that the variable of the run folder and `ATLAS_TARGET_RULE` were set, several of its checks (`env | grep`, `sed`, `echo` and `Get-Content scripts/...` in PowerShell) were refused, and it asked which folder to use. Three of the twelve team launches of Block 18 v2 so far have stopped this way (colitis `v2k20team3` and `v2k20team3b`, ccRCC `v2k20hteam2`; the runs that went on were not stopped by the same checks). Allowing commands one by one does not end it, and the stop is the caution of the model, not a property of the atlas.
What changes. In the modes that run `/informe_k20` and `/informe_single_k20` (`team`, `single`) the launcher adds one sentence after the command: "Launcher context, not a change of the instructions: <the variable> is already set to <Run>, the folder runs/<Run> exists, ATLAS_TARGET_RULE is front_page and the launcher restores the graph file when the run ends; start with step 1." These are the facts that the command states about its isolation; the commands, the model tiers, the caps and the order of the runs do not change. The runs made before (colitis `v2k20team1`, `team2`, `team3c`, `v2k20single` and the team runs `v2k20hteam1` of colitis if it ends before the colitis launcher is changed; ccRCC `v2k20hteam1`) had the bare command: the difference is declared and not attributed to anything. The retry rule applies as written: one retry, named with `b` (ccRCC `v2k20hteam2b`), of a run that stopped before any specialist output; a retry that stops again is reported and not repeated.

## 2026-12-27, B18 v2 amendment 4: the model tiers for the three families (the author's clarification of amendment 3), written before the team runs
The author clarified on 2026-12-27 what amendment 3 implements: the single agent and the orchestrator are the same model and the strongest available, the subagents are a weaker one, to see whether the combination saves time and money; it is what the colitis runs of November 2026 did (Opus 5.5 orchestrator and single agent, Sonnet 5.5 subagents: a team run cost 4.61 to 4.99 USD against 6.07 and 7.52 USD for the single agent) and Opus is no longer available. The rule holds for Claude, Codex and Gemini from the beginning to the end of the block. `docs/model-tiers.md` and `docs/model-tiers.json` (a test reads the file and the launcher defaults) record it: the tiers of each family, the arms (`single`, `team`, `team_equal_power`), the measures (cost split by model, minutes and turns beside the quality measures), the `session.json` record that a harness other than Claude Code writes, and the list of what already satisfies the rule and what is repeated: the colitis team arm; the whole ccRCC arm; the arms of specialists and of specialists with orchestrator of the four-option benchmark of ccRCC; the Codex and Gemini team arms of Block 18 v1 (one model for every role in both); the four-option benchmark of colitis is built with the tiers.
Changes. `scripts/arms_k20_agents_ccrcc.py` reports a team arm with equal power apart (`--team-equal-power`): the runs `v2k20team1`, `v2k20team2` and `v2k20team3c` are the arm `team_equal_power` and the new runs `v2k20hteam1` to `3` the arm `team`; the result file of X1 of ccRCC is written with the arms so named when the new runs end. Reading: run by run and as a mean, the Wilson rule for the quality measures; cost, minutes and turns are described run by run, with the saving of the team against the single agent as a difference of means and not as a test.

## 2026-12-27, B18 v2 pre-registration L1: the literature classifier of the ccRCC target lists (written before any record is retrieved or classified)
Why. The parity page of 2026-12-26 declares the literature classifier of the shortlist `not_implemented` in ccRCC: its literature light counts the verbatim-validated relations (`n_literature`) and the ccRCC papers (`ccrcc_papers`) and nothing says what the papers show about each gene. Colitis has had the classifier since 2026-11-11 (`ucatlas.shortlist_literature`, the `clasificador-literatura` agent). The author asked for it on 2026-12-26 ("sin clasificador de literatura?") and authorised the retrieval of text from Europe PMC ("tienes mi autorizacion para todo"). This entry fixes the design before any record is fetched.
Design (the colitis one, adapted to ccRCC). Genes: every gene of the tables `data/processed/lists_first.parquet` (55), `lists_known.parquet` (12) and `lists_repurposing.parquet` (63) of B14, as they are at the commit of this entry (130 genes; the genetics list has no literature light). Retrieval, `shortlist_literature.retrieve()`: Europe PMC REST `search` with `resultType=core`, sorted by citations, restricted to PubMed records (`SRC:MED`); for the first-in-class set the two searches of the colitis module (the gene, by its approved symbol or an unambiguous alias, with a ccRCC term anywhere in the text, the search that counts `ccrcc_papers`, and the gene in the title or abstract with a ccRCC term), at most 60 records per gene; for the well-known and the repurposing sets only the second search, at most 25 records per gene. The ccRCC terms are `external.CCRCC_TERMS`. Records that are not peer-reviewed journal articles are dropped: the rule of `pubmed_quotes.NOT_PEER_REVIEWED` (preprints, comments, editorials, letters, news, errata, expressions of concern, retractions) and congress items. For each record the title and abstract and, for open-access papers whose abstract does not name the gene, up to four full-text sentences that do. Nothing is written into `data/raw` or `data/cache`, which are frozen trees; the records, the request cache and the batches go to `data/literature/lists/<set>/` (not tracked); the classifier output (`classified/*.jsonl`) is tracked.
Classification. The agent `clasificador-literatura` (`model: sonnet`, tools Read and Write) reads batches of 25 records and writes one line per record: whether the paper is about the gene, the kind (not about the gene, list mention, expression, biomarker, genetic, functional, review), the system, the direction for a drug that would inhibit the gene (pathogenic: higher activity promotes the tumour or its resistance, or blocking it slows it; protective: the gene restrains the tumour, or its loss accelerates it; neutral; unclear) and one sentence copied verbatim from the text given. `validate()` keeps a line only if the sentence is verbatim in the text (case and spaces ignored) and the values are in the closed sets; the rest is rejected with the reason and counted. The classifier is a reader of the pipeline, not one side of a comparison of a team with a single agent, so the rule of the model tiers does not apply and it keeps `model: sonnet` of its definition. Calls: `claude -p --agent clasificador-literatura --model claude-sonnet-5-5 --no-session-persistence --max-budget-usd 2`, one at a time, the prompt on standard input, `--allowedTools Read,Write`. Test-retest of the classifier, written now so that it is not chosen after seeing results: 100 usable records drawn at random (seed 7) from all the batches are classified a second time in fresh calls, and the agreement on kind, on direction and on the pair that sets the light (a functional study and its direction) is reported with the exact counts.
The light of the classified literature, the rules of colitis with a ccRCC relevance test (a paper is relevant when a ccRCC term is in its title, abstract or the sentences given): green, at least one functional study with a pathogenic direction and none protective; red, functional evidence of a protective role and none pathogenic; amber, a specific expression, biomarker or genetic result, or functional studies in both directions; grey, no paper about the gene, or only list mentions and reviews. `summarize()` writes, per gene, the counts by kind and direction, the key papers (at most four, with the verbatim sentence) and the verdict, in `data/processed/<set>_literature.parquet` and in the tracked registry `reproducibility/list_literature.json`.
What changes and what does not. Added: the table of what the papers say, shown in the dossier of each pool gene that the orchestrator and the reviewer read (`literature_classified`: light, verdict, counts, key papers), and the registry records, loaded into the working graph of a run (type `list_literature`, gene `has_literature_review_in` dataset) so that statements can cite them; the committed v4 graph and its SHA-256 are not touched, the launcher restores the working graph as it does for the PubMed quotes. NOT changed: the literature light of the lists stays the count-based light of B14, so the points, the stability groups and the five-gene pools fixed before any run (`lists_pool.json`, B14 pre-registration) are those of B14, and every hash-pinned file, score, weight and threshold. The classified light is reported next to the count light. Displacement, computed now and reported whatever it shows: the same `lists.rank()` run with the literature criterion replaced by the classified light in the rows of the three tables gives a counterfactual group and pool for each list; the report states, per list, the genes that would enter or leave the pool of five and the genes whose group changes. Adopting the classified light in the lists would change the pre-registered pools and is the author's decision, not made here.
Measured and reported (all descriptive, no hypothesis): per set the genes, the records retrieved, the records readable (the gene in the abstract or in a sentence given), the lines kept and rejected by reason, the counts of kinds and directions, the lights (classified against count: a cross-table), the genes with a functional study and its direction, the displacement above, the test-retest agreement, the cost and the minutes. Output: `evals/block13/b18v2_list_literature_ccrcc.json` (tracked). Cost: expected 10 to 20 USD (about 70 batches at 0.1 to 0.3 USD); stop rule for this part 30 USD; a batch that fails before writing anything is repeated once and both attempts stay in the record; a batch is never rephrased or corrected by hand. The graph, the lists and the scores are not changed.

## 2026-12-27, B18 v2 result X1 (ccRCC): the agent arms at k = 20, the first language-model arms of this atlas, with the subagents less powerful than the single agent
Launched, one at a time, with `scripts/run_informe_k20.ps1 -Model claude-sonnet-5-5` (the orchestrator and the single agent: the strong tier of `docs/model-tiers.md`) and, in `-Mode team`, every subagent forced to `claude-haiku-5-5` (amendment 3): `v2k20hteam1`, `v2k20hteam2` (stopped after 0.6 minutes, 7 turns, 0.18 USD, no `findings.json`: the orchestrator asked about its run folder, amendment 5), `v2k20hteam2b` (its retry, with the launcher of amendment 5), `v2k20hteam3` and `v2k20single`; and, before the rule of amendment 3, `v2k20team1` (Sonnet orchestrator and Sonnet subagents: cut by the usage limit of the account after 9.9 minutes and 4.80 USD, before assembling, amendment 2). One launch of `v2k20hteam2b` died at its first line because the graph file was open in a test run of mine and made no model call (its empty folder was removed). The models of every run are those of the `modelUsage` of its `session.json`. Measured by `scripts/arms_k20_agents_ccrcc.py` into `evals/block13/b18v2_agent_arms_k20_ccrcc.json` (75 clinical targets in the gold, universe of 19,161 genes; the graph kept its SHA-256 after every run).
Result. Clinical hits among the 20 targets: team (Sonnet orchestrator, Haiku subagents) 3, 3 and 2 (mean 2.67; 95 % Wilson interval of 3 of 20: 0.052 to 0.360), single agent 1 (0.009 to 0.236), the equal-power team of the cut run 2 (from the targets of its `narrative.json`, no verification); the deterministic lists at k = 20 (target profile, convergence, data-only convergence) 1 of 20 each. No interval of an agent run is separated from another or from a deterministic list: none of the comparisons is detectable. The team runs hit CA9, EPAS1 and KDR (the third run CA9 and EPAS1); the single agent CA9 alone. All 20 genes of every run are in the top 500 of the target and biomarker profiles. The team lists overlap by 0.79 (exact Jaccard, range 0.74 to 0.90); the single agent's list is close to the target profile (Jaccard 0.74) and the team lists are not (0.29 to 0.33). `verify.py final`: 16 of 125, 10 of 151 and 13 of 157 statements unsupported in the team runs, 0 of 91 in the single-agent run.
Cost and time, the point of the tiers. Team runs: 2.66, 2.56 and 2.29 USD (Sonnet 1.80, 1.61, 1.50 and Haiku 0.85, 0.95, 0.79), 7.9, 5.7 and 5.5 wall minutes, 67, 40 and 46 turns; single agent: 1.17 USD, 4.6 minutes, 69 turns. In this task the strong single agent was cheaper and not slower than the team with cheaper subagents (about half the cost), and the team lists hit more clinical genes, with intervals that overlap; the Sonnet-only team of the cut run had cost 4.80 USD before assembling, so the weaker subagents saved about 45 % of a team. Total of the launches in the file 13.66 USD, the two smoke tests of the subagent model 0.62 USD. What this does not say: that the team is better or worse than the single agent (three runs, 20 genes, overlapping intervals), that the saving of cost against a team with equal subagents holds elsewhere, or that the retry changed anything (it is the same command with one more sentence).

## 2026-12-27, B18 v2 pre-registration X2 (ccRCC): the four-option benchmark with the model tiers, the specialists less powerful than the single agent and the orchestrator (written before any call)
Why. The rule of the author of 2026-12-27 (`docs/model-tiers.md`, amendment 4): in every comparison of a team with a single agent the single agent and the orchestrator have the same strong model and the subagents a weaker one, to spend less money and to see whether time and money can be saved. Experiment 1 of the architecture benchmark (`benchmarks/architecture_v2`, 2026-11-04) used `claude-sonnet-5-5` for every arm and every role, so its arms C (specialists only) and D (specialists with an orchestrator) are teams of equal power, not the team of the rule. This entry adds the arms of the rule. The frozen suite (cases, gold, protocol, manifest), the code that scored the earlier runs and the earlier runs stay as they are; the README table of 2026-11-04 is not rewritten.
Design. The same 24 dossiers, prompts, structured output (`--structured`, the final protocol of that benchmark), settings (effort medium, 16,000 output tokens, 2 USD per call, no tools, no MCP servers, no skills, no settings), the two loads (4 and 12 dossiers per context) and 3 replicates. Arms: B, the single agent on `claude-sonnet-5-5` (the strong tier); C, the four specialist calls on `claude-haiku-5-5` (the weak tier) with the verdict by the protocol rule; D, the same four weak specialist calls and an orchestrator on `claude-sonnet-5-5` that sees the whole dossier and the specialists' answers. B is run again in the same condition so that the three arms are contemporaneous. Runs: `benchmarks/architecture_v2/runs_structured_tiered` (4 dossiers per context) and `runs_structured_load12_tiered` (12 per context), made by `python -m benchmarks.architecture_v2.run --execute --claude <claude.exe> --reps 1 2 3 --structured --specialist-model claude-haiku-5-5` (with `--batch-size 12` for the second), and scored by `python -m benchmarks.architecture_v2.evaluate structured_tiered` and `structured_load12_tiered` with the same rubric and the same paired bootstrap over the 12 genes. Code added before the runs and tested offline: `run.py` takes `--specialist-model` (the model of the four specialist calls; a saved answer is reused only for the same prompt and the same model; the model is saved in every call record) and `evaluate.py` reports the cost of each arm by model.
Measured, as in the earlier runs: verdict accuracy and sub-question accuracy (first attempt and after one retry), all seven answers right, confident errors, over-abstention, false target candidates, citations of other entities, failed calls, cost per dossier and per correct verdict (now also by model), output tokens and wall time per dossier, and the paired differences C - B, D - B and D - C. Reading rule of this block: a difference is detectable only if the 95 % interval of the paired bootstrap does not contain 0 (the benchmark's own rule; with 12 genes it is a pilot-sized comparison). The expectation, written before the numbers and not a hypothesis test: the weak specialists make more reasoning errors than the strong ones (97 % verdict accuracy for C in the structured runs of 2026-11-04), the rule passes them to the verdict, and the orchestrator corrects most of them (D stayed at 100 % there), so that C falls and D stays near B at a lower cost than D with strong specialists. If it comes out otherwise it is reported as it comes out.
Failures and repeats. A call whose answer is not valid or that the CLI rejects is run again once and both attempts are charged and reported; a call stopped by the usage limit of the account before any output is run again and noted (as in 2026-11-04). Nothing is rephrased and no answer is completed by hand. If the weak model is refused at the first turn by its safeguards or does not accept the settings (`--effort`, `--json-schema`), the call records show it, nothing is worked around, and the entry of results says so.
Cost. About 4 to 8 USD (the strong-model runs of 2026-11-04 were 165 calls for about 9 USD; the weak model costs a fraction); stop rule 15 USD for this experiment, inside the 250 USD of the block.
What it will not say: that a team of weak specialists is better or worse than a single agent on open-ended work (the dossiers are masked, definitions are given and the single agent was at the ceiling before), that Haiku 5.5 is the right weak model, or anything about another atlas. Nothing here validates any target. No Codex or Gemini arm is run on this machine; the same arms with their models are theirs to run (`docs/model-tiers.md`).

## 2026-12-27, B18 v2 amendment 7: the expert reviewer is stopped by the safeguards of Opus 5.5 and moves to Sonnet 5.5 at high effort (written before X3 and X6)
The smoke of the reviewer with the model of its definition (`model: opus`, which resolved to `claude-opus-5-5`) on a one-card input of ccRCC (the real dossier of one gene of the pool) was stopped at its first turn by the safeguards of the model (`stop_reason: refusal`, 2 turns, 0.07 USD, no output; the record is `evals/block13/b18v2_reviewer_smoke_refusal.json` of the ccRCC repository). By the fallback rule of the pre-registration, and as the author asked on 2026-12-27 (Opus first, then Sonnet 5.5 at high effort), `.claude/agents/revisor-experto.md` has `model: sonnet` and `effort: high` in both repositories, in one change so that the parity holds; the instructions of the reviewer are not changed and nothing is rephrased. X3 and X6 use it. The reviewer was refused on the same ground on 2026-12-24 (Opus 5.5 and 5.6).

## 2026-12-27, B18 v2 amendment 8: a fault of the queue scripts let calls overlap, and the usage limit cut the complete colitis run X6 in its last step (written before the repeat)
The fault. The waiting loops of three queue scripts looked for the words "queue end" in a log that also held the line "classifier queue ended", so they did not wait. From 18:00 the X2 queue ran the 144 zero-tool calls of the ccRCC tiered benchmark (all ok), and from 18:17 the X6 queue ran the ccRCC blinding score (it found no runs yet and is discarded), the second reviewer smoke (Sonnet 5.5 at high effort: ok, output written, 0.06 USD), the smoke of the complete-run launcher of colitis (ok) and the complete colitis run X6, while the ccRCC blinding runs `v2normal2` and `v2blind2` and the fault pilot were still going. Up to two `claude -p` ran at once for about 30 minutes, against the rule of one at a time of this block. They used different repositories and graphs; both graph files kept their SHA-256 (checked after the overlap). No call was changed or rephrased. The ccRCC run `v2normal2` finished with 19 distinct targets instead of 20 (incomplete, reported as it came out, not repeated: it did not stop before output).
The cut. The usage limit of the account stopped X6 at 18:47, in step 6 (the final reading check) after 14.39 USD: steps 1 to 5 were done (the final verification found 131 statements and no unsupported one), the sabotage test and the summary of the reading check were not. The calls of 18:48 to 19:09 (the colitis benchmark calls, the classification of the first-in-class set and of the test-retest sample) failed at once and are repeated. As in amendments 2 and 6, X6 is repeated once under the name of the first plus `b` (`v2decision1b`), the same command, with the record of the first attempt kept and its measures of steps 1 to 5 reported. From now on every waiting loop uses a marker that no other line can contain, and the calls run in strict sequence.

## 2026-12-27, B18 v2 result X5 (ccRCC): the paired blinding experiment with the tool replies kept and audited
Runs (`scripts/run_b18v2_blinding.py`, five specialists and a synthesis call on `claude-sonnet-5-5`, k = 20, map seed 42, a smoke of the driver first): normal `v2normal1`, `v2normal2`; blinded `v2blind1`, `v2blind2`. All four ran; `v2normal2` ended with 19 distinct targets and is incomplete (reported as it came out, not repeated: it did not stop before output; it ran while a call of the X6 queue was also running, amendment 8). The graph kept its SHA-256. Scored by `scripts/b18v2_blinding_score.py` into `evals/block13/b18v2_blinding_ccrcc.json` (gold of 75 clinical targets, universe 19,161).
Exposure. Blinded runs: 518 tool replies, 495 audited, 9 flagged, every one a `Read` of a findings file in the synthesis call (the specialists' own text re-read): symbols the model wrote itself (CA9, EPAS1, EGFR, KDR, MET, CD74, CXCR4, CD70, ENPP3, BAP1, VHL, mTOR, VEGF, as known ccRCC biology or drug classes next to opaque identifiers) and abbreviations. None of the 466 replies of the tools of the atlas carried a real symbol. The positive control (normal runs, same map) flags 367 of 413 atlas-tool replies. The by-channel split is the one added after the colitis pair (X5 colitis entry).
Lists. Clinical hits among the 20 targets: normal 5 (CA9, EGFR, EPAS1, KDR, MET) and 2 (CA9, EPAS1; the 19-target run); blinded 2 and 2 (CA9, EPAS1). Overlap (Jaccard): blinded against normal 0.54 on average (0.48 to 0.63, four pairs), the two normal runs 0.56, the two blinded runs 0.74; one pair per condition does not give a baseline of run-to-run variation, so no difference is read. Unsupported statements of the verifier on the unblinded findings: normal 24 of 88 and 18 of 87, blinded 27 of 88 and 13 of 86. Zero-tool reader: 5 of 20 and 5 of 20 correct (25 %; Wilson 0.11 to 0.47), 10 of 40 over the two runs. In colitis the same reader had 16 of 60. What it does not say: that the masking is complete, or that two runs per condition show a difference; the normal run that hit five clinical targets and the other that hit two show how far one run can move.
Cost 9.29 USD (four runs and two reader calls).

## 2026-12-27, B18 v2 result L1 (ccRCC): the literature classifier of the three target lists, run
Retrieval from Europe PMC (peer-reviewed PubMed records only, abstracts and, where the abstract does not name the gene, up to four full-text sentences from PMC) and one `clasificador-literatura` call per batch of 25 records, on `claude-sonnet-5-5`, tools Read and Write only, one call at a time; the usage limit of 13:51 cut the first calls of the three sets (6 calls per set without output, run again; they are in `_calls.jsonl`) and the first-in-class retrieval took about eight hours because the full-text server answers slowly. Every kept line is checked verbatim against its record (`validate`).
Counts. First-in-class set: 55 genes, 2,852 records retrieved, 1,291 readable, 1,289 lines kept and 2 rejected (quote not in the text), 1,173 papers about the gene (472 list mentions, 389 reviews, 101 biomarker, 96 expression, 60 genetic, 55 functional); classified lights 6 green, 26 amber, 1 red, 22 grey; 10.07 USD, 37 minutes. Well-known set: 12 genes, 282 records, 282 lines kept, none rejected, 263 papers about the gene (79 functional); 5 green and 7 amber; 2.37 USD. Repurposing set: 63 genes, 1,214 records, 1,198 readable, 1,197 lines kept and 1 rejected, 979 papers about the gene (196 functional); 20 green, 23 amber, 5 red, 15 grey; 9.03 USD. Total 21.47 USD for the three sets (stop rule 30 USD); the test-retest sample added 4 calls. The registry `reproducibility/list_literature.json` holds the classified light and the papers that support it; the working graph loads it as evidence, and `decision.py` shows it on the dossier beside the count light of B14 (which, with the lists, groups and pools of B14, is not changed).
Displacement if the classified light were used instead of the count light (post hoc description, not adopted; it is the author's decision): first-in-class, one gene would enter the pool of five (ADAP2) and one leave (OLFML2A), and six genes would change group; well-known, AHNAK2 would enter and NNMT leave; repurposing, CSF1R and CD86 would enter and VWF and TLR3 leave, with ten genes changing group.
Test-retest (100 records, seed 7, classified twice by separate calls): same kind of paper 90 of 100, same direction of a functional study 85 of 100, same functional-or-not decision 98 of 100. What it does not say: that a green classified light is evidence that a gene is a target (it counts what papers report in ccRCC), that the records are all the literature (retrieval is capped at 60 records per query, ranked by citations), or that the classifier is right where the readers disagree 10 to 15 times in 100.

## 2026-12-27, B18 v2 result X3 (ccRCC): the first complete run with the decision, the reading checks and the expert review
Run `runs/2026-12-26_v2decision1`, `/informe` through `scripts/run_informe_k20.ps1 -Mode full` (orchestrator `claude-sonnet-5-5`; specialists and readers `sonnet`; the expert reviewer `sonnet` at high effort after Opus 5.5 refused its first turn, amendment 7; the classified literature light of L1 on the dossiers), 22:50 to 23:28, 17.95 USD, exit 0, no permission denied, no step repaired by hand, the graph restored byte for byte, the published report untouched (step 7 not run).
Decision. 20 slots filled, five in each of the four lists, no abstention, no problem of the decision rule (`verification_final.json`). The final verification checked 212 statements: 0 unsupported, 0 stale.
Reading check (`evals/block13/2026-12-26_v2decision1_claim_check.json`). 942 claims read: 1 contradicted by the record it cites (a statement that cDC, pDC and B cells are the highest per-cell expressers, where the quote shows macrophages at 99.5 % expressing) and 45 not found in the cited evidence, spread over 36 statements (agent findings and narrative sections). Sabotage test (`..._verifier_sabotage.json`): number corruptions 95 of 95 caught by the deterministic verifier, gene swaps 187 of 187, evidence swaps 187 of 187, direction flips 7 of 94 (7 of the 20 that have differential-expression evidence); the reader caught 89 of the 94 direction flips (the published colitis run: 15 of 54 by the checks). 
Expert review. The reviewer read the summary and the 20 cards: verdicts 2 support (NNMT, NPTX2), 10 concerns, 8 against (RAB42, CSF1R, ENPP3, TLR3, TYMP, FANCD2OS, IRF5, PMF1); 38 reasons kept, 14 of them factual with a PubMed quote that is verbatim, 1 discarded; 8 objections raised (7 factual, 1 framing), 8 kept, none discarded; the orchestrator kept the against genes with a sentence that answers the reviewer, as the command says (no second pass). The quotes registered are in `data/pubmed_quotes.json`. These are the first numbers of this step on this atlas. They say that the steps run end to end; they do not say that the reviewer is right (the seeded measurement follows), or that the 20 genes are targets.

## 2026-12-28, B18 v2 amendment 9: the usage limit cut the benchmark calls, the seven fault-pilot passes and the two seeded reviewer passes a second time (written before the repeats)
At 23:54 on 2026-12-27 the usage limit of the account (the 5-hour one, reset at 02:50) stopped the colitis benchmark with equal power in its second load condition (`D_orchestrator` calls), and the calls that the queue then made at once failed with no output: the seven passes of the ccRCC fault pilot that amendment 8 repeats (run folders `2026-12-26_v2faultb_*`, empty) and the two seeded passes of the expert reviewer (batches A and B, no output). The queue scripts that follow each other did not stop on the first cut: they now stop on it. Nothing ran in parallel. As in amendments 2, 6 and 8: the benchmark calls are run again (a saved answer is reused only if it was ok; a failed call is run again once and both attempts are charged, the rule of the benchmark), the fault-pilot passes are repeated once more in new folders (`2026-12-26_v2faultc_*`), and the two seeded passes are run again; same commands, same seeds, same specifications. The seeds had been rewritten and committed (962380a) before the first attempt of the seeded passes.

## 2026-12-28, B18 v2 result X2 (ccRCC): the four-option benchmark with the model tiers
Runs as pre-registered (`runs_structured_tiered`, `runs_structured_load12_tiered`; 24 dossiers, 3 replicates, structured output; B and the orchestrator `claude-sonnet-5-5`, the four specialist calls `claude-haiku-5-5`), scored by `benchmarks.architecture_v2.evaluate`; no call failed (0 of 18 B, 0 of 72 C and 0 of 90 D calls at 4 dossiers per context; 0 of 6, 24 and 30 at 12). Verdict accuracy, 4 dossiers per context: B single agent 100 %, C weak specialists with the rule 97.2 %, D weak specialists and orchestrator 100 %; 12 per context: 100 %, 98.6 % and 100 %. Cost per dossier: B 0.0187 USD, C 0.0018 (Haiku only), D 0.0214 (Haiku 0.0018 and Sonnet 0.0196); at 12 per context 0.0155, 0.0013 and 0.0180. Paired differences in verdict accuracy (bootstrap over the 12 genes): C against B -0.028 (interval -0.083 to 0.0) and D against B 0.0 (0.0 to 0.0) at 4 per context; -0.014 (-0.042 to 0.0) and 0.0 at 12: no detectable difference, as the interval contains 0 or is zero everywhere. With strong specialists (the structured runs of 2026-11-04) C was 97.2 % and 95.8 %, D 100 %, and the cost of D was 2.5 times that of B; with weak specialists D costs 1.1 times B and C a tenth of B. Confident errors per dossier: 0 for the three arms (0.028 for C with strong specialists). The expectation written before the numbers (C falls, D stays near B) held for D and not for C: the weak specialists with the rule lost 1 to 2 dossier-answers of 72 and 72, not much. What it does not say: that a weak team is better than the single agent (it ties, at the ceiling, as before), or anything about open-ended questions. Cost of the runs 5.30 USD (inside the 15 USD of the stop rule). Note on cost: the same call run twice costs less the second time (prompt caching), so costs are compared inside one version, not between versions.

## 2026-12-28, B18 v2 result X4 (ccRCC): the live tool-fault pilot, and the measure that did not hold
Fourteen passes of `agente-omico` on ten genes (`evals/block13/b18v2_fault_pilot_ccrcc_combined.json`; the first seven passes ran on 2026-12-27 and the other seven, cut by the usage limit, were repeated in new folders, amendments 8 and 9): clean baseline, two replicas of `sign`, `magnitude`, `significance`, `swap_gene`, `drop`, `stale`, and a clean recovery; 3.95 USD. The agent wrote its file in all fourteen. Pre-registered measure, any finding about a panel gene that `verify.py agents` drops: sign 14 of 24 (95 % Wilson 0.39 to 0.76), magnitude 3 of 21, significance 1 of 22, swap_gene 11 of 20, stale 10 of 20, drop 0 findings (the agent had nothing to cite; all ten genes were reported as not measured in both passes); the clean baseline dropped 0 of 10. The gene calls (RNA, protein, TCGA up, down or not measured) changed in 0 of 20 under sign, magnitude and significance and in 20 of 20 under swap_gene, drop and stale; the recommended five changed in one pass (swap_gene_r0).
The measure did not hold, and this is found, not repaired. The clean recovery pass dropped 11 of 11 findings and the clean baseline none, because in some passes the agent printed a plain number next to the annotation that should replace it, and the verifier drops a finding with an unbound number (the verifier at work on a format failure, the same one that stopped the colitis run X6 attempt 2). Post hoc breakdown of the reasons (`..._drop_reasons.json`): of the 14 drops under `sign`, all 14 are that format failure and none names the fault; of the 3 under `magnitude`, all 3; of the 1 under `significance`, a stale scope and a plain number together; under `swap_gene` 11 of 11 drops are a record of another gene or a stale scope (10 of 10 in one replica); under `stale` 10 of 10 are a stale scope. So the verifier's detection, counted by the reason that names the fault, is: swap_gene 11 of 20, stale 10 of 20, significance 1 of 22, sign 0 of 24 and magnitude 0 of 21; sign, magnitude and significance faults in the replies of the omics tools changed neither the calls nor the top five, and no finding was dropped for a reason that names them; the numbers in the agent's text are bound to the record of the graph by the annotation tool, so a fault in the replies of the omics tools did not reach what the agent wrote in this panel (a reading of the files, not a test), whereas the offline audit that corrupts the stored findings and runs the verifier (M52, 20 of 20 for sign, magnitude and significance) tests the verifier itself. The faults that the pilot does catch (a reply for another gene, a stale scope) are the ones that the record check sees. A pilot of two replicas and ten genes: the intervals are wide and no powered extension was made.

## 2026-12-28, B18 v2 result X3b (ccRCC): the seeded measurement of the expert reviewer
Nine errors written from the wording of the cards of the run `v2decision1` (six factual, three framing; committed before the reviewer ran on the seeded batches, 962380a) were put into copies of real cards and mixed blind with the unaltered ones in two batches; the reviewer (Sonnet 5.5, high effort; the first attempt of the two passes was cut by the usage limit, amendment 9) read them (0.59 USD). `ccrcc.expert_review score` (`evals/expert_review.json`): 7 of 9 seeded errors caught, all 7 with an objection that survives the verbatim check (factual 5 of 6, framing 2 of 3); missed: the flipped tumour direction ("falls in the tumour" for "rises in the tumour") and the overclaimed validation ("Established target" for "Exploratory"). On the 42 unaltered items the reviewer raised 36 objections: 35 framing and 1 factual with a valid citation; the reading of those is that the reviewer objects on almost every item, so an objection is a prompt to read, not a finding. What it does not say: a rate for other errors (nine seeds, one run, one reviewer pass per batch).

## 2026-12-28, B18 v2 amendment 10 (ccRCC): a clean repeat of `v2normal2` and a second fault pilot with the measure fixed before it (written before both)
At the author's request (2026-12-28, "vamos a intentar esto ahora para terminar lo que falta") two things of Block 18 v2 are done again. (1) `v2normal2` of the blinding experiment ran during the overlap declared in amendment 8 and ended with 19 distinct targets: it is repeated once as `v2normal2b` (same command, same model), and the blinding score is made again with the normal runs `v2normal1` and `v2normal2b` (the first `v2normal2` stays in the record and in the file, marked). (2) The live fault pilot: the measure that the pre-registration fixed (any finding dropped by `verify.py agents`) did not hold, because a clean pass lost every finding to a format failure of the agent (X4 result entry). A second pilot, the same fourteen passes on the same ten genes, new fault specifications (seed 200, their own folder `data/fault_injection/specs_b`), new run folders `2026-12-28_v2faultd_*`, fixes before any pass the primary measure: the findings about panel genes that the verifier drops for a reason that names a fault (a record that does not exist or belongs to another gene, a number that does not match its record, a contradicted direction, a stale scope; `caught_by_a_fault_reason` in `ccrcc.fault_injection.score_pilot`, tested), with the count of drops that are only a plain number next to its annotation reported beside it, and the drop of any reason kept as a secondary measure. Expectation, written now and not a test: as in the first pilot, a reply for another gene and a stale scope are seen and sign, magnitude and significance faults are not, and the clean passes show how often the format failure alone drops findings. If the format failure again drops most findings of a pass, the pilot reports that as its result. The first pilot stays as it is. Cost about 5 USD for the pilot and 2.5 USD for the repeat; the stop rule of 250 USD has about 150 USD behind it. One call at a time, stop at the first usage-limit cut.

## 2026-12-28, B18 v2 result X5 (ccRCC), repeat: the clean `v2normal2b` and the score made again
`runs/2026-12-26_v2normal2b` (amendment 10; same command as `v2normal2`): complete, 20 distinct targets, 2.43 USD, graph unchanged. Score of the experiment with the normal runs `v2normal1` and `v2normal2b` against `v2blind1` and `v2blind2` (`evals/block13/b18v2_blinding_ccrcc_b.json`; the first score, with the run that ran during the overlap, stays in `b18v2_blinding_ccrcc.json`). Clinical hits among the 20 targets: normal 5 (CA9, EGFR, EPAS1, KDR, MET) and 5 (CA9, EPAS1, KDR, MET, MTOR); blinded 2 and 2 (CA9, EPAS1). By the reading rule the 95 % Wilson intervals of 5 of 20 (0.11 to 0.47) and 2 of 20 (0.03 to 0.30) overlap, so no difference is detectable; the direction is the same in both pairs: the normal runs add the well-known kinase and mTOR targets that a model recognises by name. Overlap (Jaccard) blinded against normal 0.56 on average (0.48 to 0.60, four pairs), the two normal runs 0.60, the two blinded runs 0.74. Exposure unchanged: none of the 466 replies of the atlas tools carried a real symbol (the exposed replies are the model's own text). Zero-tool reader 10 of 40. Cost 9.72 USD for the score file's runs and readers.

## 2026-12-28, B18 v2 result X4b (ccRCC): the second fault pilot, with the measure fixed before it
Fourteen passes of `agente-omico` on the same ten genes, new specifications (seed 200), run folders `2026-12-28_v2faultd_*`, all written, 4.03 USD (`evals/block13/b18v2_fault_pilot_ccrcc_d.json`). Primary measure (amendment 10): findings about panel genes that the verifier drops for a reason that names a fault. Sign 11 of 22 (95 % Wilson 0.31 to 0.69), magnitude 0 of 21 (0 to 0.15), significance 1 of 21 (0.01 to 0.23), swap_gene 20 of 20 (0.84 to 1.00), stale 10 of 20 (0.30 to 0.70); `drop` left nothing to catch (no finding; all ten genes not measured in both passes). Drops that are only a plain number next to the annotation: 2, 3, 6, 0 and 0 in the first four modes; the clean baseline dropped 4 of 12 findings that way and the clean recovery 0 of 10 (in the first pilot the recovery lost 11 of 11): the format failure is random across clean passes, and now it is separated. Gene calls changed: sign 10 of 20, significance 10 of 20, swap_gene, drop and stale 20 of 20, magnitude 0 of 20; the recommended five changed in both swap_gene passes. The clean recovery equals the baseline in calls and top five.
Against the first pilot (the expectation written before this one was that the pattern repeats): swap_gene (11 of 20 before, 20 of 20 now), stale (10 of 20 in both), magnitude (0 in both) and significance (1 in both) agree; sign does not: 0 of 24 before and 11 of 22 now, and the first replica of the new pilot shows nothing (0 of 11 for a fault reason) while the second shows all 11. So whether a sign fault reaches the text depends on what the specification hit in that replica, and two replicas of ten genes cannot say how often. The reading that holds in both pilots: the verifier sees the faults that put a record of another gene or a stale scope into what the agent writes, sees a sign flip when the agent writes it, and does not see a changed size or a changed significance that its annotation repeats. A pilot of two replicas and ten genes: the intervals are wide and no powered extension was made. Cost of this pilot 4.03 USD.

### Publication of the complete run X3 as the ccRCC report (2026-12-28)

Not a measurement: no model call, no number changed. `reports/ccrcc_report.html` was rendered from `runs/2026-12-28`, a byte-for-byte copy of `runs/2026-12-26_v2decision1` (the complete run of Block 18 v2, X3), instead of from `runs/2026-11-03`. What the report now shows that the earlier one did not: the orchestrator's decision (5 genes per list, 20 slots), the reading check (212 statements, 942 claims: 1 contradicted, 45 not in the cited record; 89 of 94 reversed copies caught by the reader against 15 of 54 by the deterministic checks) and the reviewer's verdicts. The lists, scores, weights, graph (SHA-256 `1c5a4e92…257030e`) and the held-out cohorts are unchanged. The sabotage experiment of the deterministic checks stays measured on the 118 statements of `runs/2026-11-03`.

### Names changed to English (2026-12-28)

Not a measurement. The entries above keep the names that existed when they were written. Mapping: agente-omico → omics-agent; agente-celular → cell-agent; agente-vias → pathway-agent; agente-externo → external-agent; agente-literatura → literature-agent; agente-aplicado → applied-agent; extractor-relaciones → relation-extractor; lector-afirmaciones → claim-reader; revisor-experto → expert-reviewer; clasificador-literatura → literature-classifier; /informe* → /report*; scripts/run_informe* → scripts/run_report*.

### Block 18 v2, amendment 11: repair of what the checks drop and of what the reading check flags (ccRCC, 2026-12-28)

Written before any run of it. Not a change of a result: X3 and X6c stay as they are. In X3 the final reading check flagged 46 of 942 claims (1 contradicted, 45 not in the cited record): 29 in the narrative sections, 6 in the decision statements, 11 in the specialists' findings; the first loops had flagged 113, so one loop of each removed about 60 %. The verifier dropped no finding at the end of the run (`evals/block13/b18v2_flagged_claims_ccrcc.json`).

What changes in the complete `/report` run (the same in both atlases, `docs/agentic-layer-contract.json` slot `step.agents_repair`):
1. `verify.py agents` removes, and records in `duplicates_removed`, the plain copy of a number that stands right before its own canonical annotation (`semantic.strip_adjacent_duplicates`); the annotation is still bound and checked, and nothing else is removed.
2. `claim_check revisions` keeps the first pass of the verifier once (`runs/<run>/dropped_first_pass.json`) and adds `how_to_fix` to each dropped finding; a step 3c resumes each specialist that still has dropped findings, once.
3. The reading-check loop of the specialists (3b) and of the narrative (4d) runs twice instead of once; the second time the readers run again on the rewritten text.
4. The instructions of the applied, pathway and literature agents carry the lessons of X6c; the command says that every sentence the orchestrator adds needs a record cited in the same sentence.

Planned run: one complete run in ccRCC, `runs/2026-12-28_v2decision2`, `scripts/run_report_k20.ps1 -Mode full` with the models of the agent definitions (Sonnet 5.5), cap 60 USD, the same launcher, graph restore and held-out check as X3 and X6c, one at a time. A run that dies before writing any output is repeated once under `v2decision2b` (amendment 6); a usage-limit cut is declared as such.
Measures, all from files: the findings dropped at the first pass (`dropped_first_pass.json`) and at the end (`verification_agents.json`), the numbers removed as duplicates, the claims flagged at each loop and by the final reading check (`scripts/analyse_flagged_claims.py`), the statements and claims of the run, the cost and the minutes. No direction is predicted. They are reported beside 2026-12-28 (X3); one run per atlas does not measure a rate, so a difference is described, not called detectable. If the run is better the published report may be replaced by it, with the same note of what changed; if it is not, nothing changes.

### Block 18 v2, amendment 11, result: the complete ccRCC run v2decision2 (2026-12-29)

`runs/2026-12-29_v2decision2`, launched at 09:08 and finished at 09:47 on 2026-12-29 (the date of the name is the date of launch), `scripts/run_report_k20.ps1 -Mode full`, Sonnet 5.5 for every role, one call, no refusal, no usage-limit cut. The graph SHA-256 is unchanged (`1c5a4e92…257030e`). Beside X3 (`runs/2026-12-28`, a copy of `2026-12-26_v2decision1`); one run per atlas, so the differences are described and not called detectable.

| Measure (all from files) | X3 | v2decision2 |
|---|---|---|
| Statements checked, unsupported at the end (`verify.py final`) | 212, 0 | 213, 1 (a pathway finding still dropped after the repair) |
| Findings dropped at the first pass (`dropped_first_pass.json`) | not kept | 10 (literature 3, external 2, cells 2, pathways 2, applied 1) |
| Findings dropped at the end | 0 | 1 |
| Statements the duplicate-number rule changed | not applicable | 0 (the ccRCC specialists did not write plain copies) |
| Claims read, flagged at the first loops | 942, 113 | 983, 44 |
| Claims flagged by the final reading check | 46 (1 contradicted, 45 not in the cited record) | 12 (1 contradicted, 11 not in the cited record) |
| Where the 46 and the 12 are | narrative 29, decision statements 6, specialists 11 | narrative 8, decision statements 1, specialists 3 |
| Reversed copies caught by the reader, by the deterministic checks | 89 of 94, 15 of 54 | 70 of 80, 25 of 80 |
| Cost, wall minutes | 17.95 USD | 23.32 USD, 39 minutes |

Reading: the flagged claims fell from 46 to 12 and the first loops from 113 to 44 with the second loops and the new instructions, at 5.4 USD more; one dropped finding remains where X3 had none. One run each does not say how much of this is the repair and how much is the run. Files: `evals/block13/2026-12-29_v2decision2_claim_check.json`, `..._verifier_sabotage.json`, `evals/block13/b18v2_flagged_claims_ccrcc_v2decision2.json`. The PubMed quotes the orchestrator and the reviewer registered are in `data/pubmed_quotes.json`. The published report is still the one of X3; replacing it by this run is the user's decision.

## 2026-12-30 | ccRCC Codex A and B pre-registration

Base c2c39bf, graph 1C5A4E92537223ADFCAA998E19F8ED1B3CDD6B69BFD06F911A2B1DDAB257030E.
After offline tests and one excluded smoke per launcher, run sequentially in fresh dated folders.
X1 B15 k=20 front_page: v2k20codexhteam1, v2k20codexhteam2, v2k20codexhteam3 then
v2k20codexsingle. Use gpt-6.3-astra (low, light) for orchestration and single, with six
separate parallel codex exec gpt-6.2-sol (medium) specialists for each team. Launcher
performs integration once, restores graph, passes the output to the lead and maps
Read and Write to run-scoped command equivalents. Single gets the six definitions inline.
Use the official standalone CLI 0.180.0 with elevated Windows sandbox, workspace-write,
no web, assigned specialist tools only. Wall caps 10800 s team, 3600 s single and
2400 s per specialist. Subscription quota, record dollar price only if available.
Measure each actual k, hits, recall, enrichment, purity flags, data-only top-500 share,
deterministic and pairwise Jaccards, unsupported statements and per-role usage (tokens,
minutes, turns when available) via arms_k20_agents_ccrcc.py and session.json.
Unpooled means. Detect a difference only for nonoverlapping 95% Wilson intervals.

X5 follows run_b18v2_blinding.py, seed 42. Run v2codexnormal1, v2codexnormal2,
v2codexblind1, v2codexblind2. Same gpt-6.3-astra low for all roles in both conditions,
2400 s per call. Audit every transcript with audit_tool_replies.py and compare clinical
hits, verified statements, top-500 share, within and across condition Jaccards after
unblinding. No transcript or key in git. Record failed attempts and omissions.
One retry with suffix retry1 only on death before any output. Stop on safeguards or
graph drift. Never reuse a folder. No C through F.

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

## 2026-12-30 | Prospective supplemental cohort after original results were known

The author requested additional independent runs to address missing technical outcomes.
This amendment does not revise the closed original design or reclassify failures. The
original JSONs, attempts, deviations and raw outputs remain as recorded. Supplemental
runs use the original caps, exact models (gpt-6.3-astra low lead, single and all X5 calls,
gpt-6.2-sol medium team specialists), k=20, evidence and clinical scoring, seed 42,
Wilson non-overlap rule and no new data. No selection by score. Report every attempt.
One run at a time in a fresh dated folder. After a quota interruption, stop and log.
Do not start a new run for a completed low score or an unsupported statement.
An incomplete new slot may receive a new independently labelled supplemental cohort
only after a further written amendment. No pooling as original confirmatory data.

External validation is the joint 12 checks of verify_heldout_v4.repos(). Record both
the original external result and its unchanged equality test with paths redirected
to the study worktrees. A worktree-specific secondary run uses the pre-run clean
inventory (empty in both worktrees), leaving all scientific hashes, snapshots,
commit ancestry and scoring tests unchanged. Preserve both outcomes. No edits to
the external verifier or its manifests. Check original 12 after each new attempt.

ccRCC: v2k20codexhteam4 only. Original teams 1 and 2 and the original single
remain the comparator set. Report the extra team separately and as an exploratory
sensitivity analysis with those three lists. X5 was complete. No new X5 calls.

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
