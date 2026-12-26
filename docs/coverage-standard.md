# Coverage standard of the ccRCC atlas

An atlas that leaves a layer out has to say why. A slot of the architecture (germline genetics, single-cell eQTL, microbiome, ...) is either **built** and verified
or **declared** in one of a few fixed states, with the audit that justifies it. Nothing is dropped silently, and nothing is built only to fill a matrix. This page
is the ccRCC side of the standard; the canonical two-atlas definition, with the matrix of both atlases and the worked examples, is
[`docs/coverage-standard.md` in the colitis repository](https://github.com/rsolerortuno/agentic-colitis-atlas/blob/main/docs/coverage-standard.md), and
`docs/universal-core-parity.md` here lists each slot of the two atlases side by side.

## The states

| Class | State | Meaning |
|---|---|---|
| terminal | `functional_real` | a real public dataset, ingested with a SHA-256 manifest, computed by deterministic code, loaded into `kg.sqlite` with `EV:` provenance and verified |
| terminal | `unavailable_data` | meaningful for this disease, audited live against public repositories with the date and the query logged, and confirmed absent |
| terminal | `blocked_permissions` | the data exist under controlled access and access was deliberately **not requested**, to keep the atlas reproducible from open data |
| terminal | `not_implemented` | the slot is valid and public data exist, and the atlas did not build it (the honest "did not build") |
| terminal | `not_applicable_construct` | public data exist, but the assay measures a different construct from the slot's question in this disease class |
| transient | `fixture_only` | a synthetic fixture used in unit tests or scaffolding before real data; absent from a released atlas |
| transient | `pending_review` | a candidate layer awaiting the author's sign-off; absent from a released atlas |

A released atlas has left the two transient states; their absence is what "released" means.

## What this atlas declares

`reproducibility/coverage_declarations.json` holds one record per declared slot, with its classification, the audit date, the statement and the reference. The
records are read through `ccrcc.graph.load_coverage_declarations()` and resolve by evidence id (`EV:coverage_declaration:...`) **without being written into
`kg.sqlite`**, whose hash is pinned (`tests/test_coverage_declarations.py`). The seven declarations:

| Slot | Label | State | Audit date | Statement (first sentence) |
|---|---|---|---|---|
| `germline_mr_somatic_target` | Germline Mendelian randomisation as the somatic therapeutic-target slot | `not_applicable_construct` | 2026-12-24 | The data exist: the ccRCC GWAS GCST90320058 (Purdue et al. 2024, PMID 38671320; 752,817 European-ancestry participants; GRCh38, GWAS-SSF) is downloadable without registration (HTTP 200 on 2026-12-24, MD5 ... |
| `kidney_cell_sceqtl` | Kidney cell-type single-cell eQTL | `unavailable_data` | 2026-12-24 | No kidney sc-eQTL exists in the sources checked on 2026-12-24. |
| `germline_etiology_plasma` | Germline aetiology slot: plasma pQTL against the ccRCC GWAS | `functional_real` | 2026-12-24 | Built. |
| `germline_etiology_kidney_tissue` | Germline aetiology slot: kidney-cortex eQTL, sQTL and tuQTL against the ccRCC GWAS | `functional_real` | 2026-12-24 | Built. |
| `germline_etiology_immune_cell` | Germline aetiology slot: circulating immune-cell single-cell eQTL against the ccRCC GWAS | `functional_real` | 2026-12-24 | Built. |
| `rcc_survival_progression_gwas` | Population-scale GWAS of ccRCC survival or progression | `unavailable_data` | 2026-12-24 | No population-scale GWAS of ccRCC survival or progression with public summary statistics was found on 2026-12-24. |
| `host_associated_microbiome` | Host-associated microbiome (gut or tumour; 16S rRNA or shotgun metagenomics) | `not_implemented` | 2026-12-24 | No microbiome layer was implemented in this atlas. |

The Block 13 audits (M59, M66, M69) made these declarations; the germline slots built on 2026-12-24 are described in `evals/history.md` and `evals/block13/m65_germline_ccrcc.json`.

## Adding or changing a declaration

1. Do the audit first: query the public repositories, log the date and the query, and keep the evidence (the study table, the HTTP status, the PubMed search).
2. Add the record to `reproducibility/coverage_declarations.json` with its slot, label, classification (one of the states above), audit date, statement and reference.
   The evidence id is `graph.evidence_id("coverage_declaration", "ccrcc", <slot>)`; the registry test checks it.
3. A `not_applicable_construct` statement says three things in order: the data exist, why the construct differs, and what fills the slot instead.
4. Regenerate the parity page (`uv run python scripts/agentic_parity.py --write`) when a declaration changes what `docs/universal-core-parity.md` shows.

## Not to be confused with the integration coverage of a run

`scripts/coverage.py <run>` (`src/ccrcc/coverage.py`, step 4b of `/informe`) is a different check: it lists the key findings of the specialists that the orchestrator's
narrative does not cite and the evidence types it never mentions, and writes `RUN/coverage.json`. It is advisory (the orchestrator integrates each item or says in
`limitations` why not) and says nothing about which layers the atlas has.
