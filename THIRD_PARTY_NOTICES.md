# Third-party materials and release boundaries

Review date: 2026-12-24. Scope: `reports/ccrcc_report.html`, `README.md`, `GUIDE.md`, `runs/`, and the packaged and cached data files of this repository. The maintainer (author) is
responsible for clearance and publication decisions. This inventory documents provenance and risks; it does not grant third-party rights.

## Licence of the original material

`LICENSE` holds the MIT licence of the code. The terms for the rest of the repository followed the MIT text in that same file until 2026-12-26; they are kept here without change, except that the last sentence points to the inventory below instead of to this file, so that GitHub recognises the MIT licence of the code.

The generated report (reports/), the documentation (docs/, README.md, evals/) and the agent outputs (runs/) are
licensed under Creative Commons Attribution 4.0 International (CC BY 4.0,
https://creativecommons.org/licenses/by/4.0/).

Third-party data used by the pipeline (GEO, Broad Single Cell Portal, Open Targets, GWAS Catalog, UK Biobank
Pharma Proteomics Project, GTEx, CEDAR, IBDverse, AlphaFold DB, PDBe-KB, Human Protein Atlas, PubTator3, Europe PMC,
STRING, UniProt) keeps the terms of its providers. Bundled JavaScript libraries keep their own licences (Plotly.js MIT,
Cytoscape.js MIT, 3Dmol.js BSD-3-Clause; see src/ccrcc/report_assets).

The CC BY grant covers only original material for which the author can grant those rights.
It excludes third-party images, verbatim article extracts, AlphaGenome Atlas scores and
direct AlphaGenome API outputs, including copies embedded in the HTML and run files.
The inventory below gives source-specific attribution and unresolved permissions.

## Master third-party inventory

| Resource | Where | Provider | Terms and redistribution measure |
|---|---|---|---|
| Public omics, proteomics, single-cell, spatial, GWAS, QTL, dependency, drug and database inputs: CPTAC ccRCC discovery and confirmatory cohorts, TCGA-KIRC, four GEO tumour-against-normal cohorts, Li 2022 and Zhang 2021 single cell, IMmotion150, CheckMate 025, Choueiri 2016, DepMap, PRISM, Human Protein Atlas, GTEx proteome, Open Targets 26.09, UKB-PPP, the Purdue 2024 GWAS (GCST90320058 and, for the second outcome of the plasma control, GCST90320057; the GWAS Catalog states CC0 for both), MGI, OmniPath, SURFY and CSPA, UniProt, ChEMBL, STRING | `GUIDE.md` section 3, `reproducibility/inputs.json`, `reproducibility/block13_inputs.json`, `reproducibility/inputs_v4.json`, `data/raw/manifest.json` (raw files are not in git) | the respective consortia, repositories and databases | Each provider's terms apply. Raw matrices are not redistributed; derived tables carry only the quantities that the report cites. Controlled-access tiers (IMmotion151, TCGA-KIRC controlled data) are not requested. |
| Microscope images of 4 Visium sections embedded in the tissue viewer of `reports/ccrcc_report.html` | `reports/ccrcc_report.html`, `data/processed/spatial_viewer.json` | Li et al. 2022 (10x Visium, 16 sections, 8 donors) | Depositor terms must be confirmed before reuse outside this repository; the images are excluded from the clean query package and from the CC BY grant. |
| Verbatim PubMed abstract excerpts: 81 literature-relation records and 2 provenance chunks shown in the evidence appendix (41 PMIDs linked); 198 literature-relation and 3 literature-review records in the graph | report evidence appendix, `data/literature/` | publishers and authors indexed in PubMed | Quoted for verification only; the publishers' terms apply and the sentences are excluded from the CC BY grant and from the clean query package. |
| Bundled browser JS libraries (`Plotly.js`, `Cytoscape.js`, `3Dmol.js`) | `src/ccrcc/report_assets/`, embedded in `reports/ccrcc_report.html` | Plotly, Cytoscape Consortium, 3Dmol authors | MIT (Plotly.js, Cytoscape.js) and BSD-3-Clause (3Dmol.js); the 3Dmol licence text is `src/ccrcc/report_assets/3Dmol-LICENSE.txt`. |

## Release boundaries

- **Code:** MIT (`LICENSE`, identical to the colitis atlas).
- **Original report text, documentation and structured outputs:** CC BY 4.0, as granted in the section "Licence of the original material" above, limited to material for which the author can grant those rights. It excludes the third-party images, the verbatim article extracts and the
  third-party data listed above.
- **Atlas query package:** `atlas install ccrcc` marks the package `redistributable=True` under the same terms; raw matrices, microscope images and verbatim abstract sentences are excluded from it.
- **Before each Zenodo, preprint or Pages release,** review the embedded images and the verbatim extracts again: general research access to a service does not imply permission to redistribute its outputs.
