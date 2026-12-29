# Epistemic blinding

A language model that is told the name of a gene knows a great deal about it before it opens a record. Epistemic blinding replaces the names
by opaque identifiers inside the tool replies, so that the same run shows how much of the result comes from the data and how much from what the
model remembers (arXiv:2604.06013). It is the same tool as in the colitis atlas (`docs/epistemic-blinding.md` there); this page covers what
is built for ccRCC and what is not measured yet.

**What is built** (`src/ccrcc/blinding.py`, applied in `src/ccrcc/mcp_servers/common.py`):

- `AuditedServer` wraps every tool of the five servers, so the reply is scrubbed whatever path built it (a record, the message for a gene
  that is not measured, an error, a ranking read from a file: the replies that do not go through `clean()` would otherwise carry the real
  symbol). `canonical_gene()` decodes the identifier a specialist sends back, so a blinded specialist can still call every tool with
  `GENE_00123`.
- The map is deterministic for a seed. It covers the approved HGNC symbols, their previous and alias symbols, the HGNC gene names ("carbonic
  anhydrase 9") and the ccRCC names that the HGNC table does not hold (CAIX, G250, HIF-2alpha, PD-L1, VEGF, ...). Evidence ids, numbers,
  cohorts and URLs are left as they are. (The `uniprot_entry` records of this graph hold only the accession, so no protein name comes from
  there, unlike in colitis.)
- Options: `--blind-drugs` also replaces drug names by `DRUG_0001` ... and redacts ChEMBL links (the drugs of ccRCC identify the target as
  surely as the symbol: sunitinib, belzutifan, nivolumab, ...); `--include-gene-family` attaches the HGNC gene group of each gene with the
  gene's own symbol and its members' symbols removed.
- A word with a hyphen or an underscore is scrubbed part by part (`CA9-mediated`, `EPAS1_HUMAN`: the colitis scrubber left such words in
  publication titles). The abbreviations of this atlas that are also HGNC aliases (TMT, BH, OS, RCC, HR, CI, MR, ADC, ...) and the fields `site`,
  `unit` and `method` stay as they are: they were found by rewriting the strings of the v4 graph, and what the blinder changes in them now is
  gene, protein and drug names (and the targets named in a mechanism of action, `EGFR inhibitor`).
- The map is written outside the run folder, in `data/blinding/seed_<seed>/map.json`, which no MCP tool reads and which is not tracked.
- **Scope:** the five numerical specialists (`omics-agent`, `cell-agent`, `pathway-agent`, `external-agent`, `applied-agent`). The
  literature agent is left out: its verbatim abstract quotes name the gene, and redacting them would break the literal check.

It is **off by default**. `ATLAS_BLINDING_MAP` must point to the map; without it the reply of every tool is what the tool returned and
`canonical_gene()` looks symbols up as before (`tests/test_blinding.py`).

```powershell
uv run python -m ccrcc.blinding --prepare --seed 42 --blind-drugs     # builds the map and runs the zero-leak audits (exit 0 only if all pass)
$env:ATLAS_BLINDING_MAP = "data/blinding/seed_42_drugs/map.json"      # the MCP tools of this shell now answer with opaque ids
```

`--prepare` runs three audits, and the tests run them too: `audit_known_leaks` (the aliases and protein names of ccRCC targets: no symbol, no
name, no alias in the blinded reply and the evidence id intact), `audit_drug_leaks` (every pilot drug and the drug names of the graph) and
`audit_family_leaks` (no gene family label contains the symbol of its own gene).

## What has been measured, and what has not

- **Offline:** the zero-leak audits above pass, on the HGNC table of this workspace when it is present and on a small built map otherwise.
- **Paired blinded runs on Claude (Block 18 v2, X5, merged 2026-12-28):** measured in `evals/block13/b18v2_blinding_ccrcc.json` and
  `evals/block13/b18v2_blinding_ccrcc_b.json` (with `v2normal2` repeated clean as `v2normal2b`). Zero of `466` audited replies from the atlas
  tools carried a real gene symbol (`scripts/audit_tool_replies.py`; note that raw stream-json transcripts remain outside git and future audits
  record per-transcript byte counts and SHA-256 digests). Blinded-versus-normal target-list Jaccard was `0.56` (colitis `0.51`); clinical
  target hits were `5` and `5` in normal runs versus `2` and `2` in blinded runs (confidence intervals overlap); the zero-tool auditor guessed
  `10` of `40` blinded targets (`16` of `60` in colitis).
- **Still pending:** cross-family replications on Codex and Gemini under the model-tier rule (`docs/objective-b18-v2.md`).
