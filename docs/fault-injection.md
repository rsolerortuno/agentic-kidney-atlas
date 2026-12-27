# Tool fault injection

The Verifier of this atlas checks sentences against the records they cite. It cannot see a tool that returned a wrong record in the first
place, because a wrong record is still a record. Fault injection corrupts the replies of the MCP tools on purpose, so that a run shows
whether the specialists, the Verifier and the reading checks notice. It follows the BioAgent-DF critique (arXiv:2611.01527), as in the colitis
atlas (`docs/fault-injection.md` there).

**What is built** (`src/ccrcc/fault_injection.py`, applied at the server boundary: `AuditedServer` in `src/ccrcc/mcp_servers/common.py` wraps every
tool of the five servers as it is registered, so a reply is faulted whatever path built it, and no tool added later can skip it):

| Mode | What the tool returns |
|---|---|
| `sign` | the effect size (`log2fc`, `beta`, ...) with its sign flipped |
| `magnitude` | the effect size multiplied by 10 or divided by 10 |
| `significance` | `padj`, `pvalue` or `q` pushed across 0.05, and the `significant` flag flipped |
| `swap_gene` | the record of a neighbouring panel gene under the requested gene |
| `drop` | an empty record (the specialist has to abstain) |
| `stale` | the TCGA-KIRC record when the CPTAC record was asked for (a real record of the wrong cohort) |

It is **off by default**. `ATLAS_FAULT_SPEC` must point to a JSON spec for a single mode; without it the reply of every tool is exactly what the
tool returned (`tests/test_fault_injection.py` checks that it is the same object). The spec lists the target genes, the seed and, for
`swap_gene` and `stale`, the donor records, which are read from the v4 graph and never written back. A mode acts on the records of the reply that
carry a gene, the ones nested in it included; a reply that is not about one gene (a list of evidence ids, a message) is left alone, and a tool
that calls another tool is faulted once.

```powershell
uv run python -m ccrcc.fault_injection --build-specs --modes sign stale --replicas 3     # writes data/fault_injection/specs/*.json
$env:ATLAS_FAULT_SPEC = "data/fault_injection/specs/spec_stale_r0.json"                  # every MCP tool of this shell now returns the faulty record
```

The panel is the 20 genes of the Block 12 audit (tumour-up CA9, NNMT, CD70, ...; tumour-down UMOD, AQP2, PCK1, ...), with NDUFA4L2 under its
approved symbol COXFA4L2: the graph holds it under that name, which is why the Block 12 audit measured 19 genes. `data/fault_injection/` is a
working folder and is not tracked.

## What has been measured, and what has not

- **The Verifier alone, offline.** Block 12 (M52, run from the colitis repository on a 19-gene panel) corrupted the records the ccRCC Verifier
  reads: sign, magnitude, significance and swap were caught 19 of 19 times, `drop` made the specialist abstain 19 of 19 times, and the stale
  substitution was caught 0 of 19 times, because ccRCC had no cohort-scope rule. Block 13 (M58) ported the rule (`semantic.py`,
  `tests/test_cohort_scope.py`): stale substitutions caught 19 of 19, the other modes unchanged
  (`docs/block-12/artifacts/m52_ccrcc_fault_audit.json`, `m58_ccrcc_stale_port.json` in the colitis repository).
- **The same audit, from inside this repository (2026-12-26).** `uv run python -m ccrcc.verifier_fault_audit` (`src/ccrcc/verifier_fault_audit.py`,
  `tests/test_verifier_fault_audit.py`) builds the statement an agent would write after each fault, on the graph opened read-only, and asks the
  Verifier. Result (`evals/verifier_fault_audit.json`, 20 genes, because COXFA4L2 resolves where NDUFA4L2 did not): sign, magnitude, significance
  and swap caught 20 of 20, `drop` 20 of 20 abstentions, the stale substitution under a CPTAC attribution 20 of 20, a faithful TCGA-KIRC
  citation 0 of 20 (it is not an error and is not flagged), and 50 of the 130 statements of the archived run 2026-11-01 flagged as semantic
  failures, as in M58. The audit no longer needs the colitis repository.
- **Live agents, not yet.** No run of a specialist against a faulty tool has been made on this atlas. What the colitis atlas found (a
  specialist that is handed a wrong record prints it, and the Verifier catches it only when the record contradicts the cited ones; a
  substituted real record escapes) is the hypothesis, not the ccRCC result. The runs belong to the Block 18 repetition on the structure of this
  branch, with their own pre-registration.

The port is the engine, the specs and the offline audit. The harness of the colitis atlas, which runs a panel against the specialists and scores
the live runs, is `score_pilot` of `src/ccrcc/fault_injection.py` with the driver `scripts/run_fault_pilot.py`: fourteen passes of the omics specialist on ten genes (a clean baseline, the six modes with two replicas each, a clean recovery), scored by the findings the verifier drops, the gene calls that change, the distance of the evidence sets, the recommended five and the abstentions under `drop`. It was written for the pilot of Block 18 v2 (pre-registered in `evals/history.md`); its result is added when the pilot has been run.
