# Scientific integrity audit T00–T03

Base 0ca19e5ca6145e9552e038db9fb38769a253fc87. Implementation e1ff052fd41ed82e751985912dfbe4f15c4cabe0. See [task records](tasks.json), [baseline](baseline/manifest.json), [initial failures](baseline/before.txt) and [tool inventory](mcp_inventory.json). The inventory covers 56 decorated definitions. Test-name mentions are not coverage. Source snapshots use normalized line endings. Prior fault-injection notes and historical QA are preserved.

## Replay from the repository root

```sh
python tests/test_integrity_offline.py
python tests/test_expression_contract.py
python tests/test_registration_offline.py
python -m pytest -q
```

Python 3.12.14 and pandas 3.0.1. The first three commands cover 8 + 6 + 2 offline tests. All passed. Initially 5/8 failed in the regression suite. Both package registration tests failed before instrumentation. The native-unit case initially errored before the legacy adapter existed. The ranking tests isolate the actual function body. The registration tests substitute a decorator and service. The fourth command failed before collection because pytest was missing. MCP was unavailable and the local checkout was older than GitHub. Selected modules were retrieved at fixed commits. Full coverage, production graphs matched to those commits and live transport remain unverified. No new model runs or benchmark scores.

## Scientific impact and residual risks

| Risk | Evidence and remaining work |
|---|---|
| Sign reversal | Fixed noun forms and simple terminal denials in signed expression. Free prose, compound negations and treatment language still require review. |
| Direction fallback | Invalid directions now raise. Mixed-case values normalize. Both directions require explicit both. |
| Wrong identity | Selected DE and cell tools check returned symbols outside blinded mode. Other tools need graph-backed tests. |
| Missing values | New expression adapter separates null, zero and significance. Upstream AlphaGenome, variant context and missing-value aggregation belong to T04. |
| Hardcoded groups, sample alignment | Pending original matrices and metadata in T05–06. |
| QA leakage, replicates and reporting | Historical regex scoring is not an independent benchmark. Preserve reference versions and reassess in T07–09. |

No changes to saved rankings, figures, evidence stores, answers or scoring keys. No estimate of real ranking changes. No claims of causal or clinical validity.

## Interface and review policy

Use expression(record, gene=..., layer=..., contrast=..., provenance=...) from the integrity module for measured DE. Require commit, dataset_version, input_hash and method. For an omitted historical contrast adapt_legacy also requires source and source_contrast from trusted metadata. The adapter preserves native units and explicit significance. Without a significance flag the fallback is adjusted p below 0.05. render_expression is opt-in. The legacy report generator has not been migrated.

Accept supported fields, reject contradictions or missing evidence, split partial statements, flag ambiguity for review and label hypotheses explicitly. This policy still needs human review for prose that the verifier cannot parse.

Set ATLAS_INTEGRITY_LOG to a private writable JSONL file and ATLAS_DATA_VERSION to a verified data version to opt in. Keep logs outside version control. The guard records selected fields, errors and available evidence IDs, excluding free queries and suppressing gene identifiers and evidence IDs under blinding. Counts are requested bounds before any internal caps. Paths must be writable. A failed log write raises an error. Disabled by default.

## Historical renal probe

Run python audits/probe_de.py PATH_TO_GRAPH e1ff052fd41ed82e751985912dfbe4f15c4cabe0 from the root with a compatible historical CPTAC graph. SHA256 3114f8ecb9b08f412b7117dc8d870c9963931389010f9ffe42393009bd061b80. This separate historical snapshot is not the pinned production baseline. All 35,721 DE records passed native unit adaptation under an explicitly supplied tumor-versus-normal contrast. Among 7,355 significant nonzero effects, two synthetic noun templates produced 7,355 detected contradictions and 7,355 accepted concordant statements. This probes wording against stored signs only. It cannot verify the measurements, independent contrast orientation or general language accuracy.
