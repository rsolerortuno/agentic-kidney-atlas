# Auditing the integrity branch

These changes are for technical validation. The December reports, human-review sheets, and archived agent runs retain their original status. Do not refresh their hashes, impute reviewer decisions, pool runs or reinterpret these checks as prospective validation.

## Environment

Use a disposable clone and a fresh environment. Run `uv sync --frozen` and install the local raw, literature and cached data from the authorized snapshot. The clinical and external API archives are not redistributed. The colitis v4 inventory pins the LF-normalized lock from commit 690c928ea5936c5a7bb612ba8cf625beb6b751bb. In a separate colitis reconstruction clone only, restore that revision's uv.lock and pyproject.toml and sync again. This leaves the working branch's current packaging intact. Missing files must match the pinned hashes. The command below accepts the path to another local data directory and refuses to replace conflicting files.

```sh
python -m ccrcc.restore_snapshot /path/to/archived/data
python -m ccrcc.reproducibility
```

The additional colitis corpus inventory was established during the retrospective reproduction. It records the 585 publications selected by the saved query log, four frozen extraction batches and their four responses, and three local tables. The sequence of retained relations was checked against the historical parquet. These additional pins do not establish original availability dates. The kidney snapshot includes 372 PubTator JSON files.

## Replaying technical checks against an unmodified graph

Use a new external output path for each run. Keep independent atlas outputs separate. Run the tests with the companion checkout specified in ATLAS_PEER_REPO. For each atlas, run the following from the root with a pre-existing, empty external directory named by OUT.

```sh
python -m pytest -q -rs
python scripts/replay_contextual.py "$OUT/paired" ccrcc
python -m ccrcc.flag_review "$OUT/reader"
python -m ccrcc.strict_graph data/graph/kg.sqlite "$OUT/strict.sqlite"
python -m ccrcc.audit_strict "$OUT/strict.sqlite"
python -m ccrcc.interpretation "$OUT/strict.sqlite" "$OUT/annotated.sqlite"
python -m ccrcc.observed_scores "$OUT/coverage.csv"
python -m ccrcc.rank_audit "$OUT/ranks.csv"
```

* QA. Public answers and synthetic counterexamples are development controls. A direction sent for review does not count as a rejection.
* Claims. The ledger contains each flagged claim, source statement and available statement-level references. Omit a claim from the errata when a specific supporting record is unavailable. The proposed corrections require expert review. Distinguish repeated uses of the same evidence.
* JSON. Missing paths are JSON pointers in _missing. The strict graph retains identifiers and indexes context without inventing edges. A separate in-memory replay mode preserves the original literature encoding for historical fingerprint comparison. New agent bases have an explicit encoding version. The first publication dates use Europe PMC MED firstPublicationDate for PMIDs 37523719, 41971124 and 42440812. Availability dates must be established separately.
* Labels. The annotated copy records previous predicates by claim ID. A failed selection criterion cannot demonstrate equivalence. MR estimates require instrumental-variable assumptions and cannot establish treatment efficacy.
* Coverage. A stream is available if a relevant input is observed. In compound streams a single available source can suffice. The original component formula is preserved. The adjusted score rescales available weight to full weight. Inspect covered_weight before interpreting it. Complete-case selection can also bias results. The historical auxiliary scoring formulas remain separate.
* Quota. execution_guard.dispatch requires an externally confirmed availability callback, the exact schedule digest and the original launcher. It stops on an incomplete record, residual lock or quota signal. Investigate any hold before resuming. No scheduler is installed. The recorded_query adapter requires the existing restricted, redacted catalog. Replacing the frozen transport would change error and truncation behavior, so register this amendment before deploying it in new experiments. Previously submitted sessions remain unchanged.
* Rankings. Use nine-decimal tied groups, AP over score thresholds, exact hit bounds and the mean under uniform random ordering within a tie. Removal and weight perturbations are deterministic sensitivity checks. Later references are retrospective because features are not time frozen.

## Reconstruction audit

Use a separate disposable clone for each clean rebuild. The run-all commands remove derived files. Do not run them against linked author data. Use the original frozen model responses without starting new agents. The colitis clean command retains selected pseudobulk inputs. Record whether those inputs were additionally regenerated. Each atlas may have modules beyond its default run-all pipeline. Report missing and additional layers separately.

Compare the historical and regenerated processed directories with `python -m ccrcc.compare_rebuild OLD NEW TABLES.csv`. The output checks bytes first, then column values in row order. For floats, rtol is 1e-8 and atol is 1e-10. Changes of ordering remain flagged. Byte identity of retained inputs does not mean they were regenerated. A stale historical narrative must trigger review when the evidence has changed. Do not regenerate fingerprints to force a pass.
