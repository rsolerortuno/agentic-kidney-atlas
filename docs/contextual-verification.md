# Contextual verification and public QA checks

The current verifier checks an additional set of English exposure, outcome and contrast constructions against signed estimates. The checks do not determine causality, significance or the validity of the underlying study.

Read both **unsupported** and **direction_review** in the final report. The first tracks failures. The second lists retained statements needing independent review. **requires_review** is true if either list is nonempty. Do not equate retention with scientific approval. The review filter is intentionally broad, including on clean statements. The previous report format did not expose this distinction.

The paired replay in sabotage.run returns the previous protocol under corruptions and the new one under contextual.corruptions. Both use the restored evidence store of the original run. Supply a separate out_path to preserve frozen reports. The first-word mutation algorithm also changes idioms such as follow-up. Count these edits transparently and do not infer biological sensitivity from the mutation rate.

## Reproduction

Run the repository test suite with its locked environment, the original local datasets and ATLAS_PEER_REPO pointing to the other checkout. Tests in tests/test_phase1_semantics.py cover affirmative controls and adversarial examples from public questions. These are development tests. No held-out performance estimate is implied.

Run scripts/replay_contextual.py from the repository root with an empty output directory as the first argument and the Python package name as the second. It loads the December decision run, checks original and edited statements in both modes and compares checksums. The output location must be external to the checkout. The script does not invoke models.

## December development replay

| Atlas | Published rejection | Current rejection | Edited statements deferred | Original statements deferred |
|---|---:|---:|---:|---:|
| UC | 29/34 | 31/34 | 3 | 19 |
| ccRCC | 7/94 | 41/94 | 51 | 90 |

None of the 128 unedited statements was rejected. Two edits of follow-up were neither rejected nor deferred. The original denominators are retained. The high clean review rate limits practical utility. Do not present these results as independent validation or combine them with the November replay.
