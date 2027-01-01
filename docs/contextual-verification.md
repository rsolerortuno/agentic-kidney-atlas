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

## Contextual v2 development replay

The previous table describes contextual v1 (UC 7e992c2 and kidney f5b57e9). In v2, explicit estimates can resolve a review when the directional cues are accounted for. A survival coefficient cannot establish tissue elevation. A functional manipulation needs separate evidence. A matched proliferation experiment cannot verify a separate claim about expression. The checks include narrowly scoped predictions, cohort contrasts, regulon activity, ligand–receptor scores, pooled ranks and selected events in quoted text. Missing or conflicting estimates can require review. The parser is heuristic and English only.

| Dec 26 run | Edited | Rejected v1 → v2 | Referred v2 | Unflagged v2 | Original referrals v1 → v2 |
|---|---:|---:|---:|---:|---:|
| UC v2decision1c | 34 | 31 → 33 | 1 | 0 | 19 → 16 |
| ccRCC v2decision1 | 94 | 41 → 64 | 28 | 2 | 90 → 41 |

All 72 previously rejected edits remained rejected. No paired original was rejected. Of 109 original referrals, 54 cleared and 55 persisted. Two previously unflagged originals were referred. The six lexical edits flagged separately by sabotage.run include two changes each to follow-up, hold up and knocking down. Four were referred and two were unflagged. All six remain in the denominator. The 97 rejections are operational decisions on edited statements. They do not measure clinical accuracy or the validity of all cited claims.

A second development replay used the December 29 runs v2decision2b (UC) and v2decision2 (kidney). Apply corrupt_direction once to each editable statement in the archived findings, using its own run_store and basis. Among 48 UC and 80 renal edits, v2 rejected 39 and 41, referred 9 and 35 and left zero and four unflagged, respectively. All four unflagged edits affect knock-down or follow-up. Outside those pairs, the old verifier misread a functional perturbation in the HILPDA rationale as a tissue contrast. V2 defers that finding. The second replay informed fixes and cannot serve as a held-out test. The runs overlap in subject matter. Do not pool them or assume independence across statements.

Run the paired replay as above and inspect contextual.lexical_edits_for_review from sabotage.run with an explicit external output path. tests/test_round56.py exercises conflicting, incomplete and affirmative examples. The two replays cannot substitute for independent adjudication or justify merging.
