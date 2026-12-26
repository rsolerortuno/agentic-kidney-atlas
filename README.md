# Clear Cell Kidney Cancer Target Atlas

**A protein can mark a tumour even when the cancer cells can survive without it. How do you tell the difference?**

[**Explore the interactive atlas →**](https://rsolerortuno.github.io/agentic-kidney-atlas/) · [Guided tour](https://rsolerortuno.github.io/projects/agentic-kidney-atlas.html) · [Methods and results](GUIDE.md) · [Rebuild the atlas](docs/reproduction.md)

Start with **CA9**. It stayed in the top ten in **89% of 1,000 runs** that varied the weights assigned to different types of evidence. Yet none of the expression-based target picks met the atlas criteria for a cancer-cell dependency. The distinction matters when deciding whether to study a protein as a surface marker or as a possible vulnerability.

## Three questions to explore

| Question | Where to look in the atlas |
| --- | --- |
| Does the signal replicate? | Compare RNA and protein in 110 discovery tumours with protein measurements from 111 additional tumours. Check survival associations in TCGA-KIRC. |
| Which cells carry it? | Compare single-cell data with 38,836 Visium spots across 16 tissue sections. Check normal tissues before interpreting tumour specificity. |
| What kind of target might it be? | Compare surface-protein evidence, DepMap CRISPR screens and PRISM drug responses. Rotate the 3D model to inspect predicted pockets and structural confidence. |

For a second route through the data, compare **CD70** and **ENPP3** with the biomarker candidates **PSAT1** and **PCK1**. Then inspect the treatment-response evidence from IMmotion150 and CheckMate 025.

## How well did the ranking hold up?

- **Known targets.** Across 75 clinical kidney cancer targets, the target profile scored 0.90 AUROC versus 0.86 for predicted tractability alone. Leaving one stream out at a time, only predicted tractability carries that AUROC (0.90 falls to 0.72 without it). The overall Open Targets association scores 0.83, but it contains the known-drug evidence that defines the labels.
- **Later trials.** Only one of six targets first trialled from 2016 onwards appeared in the top 100. Removing ligand history lowered AUROC from 0.89 to 0.67. Three of the six targets belonged to the PARP family.
- **Agent checks.** Automated rules flagged none of 118 statements. When we deliberately reversed directions, the verifier caught 74% of the changes in sentences that cite expression evidence (14 of 19) but only 28% of all reversals (15 of 54), because literature and treatment sentences are not direction-checked.
- **A guard that had to be ported.** The check against a silently swapped cohort, built for the colitis atlas, caught 0 of 19 swapped-cohort statements here until it was ported; after the port it caught 19 of 19 and flagged none of the 19 honest citations.

[Full evaluation](evals/results.md) · [Limits of the checks](docs/numeric-claims.md) · [Single agent vs team](benchmarks/architecture_pipeline/README.md)

## How the atlas works

Python computes the statistics and builds an evidence graph. Five specialist agents inspect the records and explain their choices. The report links findings to their sources so you can check the reasoning yourself.

[View the full workflow](assets/ccrcc-architecture.png)

![From tumour cohorts and spatial data to the evidence graph, agent checks and interactive report](assets/ccrcc-architecture.png)

**Research limits.** These public-data analyses generate hypotheses. The project has not tested its candidates in the laboratory or in patients.

[Change history](evals/history.md) · [Licence: MIT for code](LICENSE), [CC BY 4.0 for reports and documents](THIRD_PARTY_NOTICES.md#licence-of-the-original-material) · [Third-party notices](THIRD_PARTY_NOTICES.md) · [Ulcerative colitis atlas](https://github.com/rsolerortuno/agentic-colitis-atlas)
