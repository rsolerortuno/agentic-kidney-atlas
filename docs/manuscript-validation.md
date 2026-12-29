# Evidence boundaries for the manuscript

The archived outputs describe particular runs. A positive automatic verdict cannot establish factual accuracy. Use the linked source records for any scientific assertion. Keep exploratory rankings separate from clinical effectiveness and causal claims.

## Clear cell kidney cancer

The [reader audit](../evals/claim_check.json) flagged 46 of 942 atomic claims in 212 statements. The reader classified 45 as unsupported by the cited evidence and 1 as contradicted. Exclude flagged wording pending source review. The reader was a model and its labels are not expert adjudications.

* CD74, EV:sc_summary:ee059aa145d0. In tumour cells grouped by annotated cell type, the highest mean log-normalized values were cDC 6.114, macrophage 5.390, pDC 5.310 and B cells 5.218. Omitting macrophages misstates the top three. These are descriptive cell summaries, not independent patient replicates.
* Across 44 arms, 3p had the highest median gene-level loss frequency (0.80 across 486 genes). Do not interpret this as the fraction of tumours losing the whole arm.
* Checking sample alignment against the archived inputs reproduced paired effects for 19,022 RNA, 10,877 protein and 6,127 phosphoprotein features. The 367 additional protein comparisons used Welch tests. The check reproduced their effects and p values.

## Reproduction and scoring

From the repository root with the archived local inputs, run:

```sh
uv run --frozen python scripts/check_paper_inputs.py
uv run --frozen python -m pytest -q
uv run --frozen python -m ccrcc.qa_strict answers.json
```

The last command checks a separate canonical JSON response file. Use the snapshot string from evals/qa_v3.yaml and a claims object keyed by question ID. Each value is one assertion using the exact fields and canonical units of expected_claim. Omit tol and subject_aliases. Replace entities by one entity and allowed_statuses by status (not_measured for both measurement questions). Missing answers or null are abstentions. Extra or inconsistent fields fail. Use fractions between 0 and 1, not percentages. Supply the answer before inspecting the reference key.

The JSON score measures agreement with the specified key only. It does not check prose or prove a source supports the original answer. Report coverage and abstentions separately. Do not use the free-text parser as an independent accuracy endpoint. The regression examples were used during development. Historical benchmark and model-reader results must retain their original run IDs and grading versions.
