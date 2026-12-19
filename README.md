# Recovering a Markov tree from its root response

**Yitzchak Shmalo** · 19 December 2026 · Research preprint

[Read the paper](paper.pdf) · [Source](paper.tex) · [Proof and computation audit](AUDIT.md) · [File checksums](SHA256SUMS)

Can we identify a hidden tree by changing the evidence at a few leaves and watching just the posterior probability at the root? For a binary-state Markov model, a pair of leaves traces a line determined by its last common ancestor. The geometry of those lines identifies both the tree and its transition probabilities, up to the choice of labels at hidden vertices.

## How many measurements?

Let C be the number of unordered pairs of leaves. Baseline and single-leaf readings are free. The following bounds hold with at least three leaves and arbitrary branching.

| Experiment | Target | Result |
| --- | --- | --- |
| Deterministic pairs | Tree or law | Exactly 2C in the worst case |
| Adaptive pairs, continuous strengths | Law | Worst-input mean C and simultaneous cap C + 1, both optimal |
| Countably many strengths, zero error | Tree or law | Worst-input mean 2C |
| Deterministic pairs and triples | Law | Between ceil(2C/3) and C + n − 1 |

Sections 11–14c distinguish almost-sure recovery on each fixed model from correctness for every possible random draw. The algorithms with continuous strengths use exact real arithmetic.

## What changes with measurement error?

Sections 16–18h derive bounds for adversarial errors. Three choices matter. How many second readings can the design afford? Is the budget a limit on every run or on its expectation? Can later choices depend on earlier responses?

Two batches attain the adaptive minimax orders. For one example of the gain, take the normalized error to be 1/n and omit a fraction 1/√n of C readings from the full budget of 2C. In the small-error range, the error probability has order 1/√n for a fixed pair list and order 1/n for two batches. Sections 26a and 26b illustrate the rules and the change in rate.

Sections 19–20b treat errors in transition probabilities and total variation for the complete oriented law. Sections 21–23 give a different query bound when the number of children is bounded.

## Reproduce the finite checks

Keep the Python and JSON files together. With Python 3.11 or later, run

```sh
python -I -B verify.py
```

All ten programs use only the standard library. The command runs them separately and compares their summaries with the archived JSON files. The enumeration programs may take several minutes. To run one check, substitute its filename for `verify.py`. A summary of each test and its limitations appears in [the audit](AUDIT.md).

The fourteen figures are drawn in the [TeX source](paper.tex). Compile it with pdfLaTeX and the packages named in its preamble, including pict2e. Repeat until the cross-references stabilize.

## Preparation

OpenAI Codex using GPT-6 developed the arguments, drafted the text and ran the checks as part of the author's Math Brain project. The manuscript includes the author's affiliation, funding and competing-interest declarations. This is a research preprint. The finite checks provide evidence for the calculations they exercise. Peer review and formal verification are separate.
