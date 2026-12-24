# Proof and computation audit

[Manuscript](paper.pdf) · [Verification command](README.md#reproduce-the-finite-checks)

This is an internal audit of the preprint. It records what a reader can check in the proofs and what the programs test. The tests use generated examples and explicit counterexamples.

## Proof checks

1. **Identifiability, §§1–7.** Each edge has strictly positive conditional probabilities and nonzero slope. The two readings of a pair have distinct horizontal coordinates. Verify this before fitting the line. Orient every hidden bit by positive covariance with the root and leave observed labels fixed. Strictly nested intervals give admissible transitions in this orientation.
2. **Hidden refinements, §§8–11.** A single specified reading on a star can be preserved by a particular cherry refinement. The deterministic lower bound chooses a refinement after fixing the star transcript. The countable-strength lower bound instead fixes a positive-probability event and a single refinement on that event.
3. **Continuous randomization, §§11–14.** Intersections of distinct lines are exceptional for each fixed input. Track the first probes and repeated probes separately through four-leaf initialization. Once a nonsingleton class persists, a saved comparison can pay for an extra reading. The cap lower bound varies two parameters for the final pair on a star.
4. **Triple probes, §§14a–14c.** The denominator coefficient distinguishes three positions. A tie at the first orientation test needs a second choice of strength. The bound counts an experiment with two or three active leaves once. The upper and lower constants remain different.
5. **Symbolic recovery, §§15–17.** The required separation is only between a branching vertex and its branching child. Distant labels may agree. The bisection tolerance includes error both in the baseline and in the reading.
6. **Matching lower bound, §§17a–17b and 18a.** Fix a random tape and integrate over hidden completions of the visible matching. Removing a hidden cherry changes no answer on that run. The empty completion has maximum weight. An expected budget controls the mean number of eligible pairs. A cap also gives a probability bound on that count.
7. **Compatible probes, §§18b–18e.** Both the positive and negative targets lie within the bisection range. Their separation controls the slope estimate. Heights classify all children meeting the complement of the selected subset. Symbolic separation is needed only on edges to hidden branching children.
8. **Adaptation, §§18f–18h.** The one-batch pair list is independent of the matching under the lower-bound prior. In two batches an inferred pair has a witness with two comparable heights. At most one vertex can have more than half the leaves and no child with at least half. Disjoint boundary pairs give independent indicators before conditioning on sample size.
9. **Loss functions, §§19–20b.** The edgewise error estimate is uniform in depth. Coupling gives a sum over vertices for the full law. The lower-bound event involves hidden states. Marginalization gives an upper bound for leaf-only loss and does not by itself transfer that lower bound.
10. **Bounded degree, §§21–23.** Check the conversion of a normalized response to an ancestor comparison, the height used in the distance subfamily, and the adjustment from special sizes to general leaf counts. The distance lower bound is proved by counting answer histories in Section 22.

## Reproducible finite checks

| Program and output | Scope |
| --- | --- |
| [Pair readings](pair_queries.py) · [JSON](pair_queries.json) | 108 generated models, 846 edges, 5,364 measurements and additional multileaf comparisons |
| [Topology](topology_checks.py) · [JSON](topology_checks.json) | 11,463 labelled binary trees in the matching check, further insertion cases and ambiguity examples |
| [Random orders](random_checks.py) · [JSON](random_checks.json) | 28,591 partitions and 168 reconstruction runs |
| [Stability](stability_checks.py) · [JSON](stability_checks.json) | 3,528 two-site comparisons and 3,072 corner tests |
| [Symbolic labels](symbolic_checks.py) · [JSON](symbolic_checks.json) | Repeated labels, noisy bisection and a deliberately planted grid collision |
| [Adaptive costs](adaptive_checks.py) · [JSON](adaptive_checks.json) | 72,360 orders on labelled trees of three through six leaves, with 162 further likelihood tests. The five- and six-leaf enumeration uses abstract labels |
| [Three active leaves](triple_checks.py) · [JSON](triple_checks.json) | 708 likelihood trials and two deliberately tied first probes |
| [Minimax constructions](minimax_checks.py) · [JSON](minimax_checks.json) | 3,624 finite assignments, 824 completion weights, and 750 comparisons for the joint-law construction |
| [Budget decisions](budget_checks.py) · [JSON](budget_checks.json) | 221,528 insertion trials, 13,970 subset trials, and 93,700 integer budget checks |
| [Two batches](batch_checks.py) · [JSON](batch_checks.json) | 175,415 shape and sample combinations, 3,127,540 inferred pairs and 4,648,008 witnessing triples |

The last two programs isolate the combinatorial decisions after the height or label errors have been bounded. The finite counting arguments use integers and rational arithmetic. Some ratios use floating point, and the joint-law example uses high-precision decimal arithmetic. The curves in Figure 14 compare theoretical rates with multiplicative constants suppressed.

Run [verify.py](verify.py) to reproduce the summaries. The archived [digests](SHA256SUMS) cover the manuscript, the explanatory files, the programs and the JSON outputs.
