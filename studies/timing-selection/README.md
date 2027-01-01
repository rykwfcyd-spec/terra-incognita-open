# Timing limits and selection of coincident events

<!-- summary:start -->
**In short.** Two clocks can meet every relaxed error limit yet fail at the endpoint under conditional independence. A separate four-time example gives sharp selection probabilities of 7/9 with independent choices and 4/5 with bounded swap ratios.

`self-checked` · `proof` · `computation` · `partly known` · [Laws, hidden states and energy](../../README.md#laws-hidden-states-and-energy) · [what the labels mean](../../README.md#labels)

The full proofs are written in Japanese.
<!-- summary:end -->

## Two constraints on a coincidence record

For a uniform time u on the unit interval, report either (u+1,u) or (u,u+1) with equal probability. A uniform true time t within one unit of both reports must satisfy t ≥ u, hence t=u almost surely. Conditional independence would also put mass on equal reports. For any larger error limit, split a fine partition of true times into half cells and stretch each half onto its full cell to generate u. The half chooses the order deterministically.

For selection, score four reference times 3, 2, 1, 0. Condition on exactly two matches. Bound the probability ratio for any one swap by two. The largest probability of scoring at least three is 4/5. With independent detections before conditioning it is 7/9. For a binary score the [sector test](sector-test.md) instead has the same sharp bound at fixed total matches, and for arbitrary mixtures of these conditional laws, including the specified allowance for missed pairs.

The [check](check.py) enumerates all endpoint odds and integer heights, and, on three equal-mass grids, verifies which reports the unit error allows and the error of the relaxed construction. The obstruction at the endpoint follows from the argument above.

## Prior work

Random-set selection gives the ordinary coupling test. Long, page 9, analyzes odds sensitivity for binary overlap. Conditional product laws and multilevel scores impose different restrictions.

[Source 1](https://hexagonmath.org/pdf/2612.00346v1#page=9) · [Source 2](https://weizmann.elsevierpure.com/en/publications/distributions-of-random-sets-and-random-selections/)
