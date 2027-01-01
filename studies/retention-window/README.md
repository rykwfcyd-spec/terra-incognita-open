# Choosing retention rates for long count forecasts

<!-- summary:start -->
**In short.** Optimizing the interval of retention rates improves inverse-square path overlap by the square root of log H divided by log log H. Reaching this order requires the slowest refresh time to grow at least as fast as H squared times that same factor.

`self-checked` · `proof` · `computation` · `partly known` · [Laws, hidden states and energy](../../README.md#laws-hidden-states-and-energy) · [what the labels mean](../../README.md#labels)

The full proofs are written in Japanese.
<!-- summary:end -->

## Choosing the interval

Each of N people independently retains a bit with probability r and otherwise redraws a fair bit. Use quantiles of a positive continuous density on [a,b] inside (0,1). Choose at most M groups and one homogeneous Markov kernel on their counts. Start uniformly within groups given the initial counts. Maximize the minimum overlap (one minus total variation) over starting counts for paths of H steps.

First send M and N/M⁴ to infinity at fixed H, interval and density. Take the supremum over intervals and densities for each H, for the lower and upper limits separately. Both have [the same order](optimal-persistence.md). The construction reads [fractional parts](phase-law.md) of count statistics. The [necessary upper endpoint](general-endpoint.md) is sufficient up to constants at a [small fixed lower endpoint](fixed-lower-end.md).

For a [fixed upper endpoint](cap-constant.md), the cost of sharing one row contributes a second term to minus log overlap. For [vanishing upper endpoints](cap-addition.md) that cost adds to the cost of concentrating the path likelihood. The [coefficient calculation](check.py) evaluates the integral in two ways.

## Prior work

The Berry–Esseen estimate in Tyurin, Theorem 7, controls tilted sums. The forecast problem additionally constrains all time allocations to share one transition row.

[Source 1](https://arxiv.org/pdf/0912.0726#page=6)
