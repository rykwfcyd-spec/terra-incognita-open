# Recovering a path from switch counts

<!-- summary:start -->
**In short.** Even all switch counts in successive bins leave a double logarithm in the worst path error when individual word probabilities have finite precision. Zero and one switch per bin already give the matching upper bound under symmetric flows within each color.

`self-checked` · `proof` · `computation` · `partly known` · [Laws, hidden states and energy](../../README.md#laws-hidden-states-and-energy) · [what the labels mean](../../README.md#labels)

The full proofs are written in Japanese.
<!-- summary:end -->

## Two limits on resolution

Use the [two-color diffusion](../forced-diffusion/README.md) as target. Compare stationary pure jump Markov models on standard Borel spaces, with mean jump rate at most A and symmetric stationary flows within each color. Fix positive bin width and path horizon. For the initial color and each word of up to m counts allow absolute probability error ε.

Write L = log(min(m,log(1/ε))), with infinite precision giving an infinite inner logarithm. For large A and m and small ε the supremum of total variation distance on paths is of order min(1,A/L)/L. At fixed sufficiently large A this is an inverse squared logarithm of length, or an inverse squared double logarithm of precision when all lengths are compared. Exact agreement at every length determines the path. For positive ε the same order holds among finite machines.

The [upper bound](BIN-ROOTS-SHARP.md) uses only words specifying zero or one switch in each bin. The [lower bound](BIN-FULL-SHARP.md) matches even words containing multiple switches. At finite length the construction cancels the entire joint generating function at once.

## Prior work

Gerth and coauthors analyze conditional stability for Hausdorff moments. Borwein and Erdélyi use Blaschke’s theorem for zeros of a moment transform. Here a finite product prescribes the zeros and nonnegative jump rates realize the cancellation.

[Source 1](https://arxiv.org/pdf/2104.06029) · [Source 2](https://people.tamu.edu/~terdelyi/papers-online/Fullmuntz.pdf#page=8)
