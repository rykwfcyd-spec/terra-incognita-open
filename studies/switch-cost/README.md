# The dissipation cost of matching every switch count

<!-- summary:start -->
**In short.** One finite jump machine can match the two-color diffusion at every length when only the initial color and counts per bin are recorded. The sharp order of the dissipation budget changes when the bin width crosses the inverse square root of the activity budget.

`self-checked` · `proof` · `computation` · `partly known` · [Laws, hidden states and energy](../../README.md#laws-hidden-states-and-energy) · [what the labels mean](../../README.md#labels)

The full proofs are written in Japanese.
<!-- summary:end -->

## One machine for all complete bins

Take the [two-color diffusion](../forced-diffusion/README.md). For each integer n ≥ 1 require the joint law of the initial color and all n consecutive switch counts in bins of width b. A stationary pure jump Markov model may spend at most A jumps per unit time on average, including jumps that preserve color. Dissipation is the relative entropy rate of the stationary flows against their reversals.

For sufficiently small positive b and sufficiently large A, the [infimum](PROOF.md) is bounded above and below by constant multiples of the smaller of A^(−9/4) and A^(−11/4)/b. The constants are uniform. The upper bound uses [one finite irreducible machine](BIN-FINITE.md) for all n. Each positive rate has a positive reverse. The [lower bound](BIN-RESIDUAL.md) uses the information that a bin held two switches even when the endpoint colors agree.

The calculation checks the leading coefficients and the resonance identities. The uniform bounds follow from the proofs.

## Prior work

Skinner and Dunkel use steady flows and short transition statistics to bound entropy production. Aznagulov studies closure under a bound on the number of states. Here the constraint is mean jump rate and a single realization matches count laws at every length.

[Source 1](https://math.mit.edu/~dunkel/Papers/2021SkDu_PRL.pdf) · [Source 2](https://arxiv.org/pdf/2609.14623v2#page=4)
