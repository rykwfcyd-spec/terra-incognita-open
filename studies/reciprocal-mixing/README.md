# When a fixed time to forget has a positive cost

<!-- summary:start -->
**In short.** For one rapidly mixing lamp, a countable machine can forget its own past with arbitrarily low positive entropy production, while keeping all transitions reciprocal and matching every reading. If the time to forget is fixed in advance, the cost is bounded away from zero even when the prescribed distribution of a finite window has small errors.

`self-checked` · `proof` · `computation` · `partly known` · [Laws, hidden states and energy](../../README.md#laws-hidden-states-and-energy) · [what the labels mean](../../README.md#labels)
<!-- summary:end -->

[Proof and sources](PROOF.md) · [Exact arithmetic](check.py)

Take [a binary lamp](../hidden-mixing/README.md) whose past quickly loses its influence on its future. In equilibrium its hidden machine must carry a pointer on a circle. At any two times the ratio of the pointer's folded phases belongs to a countable set. Two independent uniform phases would satisfy this restriction with probability zero.

Can the machine forget its past at a small cost in entropy production? **Yes, if it can take longer to forget.** Fixing the time changes the answer.

## A machine that can run in either direction

For every positive dissipation budget there is a countable machine with a reverse transition for every transition, exit rates at most 20, and uniform exponential convergence. The entire color law is exact in continuous time. Zero dissipation itself is impossible for countably many states.

The [construction](PROOF.md#3-two-ways-of-traversing-a-path) adds paths that connect arbitrary phases. At a crossing, an average of 29 ordinary routes predicts the same future as a fresh phase. A return to the entrance leaves the phase alone. Extra coordinates of ordinary states subtract the contribution of the routes that are being replaced. The actual rates remain positive on those edges. Both path types agree even when they turn around repeatedly or the last reading falls in the middle.

## A fixed time has a cost

Suppose that in a given time the hidden state must come within total variation distance 1/4 of stationarity from every starting state. The entropy production rate is bounded away from zero. Even requiring sufficiently close agreement with the distribution of just **315** readings at a fixed spacing gives this obstruction.

The [proof](PROOF.md#2-taking-an-equilibrium-limit-despite-changes-of-state-space) allows changing hidden spaces and diverging jump rates. Near zero dissipation one can recover the limiting pointer from a fixed set of conditional word probabilities. At every fixed lag the hidden two-point law approaches maximal separation from the product of its marginals, and the mutual information diverges.

## Quantitative limits

For small budget $`s`$ our machine needs at most $`C/s`$ time and stationary entropy at most $`\frac12\log(1/s)+C'`$ in nats. The constants are large.

[The quantitative result](QUANTITATIVE.md) treats a window error budget $`\xi`$ and either continuous time ($`\delta=0`$) or a hidden step of length $`\delta`$ dividing the observation interval. Write $`\varepsilon=s+\xi+\delta`$ in the lamp's fixed time units. Both the least stationary entropy and the least hidden endpoint mutual information have order $`\log(1/\varepsilon)`$, uniformly up to lags growing as a positive power of $`1/\varepsilon`$. The best mixing time lies between two powers, with its sharp exponent open. These bounds take the window's joint distribution or an upper bound on its total-variation error as input, rather than a single observed sequence.

## Reproduction

Run **python -B check.py** in this folder. Rational arithmetic checks the routes at both ends, the effect of changing weights at one end, the sum over backtracking walks, and the margins ensuring positive rates. See the [proof](PROOF.md) for the infinite-state arguments.
