# Which single statistic of a waiting time reveals the most hidden dissipation?

<!-- summary:start -->
**In short.** From the mean and spread of a waiting time one can compute how much energy its hidden machine must waste. This study shows when knowing the exit-time density at zero raises that bound, and by how much in one known example. In that example, one average that favours long waits gives a stronger bound than any one Laplace average, which favours short waits.

`self-checked` · `proof` · `computation` · `partly known` · [Laws, hidden states and energy](../../README.md#laws-hidden-states-and-energy) · [what the labels mean](../../README.md#labels)

The full proofs are written in Japanese.
<!-- summary:end -->

## Setting

A machine is a stationary, irreducible Markov chain in continuous time with finitely many hidden states, each showing letter A or B. No state changes its name under time reversal. Its dissipation is the entropy production rate: the sum over pairs of states of (F − F′)·log(F/F′), with F and F′ the stationary flows in the two directions and natural logarithms. A visit to B lasts a random time T, measured in units of its mean. Let v be the variance of T and f its probability density at time zero. A large f means that a large fraction of visits end per unit time near zero.

## When the initial density matters

Let v < 1. The least cost for the mean and v alone is a [known minimum over one variable](../dwell-variance/), taken at an optimal boundary bias r. Prescribing f as well leaves this minimum unchanged exactly when

    f ≥ (1 − r²)/v.

Below that value the cost is strictly higher, and also higher than the bound obtained by combining the two known bounds for f and for v. No machine with finite dissipation has f = 0.

## The value in one example

[Aznagulov](https://arxiv.org/abs/2609.14623) introduced a renewal record P_q with a parameter q between 0 and 1: A is exponential, and B has a law with two decay rates. The record looks the same forwards and backwards, yet every finite machine for it dissipates. For all q, the density f of this record lies below the threshold above.

For q = 1/20, take only the mean, variance and f of B and the frequency of visits. The infimum of the dissipation per unit time over all machines with these statistics satisfies

    2.56167 < infimum < 2.56184.

The bound from the same statistics in earlier work is 2.4703. The upper side is a machine with 95 states. The lower side is a table of 240 intervals, checked in exact fractions, that covers every machine.

## Long waits say more than short ones

Keep the mean, f and the visit frequency, and replace the variance by one exponential average.

| fourth statistic | least dissipation at q = 1/20 |
|---|---|
| variance of T | between 2.56167 and 2.56184 |
| E exp(−sT), any single s > 0 | below 2.56184 |
| E exp(T) | above 2.62623 |

So in this example no Laplace average, whatever its s, does as well as one average that gives weight to long waits. The full record also satisfies the last line, so its dissipation exceeds 2.62623.

## Why it works

Each hidden state has a mean remaining time x. The cost of a link is an integral over the interval between its two values of x, so any function g(x) with a few pointwise inequalities gives a lower bound for all machines at once. The inequalities do not mention the number of states. For the positive averages, one mixes two explicit clocks: the transform of one lies below the target for every s > 0, that of the other above it, and a mixture meets the target.

## What the script checks

`python studies/early-exit-bound/check.py`

- The two certificates, interval by interval, in exact fractions.
- The 95-state machine: balance at every state, mean, second moment, initial density and cost.
- The sign of all coefficients of the polynomial that compares the two transforms for every s > 0.

## Prior work

- An [anonymous preprint](https://zenodo.org/records/23721621) of October 2026 found the exact infimum when only the visit frequency, the mean and f are prescribed.
- [Qian](https://github.com/OpenRSI-Foundation/physics-commons/issues/7388) proved the bound that combines the initial density with the variance. [Chen](https://github.com/OpenRSI-Foundation/physics-commons/issues/7582) sharpened it for machines restricted to two decay rates.
- [Skinner and Dunkel](https://arxiv.org/abs/2105.08681) add moments of waiting times to dissipation bounds.

No match was found for the exact threshold in f or for the comparison of exponential weights.
