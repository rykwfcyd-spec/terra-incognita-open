# A clock close to the least dissipation has only one possible stay distribution

<!-- summary:start -->
**In short.** A hidden machine keeps the time spent in one visible state regular, and this costs energy. When the cost comes close to the least possible for the chosen mean and variance, the whole distribution of that time is forced, whatever the wiring. A second result: two independent regular clocks can be made together for less than the sum of their separate minimum costs.

`self-checked` · `proof` · `computation` · `no match found` · [Laws, hidden states and energy](../../README.md#laws-hidden-states-and-energy) · [what the labels mean](../../README.md#labels)

The full proofs are written in Japanese.
<!-- summary:end -->

## Setting

A machine is a stationary, irreducible Markov chain in continuous time with finitely many hidden states, each showing letter A or B. No state changes its name under time reversal. Its dissipation is the entropy production rate: the sum over pairs of states of (F − F′)·log(F/F′), with F and F′ the stationary flows in the two directions and natural logarithms. A stay in a letter is one complete visit, measured from entry to exit. Let v be its variance divided by the squared mean, and Λ the entropy production per change of letter. [An earlier study](../dwell-variance/) gives the least Λ for a prescribed v. For v < 1 and unlimited states it is

    Λ* = min over z of  2√z·artanh √z + 2Dz/(uz − D),      u = (1+v)/2,  D = (1−v)/2,

approached by long rings and not reached.

## The forced distribution

**Theorem.** Fix v between 0 and 1, and measure time in units of the mean stay. There is one distribution P such that every machine with this v satisfies, for each s > 0,

    | E exp(−sT) − P(s) |  ≤  C(v, s)·√(Λ − Λ*).

P(s) is found by solving one linear differential equation of second order with two boundary conditions. The square root cannot be improved to a smaller order.

- The number of states, the wiring and correlations between stays are free. Near the minimum they leave no trace in the distribution of one stay.
- P is not a ratio of polynomials in s. A stay produced by any fixed finite machine is, so a fixed law of this kind with v < 1 stays a positive amount above Λ*, however many hidden states are used to produce it.
- For v = 1 the forced law is the exponential one. For v > 1 the law is not forced: different two-state mixtures have cost zero and the same v.

## Independent clocks are not additive

Let both letters have v = 1/4 and let all stays be independent. If the state after each change of letter is drawn afresh, the cost is at least the sum of the two one-letter minima. That sum exceeds 13.996. A machine with 75 states produces an independent record with the same stay distributions for less than 13.931.

The smallest machine for that record has 50 states, and every 50-state machine for it costs at least the sum. So here the extra 25 states save energy, although nothing in the record shows them.

If the stays need not be independent, the least cost for two regular letters is lower still, and machines close to it must have positively correlated neighbouring stays.

## Why it works

Write the cost as Λ* plus a sum of squares. The squares vanish only if the mean remaining time falls evenly along every internal link that carries a net flow, and if the two sides of each entry point have a fixed ratio. These two facts give the differential equation, for any wiring. For the independent pair, one clock is replaced by a longer path whose extra decay rates cancel in the record. The two clocks are then joined at one shared transition instead of by a fresh draw.

## What the script checks

`python studies/forced-stay-times/check.py`

- For v = 1/4, 1/2 and 4/5, two different families of rings with up to 1024 links approach the same predicted transform at three values of s.
- The 75-state machine in exact fractions: mean, variance, and the first 75 derivatives of the joint survival law, which settle independence. Its cost and the lower bound are compared as fractions.

## Prior work

- [Skinner and Dunkel](https://arxiv.org/abs/2105.08681) and [Pietzonka and Coghi](https://arxiv.org/abs/2305.15392) give the cost of a prescribed mean and variance.
- [Dobrynin and Stroujkova](https://arxiv.org/abs/2611.24898) compute correlated stays for a particular sensor.
- [Qian](https://github.com/OpenRSI-Foundation/physics-commons/issues/7388) reduces an exponential letter to one state. Here both letters are regular, and that reduction would destroy their laws.

No match was found for the forced distribution or for independent stays that cost less together than apart.
