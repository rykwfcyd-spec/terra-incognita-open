# How well can two equilibrium readings tell time?

<!-- summary:start -->
**In short.** Only two readings of a stationary reversible process are available. The sharp worst-case mean squared error for a lag in a fixed positive interval is asymptotically twice the squared upper endpoint divided by the information budget in nats. A finite uniform chain reaches it. Every optimal sequence must lose information at an asymptotically constant rate.

`self-checked` · `proof` · `partly known` · [Laws, hidden states and energy](../../README.md#laws-hidden-states-and-energy) · [what the labels mean](../../README.md#labels)
<!-- summary:end -->

[Proof and sources](PROOF.md) · [Earlier occupation problem](../occupation-clock/README.md)

Read a machine once, walk away and read it again. There is no record of its jumps. The time between readings is somewhere in a fixed interval $`[a,B]`$ with $`0<a<B`$. The machine is a stationary reversible Markov process. You can design it and the estimator for that interval.

## The best possible error

Let $`b`$ be the number of bits. Minimize the worst mean squared error over the interval. Its [sharp asymptotic value](PROOF.md#1-two-extreme-budgets-give-the-same-constant) is

```math
 \frac{2B^2}{b\log 2}(1+o(1)).
```

All the internal states of the machine can fit into $`b`$ bits. A system with unlimited states and a perfect second reading cannot beat the leading constant if the first reading carries at most $`b`$ bits of mutual information about the initial state. Bias is allowed.

## What every optimal clock forgets

For a sequence attaining this value, at time $`s`$ the information shared between the initial reading and the current state must be approximately $`b(1-s/B)`$ bits up to $`B`$, with an error small relative to $`b`$. Even if the earliest possible final reading is quite late, the [information loss](PROOF.md#rigidity-at-equality) is constrained starting at time zero.

## How to reach the bound

[Small random steps in the hyperbolic plane](PROOF.md#3-distance-in-a-negatively-curved-plane) have no preferred direction. There is so much more room far away that the distance from the starting point grows approximately linearly with time. The ratio of its variance to its mean approaches two. The distance therefore serves as a clock.

[Fold the plane](PROOF.md#4-folding-onto-finitely-many-triangle-labels) into a finite collection of triangle labels connected in three random matchings. For a typical trajectory, the two labels determine the displacement of the triangle centers before the number of possible destinations becomes too large. A counting argument supplies a single choice of matchings for all candidate times. Finally [split the triangles into equal-area cells](PROOF.md#5-a-finite-uniform-chain-within-the-budget). This gives a finite symmetric jump chain. Its rate and the work needed to read it are unrestricted.

## Reproduction and scope

The evidence is analytic. The [proof](PROOF.md) specifies a family, a decoder, probability bounds on misreadings and the cost of making the state space finite. It derives the lower bound from an [information inequality](../occupation-clock/PRECISION.md#2-an-information-bound-for-a-time-measurement) proved for arbitrary reversible semigroups. [The script](check.py) evaluates the information inequality for a symmetric two-state clock.
