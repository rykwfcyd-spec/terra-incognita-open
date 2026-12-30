# Every entropy between zero and the free entropy

<!-- summary:start -->
**In short.** For a fixed random walk of finite first word moment on a finitely generated virtually free group, a single normal subgroup can realize any entropy rate from zero to the original value. One can even keep a specified quotient observable and increase the rate to any value short of the maximum while preserving its spectral radius for symmetric laws.

`self-checked` · `proof` · `partly known` · [Laws, hidden states and energy](../../README.md#laws-hidden-states-and-energy) · [what the labels mean](../../README.md#labels)
<!-- summary:end -->

[Short route to the maximum](PROOF.md) · [Full interval](RANGE.md) · [Virtually free groups](VIRTUAL.md)

## How much of a walk can one group quotient remember?

Take a walk that multiplies independent identically distributed steps in a group. A quotient identifies positions by a fixed normal subgroup. The steps keep their original probabilities. We ask for the possible rates $`h`$ of Shannon entropy of the position, in nats per step.

**The normal spectrum is a closed interval.** For a finitely generated virtually free group $`\Pi`$ and any step law of finite first word moment, it is $`[0,h_\Pi]`$. Every value below the maximum is attained by an elementary amenable quotient. This includes, for instance, the modular group. For a free group of rank at least two and a law generating as a semigroup only the original group attains its maximum.

For the uniform walk on a tree of degree four the interval is $`[0,(\log 3)/2]`$. Even if the observed graph must have no cycles of length up to a prescribed million, a quotient can retain exactly half that rate. The same conclusion with the appropriate maximum holds at [every degree at least three](DEGREE.md).

## A fixed observation can be retained

Let $`\Gamma`$ be any prescribed quotient of $`\Pi`$. One can realize every rate from $`h_\Gamma`$ up to but excluding $`h_\Pi`$ on a quotient still mapping onto $`\Gamma`$, with elementary amenable kernel over it. Thus every symmetric step law keeps the [spectral radius it had on the prescribed quotient](RELATIVE.md). The choice of quotient can depend on the entropy target and on the law for which it is prescribed.

## How to read the proof

1. [The maximum alone](PROOF.md) has a short separate proof for free groups. Record the parity of edge traversals on increasingly large approximations to the tree. Each retains a common transient projection, so late overwrites of a named edge are rare uniformly in the approximation.
2. [The local construction](LOCAL.md) starts afresh for the interval. Its pointer moves on a recurrent line. At each place three integer counters give addresses that are transient at visits to that place. [Limiting lamps](BOUNDARY.md) carry the entire entropy rate.
3. [The interpolation step](OBSERVE.md) reads an earlier register only from far away. New addresses for this readout cost little per step. A flag of invariant binary subspaces exposes one extra bit per address at a time. An odd readout can recover a stabilized bit even if many readings cancel.
4. [The limit](RANGE.md) keeps all relations of bounded pointer diameter, including relations of arbitrary word length. At each stage it protects a finite-time upper bound on the entropy of the eventual quotient. Taking a marked limit without this precaution can increase entropy.
5. [The relative argument](RELATIVE.md) keeps a prescribed quotient using joint information. [The finite-index proof](VIRTUAL.md) uses [one common pointer](POINTER.md) and [simultaneous readout](FAMILY.md) to retain normality in the ambient group, even for a walk supported in a proper subgroup.

## Previous results and scope

[Tamuz and Zheng, Theorem 1.1 and the question on p. 880](https://ems.press/content/serial-article-files/51221#page=2) proved small strict increases above any proper free-group quotient under semigroup generation and finite first moment. They left closedness open, and possibly an isolated maximum. [Ron-George and Yadin, Definition 1.1 and Conjecture 1.3](https://arxiv.org/pdf/2106.10172#page=3) distinguish the normal spectrum from that of ergodic invariant random subgroups and conjecture the full normal interval for virtually free groups with symmetric finite-support laws. Their IRS results and [Bowen's stationary realizations](https://arxiv.org/abs/1008.4933) concern a larger class of observations.

[Dodds, Theorem A](https://arxiv.org/pdf/2211.04554#page=3) obtains a lower estimate for the entropies of proper boundaries for the standard simple walk on a free group, with [a construction via normal quotients](https://arxiv.org/pdf/2211.04554#page=12). His lower estimate approaches a fraction of the original rate. The full interval with a fixed quotient retained is a stronger realization statement.

The proof uses classical boundary theory, including [Kaimanovich's end identification](https://arxiv.org/pdf/math/9802132#page=23). Stabilized configurations are central also to [Frisch and Silva on wreath products](https://arxiv.org/abs/2310.10160). [Kassabov and Pak](https://www.math.ucla.edu/~pak/papers/Nonamenable24.pdf) obtain continuum many values of several parameters. The result here fills the entire entropy interval for a fixed walk, with an amenable-kernel refinement.

The proof gives existence, without an algorithm for producing a presentation from a real target. The finite-first-moment assumption is used essentially in several estimates here. See also [the joint range at fixed degree](../spectral-interval/JOINT.md).
