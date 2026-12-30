# Exact escape speeds in every fixed degree

[Proof](PROOF.md) · [Related entropy interval](../quotient-entropy/README.md) · [Spectral interval](../spectral-interval/README.md)

<!-- summary:start -->
**In short.** On infinite Cayley graphs of any fixed degree d at least three, a uniform walk can have every speed from zero to the speed (d−2)/d of the tree. Any finite lower bound on girth can be imposed at the same time.

`self-checked` · `proof` · `partly known` · [Laws, hidden states and energy](../../README.md#laws-hidden-states-and-energy) · [what the labels mean](../../README.md#labels)
<!-- summary:end -->

A uniform walk on the 3-regular tree gets about one edge farther from its start every three steps. Can an infinite Cayley graph with exactly three choices per step give any fraction of that speed? Yes. The same holds at every fixed degree $`d\ge3`$, up to the tree speed $`(d-2)/d`$. Below the maximum the groups can all have a locally finite normal subgroup with infinite dihedral quotient, can be residually finite at two, and can have arbitrarily large prescribed finite girth lower bounds.

## Why counting retained information alone is insufficient

A rare record made a long way away might require an entire round trip to reproduce. One needs to control the distance traveled by a shortest representative. We use two moves along a line and $`d-2`$ switches. A window records its switches in a finite group and remembers their order relative to two faraway windows. The typical endpoint cost is estimated by grouping the visits to a window until the pointer travels far enough away. Changing that threshold by one changes the cost by little, uniformly in the size of the finite group.

- [The starting point](START.md) uses three fixed sites to stabilize the first switch of a much larger window.
- [The groups](WINDOWS.md) preserve every identity of the old system on paths of bounded width, even on paths of unlimited duration.
- [The visit estimates](VISITS.md) control the cost of the episodes split by a change of threshold, including unusually expensive ones.
- [The lower estimate](LOWER.md) reads necessary costs from a reduced free product. A cancellation can expose another one. Independent parities bound even these losses.
- [The upper estimate](UPPER.md) compresses visits to overlapping patches and replays just their interfaces in chronological order. It verifies the order in the free products as well as the values at the individual windows.
- [Finite observations](FINITE.md) and [the limiting proof](PROOF.md) turn approximate tuning into a single group with the specified speed.

## Precedents and scope

[Kassabov and Pak, Section 6.2, p. 1512](https://ems.press/content/serial-article-files/54862#page=20) derive continuum many speed values conditionally on a conjecture about strict monotonicity under quotients. Our construction gives the cardinality consequence in every degree at least three. It does not require strict monotonicity in that generality.

[Brieussel and Zheng, Theorem 1.1 and Sections 2–3](https://arxiv.org/pdf/1510.08040#page=2) use diagonal products with spatially separated lamps to prescribe growth of expected distance up to multiplicative constants. Our use of a line, separation and repeated finite approximations owes much to that family of ideas. Multiplicative comparison does not fix a linear coefficient.

[Blanchi, 18 December 2026, Theorem 1 and Sections 3.3–3.4](https://hexagonmath.org/pdf/2612.03720v1#page=1) reports exact speeds and joint realization with the Cheeger constant when degree is allowed to vary, and compact subintervals of speeds below one at sufficiently large degree, including solvable examples. We use none of its results as lemmas. Here degree is prescribed first, down to three. The groups constructed for the interior are elementary amenable. The construction leaves derived length unrestricted and gives Cheeger constant zero.

The distinction from [the entropy construction](../quotient-entropy/OBSERVE.md) is in the metric bounds. There, one may describe the extra bits by any short code. Here each correction must be spelled by the original generators in the correct order.

## Limits

The construction does not produce a finite presentation from a specified real number.
