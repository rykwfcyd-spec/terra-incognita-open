# Arbitrarily flat Rényi entropy rates on binary trees

<!-- summary:start -->
**In short.** For any prescribed positive integer m, a symmetric finite walk on a group of exponential growth has Rényi entropy rate bounded by a constant times the m-th power of one minus the order as it approaches one from below. The walk depends on m.

`self-checked` · `proof` · `computation` · `partly known` · [Laws, hidden states and energy](../../README.md#laws-hidden-states-and-energy) · [what the labels mean](../../README.md#labels)

The full proofs are written in Japanese.
<!-- summary:end -->

## Charging a reused bit

A step permutes two branches and sends a cyclic bit register down one branch. Its first bit acts on the other branch. Independent lamps record the visited rays. The [one-bit walk](tree-pulses.md) has a quadratic log moment near zero, strictly positive for every positive argument.

For a register of length r let λ be the root above one of λ = 1 + λ^(1−r). A weighted entropy budget [charges the duplicated column twice](tree-pulses-delay.md) and the other columns once. This gives an upper bound with exponent log 2 / log λ. For r=1 this gives one. As r grows the order becomes arbitrarily large.

## Prior work

Golubeva, Pan and Tamuz ask whether the rate can vanish below one on a group of exponential growth. Their Theorem 2 treats the lamplighter over the integers. Here the base action uses cyclically shifted bits on a rooted tree. The underlying tree action is Šunić’s binary group for the polynomial x^r+1, equation (8) and Definition 3. The weighted estimate concerns the walk with lamps.

[Source 1](https://www.tamuz.caltech.edu/papers/renyi.pdf#page=4) · [Source 2](https://arxiv.org/pdf/math/0210471)
 · [Source 3](https://arxiv.org/pdf/math/0608488#page=7)
