# Counting full-rank representations of a linear set

<!-- summary:start -->
**In short.** Different subspaces can meet exactly the same lines. At full rank a trace decomposition separates independent choices. In degree 30 the largest count is 16 both up to scaling and up to semilinear maps.

`self-checked` · `proof` · `computation` · `partly known` · [Algorithms and computation](../../README.md#algorithms-and-computation) · [what the labels mean](../../README.md#labels)

The full proofs are written in Japanese.
<!-- summary:end -->

## Separating the two counts

A representation is an n-dimensional space over GF(q) in the plane over GF(q^n). Record the lines through zero that meet it away from zero. Fix a list with maximum field of linearity GF(q). Scaling acts on the whole space at once. Semilinear equivalence also allows invertible changes of coordinates and field automorphisms.

The [classification](PROOF.md) uses [invariant cuts](FULL-CUT.md) to split off a trace. The [bordered matrix](COUNT.md) supplies independent binary choices. The [spectrum](SPECTRUM.md) counts the final cyclic orders only once and gives the [scalar maximum](MAX.md). For the [semilinear maximum](GAMMA.md), degrees two through four give one class. In higher degrees take the largest of half the totient, the scalar maximum at half the degree and twice that at one third the degree. Omit nonintegral degrees.

The proof of [Pepe’s Theorem 24](https://arxiv.org/pdf/2403.01551v2#page=29) identifies the outer map after normalization. The [degree-six example](../partial-adjoint/PROOF.md) shows that this map can also change by transposition.

The [check](check.py) groups all binary graphs in degree three by their slopes and enumerates scalar orbits. It also evaluates the two formulas.

## Prior work

Csajbók, Marino and Polverino define the classes. Pepe relates point sets to principal minors in Theorem 8. Chatterjee et al. characterize equality of principal minors in Theorem 1.1. The trace decomposition turns that equivalence into a count.

[Source 1](https://arxiv.org/pdf/1607.06962#page=6) · [Source 2](https://arxiv.org/pdf/2403.01551v2#page=15) · [Source 3](https://www.cse.iitb.ac.in/~rgurjar/papers/PMESTOC25.pdf#page=2)
