# Two graphs outside a five-case classification

<!-- summary:start -->
**In short.** Two graphs over a degree-six field extension meet every line in the same number of vectors. Taking the adjoint on just one level of a field tower gives a pair outside the five alternatives in a classification of such graphs.

`self-checked` · `proof` · `computation` · `partly known` · [Algorithms and computation](../../README.md#algorithms-and-computation) · [what the labels mean](../../README.md#labels)

The full proofs are written in Japanese.
<!-- summary:end -->

## Which part of the graph can change?

Over a quadratic extension of a cubic field, write Q for the size of the cubic field and T for the relative trace. Choose a outside that field. In the function

    f(x) = a x^Q + T(x)^q

replace a by its conjugate. The [norm circles](PROOF.md) describing the slopes stay fixed. Exactly two slopes have weight three, and the rest have weight one. The unique line over the cubic field inside each graph changes slope. This excludes the common subspace required by the generalized perpendicular construction.

The [calculation](check.py) enumerates both graphs for the two smallest base fields, solves the perpendicular equations and checks closure under both proper intermediate fields. It also compares the slopes on the absolute trace kernel.

## Prior work

Pepe, Theorem 1 in version two, gives the five alternatives. The obstruction concerns the list for the projective line. The weight equality holds.

[Source 1](https://arxiv.org/pdf/2403.01551v2#page=3)
