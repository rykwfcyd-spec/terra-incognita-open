# How small can a spanning linear set be?

<!-- summary:start -->
**In short.** A chain of subfields determines the fewest projective points a subspace can meet. The calculation can require all weights to be divisible by a given integer while ruling out extra scalar symmetries.

`self-checked` · `proof` · `computation` · `partly known` · [Algorithms and computation](../../README.md#algorithms-and-computation) · [what the labels mean](../../README.md#labels)

The full proofs are written in Japanese.
<!-- summary:end -->

## Successive projections

Weight is the dimension of the intersection with a point over the base field. Project away a point of least positive weight. If that weight exceeds one, [extending scalars](PROOF.md) makes the relative minimum weight one. The extra dimensions disappear on projection. The next weight is divisible by the degree of the new field.

The [divisibility argument](DIVISIBLE.md) gives the admissible sequences. The [minimum formula](MINIMUM.md) counts points on lines through the chosen point and attains the bound by a product of coordinate spaces. The [program](check.py) selects the largest sequence in lexicographic order.

[Extension to the largest field](SATURATION.md) works even when the starting space has a point of weight one. The [binary case](BINARY-EXTENSION.md) accounts for carries in determinant coefficients.

## Prior work

Csajbók, Marino and Pepe, Theorem 2, and De Beule et al., Theorem 3.7, treat extension for q ≥ n and N ≤ (h−1)n. A shortest interval of conjugate rows removes these restrictions. Adriaensen and Santonastaso, Theorem 6, give the prime-degree minimum.

[Source 1](https://arxiv.org/pdf/2306.07488#page=3) · [Source 2](https://arxiv.org/pdf/2611.08044#page=9)
 · [Source 3](https://cris.vub.be/ws/portalfiles/portal/121079339/2024e_Adriaensen_Santonastaso_On_the_Minimum_Size_of_Linear_Sets.pdf#page=4)
