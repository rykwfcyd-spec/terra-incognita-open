# Testing periodic patterns after pooling cycles

<!-- summary:start -->
**In short.** Three detectors that report every event can need more than the cube root of the pool length in independent pools for consistent testing. Both lattice support and variation along real directions enter the general test.

`self-checked` · `proof` · `computation` · `partly known` · [Laws, hidden states and energy](../../README.md#laws-hidden-states-and-energy) · [what the labels mean](../../README.md#labels)

The full proofs are written in Japanese.
<!-- summary:end -->

## Totals without cycle labels

Each event contributes one of finitely many distinct nonzero integer vectors. The independent Poisson intensities per cycle lie in one of two fixed polytopes. A pool reports the sum over L cycles. Observe m independent pools with the same unknown intensities. Event matches and cycle indices are lost.

If the polytopes intersect, a common law remains. Otherwise, as m tends to infinity, [the criterion](pooled-decide.md) gives nonnegative rational β and γ. Both worst errors can vanish exactly when m (log m)^γ / L^β diverges. The [three-detector example](pooled-fraction.md) has β=1/3 and γ=0. Another [parity example](pooled-parity.md) has β=1 and γ=2.

The [check](check.py) computes the first unequal moments and lattice indices by integer minors, including the change when one extra pattern becomes active.

## Prior work

Real closed field quantifier elimination gives a decision method for polynomial inequalities. The testing argument must first reduce Poisson overlap to a finite set of constraints.

[Source 1](https://www.math.purdue.edu/~sbasu/raag_survey2011_final-sep4-2014.pdf#page=5)
