# Reverse current in a driven exclusion ring

<!-- summary:start -->
**In short.** Particles leave each site at a rate set by a traveling wave. Current runs against the wave at all speeds on rings of three and four sites and, for bounded amplitudes and densities away from zero and one, on all sufficiently large rings.

`self-checked` · `proof` · `computation` · `partly known` · [Laws, hidden states and energy](../../README.md#laws-hidden-states-and-energy) · [what the labels mean](../../README.md#labels)

The full proofs are written in Japanese.
<!-- summary:end -->

## A current over a full cycle

Each particle at site i attempts to move to each neighbor at rate k exp(A cos(2πi/N − ωt)). An occupied destination blocks the move. In the periodic law count the expected net crossings of a single edge, positive along the wave. Assume 2 ≤ M < N and k, A, ω positive.

[Three sites](triangle.md) and [one vacancy on four sites](square.md) admit direct sign proofs. With [two particles on four sites](four-cert.md), analytic estimates leave 104 closed boxes. A residual bound covers each entire box. For five through seven sites a [Fourier certificate](sign.md) gives a negative current for every allowed particle count when A and k/ω both lie between 999/1000 and 1001/1000.

For [large rings](large-ring.md), fix a finite amplitude ceiling and positive lower bounds on both occupied and empty fractions. The threshold then works for every positive speed, including sequences where the amplitude tends to zero. The sign over the remaining finite rings is open.

## Prior work

Marathe, Jain and Dhar study pumps with symmetric departure rates. Chaudhuri analyzes weak driving for model A. The finite certificates keep every configuration and the large-ring argument allows speed and amplitude to vary with ring size.

[Source 1](https://arxiv.org/pdf/0809.2468) · [Source 2](https://arxiv.org/pdf/1506.07855)
