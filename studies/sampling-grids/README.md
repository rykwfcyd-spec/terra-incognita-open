# When do sampling grids determine an unknown periodic waveform?

<!-- summary:start -->
**In short.** Three suitably spaced sampling runs determine both shape and period. A lattice criterion describes every ambiguity for point samples and interval averages.

`self-checked` · `proof` · `partly known` · [Networks and what observers can see](../../README.md#networks-and-what-observers-can-see) · [what the labels mean](../../README.md#labels)

The full proofs are written in Japanese.
<!-- summary:end -->

## A third sampling run can remove an alias

Measure a continuous periodic function at every $s_i+n\Delta_i$ for integers $n\ge0$, with known starts and positive spacings. Alternatively measure the integral between consecutive samples, allowing locally integrable periodic functions up to equality almost everywhere. Neither the shape nor the period is given.

With a finite set of runs starting together, **three pairwise irrational spacing ratios suffice**. More precisely, one needs three spacings with every pair having irrational ratio. Two spacings 1 and $\sqrt 2$ also suffice if the first run is repeated with a start shifted by $\sqrt 3$. Finite runs of rational spacings cannot give this guarantee, even with different starting times.

## The complete obstruction

For any nonempty family of runs, even an infinite family, uniqueness fails exactly when at least one of the following holds.

- For point values, all sample times together miss an open arc modulo some positive number. For integrals, use instead the condition that every spacing is an integer multiple of a common positive step.
- The runs split into two nonempty groups. Each group lies on a single translated lattice, including every starting time. The two lattice steps have irrational ratio.

Every obstruction admits positive waveforms with different least periods and identical records. Only the first obstruction allows a constant to mimic a varying signal. An example separating the observation modes uses spacing 1 with starts dense in the unit interval. Point values determine the waveform, while integrals lose every zero-mean component of period 1.

[The proof](PROOF.md) reduces two incommensurate periods to a rotation or reflection of the circle. [Hall, Reimann and Rice](https://live-statistics.pantheon.berkeley.edu/tech-reports/562) study estimation with noisy irregular observations. Here each run supplies an infinite sequence of exact measurements.

## Recovering the joint law

For locally finite records with no fixed atoms, each stationary or periodic in law, the [criterion](cut-families.md) is exact. For every length D and mesh tolerance ε, some single run must contain a stretch of length D in which every open interval of length ε contains a cut. The counts between cuts must have a known joint law in that run.

The [uniqueness of a point process from joint counts](https://stoch.math.kit.edu/img/Last/lastpenrose2017.pdf) applies once the cuts can approximate every distinguishing collection of intervals. Compact recurrence aligns two possibly incommensurable periods. If the condition fails, a perturbation of relative positions cancels on integrating just one unresolved point. Even with constant mean, every prescribed positive least distribution period can then mimic stationary Poisson counts.

## A tidal alias in Boston

[Two predictions for Boston](boston.md) pass on separate starting phases of the same tide record. The errors measure distances between fitted wave coefficients.
