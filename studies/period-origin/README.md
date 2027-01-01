# Which clock made an observed period?

<!-- summary:start -->
**In short.** For a fixed candidate period H, uniform separation with matched detectors requires and suffices that the intensity ratio across times at the same phase modulo H exceed R² on a set of positive measure. Without matching, the first order d at which the models disagree controls the error exponent in the bounded timing-error model. In four days of HiSPARC data, adding a fourth station reverses the threshold ordering for periods of three and four days.

`self-checked` · `proof` · `computation` · `data` · `partly known` · [Weather, earthquakes and other data](../../README.md#weather-earthquakes-and-other-data) · [what the labels mean](../../README.md#labels)

The full proofs are written in Japanese.
<!-- summary:end -->

![Sine waves at the threshold amplitude for one to four detectors whose efficiency is only known to lie between one half and one. The threshold falls from 60% to about 2.5%.](figure.svg)

[Full proof](PROOF.md) · [Verification script](check.py)

## Setting

When an observed record oscillates with period P, the period may belong to the underlying physical source, to the sampling clock, or to time-varying detector efficiencies. With a single record, aliasing, rounding, and value-dependent missingness all admit distinct explanations with identical distributions. With shifted clocks of the same instrument, separating source rate from detector efficiency reduces to graph connectivity across shared phases.

Here we study multi-detector Poisson records whose efficiencies p_i(t) are unknown functions bounded inside known intervals [a_i, b_i] ⊂ (0, 1], and determine (1) the sharp uniform separation threshold against all shorter periods, (2) the cost of losing event-level matching across detectors, and (3) exact rational composition thresholds on four days of four-station HiSPARC cosmic-ray data.

## Uniform separation boundary under unknown detector efficiency

Consider k matched detectors recording a P-periodic Poisson source of rate λ(t), with unknown efficiencies p_i(t) ∈ [a_i, b_i]. Define

    r = prod_{i=1}^k (b_i − a_i)/(b_i + a_i),     R = (1 + r)/(1 − r).

To test λ against all H-periodic alternatives (H = P/b, integer b ≥ 2) uniformly over all allowed efficiency functions p_i(t), let L(t) = max_j λ(t + jH) and l(t) = min_j λ(t + jH).

**Theorem.** Uniform separation with both worst-case errors tending to zero holds if and only if L(t) > R² l(t) on a set of positive measure. Whenever L(t) ≤ R² l(t) almost everywhere, the sum of worst-case type-I and type-II errors is at least 1 for every finite number of cycles (use the H-periodic rate g = L/R with random efficiency profiles on ever finer intervals). On the positive side, scoring each observed detection subset S by w(S) = 1 − prod_{i ∈ S}(1 − 2/(a_i + b_i)) separates λ uniformly without knowing λ's waveform or total intensity.

For two detectors with efficiencies in [1/2, 1], r = 1/9, R = 5/4, and R² = 25/16. Testing a sine wave λ(t) = C(1 + δ cos(2πt/P)) against all constant or half-period rates requires (1 + δ)/(1 − δ) > 25/16, giving the sharp threshold

    δ > 9/41 ≈ 0.219512.

At δ ≤ 9/41, no finite number of cycles can uniformly rule out a constant source (`check.py:uniform_threshold`).

## Dropping event matching reverses the error exponent

Suppose each detector outputs its own list of detection times per cycle (with timing error up to 1/32 of a cycle), and we compare keeping event-level correspondence across detectors against discarding which detections came from the same event. For k detectors with common efficiency range [a, c] with 0 < a < c < 1, let R_j be the sharp ratio for matching all j-way coincidence rates simultaneously.

Consider a source concentrated on two short intervals I₁, I₂ (width 1/32, half a cycle apart) with total source masses L M and L N satisfying R_d² < M/N ≤ R_(d−1)² for some 2 ≤ d ≤ k, tested against all shorter-period alternatives (including constant rate).

- **With matching:** the error exponent per cycle grows linearly as Θ(L), so even a single cycle (n = 1) suffices as L → ∞.
- **Without matching:** the error exponent is Θ(L^(2−d)), constant for d = 2 and **decaying** for d ≥ 3, and uniform separation over n cycles holds if and only if n L^(2−d) → ∞.

For k = d = 3, a = 1/3, c = 2/3, M = 5/4, and N = 1, we have R₂ = 7/6 and R₃ = 14/13, so R₃² = 196/169 ≈ 1.159763 < 1.25 < 49/36 ≈ 1.361111 = R₂². A half-period alternative with equal mass 9L/8 on both intervals matches the total rate and all pairwise coincidences, forcing the unmatched error exponent to shrink as 1/L (`check.py:matching_loss_witness`).

## Exact rational period thresholds on four-station HiSPARC data

The [HiSPARC public database](https://docs.hisparc.nl/publicdb/data_access.html) gives event times of cosmic-ray stations under [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/). We use stations 501, 510, 512 and 513 on 14, 21 and 30 May and 5 June 2019 (days 0, 7, 16 and 22, full days in GPS time). Events of different stations at most 2 μs apart are chained into one group. To rebuild the counts, combine seconds and nanoseconds into integer times for each day. Form connected components including singletons and count each by the union of its station bits in the listed order, least significant bit first. The table in `check.py` lists, for each day, the number of groups for each non-empty set of stations. These counts are derived from HiSPARC and carry its CC BY-SA 4.0 licence.

Over the four days the stations recorded 707,706 groups across the 15 non-empty station subsets (163,253, 176,903, 176,611 and 190,939 per day). Under independent station detection efficiencies in [1/100, 9/10] per shower type, we ask for the smallest total-variation shift γ in shower-type composition across days that allows a candidate minimal period d ≥ 1 to reproduce the observed counts.

Because two observed days share a residue modulo d only when d divides one of the pairwise gaps {6, 7, 9, 15, 16, 22}, solving the exact rational dual simplex over every divisor of these gaps plus the collision-free representative d = 23 determines the sharp threshold γ(d) for **every positive integer period d** (`check.py:hisparc_thresholds`). Comparing full four-station counts against all three-station marginals reveals a threshold-order reversal (values rounded to six decimals):

| Candidate period d | 3-station marginals γ | 4-station joint γ |
| --- | --- | --- |
| d = 1, 2, 11, 22 | 0.008673 | 0.008926 |
| d = 3 | 0.004187 | 0.004324 |
| d = 4, 8, 16 | 0.004200 | 0.004312 |
| d = 5, 15 | 0.004167 | 0.004292 |
| d = 6 | 0.004124 | 0.004253 |
| d = 7 | 0.004272 | 0.004382 |
| d = 9, 23 (all other d) | 0.000822 | 0.000894 |

At γ = 0.00419, three-station marginals admit period d = 3 (threshold about 0.00418681) while rejecting d = 4 (about 0.00419992). Adding the fourth station rejects both at 0.00419 and reverses their order: the threshold for d = 4, about 0.00431234, is below that for d = 3, about 0.00432357.

## Timing errors and detection floors

With independent errors on the circle and nonvanishing Fourier coefficients, a [shared rate of half the experimental period](half-phase.md) gives a finite list of least source periods, with no uniform bound on its size. Retaining [unfolded lags](two-lags.md) recovers the shared period when neither error characteristic function vanishes on an open interval. Compare [Kotlarski, Lemma 1](https://msp.org/pjm/1967/20-1/pjm-v20-n1-p08-s.pdf) on recovering independent summands. Under absolute error bounds, [finite reports](finite-pair-radius.md) give a cycle test whose [shortest obstruction](long-pair-cycles.md) can have any odd length above one.

For b repetitions and a feasible positive detection floor α, put L=floor((b−1)/2). The [largest ratio](detection-cost.md) of required mass with and without that floor is the smaller of 2 and (L+1)/(1+Lα). The [density constraint](floor-regularity.md) distinguishes an infimum from a feasible endpoint.

For [finite phase cells](phase-cells.md), closed efficiency intervals give [all positive repetition counts or a finite divisor-closed set](finite-periods.md). Open endpoints also permit an infinite set that excludes all multiples of selected integers apart from finitely many exceptions.

## Extra days and clock tests

[Additional HiSPARC observations](observations.md) distinguish fitting each period separately from fitting a common daily record. The fixed station comparison rejects four days and leaves six unresolved. The afternoon test of two shared response distributions misses its rejection threshold.
