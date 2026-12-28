# Predicting future population counts when individual identities are hidden

<!-- summary:start -->
**In short.** When independent two-state individuals have different persistence probabilities and only the aggregate count is observed, the current count does not determine the future law. Even with two individuals and identical current count, two past counts force a minimax total variation error of 1/13. Even when two histories match both the current count and the next-day conditional mean, a total variation gap of 0.000623124/sqrt(n) remains. Over a horizon h ~ a T with T = t log n, predicting the joint future law requires strictly more log-symbols at order T^2 than predicting means if and only if Delta(a) > 1/(2t), with second-order excess g^2 / [log(1/g) + log log(1/g) + O(1)] near the threshold.

`self-checked` · `proof` · `computation` · `no match found` · [Laws, hidden states and energy](../../README.md#laws-hidden-states-and-energy) · [what the labels mean](../../README.md#labels)
<!-- summary:end -->

[Full proof](PROOF.md) · [Verification script](check.py)

## Setting

Consider n independent two-state individuals. At each time step, individual i keeps its state (0 or 1) with retention probability r_i ∈ [0, 1 − δ] and otherwise redraws independently from Bernoulli(1/2). Only the aggregate count k of individuals in state 1 is observed at each step; individual identities are hidden.

How accurately can the future count distribution be predicted from past aggregate counts alone, and how many distinct summary symbols are needed as the precision scales as n^(−t)?

## Hidden individual identities force a minimax error

Even when the current count k is fixed, two histories leading to k induce different posterior mixtures over which individuals occupy state 1.

Take two individuals with retention probabilities r₁ = 3/4 and r₂ = 1/4, and fix today's count at k = 1. Starting from yesterday's count 2 (both in state 1) yields posterior probability 21/26 that the slower individual is in state 1, giving next-step count probabilities (105/832, 494/832, 233/832) and mean **15/13**. Starting from yesterday's count 0 gives the symmetric probabilities (233/832, 494/832, 105/832) and mean **11/13**. The total variation distance between the two next-step laws is 128/832 = 2/13, so every count-only predictor suffers minimax total variation error at least **1/13** (`check.py:two_person_minimax`).

In general, for groups of size n_g with current counts k_g, weights w_g = k_g(n_g − k_g)/n_g², and within-group retention variance V_g, let I(k) = sum_g n_g w_g² V_g². For every horizon h ≥ 1, the worst-case total variation over all histories reaching current count k satisfies

    c min(1, √I(k)) ≤ sup_{a, b at k} TV(P_a^h, P_b^h) ≤ C min(1, √I(k)),

with positive constants c, C depending only on δ, already achieved between the one-step histories from all-1 and all-0.

## Matching the next-day mean still leaves a 1/sqrt(n) gap

Even matching both today's count and tomorrow's conditional mean does not eliminate the discrepancy between histories. Consider n = 16L² individuals: 4L with retention 1/4, 4L with retention 3/4, and the remaining n − 8L with retention 0. Today's count is n/2. Compare two two-day histories:

- **History A:** counts n/2 two days ago and n/2 yesterday.
- **History B:** all n individuals in state 1 two days ago, and yesterday's count chosen near n(1 + y_*)/2 so that the predicted next-day mean matches History A to within O(1/n).

Solving 24 y² + 95 y + 56 = 0 yields the unique root y_* = (−95 + √3649)/48 ≈ −0.7206884741, corresponding to yesterday's fraction 0.139655763 of 1s. Although the conditional next-day means agree to O(1/n), the conditional variances differ by D/√n where

    D = sum_{s ∈ {1/4, 3/4}} s² [s(y_* + s)/(1 + y_* s)]² ≈ 0.00257520489743.

Passing to the integer lattice normal approximation gives

    lim_{n → ∞} √n TV(P_A, P_B) = φ(1) D ≈ 0.000623124195 > 0,

where φ(1) = exp(−1/2)/√(2π) ≈ 0.241970724519 is the standard normal density at 1 (`check.py:equal_mean_gap`). Below this O(1/√n) precision scale, any accurate summary must track covariance directions in addition to means.

## Phase transition between predicting means and joint laws

Now set precision n^(−t) with 1/2 < t < 1, T = t log n, c = 1/(2t), past length m/T → ∞, and future horizon h/T → a ∈ (0, ∞), with retention rates densely spanning an interval K. Write W(a) T² for the leading natural-log symbol count needed to predict only future means, and L_n for the minimum natural-log symbol count needed to predict the full joint future law.

1. **Sharp threshold:** L_n exceeds W(a) T² at order T² if and only if Δ(a) > c = 1/(2t); at equality Δ(a) = c there is no order-T² excess.
2. **Second-order logarithmic law near the threshold:** Letting g = Δ(a) − c → 0+ (after n → ∞), both liminf and limsup of L_n / T² − W(a) equal

       g² / [log(1/g) + log log(1/g) + O(1)],

   achieved by placing conjugate complex poles just outside the (h − 1)-th roots of unity and isolating them by discrete Fourier transform without real-pole product loss.
3. **Exact single-measure attainment criterion:** Let S(a, c) be the circle-potential upper bound with unique optimal negative measure π. Then

       limsup_{n → ∞} L_n / T² = S(a, c)   if and only if   ‖π‖_∞ ≤ 2a,

   where ‖π‖_∞ is the density of π relative to uniform probability on the unit circle; whenever ‖π‖_∞ > 2a, a second circle measure χ strictly lowers the attainable rate below S(a, c).

In `check.py:interval_turn_bounds`, 98-digit fixed-point integer interval arithmetic certifies the global one-bit turn inequalities (`small turn` 0.00799688 > 0, `large center` 0.12306472 > 0, `front` 0.09150906 > 0.09, and exhaustive branch-and-bound subdivision across the full (a, m) plane in 490 + 51 + 16 certified cells).
