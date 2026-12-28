# Predicting future population counts when individual identities are hidden

<!-- summary:start -->
**In short.** When independent two-state individuals have different persistence probabilities and only the aggregate count is observed, the current count does not determine the future law. Even with two individuals and identical current count, two past counts force a minimax total variation error of 1/13, and for general groups the worst-case total variation over every horizon scales as min(1, sqrt(I(k))). Even when two histories match both today's count and tomorrow's conditional mean, a total variation gap of 0.000623124/sqrt(n) remains.

`self-checked` · `proof` · `computation` · `no match found` · [Laws, hidden states and energy](../../README.md#laws-hidden-states-and-energy) · [what the labels mean](../../README.md#labels)
<!-- summary:end -->

[Full proof](PROOF.md) · [Verification script](check.py)

## Setting

Consider n independent two-state individuals partitioned into observed groups g of size n_g. At each step, individual i keeps its state (0 or 1) with retention probability r_i ∈ [0, 1 − δ] (fixed δ > 0) and otherwise redraws independently from Bernoulli(1/2). Only the aggregate count k_g of individuals in state 1 in each group is observed; individual identities are hidden.

How accurately can the future count distribution be predicted from the current counts alone, and does matching tomorrow's predicted mean eliminate the dependence on past counts?

## Hidden individual identities force a minimax error

Even when the current count k is fixed, different past count histories induce different posterior mixtures over which individuals currently hold state 1.

Take two individuals with retention probabilities r₁ = 3/4 and r₂ = 1/4, and fix today's count at k = 1. Starting from yesterday's count 2 (both in state 1) yields posterior probability 21/26 that the slower individual is in state 1, giving next-step count probabilities (105/832, 494/832, 233/832) and mean **15/13**. Starting from yesterday's count 0 gives the symmetric probabilities (233/832, 494/832, 105/832) and mean **11/13**. The total variation distance between the two next-step laws is 128/832 = 2/13, so every count-only predictor suffers minimax total variation error at least **1/13**, attained by predicting from the uniform allocation (`check.py:two_person_minimax`).

For general groups g of size n_g with current count k_g, weight w_g = k_g(n_g − k_g)/n_g², and within-group retention variance V_g, define

    I(k) = sum_g n_g w_g² V_g².

Let P_+^h and P_-^h be the h-step future laws following the one-step histories from all-1 and all-0 in every group, respectively. Then for constants c, C > 0 depending only on δ and every horizon h ≥ 1,

    c min(1, √I(k)) ≤ TV(P_+^1, P_-^1) ≤ TV(P_+^h, P_-^h) ≤ sup_{a, b at k} TV(P_a^h, P_b^h) ≤ C min(1, √I(k)).

The one-step histories from all-1 and all-0 already achieve the sharp worst-case order across all finite histories and all future horizons.

## Matching the next-day mean still leaves a 1/sqrt(n) gap

Even matching both today's count and tomorrow's conditional mean does not eliminate the discrepancy between histories. Consider n = 16L² individuals: 4L with retention 1/4, 4L with retention 3/4, and the remaining n − 8L with retention 0. Today's count is n/2. Work in normalized signed-sum units Z = (2 S_next − n)/√n, and compare two two-day histories:

- **History A:** counts n/2 two days ago and n/2 yesterday (zero conditional mean).
- **History B:** all n individuals in state 1 two days ago, and yesterday's count chosen near n(1 + y_*)/2 so that the conditional expectation of Z matches History A to O(1/n) (corresponding to O(1/√n) in raw headcount).

Solving 24 y² + 95 y + 56 = 0 yields the unique root y_* = (−95 + √3649)/48 ≈ −0.7206884741, corresponding to yesterday's fraction 0.139655763 of 1s. Although the conditional expectations of Z match, the conditional variances of Z differ by D/√n where

    D = sum_{s ∈ {1/4, 3/4}} s² [s(y_* + s)/(1 + y_* s)]² ≈ 0.00257520489743.

Passing to the integer lattice normal approximation gives

    lim_{n → ∞} √n TV(P_A, P_B) = φ(1) D ≈ 0.000623124195 > 0,

where φ(1) = exp(−1/2)/√(2π) ≈ 0.241970724519 is the standard normal density at 1 (`check.py:equal_mean_gap`).

To confirm the finite-n asymptotics directly without relying on the local CLT alone, `check.py:finite_n_dp` computes exact next-day count PMFs for n = 4,096 (L = 16), n = 16,384 (L = 32), and n = 65,536 (L = 64) via saddlepoint-tilted posteriors and FFT convolution: `√n TV(P_A, P_B)` decreases monotonically from 0.0018143 at L = 16 to 0.0012482 at L = 32 and 0.0009435 at L = 64, with Richardson extrapolation (L = 32, 64) giving **0.0006389** (approaching the theoretical limit 0.0006231; exact variance gap converging toward D = 0.0025752), confirming the O(1/√n) scaling and exact prefactor.
