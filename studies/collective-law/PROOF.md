# Proofs for aggregate-count minimax bounds and the equal-mean residual gap

## 1. Finite-population minimax total variation bounds

Let individual i ∈ {1, ..., n} keep its state X_i(t) ∈ {0, 1} with probability r_i ∈ [0, 1 − δ] (fixed δ > 0) and otherwise draw Bernoulli(1/2). Write S(t) = sum_i X_i(t).

### 1.1 Exact two-person example

Take n = 2 with r_1 = 3/4, r_2 = 1/4. A single step preserves state 1 (or 0) with probabilities p_1 = 7/8 and p_2 = 5/8, and flips with probabilities 1/8 and 3/8. Conditioning on S(0) = 2 and S(1) = 1:

    P(X(1) = (1, 0) | S(0) = 2, S(1) = 1) = (7/8)(3/8) / [(7/8)(3/8) + (1/8)(5/8)] = 21/26,
    P(X(1) = (0, 1) | S(0) = 2, S(1) = 1) = 5/26.

From (1, 0), S(2) takes values (0, 1, 2) with probabilities (5/64, 38/64, 21/64) and mean 5/4; from (0, 1), (21/64, 38/64, 5/64) and mean 3/4. Mixing gives

    P_+(S(2) = 0, 1, 2) = (105/832, 494/832, 233/832),   E_+[S(2)] = 15/13.

By 0 ↔ 1 symmetry, starting from S(0) = 0 gives P_-(S(2) = 0, 1, 2) = (233/832, 494/832, 105/832) and E_-[S(2)] = 11/13. Hence TV(P_+, P_-) = (233 − 105)/832 = 2/13. For any history, the posterior weight on (1, 0) lies in [5/26, 21/26], so the uniform allocation Q = (P_+ + P_-)/2 achieves minimax error 1/13 across all histories.

### 1.2 Pairwise posterior ratio bound

Focus first on a single group of size n with current count k. For any configuration x with x_i = 1, x_j = 0 and r_i ≥ r_j, let x' swap x_i and x_j, and set a_i = (1 + r_i)/(1 − r_i). Conditioning on the trajectories of all other individuals fixes the sum sequence of {i, j}. If their sum is 1 throughout, both orientations have equal weight. Otherwise, at the start of the final stretch of sum 1, the orientation ratio (10 vs 01) enters at a_i/a_j (if the preceding sum was 2) or a_j/a_i (if 0). Each subsequent step keeping sum 1 contracts the orientation bias by (a_i a_j − 1)/(a_i a_j + 1) = (r_i + r_j)/(1 + r_i r_j) ∈ [0, 1) with total probability independent of orientation. Averaging over all trajectories of the remaining individuals preserves the bounds

    a_j / a_i ≤ π(x) / π(x') ≤ a_i / a_j,                                  (2)

and hence |π(x) − π(x')| ≤ C_δ |r_i − r_j| π(x). The one-step histories P_± realize π_±(x) ∝ ∏_{x_i = 1} a_i^{±1}, attaining both endpoints of (2) simultaneously on every pair.

### 1.3 Horizon-uniform upper bound via exchange semigroup

Let W_x be the h-step future count-sequence law starting from configuration x (0 < k < n). Swapping x_i ≠ x_j alters only the single-step transition of {i, j} while leaving all subsequent kernels identical, so W_x / W_{x'} is bounded uniformly by a constant depending only on δ, and Hellinger(W_x, W_{x'}) ≤ C |r_i − r_j| / √n (the two-individual swap changes the next-step mean by O(|r_i − r_j|) inside a sum of variance Θ_δ(n)).

Introduce the continuous-time auxiliary exchange semigroup T_s that swaps every unordered pair {i, j} at rate 1/n, and set F_s = sum_x π(x) (T_s W)_x, interpolating from F_0 = P_{history}^h to F_∞ = P_0^h (the uniform-allocation law). Fix a pair {i, j} and write A = {x_i ≠ x_j}. Applying a random permutation before W changes any x, x' by at most one swap, so (T_s W)_x / (T_s W)_{x'} is also bounded uniformly; comparing all pairs within two swaps gives sum_{x ∈ A} π(x) (T_s W)_x ≤ C w F_s, where w = k(n − k)/n². Letting z be the time-s configuration with {i, j} frozen, we have (T_s W)_x − (T_s W)_{x'} = e^{−s} E_x[W_z − W_{z'}] and (T_s W)_x ≥ e^{−s} E_x[W_z] on A. Differentiating F_s yields dF_s/ds = −(1/(2n)) sum_{i < j} G_{ij} with G_{ij} = e^{−s} sum_{x ∈ A} (π(x) − π(x')) E_x[W_z − W_{z'}]. Applying Cauchy–Schwarz with weight e^{−s} sum_{x ∈ A} π(x) E_x[W_z + W_{z'}] ≤ C w F_s and (2) gives

    sum_{future paths} G_{ij}² / F_s ≤ C w e^{−s} |r_i − r_j|² sum_{x ∈ A} π(x) E_x[Δ(W_z, W_{z'})] ≤ C' w² e^{−s} |r_i − r_j|⁴ / n,

where Δ(P, Q) = sum (P − Q)²/(P + Q) ≤ 2 Hellinger²(P, Q). Taking square roots and summing over all pairs gives

    ‖d√F_s / ds‖_2 ≤ C'' e^{−s/2} w √n V,

where V = (1/(2n²)) sum_{i, j} (r_i − r_j)² is the retention variance. Integrating over s ∈ [0, ∞) bounds Hellinger(P_{history}^h, P_0^h) ≤ C_1 √(n w² V²). Across independent groups, summing squared Hellinger distances gives Hellinger(P_{history}^h, P_0^h) ≤ C_1 √I(k), and passing through P_0^h yields sup_{a, b} TV(P_a^h, P_b^h) ≤ C min(1, √I(k)).

### 1.4 One-step lower bound via weighted statistic and fourth-moment truncation

For one group, E[Y | x] = n(1 − r̄)/2 + sum_i r_i x_i gives the exact mean shift

    E_+[Y] − E_0[Y] = (1/n) sum_{i < j} [(r_i − r_j)² / (1 − r_i r_j)] π_+(x_i ≠ x_j) ≍_δ n w V,

since every pair probability π_+(x_i ≠ x_j) is within constant factors of the average 2k(n − k)/(n(n − 1)) by (2). Under π_+, π_-, π_0, the conditional variance of Y given x is O(n) and its centered fourth moment is O(n²); pairing two independent copies x, y and conditioning on x + y expresses sum r_i(x_i − y_i) as a bounded-coefficient independent sign sum, bounding the unconditional variance by C n and centered fourth moment by C n².

Now form the weighted linear statistic F = sum_g w_g V_g Y_g across all groups (assuming I = I(k) > 0). Between P_+^1 and P_-^1 (and similarly P_+^1 vs P_0^1), the mean gap is Θ_δ(I), the variance is O(I), and the centered fourth moment is O(I²). For large I, thresholding at the midpoint yields TV ≥ 1 − C/I. For 0 < I ≤ 1, center F at the midpoint of the two means and divide by √I to form Z, which has mean gap Θ_δ(√I) and fourth moment O(1) under both laws. Truncating Z to [−B, B] loses at most C Hellinger(P_+^1, P_-^1)/B ≤ C' √I/B in expected difference by Cauchy–Schwarz (using the upper bound Hellinger ≤ C_1 √I). Choosing B a sufficiently large constant leaves an expected difference ≥ c √I for a bounded function of range 2B, proving TV(P_+^1, P_-^1) ≥ c min(1, √I(k)).

## 2. Residual 1/√n total variation gap with matched conditional means

Set n = 16 L², with 4L individuals at retention 1/4, 4L at retention 3/4, and n − 8L at retention 0. Switch to signed spins σ_i ∈ {−1, +1} so today's sum is 0, and normalize tomorrow's signed sum as Z = (2 S_next − n)/√n. Under History A (counts n/2 at t = −2 and t = −1), every retention class has exact posterior mean M_s = 0.

Under History B (all +1 at t = −2, and yesterday's average spin y ∈ (−1, 1)), because the fraction of retention-0 individuals tends to 1, conditioning on yesterday's sum y n and today's sum 0 induces external tilts satisfying tanh(h_{-1}) = y + O(1/√n) and tanh(h_0) = O(1/√n). For a spin of retention s starting at +1 at t = −2, the weighted two-step transition gives conditional today-mean

    M_s(y) = s (y + s) / (1 + y s) + O(1/√n).

The conditional expectation of Z is g_n(y) = (1/4) M_{1/4} + (3/4) M_{3/4} → g(y) = sum_{s ∈ {1/4, 3/4}} s² (y + s)/(1 + y s). Solving g(y) = 0 gives 24 y² + 95 y + 56 = 0, with unique root y_* = (−95 + √3649)/48 ≈ −0.7206884741 in (−3/4, −1/4). Choosing yesterday's integer count closest to n(1 + y_n)/2 matches E[Z] between Histories A and B to O(1/n).

However, each spin with nonzero conditional mean M_s loses M_s² from its conditional variance: the normalized variance gap of Z is

    √n [Var_A(Z) − Var_B(Z)] → D = sum_{s ∈ {1/4, 3/4}} s² M_s(y_*)² ≈ 0.00257520489743.

In the local central limit expansion on the lattice of spacing 2/√n, the matched means and identical third cumulants cancel to o(1/√n), leaving

    lim_{n → ∞} √n TV(P_A, P_B) = (D / 4) int_{-∞}^{∞} |x² − 1| φ(x) dx = φ(1) D ≈ 0.000623124195,

since int_{-∞}^{∞} |x² − 1| φ(x) dx = 4 φ(1).
