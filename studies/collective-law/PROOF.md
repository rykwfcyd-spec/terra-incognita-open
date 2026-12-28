# Proofs for aggregate-count minimax bounds and finite-horizon complexity transitions

## 1. Finite-population minimax total variation bounds

Let individual i ∈ {1, ..., n} keep its state X_i(t) ∈ {0, 1} with probability r_i ∈ [0, 1 − δ] and otherwise draw Bernoulli(1/2). Write S(t) = sum_i X_i(t).

### Two-person exact calculation

Take n = 2 with r_1 = 3/4, r_2 = 1/4. A single step preserves state 1 (or 0) with probabilities p_1 = 3/4 + 1/8 = 7/8 and p_2 = 1/4 + 3/8 = 5/8, and flips with probabilities 1/8 and 3/8. Conditioning on S(0) = 2 and S(1) = 1:

    P(X(1) = (1, 0) | S(0) = 2, S(1) = 1) = (7/8)(3/8) / [(7/8)(3/8) + (1/8)(5/8)] = 21/26,
    P(X(1) = (0, 1) | S(0) = 2, S(1) = 1) = 5/26.

From (1, 0), S(2) takes values (0, 1, 2) with probabilities (5/64, 38/64, 21/64) and mean 5/4; from (0, 1), (21/64, 38/64, 5/64) and mean 3/4. Mixing with weights (21/26, 5/26) gives

    P_+(S(2) = 0, 1, 2) = (105/832, 494/832, 233/832),   E_+[S(2)] = 15/13.

By 0 ↔ 1 symmetry, starting from S(0) = 0 gives P_-(S(2) = 0, 1, 2) = (233/832, 494/832, 105/832) and E_-[S(2)] = 11/13. Hence TV(P_+, P_-) = (233 − 105)/832 = 2/13. By the triangle inequality, any predictor Q depending only on S(1) = 1 satisfies max(TV(Q, P_+), TV(Q, P_-)) ≥ TV(P_+, P_-)/2 = 1/13, attained by Q = (P_+ + P_-)/2.

### General group-level scaling

Partition the population into observed groups g of size n_g with observed current count k_g, weight w_g = k_g(n_g − k_g)/n_g², and within-group retention variance V_g, and define I(k) = sum_g n_g w_g² V_g².

Under the one-step history P_+ from all-1 in each group, conditioning on count k_g weights each individual i by the odds (1 + r_i)/(1 − r_i), shifting individual i's posterior inclusion probability relative to the uniform allocation k_g/n_g by Θ_δ(w_g (r_i − r̄_g)). Summing r_i over the population shifts the next-step mean E_+[S(2)] − E_-[S(2)] by Θ_δ(sum_g n_g w_g V_g), while the one-step conditional variance is Θ_δ(sum_g n_g w_g). Comparing the mean shift against the standard deviation (and applying Le Cam's bound for Poisson-binomial laws) gives TV(P_+^1, P_-^1) ≥ c min(1, √I(k)). Conversely, any history induces an exponential tilt over configurations compatible with count k_g whose KL divergence from the uniform law is bounded uniformly in h by C' I(k) via contraction of the retention channel, yielding sup_{a, b} TV(P_a^h, P_b^h) ≤ C min(1, √I(k)) by Pinsker's inequality.

## 2. Residual 1/√n total variation gap with matched conditional means

Set n = 16 L², with 4L individuals at retention 1/4, 4L at retention 3/4, and n − 8L at retention 0. Switch to signed spins σ_i ∈ {−1, +1} so today's sum is 0. Under History A (sums 0 at t = −2 and t = −1), every retention class has exact posterior mean M_s = 0 and next-day conditional variance V(A).

Under History B (all +1 at t = −2, and yesterday's average spin y ∈ (−1, 1)), because the fraction of retention-0 individuals tends to 1, conditioning on yesterday's sum y n and today's sum 0 induces external tilts whose tanh values satisfy tanh(h_{-1}) = y + O(1/√n) and tanh(h_0) = O(1/√n). For a single spin of retention s starting at +1 at t = −2, the weighted two-step transition gives conditional today-mean

    M_s(y) = s (y + s) / (1 + y s) + O(1/√n).

The next-day predicted signed sum (divided by √n) is g_n(y) = (1/4) M_{1/4} + (3/4) M_{3/4} → g(y) = sum_{s ∈ {1/4, 3/4}} s² (y + s)/(1 + y s). Clearing denominators yields 24 y² + 95 y + 56 = 0, whose unique root in (−3/4, −1/4) is y_* = (−95 + √3649)/48 ≈ −0.7206884741. Rounding n(1 + y_n)/2 to the nearest integer leaves a next-day mean gap O(1/n).

However, each spin with nonzero mean M_s loses M_s² from its conditional variance: the normalized next-day variance gap is

    √n [Var(A) − Var(B)] → D = sum_{s ∈ {1/4, 3/4}} s² M_s(y_*)² ≈ 0.00257520489743.

In the local central limit expansion on the lattice of spacing 2/√n, the matched means and identical third cumulants cancel to o(1/√n), leaving the variance difference

    lim_{n → ∞} √n TV(P_A, P_B) = (D / 4) int_{-∞}^{∞} |x² − 1| φ(x) dx = φ(1) D ≈ 0.000623124195,

using int_{-∞}^{∞} |x² − 1| φ(x) dx = 4 φ(1).

## 3. Fine-horizon log-symbol phase transition and circle-potential bounds

Let T = t log n (1/2 < t < 1), c = 1/(2t) ∈ (1/2, 1), past length m/T → ∞, future horizon h/T → a ∈ (0, ∞), and retention spectrum densely filling K ⊂ (0, 1).

1. **Threshold Δ(a) > c.** Predicting the h future means up to precision n^(−t) corresponds to a weighted logarithmic-energy equilibrium problem (ρ, ξ) on K and the unit circle with value W(a) T². The covariance matrix over h steps adds 2h − 1 power directions shifted by (s − r)². A first-variation test against signed circle measures π shows that the covariance directions create new distinguishable coordinates at precision n^(−t) (raising L_n/T² strictly above W(a)) if and only if the circle-potential excess Δ(a) > c. At Δ(a) = c, the first variation vanishes and no order-T² increase occurs.
2. **Second-order logarithmic law near Δ(a) = c.** Write g = Δ(a) − c ↓ 0 and let p = |π|.
   - *Upper bound:* Decomposing the circle variation λ = (P σ) ω + η − ξ − π gives J(μ, η, π) − W(a) = g p − int (Φ − b) dπ − int (Λ − Φ) dη − G(σ) − (1/2) sum_{j ≥ 1} |λ_j|²/j. Near θ = 0, Φ(e^{iθ}) − b ≥ c_1 θ², while the H^(−1/2) circle energy of a measure supported on an arc of width √p grows as (p²/4) log(1/p). Optimizing over p ∼ 2g / log(1/g) yields the upper bound g² / [log(1/g) + log log(1/g) + O(1)].
   - *Lower bound:* Placing conjugate pole pairs at R ζ_l just outside the (h − 1)-th roots of unity along an arc of width √p and extracting individual poles via discrete Fourier transform over the first h − 1 covariance powers eliminates the real-pole Cauchy-determinant loss, matching g² / [log(1/g) + log log(1/g) + O(1)].
3. **Exact attainment criterion for S(a, c).** Using the common rational multiplier u(s) = α(1 − R^(−B)) / (1 − (s/R)^B) with B = 2h − 1 and R = 1 + T^(−2) places poles on the finer (2h − 1)-root grid across all covariance rows simultaneously. Because the uniform spacing on the unit circle carries maximum density 2a per unit T, the unique optimal negative measure π of the single-measure potential problem S(a, c) is realizable without excess loss if and only if ‖π‖_∞ ≤ 2a. When ‖π‖_∞ > 2a, the finite-row constraint activates a second circle measure χ, strictly reducing limsup L_n / T² below S(a, c).
