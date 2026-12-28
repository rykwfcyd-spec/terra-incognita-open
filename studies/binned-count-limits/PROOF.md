# Proofs for the Toeplitz criterion, detection-time limits, and binned-count recovery

## 1. Two Toeplitz matrices for diffusion and minimum jump rate

Let g_k(t) = (1 − E[U_t^k])/t for the conditional phase increment U_t inside a center (before per-center time rescaling), with g_0 = 0 and g_1 → λ_1 = 1. Its second difference in k satisfies

    g_{j+1}(t) − 2 g_j(t) + g_{j−1}(t) = 2 ∫ u^j dρ_t(u),

where ρ_t is a finite positive measure on the unit circle S¹. In the limit t ↓ 0, the Toeplitz matrix T_{jk} = (1/2)(λ_{|j−k|+1} − 2 λ_{|j−k|} + λ_{||j−k|−1|}) (0 ≤ j, k ≤ m − 1, with λ_0 = 0, λ_1 = 1) is the moment matrix of a conjugate-symmetric positive measure ρ on S¹ (with ρ{1} equal to the Brownian diffusion coefficient D, and the pure-jump phase measure equal to ρ(du)/(1 − Re u) on S¹ \ {1}).

- **Positivity:** by Bochner / Carathéodory–Toeplitz theory, such a measure ρ exists iff T ≥ 0.
- **Uniqueness when T is singular:** any nonzero vector c in ker(T) yields a trigonometric polynomial P(u) = sum c_j u^j with ∫ |P(u)|² dρ(u) = 0, restricting supp(ρ) to at most m − 1 roots of P and uniquely determining ρ via its Vandermonde system. In particular, the mass at u = 1 is D = max { d ≥ 0 : T − d e_m e_m* ≥ 0 }. By the Schur complement on im(T), D > 0 iff e_m ∈ im(T), in which case D = 1 / (e_m* T⁺ e_m).
- **Singular non-diffusive counterexample:** for m = 2 and λ = (0, 1, 0), the second differences are (1, −1), so T = [[1, −1], [−1, 1]] is singular with ker(T) = span(e_2). Since e_2 ⊥ im(T), D = 0, and ρ is a point mass at u = −1 (antipodal jumps of rate 1/2).
- **Positive-definite non-Markov mixture:** when T > 0, both D = 0 (pure jump, attainable since −Λ restricted to e_{m+1}^⊥ equals 2T) and D = 1/(e_m* T⁻¹ e_m) > 0 exist with identical λ_0, ..., λ_m and distinct λ_k for some k > m. Mixing the two models with equal weights preserves the uniform phase marginal and all λ_0, ..., λ_m, while the k-th phase multiplier at time 2t differs from the square of the time-t multiplier by (e^{−a t} − e^{−b t})²/4 > 0, breaking phase-only Markovianity.
- **Minimum pure-jump rate:** a symmetric jump measure ν on S¹ \ {1} of total mass c satisfies ∫ (1 − u^k) dν = λ_k iff the (m + 1) × (m + 1) Toeplitz matrix c e_{m+1} e_{m+1}* − Λ is positive semidefinite (with no atom at 1 at the infimum). Hence c* = min { c : c e_{m+1} e_{m+1}* − Λ ≥ 0 }.

## 2. Single-record detection time, timing jitter, and binned switch counts

Let the target be the 46-dimensional forced-diffusion law and consider equilibrium pure-jump competitors with mean jump rate A ≥ 1 and minimax error δ ∈ (0, 1/4).

1. **Exact switch times: U ≍ (A/δ)⁵ (1 + log(1/δ)).** From the Hellinger scaling δ_H ≍ A^(−2/5) over a unit window (equivalently squared Hellinger distance ≍ A^(−4/5) at fixed path error, sharpened to the fifth-power local score variance via the short double-switch statistic), distinguishing the target from all activity-A equilibrium chains requires and achieves U ≍ (A/δ)⁵ (1 + log(1/δ)) using unit-window score averages and total switch counts (extending to general candidates via finite path partitions without assuming a mixing-time bound). Allowing dissipation S balances the 91-time exponent s^(−4/13) against A, leaving long-time residual error weight Θ(min(1, A, A^(9/13) S^(4/13))).
2. **Timing jitter: τ ≍ (δ/A)^(11/4).** Shifting switch times by at most τ preserves the short double-switch statistic of duration ~ M⁻² (where M = (A/δ)^(1/4) is the effective phase grid size) as long as τ ≪ M^(−11) / ... specifically τ = O((δ/A)^(11/4)). Conversely, an explicit leaf-time transport map shifting switch times by Θ((δ/A)^(11/4)) erases the short-gap defect while preserving switch order and counts.
3. **Binned switch counts: U ≍ ((A/δ)⁵ + b (A/δ)^(11/2)) (1 + log(1/δ)).** Compressing exact switch times into counts per bin of width b collapses pairs of switches inside the same bin into a triangular time integral. The resulting information loss adds the term b (A/δ)^(11/2) = b M²² (comparing to M²⁰ = (A/δ)⁵, crossing over at b ~ M⁻² = (δ/A)^(1/2)). Under dissipation S, canceling the low-order bin-count moments via auxiliary angles and rare signed-coefficient states fixes the sharp dissipation threshold S ≍ δ min(M⁻⁹, M⁻¹¹/b) across all bin widths up to polynomial observation time.

## 3. Inverse recovery under bounded same-color flow asymmetry

Fix bin width b > 0, horizon T > 0, mean jump rate A, m bins (total duration U = m b), joint bin-count TV error ε, and same-color flow asymmetry κ⁰ = (1/2) ∫ (√dJ⁰ − √d(J⁰)^t)² ≤ K.

- **Upper bound.** Condition on the common bin-count event W of probability p ≥ 1 − ε to build a stationary conditioned process Q' with κ⁰(Q') ≤ C(K + 1/U). In the window-start comparison for g = √(ν_s/π) ≤ p^(−1/2), splitting the generator into same-color and cross-color edges bounds the same-color L¹(π) term by

      sum^0 |j_{xy} − j_{yx}| |g_y² − g_x²| ≤ 8 √(K E(g) / p),

  contributing only O_b(√(K/m)) to the averaged window error (independent of A). Applying the internal-defect contraction on the first l_1 = floor(c min(m, log(1/ε), log(1/K))) bins of the original chain and on the first l_2 = floor(c min(log m, log(1/K))) bins of Q', and taking the smaller of the two bounds together with the return cost ε + C_T / √m, yields D ≤ C (ε + f_A(log n)) with n = min{m, log(m/ε), log(1/K)} and f_A(x) = min(1, A/x)/x. Because 2 κ⁰ ≤ D(J⁰ ‖ (J⁰)^t), the same upper bound holds under relative-entropy asymmetry ≤ K.
- **Matching lower bound.** Symmetric candidates (K = 0) already achieve c (ε + f_A(log min(m, log(m/ε)))). For K > 0, inserting a vanishing mass of four-state internal rotations with signed Fourier-canceling frequencies along a logarithmic band keeps D(J⁰ ‖ (J⁰)^t) ≤ K and matches every bin-count distribution of every length exactly (ε = 0, m = ∞) while leaving a [0, T] path TV distance at least c f_A(log log(1/K)). Taking the maximum of the two constructions matches the upper bound up to constants depending only on b, T and the target.
