# Proofs for uniform period separation, matching loss, and exact HiSPARC thresholds

## 1. Sharp R² boundary for uniform separation under unknown efficiencies

Let k detectors independently detect each Poisson event at time t with unknown efficiencies p_i(t) ∈ [a_i, b_i] ⊂ (0, 1]. Set m_i = (a_i + b_i)/2, δ_i = (b_i − a_i)/2, r_i = δ_i/m_i = (b_i − a_i)/(b_i + a_i), r = prod_{i=1}^k r_i, and R = (1 + r)/(1 − r).

**Impossibility when L ≤ R² l a.e.** Let H = P/b (integer b ≥ 2), L(t) = max_{0 ≤ j < b} λ(t + jH), and l(t) = min_{0 ≤ j < b} λ(t + jH). Set g(t) = L(t)/R, extended H-periodically. Then L(t)/R ≤ g(t) ≤ R l(t), so λ(t)/g(t) ∈ [1/R, R] wherever g is positive. Where g vanishes both intensities are zero. If any efficiency interval collapses, R=1 and g=λ almost everywhere, so the same parameters suffice. For the inverse below assume every interval has positive length.

For any fixed t, let V = ⊗_{i=1}^k [[1 − a_i, 1 − b_i], [a_i, b_i]] map nonnegative vertex-efficiency weights x ∈ R^{2^k}_≥0 (at corners {a_i, b_i}^k) to observed subset intensities (including ∅). Since V is invertible and only ∅ is unobserved, two vertex-weight vectors produce identical non-empty subset intensities iff their difference is a multiple of

    d = V⁻¹ e_∅ = ⊗_{i=1}^k (b_i, −a_i) / (b_i − a_i),

which satisfies sum d = 1 and sum |d| = 1/r. Splitting d = d⁺ − d⁻ gives total masses P_+ = (1/r + 1)/2 and P_- = (1/r − 1)/2 with ratio P_+ / P_- = R. Whenever two target intensities satisfy U_1 / U_2 ∈ [1/R, R], adding a common nonnegative vertex allocation makes two relaxed vertex-weight profiles x^(0)(t), x^(1)(t) yield identical non-empty subset intensities at every t.

Note that deterministic independent functions p_i(t) cannot directly realize a non-product mixture at a single time (for k ≥ 2, (λ p_1)(λ p_2)/(λ p_1 p_2) = λ uniquely recovers λ from the infinite-sample law). Instead, let Λ be the total mass of λ + g over one period and cut the period into K subintervals of (λ + g)-mass Λ/K each. Draw one independent uniform variable U_j per subinterval. At each time t in subinterval j, let p(t) be the corner of prod [a_i, b_i] at the U_j-quantile of the normalized vertex profile at t, with the corners in a fixed order. Fix this function p(t) for all n cycles. Under either hypothesis the source rate is at most λ + g, so the probability that some subinterval receives two or more events over the n cycles is at most n² Λ² / (2K). Outside this event, all events use different variables U_j, so each sees an independent corner drawn from the profile at its own time. The n-cycle law under this prior therefore differs from the relaxed Poisson process by at most n² Λ² / (2K) in total variation. The two relaxed processes have identical laws. Letting K → ∞ brings the two priors together in total variation, so by Le Cam's inequality the sum of worst-case type-I and type-II errors is at least 1 for every finite n.

**Uniform test when L > R² l on a positive-measure set.** Define the subset score w(S) = 1 − prod_{i ∈ S} (1 − 1/m_i). For any efficiency vector p ∈ prod [a_i, b_i],

    E_p[w(S)] = 1 − prod_{i=1}^k (1 − p_i/m_i) ∈ [1 − r, 1 + r],

since |1 − p_i/m_i| ≤ r_i. If L(t) > R² l(t) on a positive-measure set, then for some j ∈ {1, ..., b − 1} there exists a short rational-endpoint interval E disjoint from E + jH such that int_E λ > R² int_{E + jH} λ. Scoring events in E by w(S) and events in E + jH by −R w(S) gives per-cycle expected score Z satisfying:

    E_g[Z] ≤ (1 + r) int_E g − R(1 − r) int_{E + jH} g = 0

for every H-periodic g and every efficiency profile, while under λ,

    E_λ[Z] ≥ (1 − r) int_E λ − R(1 + r) int_{E + jH} λ = (1 − r)(int_E λ − R² int_{E + jH} λ) > 0

uniformly over all p_i(t) ∈ [a_i, b_i]. Conditioning on the Poisson count N in E ∪ (E + jH), the scores are bounded i.i.d. variables, so Hoeffding's inequality over a countable enumeration of rational intervals (E, b, j) yields a uniform level-η test whose miss probability vanishes as n → ∞. For k = 2 with [a_i, b_i] = [1/2, 1], r = (1/3)² = 1/9, R = 5/4, R² = 25/16, and (1 + δ)/(1 − δ) > 25/16 iff δ > 9/41.

## 2. Matching-loss reversal from Θ(L) to Θ(L^(2−d))

Let I_1 = [1/4 − 1/64, 1/4 + 1/64] and I_2 = [3/4 − 1/64, 3/4 + 1/64] on the unit circle, with timing error at most 1/32 per detector and efficiency range [a, c] for each of k detectors. Under H_1, the source is uniform on each interval with total mass L M on I_1 and L N on I_2 (M > N > 0), so its rates there are 32LM and 32LN. It is 0 outside. Under H_0, the source is any 1/b-periodic rate (b ≥ 2).

For a single interval, let R_j be the largest ratio U_1/U_2 of source masses that can match all coincidence rates of order ≤ j across k detectors with efficiencies in [a, c]. Rates are multilinear in the efficiencies, so finite measures on the corners {a, c}^k suffice and the maximum exists by compactness. Two masses U_1 ≥ U_2 can match exactly when U_1/U_2 ≤ R_j: convex combinations of the two extremal measures have the same rates and every intermediate mass. Adding constraints cannot raise the maximum, so R_1 = c/a ≥ R_2 ≥ ... ≥ R_k = (1 + r)/(1 − r) > 1 with r = ((c − a)/(c + a))^k. For k = 3 and [a, c] = [1/3, 2/3]:
- R_1 = c/a = 2.
- R_2 = 7/6: writing s ∈ {0, 1, 2, 3} for the number of detectors at c = 2/3 (so average 1-way and 2-way rates are P_1(s) = (3 + s)/9 and P_2(s) = (3 + 2s + s(s−1)/2)/27), the dual polynomial 1 − (54/13) P_1(s) + (54/13) P_2(s) = (1 − 3s + s²)/13 takes values (+1/13, −1/13, −1/13, +1/13) on s = 0, 1, 2, 3, proving R_2 ≤ (1 + 1/13)/(1 − 1/13) = 7/6; conversely, placing mass 2/3 on s = 0 and 1/2 on s = 3 (total 7/6) vs mass 1/3 on each of the three s = 2 vertices (total 1) matches P_1 = 5/9 and P_2 = 8/27 identically (`check.py:matching_loss_witness`).
- R_3 = 14/13 (from r = ((c − a)/(c + a))³ = (1/3)³ = 1/27 and R_3 = (1 + 1/27)/(1 − 1/27) = 14/13).

Suppose 2 ≤ d ≤ k and R_d² < M/N ≤ R_(d−1)², with 0 < a < c < 1. Error exponents refer to the Chernoff information C(P_0, P_1) of one cycle, minimized over the alternatives. With ρ = ∫ √(dP_0 dP_1), it satisfies −log ρ ≤ C(P_0, P_1) ≤ −2 log ρ.

**Reduction to three symbols.** Report each detection as A (within 3/64 of 1/4), B (within 3/64 of 3/4) or O (elsewhere). This loses information, so lower bounds on the exponent carry over to the original record. Under H_1, detections from I_1 always give A and those from I_2 always give B. Under H_0, only true times within 5/64 of 1/4 or 3/4 (sets A', B') can give A or B. Let LU be the total source mass under H_0.

- *Extreme totals.* One detector's total count has mean in [aLU, cLU] under H_0 and in [aL(M + N), cL(M + N)] under H_1. If U is below a small constant or above a large one, the two means differ by a factor bounded away from 1, and the exponent is at least a constant times L. From here on U lies in a fixed compact interval.
- *b ≥ 3.* Among b equally spaced points, at most 13/16 lie in A' ∪ B': for b = 3 at most one lies in each set, and for b ≥ 4 the fraction is at most 5/16 + 2/b. So one detector reports O with mean at least (3/16)aLU, against 0 under H_1, and the exponent is again at least a constant times L.
- *b = 2.* If no O is reported, the source lies in A' ∪ B' with equal mass LC in both. Matching all coincidence rates up to order d would need M/R_d ≤ C ≤ R_d N, which M/N > R_d² excludes. The possible vectors of coincidence rates divided by L, including the rate of O, form a compact set under each hypothesis (assign mass to pairs of opposite times, to the symbols allowed at each time and to corner efficiencies). These sets are disjoint, so some coincidence rate of an order j ≤ d differs by at least κL for a fixed κ > 0.

**Matched records: Θ(L).** The number of such matched coincidences is itself a Poisson count, so the exponent is at least a constant times L. It is at most a constant times L, because an empty cycle has probability at least exp(−constant · L) under both laws.

**Unmatched records: at least a constant times L^(2−d).** Only the counts per detector and symbol are observed. Their joint cumulant over j different coordinates is the j-way coincidence rate. If j = 1, two Poisson means differ by κL and the exponent is at least a constant times L. If j ≥ 2, the multivariate k-statistic from j cycles is an unbiased estimator of this cumulant and a polynomial of degree j in the centered counts. Divide it by L^(j/2) to get Z. Poisson counts divided by √L after centering have bounded moments, so Z has bounded second moments, and its two means differ by at least κL^(1−j/2). By the Cauchy–Schwarz inequality applied to the difference of the j-cycle densities,

    |E_0 Z − E_1 Z|² ≤ 4(1 − ρ^j)(E_0 Z² + E_1 Z²).

So −log ρ ≥ (1 − ρ^j)/j ≥ constant · L^(2−j) ≥ constant · L^(2−d).

**Unmatched records: at most a constant times L^(2−d).** Choose C with M/R_(d−1) ≤ C ≤ R_(d−1) N (for the example, C = 9/8), the half-period source with mass LC on each of I_1, I_2, and efficiency profiles that match all coincidence rates up to order d − 1 on each interval. Let every detection be reported at the center of its interval, a shift of at most 1/64 < 1/32. The two laws then differ only through the counts, with rates κ_A of coincidence over sets A of coordinates that agree for |A| ≤ d − 1. Since c < 1, each coordinate i also has events detected by it alone, with rate at least Lc_i under both laws, c_i > 0.

*For d ≥ 3.* Interpolate the vector of event-type rates linearly between the two laws, for 0 ≤ t ≤ 1, and let P_t be the law of the counts. Its generating function satisfies

    log G_t(z) = L sum_A κ_A(t) prod_{i ∈ A} (z_i − 1),

because an event adds at most 1 to each coordinate. Split off from each coordinate an independent Poisson variable X_i of mean Lc_i. Since E[(X_i/(Lc_i) − 1) z^{X_i}] = (z − 1) E[z^{X_i}], the score ∂_t log P_t is the conditional expectation, given the counts, of

    L sum_{|A| ≥ d} Δκ_A prod_{i ∈ A} (X_i/(Lc_i) − 1).

Terms for different A are orthogonal, and each factor has second moment 1/(Lc_i). Integrating ∂_t √P_t over t gives

    1 − ρ ≤ (1/8) sum_{|A| ≥ d} L^(2−|A|) (Δκ_A)² / prod_{i ∈ A} c_i = O(L^(2−d)).

*For d = 2.* The two laws have the same mean vector. Write the counts as X + Y with X the vector of the independent X_i. By Chebyshev's inequality Y lies within a constant times √L of its mean with probability at least 1/2, and X gives each lattice point within a constant times √L of its mean probability at least a constant times L^(−h/2), where h is the number of coordinates. So both laws give at least that much to each of about L^(h/2) common points, and ρ is bounded below.

In both cases C(P_0, P_1) ≤ −2 log ρ = O(L^(2−d)).

**Several cycles.** Let L → ∞ with n cycles. If nL^(2−d) stays bounded along a subsequence, the affinity ρ^n of the last pair stays bounded below, so no test has both errors tending to 0. If nL^(2−d) → ∞, reject H_1 when the mean total count is outside a fixed factor of its range or when O is reported, and otherwise average the statistics Z over disjoint groups of cycles. Their variances are O(1/n) and the squared gaps are at least a constant times L^(2−j) ≥ L^(2−d), so both worst-case errors tend to 0.

## 3. Exact rational period thresholds for four-station HiSPARC data

Fix the four observation days of the README at offsets D = (0, 7, 16, 22) and observed non-empty 4-station count vectors n^(i) ∈ Z^15 (i = 0, 1, 2, 3), with unknown day-i total shower count N_i = 1/t_i and independent station efficiencies in [1/100, 9/10]. Applying the inverse vertex transform maps any candidate total N_i to a linear family of extremal shower-type distributions r_i(t_i) = a + t_i b_i on the 16 vertex types (scaled by 89⁴ for exact integer arithmetic).

For a candidate minimal period d ≥ 1, days with equal residue modulo d share the same total rate N_i (hence the same t_i). Because two days in {0, 7, 16, 22} collide modulo d if and only if d divides one of {6, 7, 9, 15, 16, 22}, every positive integer d is represented by the divisors {1, 2, 3, 4, 5, 6, 7, 8, 9, 11, 15, 16, 22} together with the collision-free representative d = 23 (for d ≥ 3 there is always an unobserved residue allowing a distinct rate that guarantees minimal period exactly d; for d = 2 the optimal solution satisfies t_0 ≠ t_1 directly).

When only all three-station marginals are retained, the unobserved four-station parity component adds one free signed multiple η_i s with s(V) = (−1)^{|V|} per day (the unique 1-dimensional kernel of all four 3-station projections). Minimizing max_{i < j} TV(r_i, r_j) subject to nonnegativity of all 16 vertex masses is a linear program solved exactly over Q by the dual simplex method with Bland's rule in `check.py:hisparc_thresholds`.
