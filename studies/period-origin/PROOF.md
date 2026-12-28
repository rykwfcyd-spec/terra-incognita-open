# Proofs for uniform period separation, matching loss, and exact HiSPARC thresholds

## 1. Sharp R² boundary for uniform separation under unknown efficiencies

Let k detectors independently detect each Poisson event at time t with unknown efficiencies p_i(t) ∈ [a_i, b_i] ⊂ (0, 1]. Set m_i = (a_i + b_i)/2, δ_i = (b_i − a_i)/2, r_i = δ_i/m_i = (b_i − a_i)/(b_i + a_i), r = prod_{i=1}^k r_i, and R = (1 + r)/(1 − r).

**Impossibility when L ≤ R² l a.e.** Let H = P/b (integer b ≥ 2), L(t) = max_{0 ≤ j < b} λ(t + jH), and l(t) = min_{0 ≤ j < b} λ(t + jH). Set g(t) = L(t)/R, extended H-periodically. Then L(t)/R ≤ g(t) ≤ R l(t), so λ(t)/g(t) ∈ [1/R, R] almost everywhere.

For any fixed t, let V = ⊗_{i=1}^k [[1 − a_i, 1 − b_i], [a_i, b_i]] map nonnegative vertex-efficiency weights x ∈ R^{2^k}_≥0 (at corners {a_i, b_i}^k) to observed subset intensities (including ∅). Since V is invertible and only ∅ is unobserved, two vertex-weight vectors produce identical non-empty subset intensities iff their difference is a multiple of

    d = V⁻¹ e_∅ = ⊗_{i=1}^k (b_i, −a_i) / (b_i − a_i),

which satisfies sum d = 1 and sum |d| = 1/r. Splitting d = d⁺ − d⁻ gives total masses P_+ = (1/r + 1)/2 and P_- = (1/r − 1)/2 with ratio P_+ / P_- = R. Whenever two target intensities satisfy U_1 / U_2 ∈ [1/R, R], adding a common nonnegative vertex allocation makes two relaxed vertex-weight profiles x^(0)(t), x^(1)(t) yield identical non-empty subset intensities at every t.

Note that deterministic independent functions p_i(t) cannot directly realize a non-product mixture at a single time (for k ≥ 2, (λ p_1)(λ p_2)/(λ p_1 p_2) = λ uniquely recovers λ from the infinite-sample law). Instead, for any finite sample of n cycles, partition the period into K subintervals of equal total source mass Λ/K and independently draw one random corner efficiency vector in each subinterval (according to the normalized vertex profile), fixing the resulting piecewise-constant deterministic function p_i(t) across all n cycles. Conditioning on the event that no subinterval receives two or more events across all n cycles — whose complement has probability at most n² Λ² / (2K) — every event sees an independent corner draw, so the n-cycle marginal under this Bayes prior differs from the relaxed Poisson process by at most n² Λ² / (2K) in total variation. Letting K → ∞ drives the total variation between the two priors to 0, so by Le Cam's inequality the sum of worst-case type-I and type-II errors is at least 1 for every finite n.

**Uniform test when L > R² l on a positive-measure set.** Define the subset score w(S) = 1 − prod_{i ∈ S} (1 − 1/m_i). For any efficiency vector p ∈ prod [a_i, b_i],

    E_p[w(S)] = 1 − prod_{i=1}^k (1 − p_i/m_i) ∈ [1 − r, 1 + r],

since |1 − p_i/m_i| ≤ r_i. If L(t) > R² l(t) on a positive-measure set, then for some j ∈ {1, ..., b − 1} there exists a short rational-endpoint interval E disjoint from E + jH such that int_E λ > R² int_{E + jH} λ. Scoring events in E by w(S) and events in E + jH by −R w(S) gives per-cycle expected score Z satisfying:

    E_g[Z] ≤ (1 + r) int_E g − R(1 − r) int_{E + jH} g = 0

for every H-periodic g and every efficiency profile, while under λ,

    E_λ[Z] ≥ (1 − r) int_E λ − R(1 + r) int_{E + jH} λ = (1 − r)(int_E λ − R² int_{E + jH} λ) > 0

uniformly over all p_i(t) ∈ [a_i, b_i]. Conditioning on the Poisson count N in E ∪ (E + jH), the scores are bounded i.i.d. variables, so Hoeffding's inequality over a countable enumeration of rational intervals (E, b, j) yields a uniform level-η test whose miss probability vanishes as n → ∞. For k = 2 with [a_i, b_i] = [1/2, 1], r = (1/3)² = 1/9, R = 5/4, R² = 25/16, and (1 + δ)/(1 − δ) > 25/16 iff δ > 9/41.

## 2. Matching-loss reversal from Θ(L) to Θ(L^(2−d))

Let I_1 = [1/4 − 1/64, 1/4 + 1/64] and I_2 = [3/4 − 1/64, 3/4 + 1/64] on the unit circle, with timing error at most 1/32 per detector and efficiency range [a, c] for each of k detectors. Under H_1, the source rate is constant L M on I_1, L N on I_2 (M > N > 0), and 0 outside. Under H_0, the source is any 1/b-periodic rate (b ≥ 2).

For a single interval, two intensities U_1 ≥ U_2 can match all coincidence rates of order ≤ j across k detectors with efficiencies in [a, c] if and only if U_1/U_2 ≤ R_j, where R_1 = c/a > R_2 > ... > R_k > 1 is the sharp extreme-point ratio from the alternating-sign degree-j polynomial on {a, c}^k. For k = 3 and [a, c] = [1/3, 2/3]:
- R_1 = c/a = 2.
- R_2 = 7/6: writing s ∈ {0, 1, 2, 3} for the number of detectors at c = 2/3 (so average 1-way and 2-way rates are P_1(s) = (3 + s)/9 and P_2(s) = (3 + 2s + s(s−1)/3)/27), the dual polynomial 1 − (54/13) P_1(s) + (54/13) P_2(s) = (1 − 3s + s²)/13 takes values (+1/13, −1/13, −1/13, +1/13) on s = 0, 1, 2, 3, proving R_2 ≤ (1 + 1/13)/(1 − 1/13) = 7/6; conversely, placing mass 2/3 on s = 0 and 1/2 on s = 3 (total 7/6) vs mass 1/3 on each of the three s = 2 vertices (total 1) matches P_1 = 5/9 and P_2 = 8/27 identically (`check.py:matching_loss_witness`).
- R_3 = 14/13 (from r = ((c − a)/(c + a))³ = (1/3)³ = 1/27 and R_3 = (1 + 1/27)/(1 − 1/27) = 14/13).

Suppose R_d² < M/N ≤ R_(d−1)².

- **Matched exponent Θ(L):** Discretize reported times into A (within 3/64 of 1/4), B (within 3/64 of 3/4), and O (outside). Under H_1, O has zero rate. Any b ≥ 3 alternative places at least 3/16 of its mass outside the preimage of A ∪ B, giving O-rate Ω(L) and Chernoff information Ω(L). Any b = 2 alternative with zero O-rate has equal mass L C on both half-cycles, which cannot match all d-way coincidences simultaneously because R_d² < M/N prevents M/R_d ≤ C ≤ R_d N. By compactness of the efficiency polytope, the matched Poisson rates of some d-way coincidence differ by Ω(L), so the matched Chernoff exponent is Θ(L).
- **Unmatched exponent Θ(L^(2−d)):** Without matching, only the per-detector counts (N_{i,A}, N_{i,B}) are observed. Because M/R_(d−1) ≤ C ≤ R_(d−1) N is feasible (e.g. C = 9/8 for M = 5/4, N = 1, R_2 = 7/6), choose a b = 2 alternative with equal rate L C on both intervals that matches all joint moments up to order d − 1 of the unmatched count vector and reports every detection at the exact interval center (shift ≤ 1/64 < 1/32). Matching the first d − 1 cumulants of a Poisson-sum vector of scale L forces the Hellinger affinity ρ per cycle to satisfy 1 − ρ ≤ C_1 L^(2−d), giving C(P_0, P_1) ≤ 2 C_{1/2}(P_0, P_1) = O(L^(2−d)). Conversely, centered degree-d polynomial statistics of the unmatched counts have mean gap Ω(L) and variance O(L^d), yielding a matching lower bound C(P_0, P_1) ≥ c_3 L^(2−d) and the exact n-cycle separation condition n L^(2−d) → ∞.

## 3. Exact rational period thresholds for four-station HiSPARC data

Fix four observation days at offsets D = (0, 7, 16, 22) and observed non-empty 4-station count vectors n^(i) ∈ Z^15 (i = 0, 1, 2, 3), with unknown day-i total shower count N_i = 1/t_i and independent station efficiencies in [1/100, 9/10]. Applying the inverse vertex transform maps any candidate total N_i to a linear family of extremal shower-type distributions r_i(t_i) = a + t_i b_i on the 16 vertex types (scaled by 89⁴ for exact integer arithmetic).

For a candidate minimal period d ≥ 1, days with equal residue modulo d share the same total rate N_i (hence the same t_i). Because two days in {0, 7, 16, 22} collide modulo d if and only if d divides one of {6, 7, 9, 15, 16, 22}, every positive integer d is represented by the divisors {1, 2, 3, 4, 5, 6, 7, 8, 9, 11, 15, 16, 22} together with the collision-free representative d = 23 (for d ≥ 3 there is always an unobserved residue allowing a distinct rate that guarantees minimal period exactly d; for d = 2 the optimal solution satisfies t_0 ≠ t_1 directly).

When only all three-station marginals are retained, the unobserved four-station parity component adds one free signed multiple η_i s with s(V) = (−1)^{|V|} per day (the unique 1-dimensional kernel of all four 3-station projections). Minimizing max_{i < j} TV(r_i, r_j) subject to nonnegativity of all 16 vertex masses is a linear program solved exactly over Q by the dual simplex method with Bland's rule in `check.py:hisparc_thresholds`.
