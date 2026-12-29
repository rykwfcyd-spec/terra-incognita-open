# Proofs for mixed-level orthogonal array counts and thresholds

## 1. Quadratic-subspace replacement on 2^n runs

Let n = 2m, q = 2^m, F = GF(q), and V = F² viewed as a 2m-dimensional vector space over GF(2). The nonzero vectors of V are partitioned by the q + 1 lines y = bx (b ∈ F) and x = 0, each of GF(2)-dimension m.

Fix a GF(2)-basis of F and let H_j (1 ≤ j < m) be the span of the first j basis elements. Whenever nonnegative integers r_j satisfy sum_{j=1}^{m-1} r_j 2^j ≤ q, we can choose r_j cosets b + H_j for each j that are pairwise disjoint across all j: allocating in decreasing order of j ensures the occupied set is a union of H_j-cosets at every step.

For each chosen coset with representative b, remove the 2^j − 1 lines with slopes in (b + H_j) \ {b} and replace them by the q − 1 subspaces of dimension j:

    U_{a,b,j} = { (a u, a(u² + b u)) : u ∈ H_j },    a ∈ F \ {0}.

Because squaring is additive in characteristic 2 and the first coordinate map u ↦ a u is injective, each U_{a,b,j} is a j-dimensional GF(2)-subspace. For any nonzero (x, y) in such a subspace, y/x = b + u ∈ (b + H_j) \ {b}, which uniquely determines the coset (b, j), then u = y/x + b and a = x/u. Thus the replacement subspaces cover the exact same nonzero vectors once each, yielding a tight strength-two linear orthogonal array with column counts

    c_j = (q − 1) r_j   (1 ≤ j < m),    c_m = q + 1 − sum_{j=1}^{m-1} (2^j − 1) r_j.

### Theorem 1A (Asymptotic count T(2^n))

Set J = m − ceil(log₂(2m)) and r_j = floor(q / (m 2^j)) for 1 ≤ j ≤ J, r_j = 0 otherwise. Then sum r_j 2^j ≤ q and c_j ≥ q² / (4m 2^j). Deleting arbitrary subsets of columns for each j gives

    log₂ T(2^(2m)) ≥ sum_{j=1}^J (2m − j − log₂(4m)) = (3/2) m² − O(m log m).

For odd n = 2m + 1, duplicating every run preserves all column multiplicities, giving log₂ T(2^n) ≥ (3/8) n² − O(n log n) for all n. The matching upper bound (3/8) n² + O(n) follows from Rao's bound: at most one column can have exponent j > n/2, and for 1 ≤ j ≤ floor(n/2) the count is at most (2^n − 1)/(2^j − 1).

### Theorem 1B (Dual atoms D(2^(2m)))

Choose r_j arbitrarily with sum_{j > m/2}^{m-1} r_j 2^j ≤ q/2 and r_j = 0 for j ≤ m/2. Every resulting tight type is a dual atom. Because the parameter set is tight (sum (s_i − 1) = N − 1), no proper parent can lead to it by deleting columns or shrinking a column's level count (both strictly decrease degrees of freedom); the last nontrivial step from any proper parent must therefore expand a single column of level S = 2^ℓ (2 ≤ ℓ < 2m) into at least two columns of the type.

- If ℓ ≤ m, then because every column in the construction has exponent j > m/2, any two columns inside the expansion have level product 2^{j_1 + j_2} > 2^m = q ≥ 2^ℓ, violating the strength-two divisibility condition inside the 2^ℓ-run replacement array.
- If ℓ > m, then no q-level column can remain outside the expansion (since 2^ℓ q > q^2 = N violates pairwise divisibility in the parent). Hence all c_m ≥ q + 1 − sum_{j > m/2} (2^j − 1) r_j ≥ q/2 + 1 columns of level q must lie inside the 2^ℓ-run expansion. By Rao's bound on that expansion,

      2^ℓ − 1 ≥ c_m (q − 1) ≥ (q/2 + 1)(q − 1) = q^2/2 + q/2 − 1 > q^2/2 − 1,

  which forces 2^ℓ > q^2/2 and hence 2^ℓ = q^2 = N, contradicting ℓ < 2m.

Restricting to m/2 < j ≤ m − ceil(log₂(4m)) (at most m/2 exponents) and allowing 0 ≤ r_j ≤ floor(q / (2m 2^j)) satisfies sum r_j 2^j ≤ q/4 ≤ q/2 and gives 1 + floor(q / (2m 2^j)) > q / (2m 2^j) choices per j, so

    log₂ D(2^(2m)) ≥ sum_{j = floor(m/2)+1}^{m - ceil(log2(4m))} (m − j − log₂(2m)) = m²/8 − O(m log m) = n²/32 − O(n log n).

## 2. Exact doubly logarithmic growth rate across all N

Write N = prod p^{v_p}, M = prod p^{floor(v_p/2)}, k = omega(N), and L = ln N.

**Upper bound.** Any column whose level count does not divide M has some prime p with exponent > v_p/2. Two columns cannot both exceed v_p/2 at the same p without violating s_i s_j | N, so at most k exceptional columns exist. All remaining level counts divide M, and each has multiplicity at most N by Rao's bound. Hence

    T(N) ≤ (N + 1)^{tau(M)} (tau(N) + 1)^k,

so ln ln T(N) ≤ ln tau(M) + O(ln L). Splitting primes of M at Y = L / (ln L)^3, primes p ≤ Y contribute O(Y ln L) = o(L / ln L) to ln tau(M), while primes p > Y satisfy ln(a + 1) ≤ a ln 2 and sum a ≤ ln M / ln Y ≤ (1/2 + o(1)) L / ln L. Thus ln tau(M) ≤ ((ln 2)/2 + o(1)) L / ln L.

**Lower bound.** Let M be the product of the first k primes and N = M². By the prime number theorem, ln M = (1 + o(1)) k ln k and ln N / ln ln N = (2 + o(1)) k. By Chowla, Erdős and Straus (1960), for large M there exist at least M^c mutually orthogonal Latin squares of order M for an absolute constant c > 0. Since tau(M) = 2^k < M^c for large k, assign one Latin square column to each divisor d > 1 of M, collapse its M symbols into d equal groups of size M/d, and independently keep or delete each column. All 2^(2^k − 1) choices yield distinct realizable types, so ln ln T(M²) ≥ k ln 2 + O(1), matching (ln 2)/2.

**Discrepancy in the earlier proof sketch.** In Rains, Sloane and Stufken (2002), equation (20) approximates prod(a_i + 1) by dropping the "+1" term, replacing 2^k on primorial squares (where every a_i = 1) by (ln N / (2k))^k / prod ln p_i = exp(o(k)), which underestimates the maximal divisor count by an exponential factor and produces 1/(2e) instead of (ln 2)/2.

## 3. Linear realizability threshold on 2^n runs

### Lower bound: liminf B(2^n) / 2^n ≥ 2/3

**Dyadic batching lemma.** Given a nonincreasing sequence of weights in {1, 1/2, 1/4, ...} and batch size B ≥ 1, choosing t ∈ {0, ..., B − 1} initial items at unit cost 1/B each and batching the remaining items in groups of B at the cost of each group's first item yields total cost at most (sum of weights)/B + 1/3.

*Proof.* Represent the sequence by a right-continuous step function w(x) on [0, ∞) assigning each item an interval of length 1/B. Extend F(t) = t + sum_{i ≥ 0} w(t + i) periodically with period 1. Its average is 1/2 + int w. As t increases, F grows with slope 1 except for downward jumps p_l ≥ 0 (collecting all dyadic drops at congruent fractional parts, including 1 − w(0) at 0), satisfying sum p_l = 1 and sum p_l² ≥ sum_{d ≥ 1} 4^(-d) = 1/3. Integrating d(F²/2) over one period gives

    int_0^1 F(t) dt = sum_l (p_l F_l + p_l² / 2),

where F_l is the post-jump value. Hence min_l F_l ≤ 1/2 + int w − 1/6 = int w + 1/3, and every jump lies at a multiple of 1/B.

**Application.** Fix η > 0 and any valid type on N = 2^n runs with freedom at most (2/3 − η)N. Let v = max(ceil(n/2), max_i j_i), k = n − v, Q = 2^v, A = 2^k, and V = X × GF(Q) where X ⊂ GF(Q) is a k-dimensional GF(2)-subspace. Use {0} × GF(Q) for one column of exponent v if present. When v > k there can be only one by pairwise divisibility. When v = k, include any other columns of exponent v in the large-column batch. For large k, apply the batching lemma with B = Q − 1 to columns with j > floor(k/3) (each coset of size Q h / A supplies Q − 1 subspaces of dimension ≥ j after intersecting with V), consuming at most 1/3 + (1 + o(1)) W_L / N of the Q slopes. Pack columns with j ≤ floor(k/3) into the remaining k-dimensional slopes via standard partial spreads, wasting at most 2^(2j) points per slope and consuming (1 + o(1)) W_S / N + o(1) of the slopes. For k = 0 the type is the single N-level column. For k = 1 every other column has two levels and uses one nonzero vector outside {0} × GF(Q), so all types within Rao's bound exist. For bounded k ≥ 2, partition the second coordinate into D-dimensional subspaces (D = lcm(1, ..., k), leaving < 2^(2D) unused points), dedicate each D-dimensional block to a single exponent j ≤ k by partitioning it into j-dimensional subspaces U over GF(2^j) (valid since j | D), and for each U take a GF(2)-linear injection e : U → X ≅ GF(A) to form the A − 1 pairwise disjoint j-dimensional subspaces {(a e(y), y) : y ∈ U} (a ∈ GF(A)\{0}), achieving freedom (A − 1)Q − O_k(1) ≥ (3/4)N − O_k(1).

### Upper bound: liminf B(2^n) / 2^n ≤ √2 − 1/2

Let N = q² with q = 2^m, L = q + 1 − a columns of q levels, and r columns of q/2 levels (L ≥ 1). Fix one reference row. No other row can match it in two q-level columns, so the set S of other rows matching in zero q-level columns has size |S| = a(q − 1). For each row in S, let Y be the number of q/2-level columns matching the reference row. Each q/2-level column matches 2q − 1 other rows, exactly one of which also matches each of the L q-level columns, and every ordered pair of q/2-level columns matches 3 other rows simultaneously. Therefore

    sum_{row ∈ S} Y = r(2q − 1 − L) = r(q − 2 + a),
    sum_{row ∈ S} Y(Y − 1) ≤ sum_{all other rows} Y(Y − 1) = 3r(r − 1).

Since (Y − 1)(Y − 2) ≥ 0 for every integer Y, summing over S gives

    3r(r − 1) ≥ 2r(q − 2 + a) − 2a(q − 1).

Setting β = 1 − 1/√2, r = floor(β q), and a = ceil((2r(q − 2) − 3r(r − 1)) / (2(q − 1 − r))) − 1 violates this inequality for all large q while satisfying all divisibility conditions, with freedom ratio tending to 1 − (2β − 3β²)/(2(1 − β)) + β/2 = √2 − 1/2.
