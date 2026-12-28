# Proofs for the André-spread counterexample, Proposition 6 repair, and determinant factor theorem

## 1. Counterexample to Dover (2024) Lemma 2 and repair of Proposition 6

Let L = GF(Q), K = GF(Q^r), Q > 2, r ≥ 3, σ(x) = x^Q, and N = N_{K/L}.

**Counterexample at Q = 3, r = 4.** Take K = GF(3)[t]/(t⁴ + t + 2) and J = GF(9) = {x ∈ K : x⁹ = x}. Then N(t) = t⁴⁰ = 2, while every nonzero a ∈ J satisfies N(a) = a⁴⁰ = (a⁸)⁵ = 1. Set I(1) = 0, I(2) = 1, and g(x) = x + t x⁹. If g(x) = 0 with x ≠ 0, then x⁸ = −t⁻¹, so 1 = (x⁸)¹⁰ = (−t)⁻¹⁰ and hence t¹⁰ = 1, contradicting t⁴⁰ = 2. Thus g is an invertible J-linear transformation of K, and T = {(g, g) U : U ∈ D_0} is a regular spread of PG(7, 3).

For every a ∈ J, g(a x) = a g(x), so (g, g) fixes the graph y = a x as well as the vertical axis `{0} × K`. Because N(a) = 1 for all a ∈ J×, all 9 graphs y = a x (a ∈ J) and `{0} × K` belong to A_I as well as D_0, giving |T ∩ A_I| ≥ 10. Conversely, if (g, g) maps y = a x to y = b x, then b g(x) = g(a x) for all x ∈ K; equating coefficients of x and x⁹ yields b = a and b t = t a⁹, i.e., a ∈ J. Hence |T ∩ D_0| = 10, so T ≠ D_0. Any other D_i (i ∈ {1, 2, 3}) meets D_0 only in the two axes, so T ∉ {D_0, D_1, D_2, D_3}, and for i = 1, 2, 3, g(a x) = b g(x)^{3^i} has only the trivial solution a = b = 0, giving |T ∩ D_i| = 2 and |T ∩ A_I| = 10 > 9 = Q². Thus Lemma 2 of Dover (2024) fails.

**Subfield intersection bound.** Suppose two distinct regular spreads S_1, S_2 in PG(2r − 1, Q) (Q > 2) share at least three subspaces (if they share at most two, then 2 < Q^k + 1 holds trivially). Applying K-linear maps before and after normalizes S_1 = D_0 and sends three shared subspaces to the two axes and the diagonal y = x, so S_2 = {(h, h) U : U ∈ D_0} for an L-linear bijection h : K → K. The set M = {z ∈ K : ∃ z' ∈ K, h(z x) = z' h(x) ∀ x ∈ K} is a subfield of K containing L (with z ↦ z' a field embedding M → K). Because S_1 ≠ S_2, M is a proper subfield of K, so |M| ≤ Q^k where k is the largest proper divisor of r. Including `{0} × K`, |S_1 ∩ S_2| = |M| + 1 ≤ Q^k + 1.

**Repaired Proposition 6 with threshold Q^(r−1).**
- If i ∈ im(I), then A_I shares the two axes plus at least one full norm coset of size (Q^r − 1)/(Q − 1) with D_i, so |A_I ∩ D_i| ≥ 2 + (Q^r − 1)/(Q − 1) > Q^(r−1).
- If a regular spread T is not in {D_i : i ∈ im(I)}, then A_I is covered by at most Q − 1 spreads D_i (since |L×| = Q − 1), and T shares at most Q^k + 1 subspaces with each. Because r ≥ 3 implies k ≤ r − 2 and Q^(r−2) ≥ Q > Q − 1,

      |T ∩ A_I| ≤ (Q − 1)(Q^(r−2) + 1) = Q^(r−1) − Q^(r−2) + Q − 1 < Q^(r−1).

Therefore the regular spreads meeting A_I in at least Q^(r−1) subspaces are precisely {D_i : i ∈ im(I)}.

- **Conclusion 1 (Preservation of the axes).** Any isomorphism ρ : A_I → A_{I'} between non-regular André spreads (|im(I)| ≥ 2) maps {D_i : i ∈ im(I)} bijectively onto {D_j : j ∈ im(I')}. Because any two distinct D_i intersect in exactly the pair of axes `{0} × K` and `K × {0}`, ρ preserves the pair of axes.
- **Conclusion 2 (Preservation of the family of norm surfaces).** Choose i ∈ im(I) and j ∈ im(I') with ρ(D_i) = D_j, and compose ρ with the Frobenius twist δ_b(x, y) = (x, σ^b(y)) (and axis swap if ρ swaps the axes) so that ρ' = δ_{-j} ρ δ_i fixes both axes and preserves D_0. Any semilinear bijection fixing both axes and D_0 has the form (x, y) ↦ (h_1(x), h_2(y)) where h_2(z x) = z' h_1(x) for every z ∈ K. Normalizing h_1(1) = 1 and h_2(1) = c gives h_2(x) = c h_1(x) and makes τ(z) = z' a field automorphism of K, so h_1(x) = τ(x) and h_2(y) = c τ(y). Because τ commutes with N_{K/L} up to an automorphism of L× and coordinate scaling multiplies N(y/x) by a constant in L×, every norm surface `{y = z σ^i(x) : N(z) = u}` is mapped to a norm surface. This establishes both conclusions of Proposition 6.

## 2. Determinant Factor Theorem for unweighted linear sets

Let K = GF(q^n), F = GF(q), n ≥ 2, and H = ker Tr_{K/F}. Given two (n − 1)-dimensional F-subspaces U, V ⊂ K², we have |L_U ∪ L_V| ≤ 2(q^(n−1) − 1)/(q − 1) < q^n + 1, so U and V share a common exterior point in PG(1, K). Move that point to ∞ via PGL(2, K) and apply a simultaneous K×-scaling `(x, y) ↦ (λ x, λ y)` (which preserves L_U) so that the first projection of U is H. Then U is the graph {(x, f(x)) : x ∈ H} of a unique linearized polynomial f(x) = sum_{j=0}^{n-2} b_j x^{q^j} (setting b_{n−1} = 0).

For y ∈ K, y ∈ L_U iff f(x) = y x has a nonzero solution x ∈ H. Applying Frobenius powers and eliminating x^{q^(n−1)} via sum_{m=0}^{n−1} x^{q^m} = 0 yields the homogeneous system `(diag(y, y^q, ..., y^{q^(n−2)}) − B)(x, ..., x^{q^(n−2)})^T = 0`, where B_{ij} = (b_{j−i} − b_{n−1−i})^{q^i} (indices mod n). Define D_U(Y) = det(diag(Y_0, ..., Y_{n−2}) − B) and P_U(T) = D_U(T, T^q, ..., T^{q^(n−2)}). By the Moore determinant factorization, the multiplicity of z ∈ K as a root of P_U(T) is exactly (q^{w_U(z)} − 1)/(q − 1), where w_U(z) is the F-dimension of the fiber over z; hence {roots of P_U} = L_U. Let J_U be the unique irreducible factor of D_U containing Y_0 (normalized so its multilinear leading term has coefficient 1).

### 2.1 Variable support S and irreducibility

Decomposing the directed graph of nonzero off-diagonal entries of B into strongly connected components factors D_U into the principal minors on those components. For the component S containing 0 (indices mod n):
- **Case 1 (1 ∉ S):** If d = gcd({j : b_j ≠ 0} ∪ {n}) > 1 (taking d = n if all b_j = 0), then every row i ∈ dZ has b_{n−1−i} = 0 and reaches only multiples of d; the nonzero differences generate dZ/n, so S = {i ∈ {0, ..., n − 2} : d | i}.
- **Case 2 (1 ∈ S):** Otherwise let d > 1 be the smallest divisor of n such that b_j is constant on every nonzero residue class mod d (always d ≥ 3, since d = 2 forces all odd b_j = b_{n−1} = 0, returning to Case 1). Then no edge leaves S = {i ∈ {0, ..., n − 2} : i ≢ −1 (mod d)}, and the quotient graph mod d is strongly connected by minimality of d.

Whenever |L_U| > 1, D_U is reducible iff S ≠ {0, ..., n − 2}, which holds iff U contains an (n/d − 1)-dimensional GF(q^d)-subspace for some proper divisor 1 < d < n of n. When |L_U| = 1 (all b_j = 0 for j ≥ 1), D_U = ∏_{i=0}^{n−2} (Y_i − b_0^{q^i}) splits completely, while J_U = Y_0 − b_0 still uniquely determines b_0 and hence U up to simultaneous scaling.

### 2.2 Equivalence L_U = L_V ⇔ J_U = J_V

**For all q > 2 (including q = 4, 8, ...).** Because every root z ∈ L_U has multiplicity (q^{w_U(z)} − 1)/(q − 1) ≡ 1 (mod q), the logarithmic derivative is

    P'_U(T) / P_U(T) = sum_{z ∈ L_U} 1 / (T − z),

which depends only on the unweighted set L_U. Moreover, P_U / A_U (where A_U(T) = J_U(T, T^q, ...)) is a q-th power since every omitted variable has positive index i ≥ 1, so P'_U/P_U = A'_U/A_U. Thus J_U = J_V implies L_U = L_V for all q. Conversely, when L_U = L_V and q > 2, A'_U/A_U = A'_V/A_V gives `J_V ∂_0 J_U − J_U ∂_0 J_V = 0` on Y_i = T^{q^i}. Every variable has degree at most 2 in this expression; since q ≥ 3, base-q digit sums in {0, 1, 2} never carry, so the polynomial vanishes identically. Since J_U and J_V are irreducible and linear in Y_0 with leading coefficient 1, J_U = J_V.

**For q = 2.** Let N_U(T) = (diag(T^{2^i}) − B)⁻¹. Since P_U/P_V is a square, comparing Hasse derivatives of P(T + Z)/P(T) through Z³ shows that N_{01} N_{10} is determined solely by L_U; it vanishes in Case 1 and is nonzero in Case 2, so U and V belong to the same case.
- *Case 1:* S_U, S_V consist of multiples of d_U, d_V ≥ 2, so whenever index i appears in both, i + 1 is absent from both; base-2 carries from degree 2 at i into the empty slot i + 1 cannot collide with any other monomial, so `J_V ∂_0 J_U + J_U ∂_0 J_V = 0` identically and J_U = J_V.
- *Case 2:* First, U and V have the exact same set of weight-1 points (proved algebraically for odd n, and for even n ≥ 4 by reducing any weight-1 mismatch to 10 finite-field projections of degree ≤ 12 via `moments.cpp` and certifying `1` in the weighted-degree-≤-10 ideal of power sums up to degree 31 via `window.py`, executed in `check.py:binary_even_certificate`). Setting b = min(d_U, d_V) − 1 ≥ 2 and writing P_U/P_V = r^{2^a} (r' ≠ 0), Hasse-derivative analysis using N_{10} ≠ 0 and N_{a−1, a} ≠ 0 forces a ≥ b. Then A_U/A_V is a 2^b-th power, and comparing the Z^{2^b} Hasse term with N_{0b} N_{b0} ≠ 0 forces d_U = d_V = d. Finally, if A_U ≠ A_V with A_U/A_V = r^{2^a} (r' ≠ 0, a ≥ d − 1), cyclic-shift covariance of B on S mod d forces N_{aa}(s) = N_{ii}(s)^{2^{a−i}} (i = a mod d) and hence δ(s) = (r'(s)/r(s))^{2^a} = 0 at all 2^n − |L| exterior points, exceeding the numerator degree 2e ≤ 2^(n−1) − 1 − |L| of r'. Thus A_U = A_V and hence J_U = J_V.
