# Proofs for the André-spread counterexample, Proposition 6 repair, and determinant factor theorem

## 1. Counterexample to Dover (2024) Lemma 2 and repair of Proposition 6

Let L = GF(Q), K = GF(Q^r), Q > 2, r ≥ 3, σ(x) = x^Q, and N = N_{K/L}.

**Counterexample at Q = 3, r = 4.** Take K = GF(3)[t]/(t⁴ + t + 2) and J = GF(9) = {x ∈ K : x⁹ = x}. Then N(t) = t⁴⁰ = 2, while every nonzero a ∈ J satisfies N(a) = a⁴⁰ = (a⁸)⁵ = 1. Set I(1) = 0, I(2) = 1, and g(x) = x + t x⁹. If g(x) = 0 with x ≠ 0, then x⁸ = −t⁻¹, so 1 = (x⁸)¹⁰ = (−t)⁻¹⁰ and hence t¹⁰ = 1, contradicting t⁴⁰ = 2. Thus g is an invertible J-linear transformation of K, and T = {(g, g) U : U ∈ D_0} is a regular spread of PG(7, 3).

For every a ∈ J, g(a x) = a g(x), so (g, g) fixes the graph y = a x as well as the vertical axis `{0} × K`. Because N(a) = 1 for all a ∈ J×, all 9 graphs y = a x (a ∈ J) and `{0} × K` belong to A_I as well as D_0, giving |T ∩ A_I| ≥ 10. Conversely, if (g, g) maps y = a x to y = b x, then b g(x) = g(a x) for all x ∈ K, equating coefficients of x and x⁹ to yield b = a and b t = t a⁹, i.e., a ∈ J. Hence |T ∩ D_0| = 10, so T ≠ D_0. Any other D_i (i ∈ {1, 2, 3}) intersects D_0 only in the two axes, so T ∉ {D_0, D_1, D_2, D_3}. Because |T ∩ A_I| = 10 > 9 = Q², Lemma 2 of Dover (2024) fails.

**Subfield intersection bound.** Suppose two distinct regular spreads S_1, S_2 in PG(2r − 1, Q) (Q > 2) share at least three subspaces. Applying K-linear maps before and after normalizes S_1 = D_0 and sends three shared subspaces to the two axes and the diagonal y = x, so S_2 = {(h, h) U : U ∈ D_0} for an L-linear bijection h : K → K. The set of slopes z ∈ K for which h(z x) = z' h(x) for some z' ∈ K forms an intermediate subfield M between L and K (closed under addition, multiplication, and inverses). Because S_1 ≠ S_2, M is a proper subfield of K, so |M| ≤ Q^k where k is the largest proper divisor of r. Including `{0} × K`, |S_1 ∩ S_2| = |M| + 1 ≤ Q^k + 1.

**Repaired Proposition 6 with threshold Q^(r−1).**
- If i ∈ im(I), then A_I shares the two axes plus at least one entire norm coset of size (Q^r − 1)/(Q − 1) with D_i, so |A_I ∩ D_i| ≥ 2 + (Q^r − 1)/(Q − 1) > Q^(r−1).
- If a regular spread T is not in {D_i : i ∈ im(I)}, then A_I is covered by at most Q − 1 spreads D_i (since |L×| = Q − 1), and T shares at most Q^k + 1 subspaces with each. Since k ≤ r − 2 (for r ≥ 3, k ≤ r/2 ≤ r − 2 except r = 3 where k = 1 = r − 2), we have

    |T ∩ A_I| ≤ (Q − 1)(Q^(r−2) + 1) = Q^(r−1) − Q^(r−2) + Q − 1 < Q^(r−1)

because r ≥ 3 implies Q^(r−2) ≥ Q > Q − 1. Therefore the regular spreads meeting A_I in at least Q^(r−1) subspaces are precisely {D_i : i ∈ im(I)}. When A_I is non-regular (|im(I)| ≥ 2), the intersection of these defining spreads is precisely the pair of axes, establishing both conclusions of Proposition 6.

## 2. Determinant Factor Theorem for unweighted linear sets

Let K = GF(q^n), F = GF(q), n ≥ 2, and H = ker Tr_{K/F}. Any (n − 1)-dimensional F-subspace U ⊂ K² avoiding `{0} × K` is, after a single E×-scaling of the first coordinate, the graph {(x, f(x)) : x ∈ H} of a unique linearized polynomial f(x) = sum_{j=0}^{n-2} b_j x^{q^j} (setting b_{n−1} = 0).

For a slope y ∈ K, y belongs to the unweighted point set L_U if and only if f(x) = y x has a nonzero solution x ∈ H. Applying the Frobenius powers x ↦ x^{q^i} (0 ≤ i ≤ n − 2) and eliminating x^{q^(n−1)} via the trace relation sum_{m=0}^{n-1} x^{q^m} = 0 converts f(x) = y x on H into the homogeneous linear system

    (diag(y, y^q, ..., y^{q^(n−2)}) − B) (x, x^q, ..., x^{q^(n−2)})^T = 0,

where B_{ij} = (b_{j−i} − b_{n−1−i})^{q^i} (indices mod n). Define the multilinear polynomial D_U(Y_0, ..., Y_{n−2}) = det(diag(Y_0, ..., Y_{n−2}) − B), and let J_U be its unique irreducible factor containing Y_0, normalized to have coefficient 1 on the product of its variables.

**Characterization.** Every irreducible factor of D_U is a principal minor on an index set S ⊂ {0, ..., n − 2}. Specifically:
1. If d = gcd({j : b_j ≠ 0} ∪ {n}) > 1, then f is GF(q^d)-linear and S = {i : d | i, 0 ≤ i ≤ n − 2} (in particular 1 ∉ S).
2. Otherwise, let d > 1 be the smallest divisor of n such that b_j is constant on every residue class j ≢ 0 (mod d) (always well-defined since d = n satisfies this). Then S = {i : i ≢ −1 (mod d), 0 ≤ i ≤ n − 2} (in particular 1 ∈ S when d ≥ 3).

In every case (including q = 2^m, where vanishing of the multilinear polynomial on the Frobenius locus (y, y^q, ..., y^{q^(n−2)}) is equivalent to polynomial divisibility once reduced to the minimal Frobenius-closed variable block S), the vanishing set {y ∈ K : J_U(y, y^q, ..., y^{q^(n−2)}) = 0} coincides with L_U, and the coefficients of J_U are uniquely determined by L_U via interpolation on K (or by low-degree symmetric sums and cyclic-shift elimination in characteristic 2). Hence L_U = L_V if and only if J_U = J_V.

**Corollary (Unique recovery).** D_U is irreducible if and only if S = {0, ..., n − 2}, i.e., U contains no (n/d − 1)-dimensional GF(q^d)-subspace for any proper divisor 1 < d < n of n. When D_U is irreducible (always true for prime n), J_U = D_U determines B, hence all coefficients b_j, and hence U uniquely up to simultaneous K×-scaling.
