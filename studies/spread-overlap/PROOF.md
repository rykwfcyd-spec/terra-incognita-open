# Proofs for the André-spread counterexample, the repair of Proposition 6, and point sets of linear sets

## 1. Counterexample to Dover (2024) Lemma 2 and repair of Proposition 6

Let L = GF(Q), K = GF(Q^r), Q > 2, r ≥ 3, σ(x) = x^Q, and N = N_{K/L}.

**Counterexample at Q = 3, r = 4.** Take K = GF(3)[t]/(t⁴ + t + 2) and J = GF(9) = {x ∈ K : x⁹ = x}. Then N(t) = t⁴⁰ = 2, while every nonzero a ∈ J satisfies N(a) = a⁴⁰ = (a⁸)⁵ = 1. Set I(1) = 0, I(2) = 1, and g(x) = x + t x⁹. If g(x) = 0 with x ≠ 0, then x⁸ = −t⁻¹, so 1 = (x⁸)¹⁰ = (−t)⁻¹⁰ and hence t¹⁰ = 1, contradicting t⁴⁰ = 2. Thus g is an invertible J-linear transformation of K, and T = {(g, g) U : U ∈ D_0} is a regular spread of PG(7, 3).

For every a ∈ J, g(a x) = a g(x), so (g, g) fixes the graph y = a x as well as the vertical axis `{0} × K`. Because N(a) = 1 for all a ∈ J×, all 9 graphs y = a x (a ∈ J) and `{0} × K` belong to A_I as well as D_0, giving |T ∩ A_I| ≥ 10. Conversely, if (g, g) maps y = a x to y = b x, then b g(x) = g(a x) for all x ∈ K; equating coefficients of x and x⁹ yields b = a and b t = t a⁹, i.e., a ∈ J. Hence |T ∩ D_0| = 10, so T ≠ D_0. Any other D_i (i ∈ {1, 2, 3}) meets D_0 only in the two axes, so T ∉ {D_0, D_1, D_2, D_3}, and for i = 1, 2, 3, g(a x) = b g(x)^{3^i} has only the trivial solution a = b = 0, giving |T ∩ D_i| = 2 and |T ∩ A_I| = 10 > 9 = Q². Thus Lemma 2 of Dover (2024) fails.

**Subfield intersection bound.** Suppose two distinct regular spreads S_1, S_2 in PG(2r − 1, Q) (Q > 2) share at least three subspaces (if they share at most two, then 2 < Q^k + 1 holds trivially). An L-linear change of coordinates normalizes S_1 = D_0. A K-linear change then sends three shared subspaces to the two axes and the diagonal y = x, so S_2 = {(h, h) U : U ∈ D_0} for an L-linear bijection h : K → K. The set M = {z ∈ K : ∃ z' ∈ K, h(z x) = z' h(x) ∀ x ∈ K} is a subfield of K containing L (with z ↦ z' a field embedding M → K). Because S_1 ≠ S_2, M is a proper subfield of K, so |M| ≤ Q^k where k is the largest proper divisor of r. Including `{0} × K`, |S_1 ∩ S_2| = |M| + 1 ≤ Q^k + 1.

**Repaired Proposition 6 with threshold Q^(r−1).**
- If i ∈ im(I), then A_I shares the two axes plus at least one full norm coset of size (Q^r − 1)/(Q − 1) with D_i, so |A_I ∩ D_i| ≥ 2 + (Q^r − 1)/(Q − 1) > Q^(r−1).
- If a regular spread T is not in {D_i : i ∈ im(I)}, then A_I is covered by at most Q − 1 spreads D_i (since |L×| = Q − 1), and T shares at most Q^k + 1 subspaces with each. Because r ≥ 3 implies k ≤ r − 2 and Q^(r−2) ≥ Q > Q − 1,

      |T ∩ A_I| ≤ (Q − 1)(Q^(r−2) + 1) = Q^(r−1) − Q^(r−2) + Q − 1 < Q^(r−1).

Therefore the regular spreads meeting A_I in at least Q^(r−1) subspaces are precisely {D_i : i ∈ im(I)}.

- **Conclusion 1 (Preservation of the axes).** Any isomorphism ρ : A_I → A_{I'} between non-regular André spreads (|im(I)| ≥ 2) maps {D_i : i ∈ im(I)} bijectively onto {D_j : j ∈ im(I')}. Because any two distinct D_i intersect in exactly the pair of axes `{0} × K` and `K × {0}`, ρ preserves the pair of axes.
- **Conclusion 2 (Preservation of the family of norm surfaces).** Choose i ∈ im(I) and j ∈ im(I') with ρ(D_i) = D_j, and compose ρ with the Frobenius twist δ_b(x, y) = (x, σ^b(y)) (and axis swap if ρ swaps the axes) so that ρ' = δ_{-j} ρ δ_i fixes both axes and preserves D_0. Any semilinear bijection fixing both axes and D_0 has the form (x, y) ↦ (h_1(x), h_2(y)) where h_2(z x) = z' h_1(x) for every z ∈ K. Normalizing h_1(1) = 1 and h_2(1) = c gives h_2(x) = c h_1(x) and makes τ(z) = z'/c a field automorphism of K, so h_1(x) = τ(x) and h_2(y) = c τ(y). Because τ commutes with N_{K/L} up to an automorphism of L× and coordinate scaling multiplies N(y/x) by a constant in L×, every norm surface `{y = z σ^i(x) : N(z) = u}` is mapped to a norm surface. This establishes both conclusions of Proposition 6.

## 2. What the unweighted point set determines

Let F = GF(q), K = GF(q^n), n ≥ 2, and H = ker Tr_{K/F}. Two (n − 1)-dimensional F-subspaces U, V ⊂ K² satisfy |L_U ∪ L_V| ≤ 2(q^(n−1) − 1)/(q − 1) < q^n + 1, so they have a common exterior point. Move it to ∞. The first projection of U is then injective with image a hyperplane, and a simultaneous scaling (x, y) ↦ (λx, λy), which preserves L_U, makes this image H. So U is the graph of a unique polynomial f(x) = sum_{j=0}^{n−2} b_j x^{q^j} on H; put b_{n−1} = 0 and read indices of b modulo n. Eliminating x^{q^{n−1}} = −sum_{i<n−1} x^{q^i} on H gives

    f(x)^{q^i} = sum_{j=0}^{n−2} B_ij x^{q^j},    B_ij = (b_{j−i} − b_{n−1−i})^{q^i},    0 ≤ i, j ≤ n − 2.

Put D_U(Y) = det(diag(Y_0, ..., Y_{n−2}) − B) and P_U(T) = D_U(T, T^q, ..., T^{q^{n−2}}). D_U has degree 1 in each variable and leading term Y_0 ⋯ Y_{n−2}. Let J_U be its irreducible factor containing Y_0, with leading coefficient 1.

**Multiplicities.** Let x_0, ..., x_{n−2} be an F-basis of H and M = (x_j^{q^i}). Then P_U(T) det M is the Moore determinant of the elements T x_j − f(x_j), which is a constant times the product of all their F-linear combinations taken up to scalars. So z is a root of P_U of multiplicity (q^{w(z)} − 1)/(q − 1), where w(z) is the dimension of the part of U with slope z.

**Reading off the coefficients.** The coefficient in D_U of the product of all variables except Y_i is −B_ii = −(b_0 − b_{n−1−i})^{q^i}. So D_U determines b_0 (from i = 0, as b_{n−1} = 0) and then every b_j, and hence U up to simultaneous scaling.

### 2.1 The point set and the factor J_U, for q > 2

**Theorem 1.** Let q > 2. Then L_U = L_V if and only if J_U = J_V.

*Proof.* All multiplicities are 1 modulo p, so

    P_U'(T) / P_U(T) = sum_{z ∈ L_U} 1/(T − z).

This rational function determines L_U. Since the derivative of T^{q^i} is 0 for i ≥ 1, the left side equals (∂_0 D_U / D_U)(T, T^q, ...) = (∂_0 J_U / J_U)(T, T^q, ...), where ∂_0 = ∂/∂Y_0. So J_U = J_V implies L_U = L_V.

Conversely, if L_U = L_V, then D_V ∂_0 D_U − D_U ∂_0 D_V vanishes after substituting Y_i = T^{q^i}. Every variable has degree at most 2 in it, and 2 ≤ q − 1, so different monomials go to different powers of T by uniqueness of base-q digits. The polynomial itself is therefore 0. As polynomials of degree 1 in Y_0, D_U and D_V are proportional over the field of rational functions in the other variables, so their irreducible factors containing Y_0 agree up to a constant, and the leading coefficients are 1. ∎

### 2.2 When D_U is reducible, for every q

**Theorem 2.** Suppose |L_U| > 1. D_U is reducible if and only if, for some divisor d of n with 1 < d < n, U contains a subspace over GF(q^d) of dimension n/d − 1 over GF(q^d).

*Proof. Strong connectivity.* Draw an arrow i → j between different indices when B_ij ≠ 0. If the graph is not strongly connected, ordering its strong components makes the matrix block triangular and D_U factors. Suppose it is strongly connected and D_U is a nontrivial product. Every variable occurs in exactly one factor. Take Y_i and Y_j from different factors, and let C = diag(Y) − B. Then (C⁻¹)_ii = ∂_i D_U / D_U does not involve Y_j, so

    0 = ∂_j (C⁻¹)_ii = −(C⁻¹)_ij (C⁻¹)_ji.

But with Z = diag(1/Y_0, ..., 1/Y_{n−2}) one has C⁻¹ = sum_{h ≥ 0} (ZB)^h Z as a formal series. A shortest path from i to j contributes a nonzero multiple of the product of 1/Y over its vertices. The vertices of a shortest path are ordered by their distance from i, so no other path contributes the same monomial with the same vertex set, and the entry is nonzero. The same holds for (j, i), a contradiction. So D_U is irreducible exactly when the graph is strongly connected.

*Cosets.* Index the vertices by r = n − 1 − i, the nonzero elements of G = Z/n. The arrow r → s is present when b_{r−s} ≠ b_r. For A ⊂ G consider the condition

    for every r ∉ A, the value b_{r−s} does not depend on s ∈ A.          (*)

If the graph is not strongly connected, there is a nonempty proper set S of vertices with no arrows into S from outside, and A = S ∪ {0} satisfies (*) with 2 ≤ |A| < n. Conversely, such an A containing 0 gives a set S = A \ {0} without incoming arrows. Condition (*) is preserved by translation, and by the union of two sets with a common point. Take A maximal among the proper subsets of G with at least 2 elements that satisfy (*). Then A and any different translate are disjoint or have union G.

- If |A| ≤ n/2, two different translates that meet have fewer than n elements in their union, which contradicts maximality, so different translates are disjoint. With 0 ∈ A, this makes A a subgroup.
- If |A| > n/2, any two translates meet, so the complements of different translates are disjoint, and a translate of the complement containing 0 is a subgroup J. Condition (*) for G \ J at r = 0 says that b is constant outside J. If |J| = 1, then b_j = b_{n−1} = 0 for all j ≠ 0, so f(x) = b_0 x and |L_U| = 1, which is excluded. Otherwise J itself satisfies (*).

So the graph fails to be strongly connected if and only if some subgroup J = dZ/n with 1 < d < n satisfies (*), that is, b is constant on each coset of J other than J.

*Subspaces.* Let M = GF(q^d) and W = ker Tr_{K/M}, of dimension n/d − 1 over M. If b is constant on the cosets of dZ/n other than dZ/n, then f(x) = g(x) + h(Tr_{K/M}(x)) with g M-linear and h F-linear, by grouping the exponents by their class modulo d. So the graph of f over W is an M-subspace of U. Conversely, let U contain an M-subspace of dimension n/d − 1. Its first projection is an M-subspace of H of that dimension. All its M-multiples have trace 0 to F, so it lies in W and equals W. Extend f|_W to an M-linear map g of K. Then f − g, as a map on K, vanishes on W, so it is an F-linear function of Tr_{K/M}(x), and comparing coefficients shows that b is constant on the cosets other than dZ/n. ∎

**Corollary.** Let q > 2. If U contains no subspace of the kind in Theorem 2, then the point set L_U determines U up to simultaneous scaling. In particular this holds for every U when n is prime.

*Proof.* If |L_U| > 1, then D_U is irreducible and J_U = D_U. If L_V = L_U, then J_V = D_U contains all variables, so D_V = D_U, and the coefficients agree. If |L_U| = 1, then U is a hyperplane of a one-dimensional K-space, and all of these are multiples of one another. ∎

### 2.3 Two complete enumerations for q = 2

For q = 2 the square of a variable can carry into the next binary digit, and the proof of Theorem 1 does not apply. `check.py:even_support` lists all subspaces for n = 4 and n = 6, normalized so that b_0 = 0 and the last nonzero coefficient is 1. Every subspace with more than one point takes this form after moving an exterior point to ∞, a translation of the slopes and a scaling of the slopes. The translation depends only on the point set, since b_0 is the sum of the points: all multiplicities are odd. For n = 4 the 17 normalized subspaces have 17 different point sets up to scaling of slopes. For n = 6 the 266,305 normalized subspaces have 266,215. In both cases every coincidence, including a point set preserved by a nontrivial scaling, involves only subspaces that satisfy the condition of Theorem 2. So for n = 4 and n = 6, a subspace with irreducible D_U is determined by its point set up to simultaneous scaling.
