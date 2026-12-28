# A counterexample to Dover's Andre-spread threshold and weight-free representation recovery

<!-- summary:start -->
**In short.** In PG(7, 3), a regular spread outside the defining family shares 10 subspaces with an Andre spread, refuting Lemma 2 of Dover (2024) whose published threshold is 9. Replacing the threshold with Q^(r-1) via the subfield overlap bound repairs both conclusions of Proposition 6. In addition, an unweighted projective point set of a rank-(n-1) linear set over any finite field determines its subspace uniquely whenever a single multivariable determinant is irreducible, and in general determines the exact irreducible factor containing Y_0.

`self-checked` · `proof` · `computation` · `partly known` · [Algorithms and computation](../../README.md#algorithms-and-computation) · [what the labels mean](../../README.md#labels)
<!-- summary:end -->

[Full proof](PROOF.md) · [Verification script](check.py)

## Setting

Let L = GF(Q), K = GF(Q^r) with Q > 2 and r ≥ 3, σ(x) = x^Q, and N = N_{K/L}. Each standard regular spread D_i (i mod r) consists of the vertical axis `{0} × K` together with the graphs `y = z σ^i(x)` for z ∈ K. Given I : L× → Z/r, the André spread A_I selects the vertical axis and the graph from D_{I(N(z))} for each z ∈ K×.

In [Dover (2024, JCMCC 120)](https://arxiv.org/pdf/2105.07439#page=12), Lemma 2 (Lemma 4.1 in the arXiv version) states that any regular spread sharing at least Q² subspaces with A_I must be one of the defining spreads D_i in the image of I, and Proposition 6 uses this to recover the defining family and test isomorphism. Separately, when a GF(q)-subspace U ⊂ GF(q^n)² of dimension n − 1 is projected onto PG(1, q^n), we ask when the unweighted point set L_U alone determines U up to simultaneous scaling.

## Counterexample to Dover Lemma 2 and repair of Proposition 6

Take Q = 3, r = 4, K = GF(3)[t]/(t⁴ + t + 2), J = GF(9) ⊂ K, and I(1) = 0, I(2) = 1. Define the J-linear map

    g(x) = x + t x⁹,    T = { (g, g) U : U ∈ D_0 }.

Because N(t) = t⁴⁰ = 2 whereas g(x) = 0 with x ≠ 0 would force t¹⁰ = 1, g is invertible and T is a regular spread. For every a ∈ J, g(a x) = a g(x) and N(a) = 1 (when a ≠ 0), so T shares all 9 slopes in J plus the vertical axis — **10 subspaces** — with both D_0 and A_I, while sharing only the 2 axes with D_1, D_2, D_3. Thus T is outside the defining family `{D_0, D_1}` yet exceeds Dover's published threshold Q² = 9. `check.py:dover_counterexample` constructs all 82 subspaces explicitly over all 6,561 vectors of K² and verifies the overlap vector `[10, 2, 2, 2]` with `D_0, D_1, D_2, D_3`, overlap `10` with A_I, and `[42, 42, 2, 2]` for A_I against `D_0, D_1, D_2, D_3`.

The failure stems from applying a uniform Q + 1 bound on the intersection of two regular spreads at composite r. By [Alderson and Mellinger (2008, Theorem 2.6)](https://msp.org/iig/2008/8-1/iig-v8-n1-p03-s.pdf#page=6), two distinct regular spreads share at most Q^k + 1 subspaces, where k ≤ r − 2 is the largest proper divisor of r. Raising the Lemma 2 threshold from Q² to **Q^(r−1)** repairs Proposition 6 for every Q > 2 and r ≥ 3:

- Every D_i in the image of I shares at least `2 + (Q^r − 1)/(Q − 1) > Q^(r−1)` subspaces with A_I.
- Any regular spread outside the image of I shares at most `(Q − 1)(Q^(r−2) + 1) < Q^(r−1)` subspaces with A_I.

Hence filtering regular spreads at threshold Q^(r−1) recovers the exact defining family `{D_i : i ∈ im(I)}` and proves both conclusions of Proposition 6.

## Weight-free projective representation uniqueness

Let K = GF(q^n), F = GF(q), n ≥ 2, and normalize an (n − 1)-dimensional F-subspace U ⊂ K² (avoiding ∞) as the graph of `f(x) = sum_{j=0}^{n-2} b_j x^{q^j}` over H = ker Tr_{K/F}. Form the (n − 1) × (n − 1) matrix `B_{ij} = (b_{j−i} − b_{n−1−i})^{q^i}` (indices mod n, `b_{n−1} = 0`) and the multivariable determinant

    D_U(Y) = det(diag(Y_0, ..., Y_{n−2}) − B).

Let J_U be the unique irreducible factor of D_U containing Y_0, normalized so its leading multilinear monomial has coefficient 1.

**Determinant Factor Theorem.** For every prime power q (including q = 2^m) and every n ≥ 2, two subspaces U and V have the same unweighted projective point set L_U = L_V if and only if J_U = J_V. Moreover, D_U is reducible if and only if U contains an (n/d − 1)-dimensional subspace over a proper intermediate field GF(q^d) (1 < d < n, d | n). In particular, for every prime degree n (and every irreducible D_U), the unweighted point set L_U uniquely determines U up to simultaneous scaling.

In `check.py:even_support`, exhaustive enumeration over the binary fields GF(16) (n = 4) and GF(64) (n = 6) tests all 17 normalized representations at n = 4 (17 distinct supports) and all 266,305 normalized representations at n = 6 (266,215 distinct supports). Every collision occurs strictly inside reducible intermediate-field orbits (degrees 2 or 3), with **0** collisions involving an irreducible determinant.
