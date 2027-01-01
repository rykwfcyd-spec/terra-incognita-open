# A counterexample to Dover's Andre-spread threshold and weight-free representation recovery

<!-- summary:start -->
**In short.** In PG(7, 3), a regular spread outside the defining family shares 10 subspaces with an Andre spread. This refutes Lemma 2 of Dover (2024), whose threshold is 9. Replacing the threshold by Q^(r-1) repairs both conclusions of Proposition 6. A second result asks when the points of a rank-(n-1) linear set on the projective line over GF(q^n), without their weights, determine the subspace behind it. For q > 2 this holds up to scaling unless the subspace contains a large subspace over an intermediate field, so it always holds when n is prime.

`self-checked` · `proof` · `computation` · `partly known` · [Algorithms and computation](../../README.md#algorithms-and-computation) · [what the labels mean](../../README.md#labels)

The full proofs are written in Japanese.
<!-- summary:end -->

[Full proof](PROOF.md) · [Verification script](check.py)

## Setting

Let L = GF(Q), K = GF(Q^r) with Q > 2 and r ≥ 3, σ(x) = x^Q, and N = N_{K/L}. Each standard regular spread D_i (i mod r) consists of the vertical axis `{0} × K` together with the graphs `y = z σ^i(x)` for z ∈ K. Given I : L× → Z/r, the André spread A_I selects both coordinate axes and the graph from D_{I(N(z))} for each z ∈ K×.

In [Dover (2024, JCMCC 120)](https://arxiv.org/pdf/2105.07439#page=12), Lemma 2 (Lemma 4.1 in the arXiv version) states that any regular spread sharing at least Q² subspaces with A_I must be one of the defining spreads D_i in the image of I, and Proposition 6 uses this to show that any isomorphism between non-regular André spreads preserves both (1) the pair of axes and (2) the family of norm surfaces. Separately, when a GF(q)-subspace U ⊂ GF(q^n)² of dimension n − 1 is projected onto PG(1, q^n), we ask when the point set L_U alone, without the dimension of U over each point, determines U up to simultaneous scaling.

## Counterexample to Dover Lemma 2 and repair of Proposition 6

Take Q = 3, r = 4, K = GF(3)[t]/(t⁴ + t + 2), J = GF(9) ⊂ K, and I(1) = 0, I(2) = 1. Define the J-linear map

    g(x) = x + t x⁹,    T = { (g, g) U : U ∈ D_0 }.

Because N(t) = t⁴⁰ = 2 whereas g(x) = 0 with x ≠ 0 would force t¹⁰ = 1, g is invertible and T is a regular spread. For every a ∈ J, g(a x) = a g(x) and N(a) = 1 (when a ≠ 0), so T shares all 9 slopes in J plus the vertical axis — **10 subspaces** — with both D_0 and A_I, while sharing only the 2 axes with D_1, D_2, D_3. Thus T is outside the defining family `{D_0, D_1}` yet exceeds Dover's published threshold Q² = 9. `check.py:dover_counterexample` constructs all 82 subspaces explicitly over all 6,561 vectors of K² and verifies the overlap vector `[10, 2, 2, 2]` with `D_0, D_1, D_2, D_3`, overlap `10` with A_I, and `[42, 42, 2, 2]` for A_I against `D_0, D_1, D_2, D_3`.

The failure stems from applying a uniform Q + 1 bound on the intersection of two regular spreads at composite r. By [Alderson and Mellinger (2008, Theorem 2.6)](https://msp.org/iig/2008/8-1/iig-v8-n1-p03-s.pdf#page=6), two distinct regular spreads share at most Q^k + 1 subspaces, where k ≤ r − 2 is the largest proper divisor of r. Raising the Lemma 2 threshold from Q² to **Q^(r−1)** repairs both conclusions of Proposition 6 for every Q > 2 and r ≥ 3:

- Every D_i in the image of I shares at least `2 + (Q^r − 1)/(Q − 1) > Q^(r−1)` subspaces with A_I.
- Any regular spread outside the image of I shares at most `(Q − 1)(Q^(r−2) + 1) < Q^(r−1)` subspaces with A_I.

Hence filtering regular spreads at threshold Q^(r−1) recovers `{D_i : i ∈ im(I)}`, fixing the pair of axes and, by normalizing the diagonal inside D_0, decomposing any isomorphism into axis swap, Frobenius twist, coordinatewise scalings, and field automorphism — which preserves the family of all norm surfaces.

## Weight-free projective representation uniqueness

Let F = GF(q), K = GF(q^n), and let U ⊂ K² be an (n − 1)-dimensional F-subspace. Move a point outside L_U to ∞ and scale, so that U is the graph of `f(x) = sum_{j=0}^{n-2} b_j x^{q^j}` over H = ker Tr_{K/F}. With `B_{ij} = (b_{j−i} − b_{n−1−i})^{q^i}` (indices modulo n, `b_{n−1} = 0`), form

    D_U(Y) = det(diag(Y_0, ..., Y_{n−2}) − B),

and let J_U be its irreducible factor containing Y_0, with leading coefficient 1.

- **For q > 2, the point set and the factor determine each other:** L_U = L_V if and only if J_U = J_V. The proof compares logarithmic derivatives and uses that exponents up to 2 do not carry in base q.
- **For every q, reducibility is a subfield condition:** if L_U has more than one point, D_U is reducible if and only if U contains an (n/d − 1)-dimensional subspace over some GF(q^d) with 1 < d < n and d | n.
- **Consequence for q > 2:** if U contains no such subspace, the point set alone determines U up to simultaneous scaling. This covers every U when n is prime.

For q = 2 the argument for the first statement does not apply. `check.py:even_support` lists all normalized subspaces for n = 4 and n = 6. The 17 subspaces over GF(16) have 17 different point sets, and the 266,305 subspaces over GF(64) have 266,215. Every coincidence involves only subspaces with reducible D_U, so in these two degrees an irreducible D_U is again enough to recover U.

## How many members can an unselected spread share?

Let the base field have more than two elements and the extension degree be at least three. Maximize over nonconstant norm assignments and regular spreads outside the selected family. For [even degree](SHARP.md) the maximum is twice the square root of the extension field size in odd characteristic, and that square root plus three in even characteristic.

For [odd degree](LIMIT.md) the smallest prime divisor governs the answer. In the prime-degree case one may have to test a pair of polynomials for irreducibility. The [small-intersection bound](PAIRS.md) and the [subline calculation](ODD.md) cover the two regimes. The prediction of no extra member with just one axis present fails over the field of twenty-seven elements.

## Recovery from the point list in arbitrary rank

With minimum positive weight one in each representation and at least two points, equality of point sets is equivalent to equality of the normalized irreducible factor containing the initial variable, using a common formal projection. The [coefficient argument](SUPPORT.md) works for base fields larger than two. [Binary interpolation](INTRINSIC-THEOREM.md) handles carries. The [closure of the joint projection image](IMAGE.md) is intrinsic as well, by the [consecutive-coordinate argument](RATIO-WINDOW.md).

The [degree-eight example](check.py) shows why cubic sums alone do not recover the points. The two finite slope sets differ at 122 positions, yet summing any binary coordinate polynomial of degree at most three gives the same parity.
