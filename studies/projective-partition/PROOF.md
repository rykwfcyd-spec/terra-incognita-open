# Proofs for projective-line partitions, the PG(1, 729) refutation, and switched array counts

## 1. Correspondence with scattered subspaces and constructions at degrees 4 and 5

Let F = GF(s) and E = GF(s^n). A projective point in PG(1, E) is represented by a nonzero pair (x, y) ∈ E² up to E×-scaling. Under Suen's Definition 1 (2012), choosing one representative per point so that the representatives form a projective (n − 2)-flat PG(n − 2, F) corresponds exactly to an (n − 1)-dimensional F-subspace U ⊂ E² whose nonzero vectors yield (s^(n−1) − 1)/(s − 1) distinct projective points (a scattered F-linear set of rank n − 1).

**Degree 4 (s = 3, n = 4, 82 points).** In E = GF(3)[t]/(t⁴ + t + 2), any 3-dimensional F-subspace U with 13 distinct slopes has a 1-dimensional E-kernel in the 2 × 3 matrix of its basis whose three coordinates are F-independent, and no single affine orbit of a 13-point block partitions E \ F. Taking the two subspaces U = span_F((55,35), (1,14), (17,38)) and V = span_F((61,8), (1,27), (8,9)) (base-3 polynomial encoding) produces two disjoint 13-point slope sets whose images under z ↦ z + c (c ∈ F) partition all 78 elements of E \ F, leaving the subline F ∪ {∞}.

**Degree 5 (s = 3, n = 5, 244 points).** In E = GF(3)[t]/(t⁵ − t − 1), the 4-dimensional F-subspace U = span_F((15,1), (145,164), (179,225), (59,139)) yields 40 distinct slopes L ⊂ E \ F. Every affine map z ↦ a z + b (a ∈ F×, b ∈ F) preserves the scattered linear-set property and shifts L into six pairwise disjoint 40-point blocks covering all 240 elements of E \ F, leaving F ∪ {∞}.

## 2. Refutation of Suen's conjecture at PG(1, 729)

Take s = 3, n = 6, E = GF(3)[t]/(t⁶ − t − 1), and F = GF(3). A block is a 121-point scattered F-linear set of rank 5.

**Lower bound (two disjoint blocks).** Let X = span_F(1, t, t², t³, t⁴). Both U_1 = {(x, x³) : x ∈ X} and U_2 = {(x, t x³) : x ∈ X} have F-dimension 5. For x ≠ 0, their slopes are x² and t x². Since ±x give the same slope and x² is injective up to sign, each yields 121 distinct slopes. Because t is primitive in E, x² is a square in E× whereas t x² is a non-square, so the two blocks are disjoint.

**Exhaustive upper bound (no three disjoint blocks).** Suppose three pairwise disjoint blocks B_1, B_2, B_3 exist in PG(1, E).

1. Move an exterior point of B_1 to ∞ via PGL(2, E). Then B_1 is the slope set of a graph {(x, f(x)) : x ∈ H} over some 5-dimensional F-hyperplane H ⊂ E. Since every hyperplane is a scalar multiple of X, scale x to assume H = X. Applying an affine map z ↦ a z + b fixes ∞ and sends the distinct slopes at x = 1, t to 0, 1, uniquely normalizing f on the basis (1, t, t², t³, t⁴) to (0, t, c, d, e). Exhaustive enumeration finds exactly 61,920,684 tuples (c, d, e) ∈ E³ yielding 121 distinct slopes.
2. Acting by the 6 Frobenius powers and the 730 − 121 = 609 choices of exterior point ∞ splits these 61,920,684 presentations into exactly 16,956 PΓL(2, E)-orbits, with stabilizer orders m_i ∈ {1, 2, 3, 6} occurring 16,940, 6, 8 and 2 times respectively (each orbit has size 3,654 / m_i, summing to 61,920,684).
3. Move an interior point of the anchor B_1 to ∞. Every block disjoint from B_1 now avoids ∞ and is therefore represented by a graph over X (scaling each block independently does not alter its projective point set). Two independent C++ implementations (using distinct pole coordinates, hyperplanes, and field arithmetics) enumerated every 121-point block disjoint from each anchor representative: between 1,292 and 2,048 neighbours per anchor, summing to 24,481,059 neighbours and 17,675,404,736 unordered neighbour pairs, with exact agreement on every single anchor in `counts.csv.xz`.
4. Testing all 17,675,404,736 candidate pairs yields 0 disjoint pairs. Hence no three pairwise disjoint blocks exist, refuting Suen's conjecture (which requires six).

By orbit-stabilizer counting with |PΓL(2, 729)| = 6 · 730 · 729 · 728 and presentation uniqueness up to simultaneous scaling, PG(1, 729) contains exactly 39,391,291,517,760 distinct 121-point blocks and 28,435,737,914,700,480 unordered disjoint pairs.

## 3. Non-isomorphic 59,049-row orthogonal arrays via two-step André slices

Let K = GF(q^D) be a degree-D extension of F = GF(q) with a proper intermediate subfield L = GF(q^d) (1 < d < D, d | D). In K², an André spread A_I selects on each norm coset N_{K/L}(z) = c ∈ L× the Frobenius power σ^{I(c)} (σ(x) = x^{q^d}). Slicing A_I by a codimension-1 F-hyperplane H × K produces a strength-two mixed-level orthogonal array whose big column corresponds to the F-subline and whose remaining columns correspond to the sliced spaces.

For D ≥ 6 (and also at the quartic boundary D = 4), intersecting the big column with the sliced columns recovers the ambient hyperplane geometry and field multiplication up to semilinear equivalence, forcing any isomorphism between two sliced arrays to extend to an isomorphism of the underlying André spreads (and separating every sliced array from the two unswitched 59,049-row arrays obtained from the two rigid 244-point configurations).

For a chosen set of intermediate divisors with gcd lo and lcm hi, the equivalence classes of norm-index functions I : GF(q^{lo})× → Z/(D/hi) under the induced semilinear group (generated by coset shifts of step (q^{lo} − 1)/(q − 1) · gcd(q − 1, D/lo), inversion sign ±1, and Frobenius automorphisms of GF(q^{lo}), together with constant shifts c ∈ Z/(D/hi)) are counted exactly by Burnside's lemma. Applying inclusion-exclusion across all proper divisors d of D removes overlaps between different intermediate fields. At p = 3, f = 1, D = 6:

- d = 2 gives 306 classes;
- d = 3 gives 5,593,952 classes;
- {2, 3} gives 1 shared class;
- total switched slice classes = 306 + 5,593,952 − 1 = 5,594,257;
- adding the 2 unswitched 59,049-row arrays yields at least 5,594,259 pairwise non-isomorphic arrays of this parameter type.
