# Proofs for projective-line partitions, the PG(1, 729) refutation, and sliced array counts

## 1. Correspondence with scattered subspaces and constructions at degrees 4 and 5

Let F = GF(s) and E = GF(s^n). A projective point in PG(1, E) is represented by a nonzero pair (x, y) ∈ E² up to E×-scaling. Under Suen's Definition 1 (2012), choosing one representative per point so that the representatives form a projective (n − 2)-flat PG(n − 2, F) corresponds exactly to an (n − 1)-dimensional F-subspace U ⊂ E² whose nonzero vectors yield (s^(n−1) − 1)/(s − 1) distinct projective points (a scattered F-linear set of rank n − 1).

**Degree 4 (s = 3, n = 4, 82 points).** In E = GF(3)[t]/(t⁴ + t + 2), the 2 × 3 matrix of an F-basis of any scattered rank-3 subspace U has a 1-dimensional E-kernel whose three entries are F-independent (otherwise an F-linear relation among them gives two F-independent vectors in U that are E-dependent, contradicting 13 distinct slopes). Because all 3-dimensional F-subspaces of E are E×-multiples of one another, all scattered rank-3 blocks in PG(1, 81) form a single PGL(2, 81)-orbit (represented by span_F((1,0), (0,1), (t, t²))). Exhaustive check over all 82 · 81 · 80 = 531,360 elements of PGL(2, 81) (`check.py:partition82`) confirms that no single affine orbit `a L + b` (`a ∈ F×, b ∈ F`) partitions E \ F. Using two translation orbits — U = span_F((55,35), (1,14), (17,38)) and V = span_F((61,8), (1,27), (8,9)) shifted by c ∈ F — covers all 78 elements of E \ F once, leaving the subline F ∪ {∞}.

**Binary case (s = 2, any n ≥ 3).** Let H be a hyperplane of E = GF(2^n) over GF(2) and b ∉ H. The (n − 1)-dimensional spaces {(u, u²) : u ∈ H} and {(u, u² + bu) : u ∈ H} have slopes H \ {0} and (b + H) \ {b}, each taken once. The points left over are 0, b and ∞, a subline.

**Degree 5 (s = 3, n = 5, 244 points).** In E = GF(3)[t]/(t⁵ − t − 1), the 4-dimensional F-subspace U = span_F((15,1), (145,164), (179,225), (59,139)) yields 40 distinct slopes L ⊂ E \ F. Its six affine images `a L + b` (`a ∈ F×, b ∈ F`) partition all 240 elements of E \ F once, leaving F ∪ {∞}.

## 2. Refutation of Suen's conjecture at PG(1, 729)

Take s = 3, n = 6, E = GF(3)[t]/(t⁶ − t − 1), and F = GF(3). A block is a 121-point scattered F-linear set of rank 5.

**Lower bound (two disjoint blocks).** Let X = span_F(1, t, t², t³, t⁴). Both U_1 = {(x, x³) : x ∈ X} and U_2 = {(x, t x³) : x ∈ X} have F-dimension 5. For x ≠ 0, their slopes are x² and t x². Since ±x give the same slope and x² is injective up to sign, each yields 121 distinct slopes. Because t is primitive in E, x² is a square in E× whereas t x² is a non-square, so the two blocks are disjoint.

**Exhaustive upper bound (no three disjoint blocks).** Suppose three pairwise disjoint blocks B_1, B_2, B_3 exist in PG(1, E).

1. Move an exterior point of B_1 to ∞ via PGL(2, E). Then B_1 is the slope set of a graph {(x, f(x)) : x ∈ H} over some 5-dimensional F-hyperplane H ⊂ E. Since every hyperplane is a scalar multiple of X, scale x to assume H = X. Applying an affine map z ↦ a z + b fixes ∞ and sends the distinct slopes at x = 1, t to 0, 1, uniquely normalizing f on the basis (1, t, t², t³, t⁴) to (0, t, c, d, e). Exhaustive enumeration (`cpp/classes.cpp`, independently checked without pruning in `cpp/recheck_classes.cpp`) finds exactly 61,920,684 tuples (c, d, e) ∈ E³ yielding 121 distinct slopes.
2. Acting by the 6 Frobenius powers and the 730 − 121 = 609 choices of exterior point ∞ splits these 61,920,684 presentations into exactly 16,956 PΓL(2, E)-orbits, with stabilizer orders m_i ∈ {1, 2, 3, 6} occurring 16,940, 6, 8 and 2 times respectively (each orbit has size 3,654 / m_i, summing to 61,920,684).
3. Move an interior point of the anchor B_1 to ∞. Every block disjoint from B_1 avoids ∞ and is represented by a graph over X (scaling each block independently does not change its projective point set). Two independent C++20 implementations (`cpp/neighbours.cpp` with pole 0 and exponent arithmetic; `cpp/recheck_neighbours.cpp` with pole 1, hyperplane containing GF(27), and polynomial arithmetic) enumerated every 121-point block disjoint from each anchor representative: between 1,292 and 2,048 neighbours per anchor, summing to 24,481,059 neighbours and 17,675,404,736 unordered candidate pairs, with identical counts on all 16,956 anchors (`counts.csv.xz`).
4. Testing all 17,675,404,736 candidate pairs yields 0 disjoint pairs. Hence no three pairwise disjoint blocks exist, refuting Suen's conjecture.

**Recovering a block from its points.** A block is determined by its point set up to simultaneous scaling. More generally, let F = GF(q), K = GF(q^n), and let U ⊂ K² have F-dimension n − 1 and avoid the point ∞. After a simultaneous scaling, U = {(x, f(x)) : x ∈ H} with H = ker Tr_{K/F} and f(x) = sum_{j=0}^{n−2} b_j x^{q^j}; put b_{n−1} = 0. Choose an F-basis x_0, ..., x_{n−2} of H and let M = (x_j^{q^i}), Y = (f(x_j)^{q^i}), 0 ≤ i, j ≤ n − 2. The matrix M is invertible, since a dependent row would give a nonzero polynomial of degree below |H| that vanishes on H. The Moore determinant with columns built from T x_j − f(x_j) factors into one linear form for each one-dimensional subspace of U, so

    P_U(T) = ∏ (T − slope), one factor per one-dimensional subspace of U,
           = det(diag(T, T^q, ..., T^{q^{n−2}}) − B),    B = Y M⁻¹.

On H one has x^{q^{n−1}} = −sum_{i<n−1} x^{q^i}, which gives B_ii = (b_0 − b_{n−1−i})^{q^i}. Sums of distinct powers q^i are distinct, so with D = deg P_U = (q^{n−1} − 1)/(q − 1) the coefficient of T^{D−q^i} is −B_ii. These n − 1 coefficients give b_0 and then every b_j. For a block all points have weight one, so P_U is read off from the point set. ∎

By orbit-stabilizer counting with |PΓL(2, 729)| = 6 · 730 · 729 · 728, PG(1, 729) contains exactly 39,391,291,517,760 distinct 121-point blocks and 28,435,737,914,700,480 unordered disjoint pairs.

## 3. Non-isomorphic orthogonal arrays with 59,049 rows

An isomorphism of orthogonal arrays is any permutation of rows, of columns, and of the levels inside each column. Throughout F = GF(3).

**Arrays from partitions.** Let W be a 10-dimensional F-space whose nonzero vectors are partitioned by the nonzero vectors of subspaces U_c. Take the 3^10 = 59,049 linear functionals on W as rows and the restriction to U_c as the entry in column c. Two different U_c meet in 0, so restriction to a pair of them is onto the product of their duals with fibres of equal size: the array has strength two. The column space U_c is recovered as the common kernel of the rows that agree with the zero row in column c.

All arrays below have 4 columns with 243 levels and 726 columns with 81 levels, and 4 · 242 + 726 · 80 = 59,048.

### 3.1 Two unsliced arrays, A and B

Let E = GF(3^5) and W = E². Take a packing of PG(1, 243) by six 40-point blocks with the subline {0, 1, 2, ∞} left over. The columns are the four E-lines of slopes 0, 1, 2, ∞ and the spaces aU for each block U and each a ∈ E×/F×. The nonzero vectors of U lie in 40 different E-lines, two in each, so the 121 multiples aU cover every nonzero vector of these lines once. Types A and B are the two packings rebuilt in `check.py:two_packings_243`; their stabilizers in PGL(2, 3) have orders 24 and 4.

**A and B are not isomorphic.** Write rows as pairs (X, Y) of functionals on E. The partitions of the rows given by the four large columns are those by X, Y, X + Y and X − Y. An isomorphism permutes them. Compose it with an element of GL(2, 3) acting on the pair (which induces all 24 permutations of the four) and with a translation, so that it preserves the partitions by X, Y and X + Y and fixes the zero row. It then has the form (X, Y) ↦ (f(X), g(Y)) with f(X) + g(Y) = h(X + Y), so f = g = h is additive, hence F-linear. Every isomorphism is therefore, up to translation, the composition of a mixing M ∈ GL(2, 3) of the two coordinates with one linear map applied to both coordinates. The second factor commutes with every mixing. So the number of M ∈ PGL(2, 3) that preserve the family of small columns is an isomorphism invariant. Such an M permutes the point sets of the six blocks. Conversely, if M permutes these point sets, then by the recovery result of Section 2 it maps each U to a multiple of another chosen block, so it preserves the family of columns. The invariant is 24 for A and 4 for B. ∎

### 3.2 Slices of André spreads

Let K = GF(3^6) and H = ker Tr_{K/F}, so dim H = 5. The set {z ∈ K : zH ⊆ H} is a field whose degree over F divides both 5 and 6, so it is F. Field automorphisms of K preserve H.

Let d ∈ {2, 3}, r = 6/d, Q = 3^d, L = GF(Q), N = N_{K/L} and σ(x) = x^Q. For I : L× → Z/r, the André spread A_I consists of the two axes of K² and the graphs

    Γ_z : y = z σ^{I(N(z))}(x),    z ∈ K×.

It partitions the nonzero vectors, since N(y)/N(x) = N(z) selects the exponent. Put e(z) = d·I(N(z)) ∈ Z/6, so Γ_z is y = z x^{3^{e(z)}}. Slice every member by W = H². The slice of Γ_z has dimension 5 if z ∈ F× and 4 otherwise, because σ(H) = H and H ∩ z⁻¹H is a hyperplane of H for z ∉ F. This gives 4 large and 726 small columns (`check.py:slice_geometry`).

**Theorem.** The arrays of e and e' (for any choices of d, d' ∈ {2, 3}) are isomorphic if and only if

    e'(a z^{ε 3^i}) = c + ε e(z)  for all z ∈ K×,

for some a ∈ F×, ε ∈ {1, −1}, 0 ≤ i < 6 and c ∈ Z/6. If d ≠ d', this happens only when e and e' are both constant.

*Sufficiency.* A common power x ↦ x^{3^i}, exchanging the axes, multiplying y by a ∈ F×, and applying a power of x ↦ x³ to y all preserve H² and act on e in this way.

*Necessity.* Exchanging the roles of the two arrays if needed, assume d ≤ d'. Applying a power of σ to y, assume e(1) = 0, so the diagonal y = x is a member. Write L' = GF(3^{d'}).

**Step 1: a common linear map.** Translate rows so that the zero row is fixed. The two axes and the diagonal have large slices. Let V_1, V_2, V_3 be the members of the target spread whose slices are their images. Each V_j is an L'-space, K² = V_1 ⊕ V_2, and V_3 is the graph of an L'-isomorphism V_1 → V_2. By dimensions, that isomorphism maps V_1 ∩ H² onto V_2 ∩ H². There is an L'-isomorphism K → V_1 that maps H onto V_1 ∩ H², since V_1 is an axis or a graph Γ_z with z ∈ F×. Together they give an L'-linear bijection C of K² that preserves H² and maps the two axes and the diagonal to V_1, V_2, V_3. After removing C, the row map preserves the partitions by X, Y and X + Y, and as in 3.1 it is one F-linear map applied to both coordinates. On column spaces, the isomorphism is C ∘ (g, g) with g : H → H an F-linear bijection.

**Step 2: a partial action.** Let G = ker N_{K/L} (with L from the source). For b ∈ G the graph y = bx is a member of the source. Pull the corresponding target member back by C. It is an L'-space that meets both axes in 0, so it is the graph of an invertible L'-linear map R_b, and

    g(bx) = R_b g(x)   whenever x, bx ∈ H.                              (1)

H contains exactly one L'-hyperplane of K, namely W' = ker Tr_{K/L'}, since two of them would span K. In particular g(H) = H spans K over L', and R_1 = 1. For a, b ∈ G, the maps R_{ab} and R_a R_b agree on g(V_{a,b}), where V_{a,b} = H ∩ b⁻¹H ∩ (ab)⁻¹H has dimension at least 3.

**Step 3: extension lemma.** *There is an L'-semilinear bijection h : K → K that extends g.*

*Case d' = 3.* Here |G| = 28 (d = 3) or 91 (d = 2), and proper L'-subspaces of K have F-dimension at most 3. Let P = g⁻¹(W') and E = {b ∈ G : bP ⊆ H}. If b ∉ E, then V_{a,b} ≠ P, so g(V_{a,b}) spans K and R_{ab} = R_a R_b for every a. The set E lies in the 27-element orthogonal complement P^⊥ for the trace form, so |E| ≤ 26 < 91/2. If |G| = 28, a nonzero v is a difference of at most two ordered pairs from G: the conditions N(u) = N(u − v) = 1 put u on an affine line over L' where N is a quadratic polynomial with nonzero leading coefficient. Hence |E|(|E| − 1) ≤ 2 · 26, so |E| ≤ 7 < 28/2. In both cases, for every b there is c ∈ G with c, bc ∉ E, and

    R_{ab} R_c = R_{abc} = R_a R_{bc} = R_a R_b R_c,

so R is multiplicative on G. Put Ψ = R.

*Case d' = 2.* Then d = 2, |G| = 91, and G ∩ F = {1}. Let U_b = H ∩ b⁻¹H and let B be the set of b ∈ G for which g(U_b) spans K over L. If b ∉ B, then g(U_b) = W', so U_b is one fixed space and b lies in its two-dimensional orthogonal complement span(1, b), outside F. So |G \ B| ≤ 6.

Fix b ∈ B, b ≠ 1, and let E_b = {a ∈ G : R_{ab} ≠ R_a R_b}. (E_1 is empty.) Put P = span_F(1, b) = U_b^⊥. *Claim: some 4-dimensional F-space Z ⊇ P satisfies bE_b ⊆ Z \ P.* Extend g to h_0 ∈ GL_F(K), with adjoint h_0* for the trace form. Then A = (h_0*)⁻¹P = g(U_b)^⊥ is two-dimensional and contains H^⊥ = F. Let a ∈ E_b and z = ab. If z ∈ P then V_{a,b} = U_b, contradicting b ∈ B; so z ∉ P. Since g(V_{a,b}) lies in an L-hyperplane, its complement contains a line tL:

    tL ⊆ (h_0*)⁻¹(P + Fz),  a space of dimension 3 containing A.

Hence dim(A ∩ tL) ≥ 1. If only tL = L occurs, then g(V_{a,b}) ⊆ W' for all a ∈ E_b. Two different V_{a,b} would be hyperplanes of U_b with sum U_b, giving g(U_b) ⊆ W', which is false. So P + Fz is one fixed 3-space, and any 4-space containing it serves. If some tL ≠ L occurs, then A = F ⊕ (A ∩ tL), so A ∩ L = F, and LA has dimension 2 over L. Every line t'L that occurs meets A, so it lies in LA, and A ∩ t'L is one-dimensional. By dimensions (h_0*)⁻¹(P + Fz') = A + t'L ⊆ LA, and Z = h_0*(LA) serves.

Next, |G ∩ Z| ≤ 32 for every 4-dimensional Z. Let χ be the additive character of K defined by the trace to F, and S(w) = sum_{a ∈ G} χ(wa). Then sum_w |S(w)|² = 729 · 91, S(0) = 91, and |S| is constant on cosets wG, so |S(w)|² ≤ 729 − 91 = 638 for w ≠ 0. Averaging over the 9 elements of Z^⊥, |G ∩ Z| ≤ (91 + 8√638)/9 < 33. As 1 and b are removed, |E_b| ≤ 30.

If u, v, uv ∈ B, then 3 · 30 < 91 leaves t ∈ G with t ∉ E_u, tu ∉ E_v, t ∉ E_{uv}, so R_t R_u R_v = R_{tuv} = R_t R_{uv} and R_{uv} = R_u R_v. For any b ∈ G write b = uv with u, v ∈ B and set Ψ_b = R_u R_v. If also b = wz with w, z ∈ B, choose t with t, tu, tw, tb ∈ B; then R_t R_u R_v = R_{tb} = R_t R_w R_z, so Ψ_b is well defined. It equals R_b for b ∈ B. For c ∈ B choose u, v, vc ∈ B with b = uv; then Ψ_{bc} = Ψ_b R_c. Every element of G is a product of two elements of B, so Ψ is multiplicative. Finally (1) holds with Ψ_b for every b: for each of the at least 79 elements a with a, b/a ∈ B it holds on U_b ∩ a⁻¹H, and these spaces span U_b, since otherwise they would all equal one 3-dimensional space whose 27-element complement contains all these a.

*Gluing (both cases).* For a ∈ G define h_a(x) = Ψ_a g(x/a) on aH. By (1), h_a = h_b on aH ∩ bH. There are at least 14 different hyperplanes aH (14 if |G| = 28, 91 otherwise). Two of them, H_1 and H_2, span K, and define an additive map h. At most 4 hyperplanes contain H_1 ∩ H_2. Any aH that does not contain it is the sum of its different intersections with H_1 and H_2, so h = h_a there. Using H_1 and one such third hyperplane in the same way settles the rest. So h extends g, and h(ax) = Ψ_a h(x) for a ∈ G and all x ∈ K. A generator of G lies in no proper subfield of K, so multiplications by G generate all multiplications by K as an F-algebra. The kernel of h is invariant under them, so h is bijective, and conjugation by h takes every multiplication by K to an L'-linear map. Hence h⁻¹ λ h commutes with all of K for λ ∈ L', so it is multiplication by an element of K. These elements form the subfield of K of size |L'|, which is L'. So h is L'-semilinear. ∎

Therefore ρ = C ∘ (h, h) is an L'-semilinear bijection of K² that preserves H² and maps slices to slices.

**Step 4: regular spreads.** Let D_i consist of the two axes and all graphs y = zσ^i(x), z ∈ K×. These are regular spreads, D_i ∩ D_j consists of the two axes for i ≠ j, and two different regular spreads share at most Q + 1 members, because the shared slopes, after normalizing three shared members, form a proper subfield of K containing L (see [spread-overlap](../spread-overlap/)). Let δ_b(x, y) = (x, σ^b(y)).

*Case d = d' = 3 (r = 2, Q = 27).* Every slice has dimension at least 4 > 3 and spans its member over L, so ρ maps A_I to A_{I'}. At least 365 members of A_I lie in one D_i. Their images lie in D_0 ∪ D_1, so at least 183 > 28 lie in one D_j, and ρ(D_i) = D_j. Composing with powers of δ, which only adds constants to I and I', assume ρ(D_0) = D_0. Then ρ is a common automorphism τ of K followed by a K-linear map: after a K-linear change of coordinates it fixes both axes and the diagonal, so it is (h_1, h_1) with h_1 normalizing the multiplications by K, and h_1 is a scalar multiple of an automorphism. As ρ and τ preserve H², every entry of the matrix maps H into H, so the matrix has rows (a, b), (c, e) over F. If I = 0 then A_{I'} = ρ(D_0) = D_0 and I' = 0. Otherwise a member y = zσ(x) of A_I is not in D_0, so its image is y = wσ(x). With z' = τ(z), comparing coefficients gives

    e z' = w a,    c = w b σ(z').

If a ≠ 0 then N(w) = (e/a)² N(z') = τ(N(z)); if a = 0 then N(w) = (c/b)²/N(z') = 1/τ(N(z)). The same holds for ρ⁻¹, so I'(s^{ε 3^i}) = I(s) for all s, which is the stated relation.

*Case d = d' = 2 (r = 3, Q = 9).* If the slice of Γ_z does not span it over L, the domain {x ∈ H : zσ^i(x) ∈ H} is the L-hyperplane W' = ker Tr_{K/L}. Then zW' = W', so z ∈ L. Each value of N is taken 91 times on K× and once on L× (where N(z) = z³), so at least 90 members with each norm are mapped by ρ to members of A_{I'}. For i in the image of I, the regular spread ρ(D_i) thus shares at least 90 members with A_{I'}, which is covered by three spreads D_j. As 90 > 3 · 10, ρ(D_i) = D_j for some j in the image of I'. The same holds for ρ⁻¹, so the images of I and I' correspond bijectively. If I is constant, so is I'. Otherwise two spreads D_i are involved, and ρ preserves their intersection, the pair of axes. Composing with δ_{−j}, δ_i and possibly the exchange of axes gives a map (x, y) ↦ (h_1(x), h_2(y)) that preserves D_0. So h_1 = λτ and h_2 = μτ for a common automorphism τ, and λ, μ ∈ F× because H² is preserved. Reading off the action on Γ_z for one recovered z of each norm gives the stated relation with a = (μ/λ)^{±1}.

*Case d = 2, d' = 3.* Let z ∈ K× and U = {x ∈ H : z x^{3^{e(z)}} ∈ H}, so dim U ≥ 4. The target member containing the image of the slice of Γ_z pulls back under ρ to a two-dimensional L'-space whose first projection contains U, hence is K. It is the graph of an L'-linear φ with φ(x) = z x^{3^{e(z)}} on U. For λ ∈ L'× the space U ∩ λ⁻¹U has dimension at least 2, and a nonzero x in it gives λ^{3^{e(z)}} = λ. So 3 divides e(z). It is also even, so e = 0. The array of e = 0 also belongs to d = 3, and that case shows that e' is constant. ∎

### 3.3 Counting

By the theorem, isomorphism classes within one d are orbits of functions I : L× → Z/r under I'(a^r s^{ε 3^i}) = c + εI(s).

- **d = 3.** Here a^r = 1, and the constant c is used to set I(1) = 0. This leaves subsets of 25 elements (exponents 1, ..., 25 modulo 26) under multiplication by 1, 3, 9, −1, −3, −9, with 25, 9, 9, 13, 5, 5 cycles. Burnside's lemma gives (2^25 + 2 · 2^9 + 2^13 + 2 · 2^5)/6 = 5,593,952.
- **d = 2.** The 3^8 functions GF(9)× → Z/3 form 306 orbits, by Burnside's lemma and by direct enumeration (`check.py:cross_counts`).
- **Both.** Only the class of constant functions occurs for d = 2 and d = 3.

So the slices form 306 + 5,593,952 − 1 = **5,594,257** isomorphism classes.

**Slices are not isomorphic to A or B.** Count the automorphisms that fix the zero row and preserve the partition of each of the four large columns separately. This number is an isomorphism invariant. For A and B it is at least 242, from the common multiplications by E×. For a slice with e(1) = 0, Step 1 applies with C = 1, so such an automorphism comes from ρ = (h, h). In Step 4, ρ(D_i) = D_j for some i, j. If d = 3, then i = j, since the axes and the diagonal are fixed and the diagonal lies only in D_0. In all cases δ_{−j} ρ δ_i preserves D_0 and both axes, so its first coordinate h is λτ with λ ∈ F× and τ one of the 6 automorphisms of K. That leaves at most 12 maps. ∎

Together with A and B there are at least **5,594,259** pairwise non-isomorphic arrays with these parameters.
