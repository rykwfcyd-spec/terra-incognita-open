# Proofs for variable-size block packing and randomized label complexity

## 1. Lemma P_1 (Variable-size block packing)

**Statement.** For every real N ≥ 1 and every finite list of positive integers h_i ≤ √N satisfying sum_i h_i² ≤ N², there exists a family of blocks B_i of sizes |B_i| = h_i in a ground set of size at most 1024 N such that |B_i ∩ B_j| ≤ 1 for all i ≠ j (singletons may repeat).

**Proof.** Round each h_i up to the least power of two ≥ h_i; denote the rounded values again by h_i. Then h_i ≤ 2√N and sum h_i² ≤ 4N². Let q be the least power of two with q ≥ 16√N, so q < 32√N and |F²| = q² < 1024 N where F = GF(q). Fix a GF(2)-basis of F and let H_h denote the span of its first log₂ h basis elements.

Let M_h be the count of rounded sizes equal to h, and set r_h = ceil(M_h h / (q²(q − 1))). Then

    sum_h r_h h ≤ sum_h M_h h² / (q²(q − 1)) + sum_{M_h > 0} h ≤ 4N² / (q²(q − 1)) + 4√N < q,

since the distinct powers of two ≤ 2√N sum to less than 4√N and q ≥ 16√N. Selecting r_h cosets of H_h in descending order of h guarantees disjointness because previously chosen cosets are unions of H_h-cosets. Fix one representative b per chosen coset b + H_h.

For each chosen coset (b, H), every a ∈ F \ {0}, d ∈ F, and additive coset C of H in F, define

    B(b, H, a, d, C) = { (x, x²/a + b x + d) : x/a ∈ C }.

Each coset yields (q − 1) q (q / h) blocks, so r_h cosets supply at least M_h blocks of size h. If (x, y) ≠ (x', y') belong to B(b, H, a, d, C), then x ≠ x' and, because char(F) = 2,

    sigma = (y + y') / (x + x') = b + (x + x') / a ∈ (b + H) \ {b}.

Since the regions (b + H) \ {b} are pairwise disjoint across all chosen cosets, sigma uniquely determines (b, H). Then a = (x + x') / (sigma + b), d = y + x²/a + b x, and C = x/a + H are uniquely determined. Hence no two distinct blocks share two points. Trimming each block down to its original size completes the proof.

## 2. Upper and lower bounds for Q

**Upper bound.** Each person i has an answer set A_i of size at most 2, and A_i ∩ A_j ≠ ∅ for all i ≠ j. If there is no element common to all A_i, then the family {A_i} is contained in {{A,B}, {A,C}, {B,C}} for three answers A, B, C, so sending the identity of A_i uses at most 3 labels with zero error.

Otherwise let c ∈ ∩_i A_i be a common answer. Partition the players by their second answer (grouping those with A_i = {c} into a dummy class). Every group with size t_i > √n receives one dedicated label (at most √n labels total); receiving two copies of that label outputs c and that group's private answer.

For each remaining group i of size t_i ≤ √n, let u_i be the least power of two with u_i ≥ max(s, √t_i), and set h_i = s u_i. Since u_i < 2 max(s, √t_i), we have h_i ≤ 2 s² n^(1/4) and sum h_i² ≤ 4 s⁴ n, so Lemma P_1 applies with N = 4 s⁴ √n using O_s(√n) points. Identify the h_i points of group i's block with the s u_i pairs (x, y) where x ranges over s fixed elements of GF(u_i) and y ∈ GF(u_i). Because u_i² ≥ t_i, assign each member of group i a distinct affine line y = α x + β over GF(u_i). Using b fair bits, each member chooses one of the s x-coordinates uniformly and sends the corresponding point of the block.

Upon receiving an unordered pair of distinct points {p, p'}, the receiver outputs c together with the unique group whose block contains {p, p'} (if any). Pairs from different groups always succeed because c is output. Two distinct members of group i fail only if their lines intersect at their jointly chosen x-coordinate, which occurs for at most one of the s² equiprobable coin pairs, giving error at most 1/s².

**Lower bound.** Pair players into floor(n/2) groups of size 2 with pairwise distinct private answers, and use a common answer between groups. Every private answer must appear in the receiver's two-element output for at least one unordered pair of labels {x, y}. With Q labels there are Q(Q + 1)/2 unordered pairs, carrying at most Q(Q + 1) candidate slots, so Q(Q + 1) ≥ floor(n/2) and Q = Ω(√n).

## 3. Extracting packings from an arbitrary protocol

Fix s ≥ 2 and 1/s² ≤ ε < 2/s², and suppose a protocol achieves Q ≤ A√n for all n. Let P_lambda denote the property that for any N ≥ 1 and h_i ≤ √N with sum h_i² ≤ N², blocks of sizes h_i exist in O(N) points with every pair of distinct points in at most lambda blocks.

Given an instance (N, {h_i}), a single group is placed directly; otherwise form groups of size t_i = L h_i² with B = 32 A² and L ≥ 2 B (s + 1)², so n ≤ L N². Let E_i be the number of ordered label pairs (x, y) on which the receiver includes group i's private answer; then sum E_i ≤ 2 Q². Call group i exceptional if its private answer is returned on some diagonal pair (x, x); there are at most 2Q exceptional groups.

For any non-exceptional group i of size t ≥ 2, let d_x be the total number of times label x appears across all s coin outcomes of all t members, and let D = max_x d_x. Every ordered pair of distinct members succeeds on at least s² − 1 coin outcomes (since ε < 2/s² forbids two failures), while each pair (x, y) covers at most d_x d_y outcomes; thus (s² − 1) t (t − 1) ≤ E_i D². If D > s and a label z appears D times, no member can use z twice (since D > s implies another member also holds z, producing at least two failures on (z, z) alone); hence D distinct members each use z once. Picking one non-z label from each of these D members yields D distinct labels (if two chose the same non-z label w, those two members would fail on both (z, z) and (w, w), contradicting ε < 2/s²), and every unordered pair among them must trigger group i's private answer (since the two members already exhaust their single allowed failure on (z, z)). Since the receiver outputs two answers per pair, any unordered pair of labels can belong to at most 2 such sets (at most 1 if the common answer is always included).

Whenever E_i ≤ B t_i, we get D² ≥ (s² − 1)(t_i − 1)/B ≥ (s + 1)² h_i², extracting a block of size h_i. The remaining non-exceptional groups satisfy sum h_i² ≤ 2 Q² / (B L) ≤ N² / 16. Groups with h_i > √(N/4) (at most N/4 of them) and the at most 2A √L N exceptional groups are placed on distinct lines of a separate affine plane of size O_{A,s}(N). Recursing on the leftover groups with N replaced by N/4 uses disjoint point sets whose total size is a geometric series O_{A,s}(N), so blocks of all prescribed sizes are obtained with every pair of points in at most two of them, or in at most one under the common-answer restriction.
