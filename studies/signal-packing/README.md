# Independent random bits remove the log factor in two-label communication

<!-- summary:start -->
**In short.** Two of n people each send a label using only their identity and b independent fair coin flips, and a deterministic receiver names two candidate answers. Even when knowing either person fixes the answer set to at most two values, allowing per-pair error at least 1/s^2 (where s = 2^b) reduces the worst-case label count to order sqrt(n), removing the sqrt(log n) gap across arbitrary group-size partitions. The construction packs variable-size blocks into O(N) points with pairwise intersection at most one via characteristic-two quadratic cosets.

`self-checked` · `proof` · `computation` · `prior work unclear` · [Algorithms and computation](../../README.md#algorithms-and-computation) · [what the labels mean](../../README.md#labels)
<!-- summary:end -->

[Full proof](PROOF.md) · [Verification script](check.py)

## Setting

As in [two-labels](../two-labels/), every unordered pair of distinct people among n has a correct answer, and each person sees at most two answers across all partners. Two people each send one label independently; a deterministic receiver outputs two candidates and succeeds if the true answer is among them. Here each sender has access to b independent fair coin flips (so s = 2^b equiprobable outcomes), while the receiver remains deterministic and no shared randomness is available.

When the allowed per-pair failure probability ε satisfies ε < 1/s², every coin outcome must succeed, reducing to the deterministic bound Θ(n^(2/3)). When 1/s² ≤ ε ≤ 1/2, an earlier layered construction left a gap between Ω(√n) and O_s(√(n log n)).

## Packing variable-size blocks with pairwise overlap at most one

The core geometric ingredient is **Lemma P₁**: for any N ≥ 1 and positive integers h_i ≤ √N with sum h_i² ≤ N², there exist blocks of sizes h_i inside a ground set of size O(N) such that any two distinct blocks share at most one point.

Rounding each h_i up to a power of two and choosing q to be the least power of two at least 16√N, let F = GF(q) and let H_h be the span of the first log₂ h elements of a fixed GF(2)-basis of F. Allocate pairwise disjoint cosets b + H_h in F for all required block sizes (in descending order of h). Each coset yields (q − 1) q (q / h) blocks of size h in F²:

    B(b, H, a, d, C) = { (x, x²/a + b x + d) : x/a ∈ C },

indexed by a ∈ F \ {0}, d ∈ F, and additive cosets C of H in F. Because F has characteristic 2, the slope (y + y')/(x + x') between any two distinct points of a block equals b + (x + x')/a ∈ (b + H) \ {b}, which uniquely identifies the coset b + H and recovers a, d and C.

In `check.py`, exhaustive verification over all dyadic partitions of q = 2, 4, 8, 16 and 32 (2, 4, 10, 36 and 202 shapes respectively) confirms that the nonzero differences match the assigned slope regions exactly once. For q ≤ 16, all 545,586 unordered point pairs across all translates occur without a single collision (2, 144, 7,840 and 537,600 pairs for q = 2, 4, 8 and 16). Intentionally overlapping a size-4 and size-2 slope region at q = 8 triggers a two-point collision as a negative control.

## Sharp label count for independent coin flips

When no answer is common to all people, every person's two-element answer set comes from three sets `{A,B}`, `{A,C}`, `{B,C}`, and 3 labels suffice with zero error. Otherwise, the receiver always outputs the common answer together with one group-specific answer. Groups of size > √n receive one dedicated label each (at most √n labels total). For every remaining group i of size t_i, let u_i be the least power of two at least max(s, √t_i) and pack blocks of size h_i = s u_i via Lemma P₁ with parameter N = 4 s⁴ √n (using O_s(√n) points). Inside group i's block, identify the s u_i points with s x-coordinates and u_i y-coordinates over GF(u_i), assign each member a distinct line y = α x + β, and use the b random bits to choose x uniformly.

Distinct labels from two members of group i determine their block — and hence group i — uniquely. Two members of the same group collide on at most one x-coordinate (at most one of the s² coin pairs), giving per-pair error at most 1/s² using O_s(√n) labels. Pairing n people into floor(n/2) disjoint groups with distinct private answers forces Q(Q + 1) ≥ floor(n/2), so Q = Ω(√n). Thus Q = Θ_s(√n) across the entire range 1/s² ≤ ε ≤ 1/2.

`check.py` enumerates all coin pairs on 146 players partitioned into 9 groups of sizes (2, 3, 4, 5, 7, 9, 17, 34, 65) — 10,585 player pairs in total. At s = 2, 10,227 pairs have zero failures and 358 pairs have exactly one failure; at s = 4, 9,881 pairs have zero failures and 704 pairs have exactly one failure; no pair exceeds one failure.

## Extracting block packings from any protocol

The use of packings is not special to this construction. From any protocol with O_s(√n) labels and per-pair error ε ∈ [1/s², 2/s²), a family of blocks with prescribed sizes h_i can be read off, on O_s(N) points, so that any two points lie together in at most two blocks. If the receiver always includes the common answer for pairs from different groups, they lie together in at most one block. The proof takes the most frequent label of each non-exceptional group. The single allowed failure then forces the remaining labels of its users to be distinct, and the procedure recurses on the remaining groups with N reduced by a factor of 4.
