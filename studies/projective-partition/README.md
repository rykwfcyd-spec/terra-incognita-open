# Disproving Suen's projective-line partition conjecture and counting switched orthogonal arrays

<!-- summary:start -->
**In short.** Suen conjectured that the projective line over GF(s^n) can always be partitioned into s^2 - s scattered linear sets of rank n - 1 and one subline. Explicit partitions work for every binary extension and for ternary extensions of degree 4 (82 points) and 5 (244 points), where one affine orbit suffices. At ternary degree 6 (730 points), an exhaustive census over all 16,956 orbit representatives tests 17,675,404,736 pairs of disjoint blocks and finds zero disjoint triples, disproving the conjecture. Meanwhile, slicing and Andre switching across two-step field towers produce at least 5,594,259 non-isomorphic 59,049-row orthogonal arrays of the degree-5 type.

`self-checked` · `proof` · `computation` · `no match found` · [Algorithms and computation](../../README.md#algorithms-and-computation) · [what the labels mean](../../README.md#labels)
<!-- summary:end -->

[Full proof](PROOF.md) · [Verification script](check.py) · [16,956-orbit census table](counts.csv.xz) · [C++ search sources](cpp/neighbours.cpp)

## Setting

[Suen (2012, p. 196)](https://www.scirp.org/pdf/ojs20120200007_74504738.pdf#page=9) conjectured that for every prime power s and integer n ≥ 3, the projective line PG(1, s^n) can be partitioned into s² − s scattered GF(s)-linear sets of projective dimension n − 2 (each of size (s^(n−1) − 1)/(s − 1)) together with one GF(s)-subline of size s + 1. Such partitions yield strength-two mixed-level orthogonal arrays via grouping.

For s = 2 the partition exists for every n ≥ 3 (using characteristic-two quadratic subspaces). Here we settle the ternary case s = 3 at degrees n = 4, 5 and 6, and classify the non-isomorphic orthogonal arrays built by slicing and André switching.

## Partitions at 82 and 244 points

- **Ternary degree 4 (PG(1, 81), 82 points).** Over E = GF(3)[t]/(t⁴ + t + 2), every scattered rank-3 block is PGL(2, 81)-equivalent to a single standard block, and exhaustive enumeration over all 82 · 81 · 80 = 531,360 maps in PGL(2, 81) confirms that **0** single affine orbits partition E \ GF(3) (`check.py:partition82`). However, two 3-dimensional GF(3)-subspaces U and V (spanned by `(55,35), (1,14), (17,38)` and `(61,8), (1,27), (8,9)` in base-3 polynomial encoding) produce 13 finite slopes each whose shifts `z + c` for `c ∈ {0, 1, 2}` cover all 78 points of E \ GF(3) once, leaving the subline `{0, 1, 2, ∞}`.
- **Ternary degree 5 (PG(1, 243), 244 points).** Over E = GF(3)[t]/(t⁵ − t − 1), a single 4-dimensional GF(3)-subspace spanned by `(15,1), (145,164), (179,225), (59,139)` generates 40 finite slopes `L`. Its six affine images `a L + b` (`a ∈ {1, 2}, b ∈ {0, 1, 2}`) partition all 240 points of E \ GF(3) once, leaving the 4-point subline `{0, 1, 2, ∞}`. Each block is preserved by cubing (`z ↦ z³`), and inversion permutes the six blocks (`check.py:certificate243`). Exhaustive classification yields exactly two projective equivalence classes of maximal 6-block packings (Type A and Type B), whose PGL(2, 3)-stabilizers have orders **24** and **4** respectively (`check.py:two_packings_243`).

## Disproof of Suen's conjecture at 730 points

At s = 3, n = 6 (PG(1, 729), 730 points), Suen's conjecture asks for six pairwise disjoint 121-point GF(3)-linear blocks (5-dimensional subspaces of GF(729)² whose nonzero vectors hit 121 distinct slopes) plus one 4-point subline.

- **Two disjoint blocks exist.** Over E = GF(3)[t]/(t⁶ − t − 1) with X = span_F(1, t, t², t³, t⁴), the two graphs `(x, x³)` and `(x, t x³)` have nonzero slopes `x²` (squares) and `t x²` (non-squares), giving two disjoint 121-point blocks verified directly in `check.py:ternary_six_pair`.
- **Three disjoint blocks do not exist.** Mapping one exterior point to ∞ normalizes the first block to a graph over X with slopes 0 and 1 at `x = 1, t`, leaving 61,920,684 valid 121-point presentations. Under PΓL(2, 729) (order 6 · 730 · 729 · 728), these collapse into exactly 16,956 orbits (with stabilizer orders 1, 2, 3 and 6 occurring 16,940, 6, 8 and 2 times respectively). Two independent C++ searches (bundled in `cpp/`: [classes.cpp](cpp/classes.cpp), [neighbours.cpp](cpp/neighbours.cpp), [recheck_classes.cpp](cpp/recheck_classes.cpp), [recheck_neighbours.cpp](cpp/recheck_neighbours.cpp)) enumerated every disjoint second block for every orbit representative — between 1,292 and 2,048 per anchor, totaling 24,481,059 neighbours and 17,675,404,736 unordered candidate pairs — and found **0** disjoint triples. Because weight-preserving presentation recovery holds up to simultaneous scaling, this yields 39,391,291,517,760 distinct blocks and 28,435,737,914,700,480 unordered disjoint pairs, with maximum packing size **2** (not 6).

In `check.py:verify_ternary_six`, the script checks all invariants of the complete 16,956-orbit census table `counts.csv.xz` and directly rebuilds 36 sampled rows from scratch (all 16 anchors with nontrivial stabilizer plus 20 anchors with stabilizer 1) to verify that each generates 121 distinct slopes. Full re-execution of the 17,675,404,736-pair search uses the bundled C++20 sources in `cpp/`.

This refutes Suen's conjecture in general and constrains GF(729)-linear maximum sum-rank distance codes over GF(3) with three or more blocks of length at least 5.

## 5,594,259 non-isomorphic 59,049-row orthogonal arrays

Replacing the six 40-point blocks of PG(1, 243) yields strength-two orthogonal arrays with 59,049 rows. Type A and Type B yield two non-isomorphic arrays under arbitrary row, column, and level permutations, with automorphism group orders 59,049 · 242 · 5 · 24 = 1,714,782,960 and 59,049 · 242 · 5 · 4 = 285,797,160 (`check.py:two_packings_243`).

Slicing a degree-6 extension GF(3⁶)² by a 5-dimensional hyperplane and applying André switching along proper intermediate subfields GF(3²) or GF(3³) produces orthogonal arrays of the exact same parameter type. Because every switched slice has column-fixing automorphism subgroup of order at most 12 (whereas both unswitched arrays have at least 242), every switched slice is non-isomorphic to Type A and Type B. Extending every array isomorphism to an ambient semilinear equivalence reduces the classification to Burnside's lemma with inclusion-exclusion across intermediate degrees (`check.py:cross_counts`):

- Intermediate degree 2 gives 306 classes.
- Intermediate degree 3 gives 5,593,952 classes.
- Their intersection has 1 class, giving 5,594,257 switched classes and at least **5,594,259** non-isomorphic 59,049-row orthogonal arrays in total.
- At the binary boundary p = 2, D = 6, the same formula gives 4 + 14 − 1 = 17 classes, matching complete isomorphism enumeration.
