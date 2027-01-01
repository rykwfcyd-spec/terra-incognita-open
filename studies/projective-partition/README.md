# Disproving Suen's projective-line partition conjecture and counting sliced orthogonal arrays

<!-- summary:start -->
**In short.** Suen conjectured that the projective line over GF(s^n) can always be partitioned into s^2 - s scattered linear sets of rank n - 1 and one subline. Explicit partitions work for ternary extensions of degree 4 (82 points) and 5 (244 points). At ternary degree 6 (730 points), a complete search over 16,956 orbit representatives finds no three pairwise disjoint blocks where six are needed, so the conjecture is false. The partition of degree 5 also gives orthogonal arrays with 59,049 rows, and slicing Andre spreads one degree higher gives arrays with the same parameters. Together they include at least 5,594,259 non-isomorphic arrays.

`self-checked` · `proof` · `computation` · `no match found` · [Algorithms and computation](../../README.md#algorithms-and-computation) · [what the labels mean](../../README.md#labels)

The full proofs are written in Japanese.
<!-- summary:end -->

[Full proof](PROOF.md) · [Verification script](check.py) · [16,956-orbit census table](counts.csv.xz) · [C++ search sources](cpp/neighbours.cpp)

## Setting

[Suen (2012, p. 196)](https://www.scirp.org/pdf/ojs20120200007_74504738.pdf#page=9) conjectured that for every prime power s and integer n ≥ 3, the projective line PG(1, s^n) can be partitioned into s² − s scattered GF(s)-linear sets of projective dimension n − 2 (each of size (s^(n−1) − 1)/(s − 1)) together with one GF(s)-subline of size s + 1. Such partitions yield strength-two mixed-level orthogonal arrays via grouping.

For s = 2 the partition exists for every n ≥ 3 (using characteristic-two quadratic subspaces). Here we settle the ternary case s = 3 at degrees n = 4, 5 and 6, and count the non-isomorphic orthogonal arrays built by slicing André spreads.

## Partitions at 82 and 244 points

- **Ternary degree 4 (PG(1, 81), 82 points).** Over E = GF(3)[t]/(t⁴ + t + 2), every scattered rank-3 block is PGL(2, 81)-equivalent to a single standard block, and exhaustive enumeration over all 82 · 81 · 80 = 531,360 maps in PGL(2, 81) confirms that **0** single affine orbits partition E \ GF(3) (`check.py:partition82`). However, two 3-dimensional GF(3)-subspaces U and V (spanned by `(55,35), (1,14), (17,38)` and `(61,8), (1,27), (8,9)` in base-3 polynomial encoding) produce 13 finite slopes each whose shifts `z + c` for `c ∈ {0, 1, 2}` cover all 78 points of E \ GF(3) once, leaving the subline `{0, 1, 2, ∞}`.
- **Ternary degree 5 (PG(1, 243), 244 points).** Over E = GF(3)[t]/(t⁵ − t − 1), a single 4-dimensional GF(3)-subspace spanned by `(15,1), (145,164), (179,225), (59,139)` generates 40 finite slopes `L`. Its six affine images `a L + b` (`a ∈ {1, 2}, b ∈ {0, 1, 2}`) partition all 240 points of E \ GF(3) once, leaving the 4-point subline `{0, 1, 2, ∞}`. Each block is preserved by cubing (`z ↦ z³`), and inversion permutes the six blocks (`check.py:certificate243`). Two inequivalent packings by six blocks, Type A and Type B, leave the same subline and have stabilizers of orders **24** and **4** in PGL(2, 3) (`check.py:two_packings_243`).

## Disproof of Suen's conjecture at 730 points

At s = 3, n = 6 (PG(1, 729), 730 points), Suen's conjecture asks for six pairwise disjoint 121-point GF(3)-linear blocks (5-dimensional subspaces of GF(729)² whose nonzero vectors hit 121 distinct slopes) plus one 4-point subline.

- **Two disjoint blocks exist.** Over E = GF(3)[t]/(t⁶ − t − 1) with X = span_F(1, t, t², t³, t⁴), the two graphs `(x, x³)` and `(x, t x³)` have nonzero slopes `x²` (squares) and `t x²` (non-squares), giving two disjoint 121-point blocks verified directly in `check.py:ternary_six_pair`.
- **Three disjoint blocks do not exist.** Mapping one exterior point to ∞ normalizes the first block to a graph over X with slopes 0 and 1 at `x = 1, t`, leaving 61,920,684 valid 121-point presentations. Under PΓL(2, 729) (order 6 · 730 · 729 · 728), these collapse into exactly 16,956 orbits (with stabilizer orders 1, 2, 3 and 6 occurring 16,940, 6, 8 and 2 times respectively). Two independent C++ searches (bundled in `cpp/`: [classes.cpp](cpp/classes.cpp), [neighbours.cpp](cpp/neighbours.cpp), [recheck_classes.cpp](cpp/recheck_classes.cpp), [recheck_neighbours.cpp](cpp/recheck_neighbours.cpp)) enumerated every disjoint second block for every orbit representative — between 1,292 and 2,048 per anchor, totaling 24,481,059 neighbours and 17,675,404,736 unordered candidate pairs — and found **0** disjoint triples. A block is determined by its point set up to simultaneous scaling (see the proof), so orbit counting yields 39,391,291,517,760 distinct blocks and 28,435,737,914,700,480 unordered disjoint pairs, with maximum packing size **2** (not 6).

In `check.py:verify_ternary_six`, the script checks all invariants of the complete 16,956-orbit census table `counts.csv.xz` and directly rebuilds 36 sampled rows from scratch (all 16 anchors with nontrivial stabilizer plus 20 anchors with stabilizer 1) to verify that each generates 121 distinct slopes. The full search is run from `cpp/` with a C++20 compiler (Visual C++ shown; the last argument is the number of threads):

```
cl /EHsc /O2 /std:c++20 classes.cpp
cl /EHsc /O2 /std:c++20 recheck_classes.cpp
cl /EHsc /O2 /std:c++20 /arch:AVX512 /DFAST512 neighbours.cpp
cl /EHsc /O2 /std:c++20 /arch:AVX512 /DFAST512 recheck_neighbours.cpp
classes.exe > classes.txt
recheck_classes.exe classes.txt
neighbours.exe classes.txt 0 16956 32 > all.txt
recheck_neighbours.exe classes.txt 0 16956 32 > other.txt
```

Without AVX-512, leave out `/arch:AVX512 /DFAST512`. In both output files the last columns are the numbers of ways to add one, two, three, four and five mutually disjoint blocks to the anchor; `all.txt` has one more column, for a leftover subline.

## 5,594,259 non-isomorphic 59,049-row orthogonal arrays

Isomorphism here means any permutation of rows, of columns, and of the levels inside each column. All arrays in this section have strength two, 59,049 rows, 4 columns with 243 levels and 726 columns with 81 levels.

- **Unsliced.** Replacing the six blocks of a packing of PG(1, 243) by all their scalar multiples gives such an array. Types A and B give two arrays that are not isomorphic, because the stabilizer orders 24 and 4 are isomorphism invariants.
- **Sliced.** Take an André spread of GF(3⁶)², where the graph used at each slope depends on the norm of the slope to GF(3²) or GF(3³), and intersect every member with H², where H is the hyperplane of trace zero. Any isomorphism between two sliced arrays extends to a semilinear map between the spreads. The classes are therefore orbits of the switching functions under an explicit group, counted with Burnside's lemma (`check.py:cross_counts`).

| Arrays | Isomorphism classes |
| --- | --- |
| Norm to GF(3²) | 306 |
| Norm to GF(3³) | 5,593,952 |
| In both families | 1 |
| Sliced, total | 5,594,257 |
| With types A and B | at least **5,594,259** |

A sliced array has at most 12 automorphisms that fix one row and preserve each large column, while A and B have at least 242, so no sliced array is isomorphic to A or B. `check.py:slice_geometry` builds slices for both norms and checks the column sizes and the partition of all 59,048 nonzero vectors.

## Recovering multiplication from the array

For the scalar-invariant partitions in the [proof](AUT.md), an array isomorphism in extension degree at least four determines the simultaneous multiplication group on row differences. The large columns force a common additive map. [Gill’s Theorem 6](https://arxiv.org/pdf/1502.03341v2#page=4) restricts the linear groups containing the simultaneous scalar multiplications, and unique coverage rules out additional field actions. Degree three admits the exceptional family in Section 4.

The [two stabilizers](check.py) give full automorphism groups of orders 1714782960 and 285797160 for arrays A and B respectively.
