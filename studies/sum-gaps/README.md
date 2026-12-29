# How much room does a surplus of sums need?

<!-- summary:start -->
**In short.** Count the different sums and differences that two sets of integers produce. To get five more sums than differences, a single set needs a span of 32. Allowing the two sets to differ cuts the span to 9.

`self-checked` · `proof` · `computation` · `partly known` · [Algorithms and computation](../../README.md#algorithms-and-computation) · [what the labels mean](../../README.md#labels)
<!-- summary:end -->

![The sets 0, 1, 2, 6, 9 and 0, 3, 7, 8, 9. Their sums cover all nineteen values from 0 to 18. Their differences cover only fourteen of the nineteen values from minus 9 to 9.](figure.svg)

## Changing the second set

For nonempty finite sets A and B count distinct values of a+b and subtract the count of distinct a−b. The span is the larger of the two diameters. Translating either set preserves both counts.

With A=B, the least spans for gaps 1 through 5 are 14, 17, 24, 25 and 32. At the first four minima the numbers of sets with minimum zero are 4, 2, 4 and 2. The four at gap 3 come from two sets and their reflections about 12.

- {0,2,3,4,7,11,12,15,19,20,22,24}
- {0,1,2,4,5,9,12,13,17,20,21,22,24}

The search covers all sets through diameter 31. A witness at diameter 32 is {0,1,2,4,5,9,12,13,17,20,21,25,28,29,30,32}. Removing 1 gives another example with the same gap. Their different sizes rule out uniqueness even up to reflection.

Allow B to vary. At exact spans 0 through 10 the largest gaps are 0, 0, 0, 1, 1, 2, 3, 3, 4, 5, 5. At span 9 exactly four ordered pairs attain 5. One pair is {0,1,2,6,9} and {0,3,7,8,9}. Their sums cover every integer from 0 to 18, while their differences cover only 14 values.

## Wrapping around

In the cyclic group of order n, with A=B, the maximum is zero for orders 3 through 11 and for 13. It is one for 12 and 14 through 19, two for 20 through 27, then 3, 2, 3, 2 for 28 through 31. This rules out a jump every eight orders followed by a plateau. At order 2 every subset is its own inverse, so both maxima are zero. With independent inputs the maximum is floor((n−3)/3) for every tested order from 3 through 17.

## Which subgroups produce a gap?

In a finite group replace sums and differences by products AB and AB⁻¹. Fix A=H, a subgroup. If H is normal, both counts equal the order of H times the number of cosets met by B, since inversion permutes the quotient. Conversely, if H is not normal choose g with gHg⁻¹ different from H. Take B=gH. Then HB⁻¹ is a single right coset whereas HgH contains Hg and at least one more right coset. Thus a positive gap is possible exactly for nonnormal H.

Allow arbitrary A again. In order 8 the cyclic group and C4 × C2 both reach 1, the elementary abelian group reaches 0, the square symmetry group reaches 4 and the quaternion group reaches 1. The quaternion group ties two abelian groups despite being noncommutative.

In order 12 the cyclic group and C6 × C2 reach 3, the alternating group A4 and the hexagon symmetry group reach 6, and the dicyclic group reaches 4. Even the number of involutions cannot predict the gap. The cyclic group has just one involution. In the dicyclic group the sole involution is the half-turn in the rotation subgroup. Outside that subgroup the dicyclic elements square to the half-turn.

Restricting A to subgroups gives positive maxima only for the square group (2), hexagon group (4), A4 (6) and dicyclic group of order 12 (4) among these ten cases.

For the dihedral groups of orders 4, 6, 8, 10, 12 and 14 the unrestricted maxima are 0, 2, 4, 4, 6 and 6. Taking A to be the identity and a single reflection gives 0, 2, 2, 4, 4 and 6. Replacing the reflection by a rotation gives zero throughout.

## Exhaustion

[The search](search.cpp) adds integers in increasing order. Adding i inserts i+A into the sum mask including 2i, and i−A into the positive difference mask using the old A. The difference count is one plus twice its positive part. For a cycle both signs are folded modulo n. A positive gap requires at least one missing residue, so translating the point after a gap to zero lets us omit n−1. [The pair search](check.py) places the larger diameter on the left, since swapping negates all differences.

For groups only A is translated to contain the identity. This left translates both products. For cyclic groups the least rotated mask suffices. For each A the program builds every AB by adjoining one column Ab at a time and compares the mask indexed by the inverses of B. Closure AA=A recognizes subgroups. Dihedral and dicyclic elements are a rotation followed by zero or one flip. The flip inverts rotations by conjugation and squares to the identity or the half-turn respectively.

## Prior work

[Hegarty](https://arxiv.org/abs/math/0611582) studies integer sets of small cardinality. [Correlated pairs](https://arxiv.org/abs/1401.2588) and [generalized dihedral groups](https://arxiv.org/abs/2210.00669) provide related settings. Here the objective is the largest gap at fixed span or group order.

Run `python check.py` with a C++20 compiler (GCC, Clang or Visual Studio Build Tools). The executable runs in a temporary directory.
