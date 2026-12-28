# How many mixed-level orthogonal array types exist?

<!-- summary:start -->
**In short.** For strength-two mixed-level orthogonal arrays on 2^n runs, the binary logarithm of the number of realizable column-level types grows as (3/8)n^2, and the count of dual atoms grows faster than any polynomial. Across all run counts N, the doubly logarithmic growth rate has exact upper limit (ln 2)/2, exceeding the constant 1/(2e) in an earlier proof sketch. For 2^n runs, the fraction of degrees of freedom below which every divisible type exists lies between 2/3 and sqrt(2) - 1/2.

`self-checked` · `proof` · `computation` · `partly known` · [Algorithms and computation](../../README.md#algorithms-and-computation) · [what the labels mean](../../README.md#labels)
<!-- summary:end -->

[Full proof](PROOF.md) · [Verification script](check.py)

## Setting

A strength-two mixed-level orthogonal array with N runs is an array whose columns take s_i levels equally often and in which every pair of distinct columns contains all s_i s_j level pairs equally often. Following [Rains, Sloane and Stufken (2002)](https://arxiv.org/pdf/math/0205299), we count distinct level-multiplicity types rather than labelled matrices. Every level count s_i divides N, every product s_i s_j divides N, and the total degrees of freedom sum(s_i - 1) is at most N - 1 (Rao's bound).

Replacing a single S-level column by an S-run orthogonal array, shrinking levels to divisors, or deleting columns defines a partial order on types. Write T(N) for the number of realizable types with N runs, and D(N) for the number of dual atoms — realizable types that lie immediately below the single N-level column and cannot be obtained by expanding any proper intermediate column.

## Counting types and dual atoms on 2^n runs

Rains, Sloane and Stufken bounded log₂ T(2^n) between (1/4)n² and (3/8)n² and conjectured that D(N) grows faster than any polynomial along an infinite sequence of run counts. Using characteristic-two quadratic subspaces U_{a,b,j} = {(a u, a(u² + b u)) : u ∈ H_j} over GF(2^m) to replace disjoint cosets of slopes simultaneously, we obtain tight binary linear arrays with arbitrary combinations of column exponents below m:

- **Total types:** log₂ T(2^n) = (3/8)n² + O(n log n) for all n.
- **Dual atoms:** log₂ D(2^n) ≥ n²/32 − O(n log n) for even n = 2m.

As a concrete witness, `check.py` builds a 256-run tight array with 10 columns of 16 levels and 15 columns of 8 levels (255 degrees of freedom) and verifies all 300 pairs of columns directly. For every even exponent 2m with m = 3 through 14, integer dynamic programming confirms that all 4,164 tight profiles with child exponents above m/2 have no proper one-column parent under conditions C1–C4 (2, 2, 4, 4, 10, 10, 36, 36, 202, 202, 1,828 and 1,828 profiles respectively), while a negative control `{4: 16, 2: 5}` detects its 16-level parent.

## The exact growth rate across all run counts

Across all run counts N, write ln for the natural logarithm. We prove:

    limsup_{N → ∞} (ln ln T(N))(ln ln N) / ln N = (ln 2)/2 ≈ 0.346574.

The upper bound separates the at most k columns whose level count exceeds the largest square root divisor M of N (at most one per prime factor of N) and applies the classical divisor bound to τ(M). The lower bound takes M to be the product of the first k primes and N = M²: by the [Chowla–Erdős–Straus (1960)](https://www.renyi.hu/~p_erdos/1960-11.pdf) polynomial lower bound on mutually orthogonal Latin squares, M^c > 2^k = τ(M) for large k, allowing an independent binary choice for every divisor d > 1 of M.

This agrees with the existential statement of Theorem 3 in Rains, Sloane and Stufken (2002), while refuting the numerical constant 1/(2e) ≈ 0.183940 that appears at the end of its proof sketch (where omitting the "+1" in ∏(a_i + 1) loses an exponential factor on primorial squares).

## A linear realizability threshold

Let B(2^n) be the largest integer such that every divisibility-valid type on 2^n runs with at most B(2^n) degrees of freedom is realizable by an orthogonal array. Theorem 4 of Rains, Sloane and Stufken gives B(N) ≥ N^(3/4) for prime powers. For N = 2^n we prove that B(2^n) is a strictly positive linear fraction of 2^n, yet stays strictly below 2^n:

    2/3 ≤ liminf_{n → ∞} B(2^n) / 2^n ≤ √2 − 1/2 ≈ 0.914214.

The lower bound 2/3 restricts the quadratic-subspace construction to a rectangular product X × GF(2^v) and proves a dyadic batching lemma: grouping dyadic weights in blocks of size B after an optimal single-item prefix adds at most 1/3 to the normalized cost. Exhaustive integer verification checks all 223,839 descending dyadic lists of length up to 16 for B = 1 through 11, and confirms sharpness (excess 85/256, 21,845/65,536 and 5,592,405/16,777,216 at B = 16, 256 and 4,096).

The upper bound √2 − 1/2 applies to all orthogonal arrays, linear or nonlinear. On N = q² runs (q = 2^m) with L = q + 1 − a columns of q levels and r columns of q/2 levels, counting row coincidences outside the q-level matches requires 3r(r−1) ≥ 2r(q−2+a) − 2a(q−1). Choosing r ≈ (1 − 1/√2)q yields impossible parameter sets whose freedom ratio approaches 0.914213562. At q = 16, 14 columns of 16 levels and 4 of 8 levels (freedom ratio 0.929687500) fall 10 ordered pairs short; at q = 16,777,216 the freedom ratio is 0.914213594 with a shortfall of 16,970,602 pairs.
