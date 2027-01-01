# Attainment for a linear program with finite support

Does a single linear functional attain the infimum of feasible costs? [`DualAttainment.attained`](DualAttainment.lean) answers yes when the feasible set is nonempty, costs are bounded below and each column occurs with positive weight in some feasible solution. The solution may depend on the column. The index type can be uncountable.

## Connection to Section 4

In [the written proof](../proofs/dual.md), take V to be the direct sum of the three constraint spaces in (2), b = (p, 0, 0), and J to index the usable columns of (3). Removing unused columns preserves every feasible representation. Section 3 supplies feasibility and identifies the infimum with V(P). The column costs are nonnegative. Lean's `linearCombination` sums over the finite support of y. The theorem gives a linear functional on all of V with l(aⱼ) ≤ cⱼ and l(b) = V(P).

The written proof establishes countability, enumerates columns, tests usability and derives the point and edge inequalities from the components of l. Lean assumes the columns and their usability and proves the attainment step.

## Proof

Write A and C for the column and cost maps and m for the infimum. On the subspace Ay = tb, the functional Cy − tm is nonnegative for y, t ≥ 0. For t > 0 divide by t. For t = 0 adding y to any feasible vector preserves feasibility, so Cy cannot be negative.

Usability lets a finite sum of scaled feasible vectors offset every negative coordinate of a given pair. Mathlib's `riesz_extension` therefore gives a positive extension g. The difference Cy − tm − g(y,t) vanishes on the subspace and factors through Ay − tb. Evaluating the resulting functional on columns and on −b gives the column bounds and l(b) ≥ m. Every feasible cost bounds l(b) from above.

## Definition checks

One unused column alone cannot prevent attainment. If it lay in the span of the usable columns, average feasible representations to make all coefficients in a finite spanning expression positive. Subtract a small multiple of that expression and insert the unused column with that weight. This would make it usable. Outside the span, the functional can take the column price by linear extension.

In `unusable_columns` the target (1, 0) is a column of cost one. The other columns (n, 1), for natural n, cost zero. Their second coordinate forces all their feasible weights to vanish. The only feasible cost is one. Attaining it would require n + l(0, 1) ≤ 0 for every n.

## Running the comparison

Run `lake build` to check the proofs and their axiom lists. On Linux with bubblewrap, `lake comparator` compares the attainment theorem with [Challenge.lean](Challenge.lean) under [comparator.json](comparator.json).
