# How many grid points can avoid a parallelogram?

<!-- summary:start -->
**In short.** On a square grid, counting distances in parallel rows gives the exact answer. In a cube the same count overestimates the maximum. A cube with four points along each edge holds at most 14 selected points, five below the bound.

`self-checked` · `proof` · `computation` · `partly known` · [Algorithms and computation](../../README.md#algorithms-and-computation) · [what the labels mean](../../README.md#labels)
<!-- summary:end -->

![Four layers of a cube with four points along each edge. Fourteen chosen points contain no parallelogram. Counting along parallel lines would allow nineteen.](figure.svg)

## What a single direction tells us

Select points with coordinates from 0 through n−1. A forbidden figure consists of four distinct points with a+d=b+c that do not all lie on a line. The equal sums say that the diagonals share a midpoint.

On each occupied line parallel to the last coordinate axis, k points give at least k−1 different positive distances from the lowest point. Two such lines cannot share a distance, since equal parallel segments on distinct lines form a forbidden figure. There are only n−1 possible distances. Thus the total is at most the number of occupied lines plus n−1.

In a square this gives 2n−1. Taking a bottom row and a left column attains it. A pair spanning the two open arms is determined by its sum, while any repeated sum along one axis uses only points on that axis. This is [the row bound in Avoiding configurations of small size in the square grid](https://arxiv.org/pdf/2601.14465#page=4).

In a cube the bound becomes n²+n−1. At side lengths 2, 3 and 4 it gives 5, 11 and 19. The exact maxima are 5, 9 and 14. In the last case even 15 points force a parallelogram. A 14-point example consists of all ten points on the three coordinate axes together with (1,1,2), (1,2,3), (2,3,1) and (3,3,2).

## What counts as a forbidden figure?

If four distinct collinear points with equal pair sums also count, the square maxima for sides 2 through 6 become 3, 5, 7, 8 and 10. Repeated points are excluded, so three equally spaced points alone do not violate this rule.

Two related restrictions on triples give different answers. For square sides 3 through 7, forbidding one selected point halfway between two others gives 6, 9, 16, 17 and 21, matching [A300131](https://oeis.org/A300131). Taking the Cartesian square of a largest one-dimensional set yields 4, 9, 16, 16 and 16 points. This construction works because some coordinate of two distinct endpoints differs. It loses five points at side 7.

Forbidding any three collinear points gives 2n throughout that range. Each row holds at most two and the search supplies matching examples. See the [no-three-in-line problem](https://oeis.org/A000769).

## Exact search

[The solver](search.cpp) labels a point by its base-n digits. For equality of sums it uses base 16 instead, so no coordinate carries. Modes 0 and 1 forbid midpoints and collinear triples. Modes 2 and 3 forbid equal pair sums on four distinct points, respectively including and excluding collinear quadruples.

For each partial set, branch on the least candidate. Including it removes precisely the points that would complete a forbidden figure with it and earlier choices. Excluding it leaves the other candidates in place. Stop a branch if even taking every remaining point cannot improve the best size. In the 64-point cube the occupied-line bound also applies to the lines still available. Both branches together cover every possible extension.

[The checker](check.py) decodes each maximizing mask and tests the coordinates directly, grouping pairs by vector sums. It prints the selected points of all three cubes.

Run `python check.py` with a C++20 compiler (GCC, Clang or Visual Studio Build Tools). The executable runs in a temporary directory.
