# When two identical halves cost a point

<!-- summary:start -->
**In short.** Choose positions on a circle so that no three distinct points form an arithmetic progression. Folding the circle in half turns the choice into a set of same-half and different-half constraints. Among half-lengths 3 through 32 only three allow a gain over copying, and every winning pattern has a triangle or a wheel of forced choices.

`self-checked` · `proof` · `computation` · `partly known` · [Algorithms and computation](../../README.md#algorithms-and-computation) · [what the labels mean](../../README.md#labels)
<!-- summary:end -->

![Two circles with 32 positions. Copying the best half gives eight points. Choosing three points in one half only gives nine. Neither choice contains three equally spaced points.](figure.svg)

## The copying bound

Select positions on a circle of length 2d. Forbid three **distinct** positions x, y, z with x+z=2y modulo 2d. How much can we gain by allowing the two halves to differ?

Let f(n) be the maximum under this rule on n positions. Let g(n) also forbid opposite pairs. A pattern copied onto both halves has maximum size 2g(d). A progression downstairs lifts by repeating its step, and an opposite pair lifts to a progression with step d/2. Conversely, when a forbidden triple folds onto fewer than three positions, only its endpoints can coincide, leaving an opposite pair. For odd d, copying is optimal: each parity class holds at most f(d) points after dividing out the spacing, and f(d)=g(d).

## Which positions can be doubled?

Fold the circle modulo d. Call the occupied residues S. Each x in S has two possible positions, x and x+d. Mark the following residues as forced singles.

- Both members of every opposite pair in S. Taking both copies of one makes either copy of the other a midpoint.
- Both endpoints of every three-distinct-term progression in S. Taking both copies of either endpoint guarantees that one choice completes a progression, whichever copy of the other endpoint is used.

Let U be the set of forced singles. For each midpoint y in S join its distinct endpoints x,z by an edge. Use representatives from 0 through d−1. If x+z=2y as integers, require the endpoints to use **different** halves. If the two sides differ by d, require the **same** half. Indeed, changing the half of y adds zero to 2y modulo 2d, while changing either endpoint toggles the equality. Two opposite midpoints of the same pair give contradictory requirements.

A support is feasible exactly when every cycle has an even number of different-half edges, counting parallel edges as a possible two-edge cycle. Necessity follows by walking around a cycle. For sufficiency assign a half at one vertex per component and propagate along a spanning tree. Every remaining edge agrees by the cycle condition. All unmarked residues can now be doubled simultaneously: the two cases above exhaust the ways a triple can project.

Thus the exact maximum for this support is **2|S| − |U|**. Maximizing that expression over feasible supports gives f(2d) for every d.

## Why an odd cycle is needed

Make a second graph on U by forgetting the half labels and adding edges for opposite pairs. These additional edges impose no half choice. They record which pairs cannot coexist in a copied pattern.

Any independent set I of this graph can be combined with every unmarked residue to make a legal pattern downstairs. Every forbidden pair or triple would have both endpoints in I. If the graph is bipartite, the larger color class gives at least half of U. Copying then matches or beats the support's score. So a strict gain needs an odd cycle in this second graph, even though the half requirements in the first graph must be consistent.

## Two ways to gain one point

For every d from 3 through 32, the only strict gains occur at 16, 20 and 24. Each gain is one. Exhaustion classifies **every** winning support in this range.

At 16 and 20 there are three forced singles. Two are opposite and the third joins both by midpoint edges. The second graph is a triangle. In both examples below the singles downstairs are 0, 2 and d/2. Put 2 in the second half and the others in the first. Both midpoint edges require different halves, so these choices agree. A copied pattern can keep only one of these three alongside all the doubled positions.

- At d=16, {0,1,5,6,8,17,18,21,22} gives nine positions against eight.
- At d=20, {0,1,6,7,9,10,21,22,26,27,29} gives eleven against ten.

At 24 there are five forced singles. Four form two opposite pairs and have degree three. The fifth has degree four. Removing that center leaves a four-cycle, so the graph is a wheel. At most two of the five can be kept with all unmarked positions in a copied pattern. The set {0,1,15,19,21,25,26,28,36,39,40,43,45} gives thirteen against twelve. Its center is residue 2 and its opposite pairs are {0,12} and {4,16}.

## Why the gain disappears at 28 and 32

At 28 the score never exceeds 16 even if only contradictory parallel edges are checked. At 32 that test permits 17, but every support scoring above 16 contains a contradictory triangle. For example the residues 0 through 16 score 17 before the cycle test. The endpoints 0, 2 and 4 require three different-half edges through midpoints 1, 3 and 2. Two halves cannot meet all three requirements.

Triangles alone do not suffice in general. At d=16 the support {0,1,2,5,7,8,10} scores ten before the cycle test. Its midpoint edges form the cycle 0–2–8–10–0 with midpoints 1, 5, 1 and 5. Only 8–10 requires the same half. The odd number of changes rules out ten.

## Reproduction

Run [check.py](check.py) with Python and a C++20 compiler. The [search](search.cpp) first computes f(2d) and g(d) directly by branching on each position and removing every newly forbidden third term. A second search enumerates folded supports. Translation puts zero in every nonempty example. Contradictory parallel edges persist under extension, and adding one residue increases the score by at most two. These facts justify both pruning rules. The second search retains only supports that can beat copying.

For each even d, the four bounds printed are the copying score, the best score after rejecting contradictory parallel edges, the best after also rejecting contradictory triangles, and the best after checking every cycle by parity propagation. Each includes the copying score as a lower bound. The shape records give d, score, number of singles, opposite pairs, midpoint edges, whether a vertex belongs to an opposite pair, and its degree in the second graph. The checker compares the complete set of records and tests the three examples directly.

## Prior work

[Avoiding arithmetic progressions in cyclic groups](https://people.math.ethz.ch/~halorenz/publications/pdf/colmar39.pdf) studies nonconstant progressions. At length three this includes a return to the starting point, giving the g convention, also used in [A304884](https://oeis.org/A304884). The cycle test is the usual balance condition for signed graphs. The folding rule connects that condition to the cost of forcing two identical halves.
