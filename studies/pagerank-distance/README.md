# A point two steps away can outrank a direct neighbour, even when all points look alike

<!-- summary:start -->
**In short.** Personalized PageRank scores how close points are in a network, so a direct neighbour might be expected to score highest. Even in networks that look the same from every point, a point two steps away can score higher. The smallest such network has 12 points. With three or fewer links per point it never happens.

`self-checked` · `proof` · `computation` · `no match found` · [Networks and what observers can see](../../README.md#networks-and-what-observers-can-see) · [what the labels mean](../../README.md#labels)

The full proofs are written in Japanese.
<!-- summary:end -->

![In the 16-point example the opposite point outranks the direct copy below a restart probability of 2/9. The copy leads above it. The start shares six neighbours with the opposite point and none with its copy.](figure.svg)

## Setting

A walker starts at s. At each step it returns to s with probability α, otherwise it moves to a random neighbour. The personalized PageRank of a point is the long-run share of time spent there. It is widely used as a measure of closeness to s.

With uneven networks it is easy to make a distant point win. Here every point has the same position (the network is vertex-transitive), so no point is special by itself.

## Results

**Family 1.** Take 2m points, join each to all but one opposite point, make two copies and join each point to its copy. For the opposite point v (two steps away) and the copy u (a direct neighbour):

    score(v) − score(u) = α(1−α)(2m−1)·[(2m−6) − (4m−7)α] / [(2m−2+α)(2m+2−3α)(2+(2m−3)α)]

So v is ahead exactly for α < 2(m−3)/(4m−7), which needs m ≥ 4. With 16 points (m = 4) the limit is 2/9, above the common value 0.15.

**Family 2.** The same doubling of the network with two sides of m points, all joined across, does it for m ≥ 5. The limit approaches (3−√5)/2 ≈ 0.382 for large m.

**The smallest network.** Among all networks of this kind with up to 15 points, exactly one shows the effect at any restart probability. It has 12 points and five links per point, and a distant point is ahead for α below about 0.0234, so not at 0.15. None with 13, 14 or 15 points does it.

The list comes from all groups of order at most 15 plus six networks that do not come from a group. Its size agrees with [OEIS A006799](https://oeis.org/A006799) for every number of points. The test is exact: with d links per point and t = d/(1−α), each score difference is, up to a positive factor, a polynomial in t − d > 0 with integer coefficients. In every network but one no coefficient is positive, so no unlinked point is ever ahead.

**Few links.** Four links per point are the least number for which this can happen.

- With three links per point it never happens. In every connected network of this kind in which some points are not linked, every direct neighbour of s scores strictly higher than every other point except s, for every restart probability. The [proof](proofs/three-links.md) uses an identity between the scores of the neighbours and those of the points two steps away.
- With two links per point the network is a ring, and the score falls with distance.
- With four links per point, a network with 42 points does it for α below 0.0055.

**Why.** The copy u is reached mainly through one link. The opposite point v shares many neighbours with s, so many short routes lead there.

For small α the order of the scores follows the effective electrical resistance to s. The result for three links holds for resistance as well: a neighbour is always strictly closer than a point that is not linked.

## What the script checks

- Both families against the inverse matrix, with their limits for α.
- The census, in exact arithmetic for all 0 < α < 1.
- The network with 42 points and four links per point.
- For three links per point: the two networks with 8 points in exact arithmetic, and the inequalities of the proof on networks with up to 78 points.

## Prior work

[Von Luxburg, Radl and Hein](https://arxiv.org/abs/1003.1266) show that in many large networks, resistance and travel times are governed by the numbers of links and stop reflecting distance. That such measures can disagree with distance is therefore familiar. [Boldi, Furia and Vigna](https://arxiv.org/abs/2207.06218) study a different failure of monotonicity, when links are added.
