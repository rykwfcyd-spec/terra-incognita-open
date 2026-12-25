# A point two steps away can outrank a direct neighbour, even when all points look alike

**日本語要約**：ネットワーク上の「近さ」を測る点数では、直接つながる相手が一番高くなりそうに思えます。しかし、どの点から見ても同じ形のネットワークでも、2歩先の点が直接の隣を上回る例があります。隣への道が1本しかなく、2歩先への道が何本もあるときに起きます。起きる最小のネットワークは12点で、よく使われる再出発の確率0.15では16点の例があります。

## Setting

A walker starts at s. At each step it returns to s with probability α, otherwise it moves to a random neighbour. The personalized PageRank of a point is the long-run share of time spent there. It is widely used as a measure of closeness to s.

With uneven networks it is easy to make a distant point win. Here every point has the same position (the network is vertex-transitive), so no point is special by itself.

## Results

**Family 1.** Take 2m points, join each to all but one opposite point, make two copies and join each point to its copy. For the opposite point v (two steps away) and the copy u (a direct neighbour):

    score(v) − score(u) = α(1−α)(2m−1)·[(2m−6) − (4m−7)α] / [(2m−2+α)(2m+2−3α)(2+(2m−3)α)]

So v is ahead exactly for α < 2(m−3)/(4m−7), which needs m ≥ 4. With 16 points (m = 4) the limit is 2/9, above the common value 0.15.

**Family 2.** The same doubling of the network with two sides of m points, all joined across, does it for m ≥ 5. The limit approaches (3−√5)/2 ≈ 0.382 for large m.

**The smallest network.** Among all connected networks of this kind with up to 15 points, exactly one shows the effect. It has 12 points and five links per point, and a distant point is ahead for α below about 0.0234, so not at 0.15. None with 13, 14 or 15 points does it. The list was built from all groups of order at most 15 plus the six networks that do not come from a group. The number of networks of each size agrees with [OEIS A006799](https://oeis.org/A006799).

**Few links.** A network with 42 points and four links per point does it for α below 0.0055.

**Why.** The copy u is reached mainly through one link. The opposite point v shares many neighbours with s, so many short routes lead there.

**A limit.** For small α the order follows the effective electrical resistance to s. With three links per point, and all links looking alike, each link has resistance 2(n−1)/(3n) < 2/3, while two unlinked points have at least 1/3 + 1/3. A distant point then cannot win for small α.

## How it was checked

The formulas come from one AI system. A second one built the networks anew and solved for the scores without reading the first code. Both families, their limits and the 42-point example agree. The argument for three links was checked by reading.

The census was first done with exact arithmetic for all α. The script repeats it with separate code and floating-point scores on a grid of α values; that repetition does not exclude an effect hidden between grid points.

## Prior work

[Von Luxburg, Radl and Hein](https://arxiv.org/abs/1003.1266) show that in many large networks, resistance and travel times are governed by the numbers of links and stop reflecting distance. That such measures can disagree with distance is therefore familiar. [Boldi, Furia and Vigna](https://arxiv.org/abs/2207.06218) study a different failure of monotonicity, when links are added; we know it only from the first report. We did not find these examples with fully symmetric networks, but the search was limited.
