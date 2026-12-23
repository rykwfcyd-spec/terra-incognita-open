# Refuted: repairing with the fewest changes costs more in the long run

**日本語要約**：「その場しのぎの最小限の修正を重ねると、後で高くつく」という案を、ランダムな規則の模型で調べました。結果は逆で、毎回いちばん小さい修正で済ませる方が、合計の手間は少なくなりました。最小修正のあとは次の修正が少し重くなりますが、その差は余裕を残す手間より小さいものでした。

## Question

Software maintenance, evolution and institutions all add rules one at a time and keep the old ones. Does always making the smallest repair push a system into a corner?

Model: n yes/no variables. Random rules arrive, each forbidding one combination of three variables. When a rule is broken, move to a valid state.

## Result

| Strategy (12 variables, 48 rules, 400 runs) | Total changes |
|---|---|
| Fewest changes each time | 8.75 |
| Up to one extra change, choosing the state with the most free variables | 13.04 |

The extra room does not pay for itself. The first report found the same for 14 variables, for a second rule of keeping room, for random half-spaces, and when old rules expire. We recomputed only the case in the table.

## What is true

Smallest repairs do leave a slightly worse position. The mean size of the next repair, for 12 variables:

| Rules per variable | Random valid state | Added by one smallest repair at the end | Added on top by repairing step by step |
|---|---|---|---|
| 2.5 | 0.198 | +0.016 (0.001) | +0.002 (0.001) |
| 3.0 | 0.242 | +0.024 (0.002) | +0.008 (0.003) |

Most of the effect comes from the geometry of a single smallest repair, not from history. The first report put this share at 85–93%; in our second row it is about 75%.

The reason is elementary. Start anywhere at random and go to the nearest valid state. A lone valid state collects a share that depends on distances, not on how many valid states there are. For two clusters of the simplest kind (subcubes at distance h, with rA and rB free variables of their own) the share of B is exactly

    P(W > 0) + P(W = 0)/2,   W = (2a − h) − (Y − rB),   a ~ Bin(h, 1/2),   Y ~ Bin(rA + rB, 1/2),

because each variable moves the two distances independently. Example: one single state against a cluster of 2⁵⁰, 950 variables apart, gets 21% of all starting points. This assumes a uniformly random start, which a system in use is not.

## Prior work

Smallest moves under shrinking sets are studied as [nested convex body chasing](https://arxiv.org/abs/1811.00999), where the simple strategy can be very bad against an adversary. Our rules are random, not adversarial. The [clusters of valid states](https://arxiv.org/abs/1001.2951) of random rules are well studied. We did not find the formula stated, but it follows from a short calculation, and basins of attraction in physics and nearest-codeword regions in coding are close relatives that we did not search closely.
