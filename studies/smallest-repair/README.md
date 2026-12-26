# Refuted: repairing with the fewest changes costs more in the long run

<!-- summary:start -->
**In short.** Does always making the smallest repair cost more in the long run? In a model with random rules the opposite held: the smallest repairs needed fewer changes in total. In larger systems, paying extra helped only when it freed a lot of room, and then by less than 1%.

`refuted` · `computation` · [Algorithms and computation](../../README.md#algorithms-and-computation) · [what the labels mean](../../README.md#labels)
<!-- summary:end -->

## Question

Rules arrive one at a time and the old ones stay. Does always making the smallest repair push a system into a corner?

Model: n yes/no variables. Random rules arrive, each forbidding one combination of three variables. When a rule is broken, move to a valid state.

## Result

Total changes when always making the fewest, against two ways of keeping room. Both allow up to one extra change. The first then picks the state with the most valid states one change away, the second the one with the most within two changes.

| Case | Runs | Fewest changes | Room, first way | Room, second way |
|---|---|---|---|---|
| 12 variables, 48 rules | 400 | 9.16 | 12.69 | 12.74 |
| 14 variables, 56 rules | 200 | 11.12 | 15.04 | 15.12 |
| 12 variables, 48 random half-spaces instead of rules | 200 | 3.85 | 6.30 | 6.74 |
| 12 variables, 144 rules, only the newest 48 in force | 200 | 35.56 | 43.38 | 42.66 |

The standard errors of the differences are at most 0.54. The extra room does not pay for itself in any of these cases.

## Larger systems and a more careful policy

With 50 to 200 variables, only the newest rules stay in force. The first policy takes, among the smallest repairs, the one that leaves the most variables free to change. The second pays one extra change only if that frees at least a given number of additional variables. The table shows its extra cost relative to the first policy, with intervals that hold for all 27 comparisons together at 95%.

| Variables | Rules per variable | 3 more free | 5 more free | 7 more free |
|---|---|---|---|---|
| 50 | 2.5 | +4.63% (+4.35 to +4.91) | -0.08% (-0.34 to +0.19) | +0.02% (-0.26 to +0.30) |
| 50 | 3 | +1.56% (+1.33 to +1.79) | -0.29% (-0.49 to -0.08) | -0.08% (-0.28 to +0.12) |
| 50 | 3.5 | +0.85% (+0.69 to +1.01) | -0.13% (-0.26 to -0.00) | -0.07% (-0.19 to +0.04) |
| 100 | 2.5 | +5.32% (+5.04 to +5.59) | -0.22% (-0.52 to +0.07) | -0.21% (-0.47 to +0.05) |
| 100 | 3 | +1.91% (+1.64 to +2.18) | -0.65% (-0.91 to -0.39) | -0.24% (-0.52 to +0.04) |
| 100 | 3.5 | +1.47% (+1.22 to +1.73) | -0.35% (-0.57 to -0.13) | -0.24% (-0.43 to -0.05) |
| 200 | 2.5 | +6.08% (+5.80 to +6.35) | -0.17% (-0.44 to +0.09) | -0.27% (-0.55 to +0.02) |
| 200 | 3 | +2.74% (+2.45 to +3.03) | -0.44% (-0.73 to -0.15) | -0.22% (-0.53 to +0.08) |
| 200 | 3.5 | +2.59% (+2.33 to +2.85) | -0.20% (-0.51 to +0.11) | -0.11% (-0.38 to +0.16) |

Three things follow:

- Paying extra for three more free variables costs more in all nine cases.
- Paying extra only for five or more can save something, but less than 1% everywhere.
- Choosing well among the smallest repairs matters more. Taking a random one costs 1.4% to 3.2% more.

A rule that needed more than 8 changes was drawn again.

## What is true

Smallest repairs do leave a slightly worse position. The mean size of the next repair, for 12 variables:

| Rules per variable | Random valid state | Added by one smallest repair at the end | Added on top by repairing step by step |
|---|---|---|---|
| 2.5 | 0.198 | +0.016 (0.001) | +0.002 (0.001) |
| 3.0 | 0.242 | +0.024 (0.002) | +0.008 (0.003) |

Most of the effect comes from the geometry of a single smallest repair, not from history: about 91% in the first row and 75% in the second.

The reason is elementary. Start anywhere at random and go to the nearest valid state. A lone valid state collects a share that depends on distances, not on how many valid states there are. For two clusters of the simplest kind (subcubes at distance h, with rA and rB free variables of their own) the share of B is exactly

    P(W > 0) + P(W = 0)/2,   W = (2a − h) − (Y − rB),   a ~ Bin(h, 1/2),   Y ~ Bin(rA + rB, 1/2),

because each variable moves the two distances independently. Example: one single state against a cluster of 2⁵⁰, 950 variables apart, gets 21% of all starting points. This assumes a uniformly random start, which a system in use is not.

## Prior work

Smallest moves under shrinking sets are studied as [nested convex body chasing](https://arxiv.org/abs/1811.00999), where the simple strategy can be very bad against an adversary. Our rules are random, not adversarial. The [clusters of valid states](https://arxiv.org/abs/1001.2951) of random rules are well studied.
