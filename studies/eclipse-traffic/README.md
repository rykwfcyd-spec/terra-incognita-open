# How many vehicles stopped across an event?

<!-- summary:start -->
**In short.** If moving speeds lie between known limits and each stop spans the event, two counters give a sharp interval of possible stop counts. Even rounded passage times leave no gaps in that interval.

`self-checked` · `proof` · `partly known` · [Algorithms and computation](../../README.md#algorithms-and-computation) · [what the labels mean](../../README.md#labels)

The full proofs are written in Japanese.
<!-- summary:end -->

## Result

Every integer between the shortest-path bounds is feasible. With exact passage times, fixing the count also gives linear programs for the infimum and maximum of total time stopped, including a test for whether the lower endpoint is attained.

If every vehicle spends the same time moving, the total delay is the difference between the sums of observed and expected exit times. Assigning simultaneous matches first or last gives the two extremes for the number of stops.

[Common moving time](PROOF.md) · [Speed limits and rounded times](SPEEDS.md) · [Examples](check.py)

## Method and scope

Order the vehicles separately within the stopping and moving groups. The constraints on both groups reduce to differences of cumulative counts. Rounding those counts with a shared offset preserves optimal total delays.

All vehicles cross the same segment. Overtaking is allowed. Traffic counts along the eclipse route include intervening ramps, and the available shoulder images give no stop durations. Even exact averages in spatial bins can hide a jump at the edge of totality. A limit on how fast the stop rate changes with distance gives a sharp interval for the jump.

[The eclipse boundary](BOUNDARY.md) · [Cumulative delay](https://doi.org/10.1155/2022/3260945)
