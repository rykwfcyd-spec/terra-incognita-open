# When alternating updates overtake two-block updates

<!-- summary:start -->
**In short.** In a model of a magnet with two groups of points, is it faster to update one whole group at a time or to alternate between the groups? In three small examples, alternating overtakes the group updates as the temperature falls. For complete two-group networks with an odd number of at least three points on each side, alternating is proved to be the only fastest order at low temperature, and group updates the only slowest.

`self-checked` · `proof` · `computation` · `no match found` · [Algorithms and computation](../../README.md#algorithms-and-computation) · [what the labels mean](../../README.md#labels)

The full proofs are written in Japanese.
<!-- summary:end -->

![On the complete three-by-three bipartite network, the speed of alternating updates divided by that of two-block updates. It passes 1 near inverse temperature 0.419 and rises towards 5/3.](figure.svg)

## Setting

Ferromagnetic Ising model with coupling 1 and inverse temperature β on a network whose sites split into two sides. One sweep updates every site once by the heat-bath rule in a fixed order. For the crossing calculation we use the absolute spectral gap of one sweep, one minus the second largest eigenvalue modulus. A larger gap means faster convergence by this measure. The **two-block** order (red-black, checkerboard) updates one side and then the other. The **alternating** order switches sides after every single update.

## Where the spectral gaps cross

The script constructs the full sweep matrices in floating point and uses bisection on the difference of the two gaps. The following are numerical crossings. Increasing β lowers the temperature.

- On the complete bipartite graph K33 (three sites on each side), alternating updates overtake two-block updates near β = 0.418982.
- On K44 the crossing is near β = 0.300605.
- On the cube the Gray-code order overtakes the two-block order near β = 0.491813.

The script does not locate a crossing for K55 or establish that the listed crossings are unique.

On K33 the 720 orders fall into three classes. At β = 1 the two-block order is the slowest. On the 2×3 grid it is also the slowest class at β = 1.

For the corresponding Gaussian model on K33 (a Gauss-Seidel sweep), the two-block order was faster at every tested coupling. That is the expectation this result contradicts.

## Passage times at lower temperatures

In the cold the system rarely moves between the two aligned states. Let τ be the mean number of sweeps to reach all-up starting from all-down. The script uses elimination without subtraction to compute τ. It reports the scaled rate (2/τ) exp(Eβ), with the same E for the two orders on each graph. In the ratio the scale cancels, leaving τ for two-block updates divided by τ for alternating updates.

- On K33 the script samples β = 2, 4, 6 with E = 10. At β = 6 the ratio is about 1.667.
- On K44 it samples β = 2, 3, 4 with E = 16. At β = 4 the ratio is about 1.215.
- On K55 it samples β = 2, 3, 5 with E = 26. At β = 5 the ratio is about 2.300.
- The cube has no passage-time calculation here.

## The cold limit for every order

Take K_{m,m} with m = 2k + 1 odd, and let 1 − λ₂ be the gap of one sweep, with λ₂ the second largest eigenvalue. For every update order, 1 − λ₂ falls like C·exp(−Eβ) as β grows, with the same E. The factor C measures the speed of the order.

**Theorem.** Pick k + 1 random points on each side and read them in the cyclic update order. Let r be the number of places where a point of the second side is followed by one of the first. Then C(order)/C(two-block) is the mean of r. Therefore, for odd m ≥ 3 and up to rotation of the sweep:

- the two-block order is the only slowest order,
- the alternating order is the only fastest order,
- the alternating order is faster by the factor m·Σ C(j,k)² / C(2k+1,k)², summed over j = k, …, 2k. This is 5/3 for m = 3, 23/10 for m = 5, and m/3 + 16/27 + O(1/m) for large m.

The reason: between the two aligned states the system must pass a state in which k + 1 points on each side are out of place. Whether it falls back or crosses is decided by which side has the next such point in the update order. Every change of side is a chance to cross, and the alternating order has the most of them. The full [proof](proofs/cold-limit.md) is in Japanese.

For even m a point can have as many neighbours up as down, and the proof does not apply.

## What the script checks

The [script](check.py) computes the crossings and compares the scaled passage rates at the largest sampled β for each complete bipartite graph with reference values at relative tolerance 0.001. It covers systems of up to ten spins.

For the theorem it evaluates the mean of r exactly for all orders with m = 3, 5, 7 and 9, compares it with a listing of all choices for m = 3 and 5, and compares 24 random orders on K33 and K55 with passage times from the full transition matrix.

## Prior work

- [He, De Sa, Mitliagkas and Ré (2016)](https://arxiv.org/abs/1606.03432) already give a model with two conflicting groups in which alternating between the groups is the best order and going through them one after the other is the worst. It has no temperature and is not an Ising model, but the mechanism is close.
- [Guo, Kara and Zhang (2017)](https://arxiv.org/abs/1705.05154) compare the two-block order with updates at random sites.
- [Gaitonde and Mossel](https://arxiv.org/abs/2410.11136) bound how much orders can differ in general.
- [Peres and Winkler](https://arxiv.org/abs/1112.0603) study when extra updates can delay mixing in monotone systems such as this one.
