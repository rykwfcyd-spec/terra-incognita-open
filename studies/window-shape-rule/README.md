# Why memory lengths beat each other in a circle

<!-- summary:start -->
**In short.** Three memory lengths can beat each other in a circle. For an existing evenly spaced two-cycle wave, weights at the centre and a quarter period away determine local stability. The longer memory’s payoff on that wave changes sign at a length ratio of 3. Which wave is reached from random starts depends on the windows.

`self-checked` · `computation` · `no match found` · [Games, ratings and schedules](../../README.md#games-ratings-and-schedules) · [what the labels mean](../../README.md#labels)
<!-- summary:end -->

![Mean payoff of the longer memory against the ratio of the two lengths. Games follow the one-cycle curve at small ratios and the two-cycle curve from about 2.5 on, which crosses zero at 3.](figure.svg)

## Setting

As in [window-memory](../window-memory/): two players repeat matching pennies and answer a weighted majority of the opponent's recent moves. W1 > W2, P = W1 + W2 + 2. Player 1 uses a symmetric weight k, where k(0) is the weight at the centre of the window. Player 2 uses a flat window.

## Derivation

Consider the wave with two cycles per P, that is, sign changes spaced h = P/4 apart.

1. **Payoff.** It pays the longer memory (3 − r)/(1 + r), with r = (W1+1)/(W2+1). This is positive only for r < 3.
2. **Small shifts.** Assume the evenly spaced wave exists, with transverse crossings and no extra zeros. Let the n-th sign change come late by a small d(n). Half of player 2's window is (W2+1)/2 < h, so it contains only the central sign change, and player 2 copies the shift. Player 1's window contains sign changes at the centre and at distance ±h, but not at ±2h. Setting its weighted sum to zero gives

       a·d(n) = k(h)·[d(n−1) + d(n−3)] − k(0)·d(n−2),   a = 2k(h) − k(0).

3. **Stability.** The characteristic polynomial is (z − 1)(a z² + (a − k(h)) z + k(h)). The root 1 moves the whole wave in time. For a > 0 the other two lie inside the unit circle exactly when **k(h) > k(0)**.

A flat window has k(h) = k(0): roots ±i, shifts neither grow nor shrink. That is why the plain wave is easily worn down by noise. A window that rises towards its ends repairs shifts; a triangular one amplifies them.

The derivation treats time as continuous and shifts as small.

## Tests

[Predictions 1 to 5](PREDICTIONS.md) preceded the initial trials. The spacing test in predictions 6 and 7 used fresh windows after uneven waves survived the original test. "Kept" means the wave survived shifted sign changes.

| Prediction | Result | |
|---|---|---|
| Extra weight at the centre destroys the wave in ≥ 90% of trials | 85% | **failed** |
| Extra weight at ±h or in between does not | 100% kept | held |
| Random windows, stable side ≥ 90% correct | 100% of 685 | held |
| Random windows, other side ≥ 90% correct | 86.4% | **failed** |
| Trapezoid windows lose it near edge 17, though the wave exists up to 33 | 18 and 33 | held |
| Rising window wins more often, falling one < 10% | 100% and 0% (flat 87%) | held |
| Rising window keeps its gain under 1% noise | +0.126 (flat −0.016) | held |
| Windows three times longer: centre ≥ 95%, stable side ≥ 90% | 99%, 99.6% | held |
| Windows three times longer: other side ≥ 93% | 91.1% | **failed** |
| New sizes, even wave: stable side ≥ 95% kept | 99.3% of 678 | held |
| New sizes, even wave: other side ≤ 5% kept | 14.3% of 370 | **failed** |
| Stable side: longer memory wins ≥ 60 points more often from random starts | 77% against 16% | held |
| New sizes three times longer: other side ≤ 5% kept | 2.9% of 138 | held |
| Falling windows for both players break the circle | shorter wins all three | held |
| Rising windows for both players break the circle | the circle became clearer | **failed** |
| Four new triples: circle or not | 3 of 4 | one **failed** |

Small shifts can vanish by rounding, since moves happen at whole steps; longer windows remove most of that. Many "survivors" were unevenly spaced waves with the same payoff. And the circle does not depend on flat windows being on the border.

## When a circle appears

With flat windows, 41 against longer memories (200 games each):

| Ratio r | 1.48 | 1.71 | 1.90 | 2.10 | 2.29 | 2.52 | 2.90 | 3.10 | 3.62 |
|---|---|---|---|---|---|---|---|---|---|
| Games with two cycles | 0% | 10% | 20% | 48% | 69% | 88% | 99% | 100% | 96% |
| Mean payoff of the longer | −0.19 | −0.19 | −0.18 | −0.05 | +0.03 | +0.07 | +0.02 | −0.02 | −0.12 |

One cycle favours the shorter memory. The two-cycle payoff changes sign exactly at 3. Other waves need not obey this cutoff. In the flat-window scan the lower end of the observed winning band lies between 2.10 and 2.29 for length 41, and below 2.06 for length 101. Lengths a < b < c form a circle when both steps are below this band and c/a is inside it. New triples 101/165/271 and 151/251/401 did so, and 101/183/331 (whole span 3.25) did not, as predicted. We predicted none for 101/145/209, but it is a circle too: for its outer pair (ratio 2.06) the shorter memory gets −0.034 ± 0.005 in 4000 games.

With falling windows the two-cycle wave is unstable, and the circle disappears.

## Why the frequency response is not enough

A simpler rule would be that the wave lives as long as the window's frequency response is negative at its frequency. It fails. For windows 111 and 41 and trapezoids with edge b, the response is negative for b ≤ 34, but among waves with runs (i, j, h − i, h − j), h = 77, exact orbits exist only up to b = 23. Here P = 154 is not divisible by 4, so the wave cannot be evenly spaced. For 111 and 43, where it can, the wave exists up to edge 33, close to that rule, but survives shifts only up to about edge 18.

## Prior work

[Kennedy (2014)](https://www.math.u-szeged.hu/ejqtde/p2659.pdf) studies one equation driven by the sign of a flat window of its own past. He states, without giving details, that it has countably many periodic solutions and that all but one are unstable. [Kennedy (2012)](https://www.math.u-szeged.hu/ejqtde/p1099.pdf) treats stability under step-like feedback. Linearising switching times is standard in relay control; [Illing and others](https://arxiv.org/abs/2306.06498) use it for a delayed relay with many coexisting periodic solutions.
