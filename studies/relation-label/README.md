# Refuted: pair labels keep their advantage when the pair is new

<!-- summary:start -->
**In short.** Labels attached to pairs of sensors predicted joint changes better than labels attached to single sensors. Once the past of the tested pairs was hidden, that advantage vanished in Beijing air-quality data, refuting the general claim. On the road network, a tightened spectral-support bound shows that projection through the other half still beats every binary per-sensor split on both halves, whereas additive sensor scores do not.

`refuted` · `data` · [Weather, earthquakes and other data](../../README.md#weather-earthquakes-and-other-data) · [what the labels mean](../../README.md#labels)
<!-- summary:end -->

## Question

For each pair of sensors, take the sign of the last change at both and multiply. The average over time says how often the two move together. Compare two ways to predict these averages in a later period: one binary label per **pair**, learned from the past, or one binary label per **sensor**. The second was given an unfair advantage: its best labels were picked with the test data.

## First comparison

Numbers are the share of the variance between pairs that is explained.

| | Pair label | Labels per sensor |
|---|---|---|
| Beijing air quality, 12 stations | 0.738 | 0.717 |
| Road occupancy, 963 sensors | 0.498 | at most 0.446 |

The 0.446 road bound uses the same spectral-support coupling (weight 0.08) described below. A small advantage for pairs. But does it come from having stored every pair's past?

## Test with the pair's history hidden

Split the sensors into two halves, hide all pairs inside one half, and predict them from their relation to the other half.

| | Adding up both sensors | Projection through the other half | Labels per sensor |
|---|---|---|---|
| Beijing, first half | 0.714 | −0.050 | 0.812 |
| Beijing, second half | 0.597 | −0.594 | 0.847 |
| Roads, first half | 0.340 | 0.4500 | at most 0.4358 |
| Roads, second half | 0.357 | 0.4612 | at most 0.4607 |

In Beijing, both unseen-pair methods lose to labels per sensor (0.812 and 0.847), refuting the general claim. On the road network, decompose the centered pair matrix on n sensors as `y_ij = mu + a_i + a_j + R_ij` (with `sum a_i = 0`, `R_ii = 0`, and `R 1 = 0`). For a binary sensor split with indicator `b` of size `s` (`t = n - s`), the three pair-group sums are orthogonal in `a` and `R`, giving explained sum of squares `n(n-2)(a^T b)^2 / (st) + (n-1)(n-2)(b^T R b)^2 / [2st(s-1)(t-1)]` (with the second term 0 for `s = 1`). Bounding `-rI <= R <= rI + g u u^T` via Cholesky decomposition yields `|b^T R b| <= r st/n + g |u^T b|^2`, and coupling the supports `|a^T b| <= A`, `|u^T b| <= U`, and `|a^T b| + h |u^T b| <= C` at `h = 0.08` lowers the per-sensor upper bounds to 0.43582 and 0.46073. Projection through the other half (0.44997 and 0.46124) beats every per-sensor binary split on both road halves, whereas adding up both sensors (0.340 and 0.357) loses to explicit binary splits taking the top 61 and top 59 sensors by main effect (0.41367 and 0.43970).

## Data

`beijing.json` and `roads.npz` hold only sums or averages of products of signs. The first was computed from S. Chen (2017), [Beijing Multi-Site Air Quality](https://doi.org/10.24432/C5RK5G). The second comes from M. Cuturi (2011), [PEMS-SF](https://doi.org/10.24432/C52G70). Both are distributed by the UCI Machine Learning Repository under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

The check covers both data sets. To start from the original files, save the original files as `beijing.zip` and `pems.zip` in a folder and run `python check.py --data FOLDER`.
