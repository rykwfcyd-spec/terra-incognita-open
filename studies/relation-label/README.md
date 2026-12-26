# Refuted: pair labels keep their advantage when the pair is new

<!-- summary:start -->
**In short.** Labels attached to pairs of sensors predicted joint changes better than labels attached to single sensors. Once the past of the tested pairs was hidden, that advantage could no longer be shown. Remembering the same pairs explains the first result.

`refuted` · `data` · [Weather, earthquakes and other data](../../README.md#weather-earthquakes-and-other-data) · [what the labels mean](../../README.md#labels)
<!-- summary:end -->

## Question

For each pair of sensors, take the sign of the last change at both and multiply. The average over time says how often the two move together. Compare two ways to predict these averages in a later period: one binary label per **pair**, learned from the past, or one binary label per **sensor**. The second was given an unfair advantage: its best labels were picked with the test data.

## First comparison

Numbers are the share of the variance between pairs that is explained.

| | Pair label | Labels per sensor |
|---|---|---|
| Beijing air quality, 12 stations | 0.738 | 0.717 |
| Road occupancy, 963 sensors | 0.498 | at most 0.486 |

A small advantage for pairs. But does it come from having stored every pair's past?

## Test with the pair's history hidden

Split the sensors into two halves, hide all pairs inside one half, and predict them from their relation to the other half.

| | Adding up both sensors | Projection through the other half | Labels per sensor |
|---|---|---|---|
| Beijing, first half | 0.714 | −0.050 | 0.812 |
| Beijing, second half | 0.597 | −0.594 | 0.847 |
| Roads, first half | 0.340 | 0.450 | at most 0.471 |
| Roads, second half | 0.357 | 0.461 | at most 0.505 |

Part of the structure can be predicted without the pair's own past. The advantage over labels per sensor is gone in Beijing and not shown for the roads. Memory of the same pairs explains the first result.

## Data

`beijing.json` and `roads.npz` hold only sums or averages of products of signs. The first was computed from S. Chen (2017), [Beijing Multi-Site Air Quality](https://doi.org/10.24432/C5RK5G). The second comes from M. Cuturi (2011), [PEMS-SF](https://doi.org/10.24432/C52G70). Both are distributed by the UCI Machine Learning Repository under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

The check covers both data sets. To start from the original files, save the original files as `beijing.zip` and `pems.zip` in a folder and run `python check.py --data FOLDER`.
