# Lake oscillations fail a direction test after the Tonga eruption

<!-- summary:start -->
**In short.** A phase rule calibrated on the northern part of Lake Michigan called the next atmospheric wave from the wrong direction in the south. Both assumed directions fit the recorded levels within the stated background tolerance.

`self-checked` · `computation` · `data` · `prior work unclear` · [Weather, earthquakes and other data](../../README.md#weather-earthquakes-and-other-data) · [what the labels mean](../../README.md#labels)
<!-- summary:end -->

## Result

The north-anchored raw rule predicts west for the second passage, although pressure stations indicate east. Both directional decompositions reproduce all 192 water levels within the same fitted tolerance.

## Method and scope

Use the January 2022 Tonga passages. Compare the first northern phase with the southern response at the second passage, allowing for the transfer phase. Select wind enabled, raw amplitude and north anchor. For each station and time in the second passage, add background, carry, the assumed wave and its residual. Compare each fitted discrepancy with the common pre-event tolerance in the feasibility file.

Both fitted backgrounds can mask a small oscillation. The rule uses the sign of the cosine of the adjusted phase. West denotes arrival from the west. Fitting arrival minute to longitude and latitude gives opposite longitude slopes at the two passages. The common radius is the 95th percentile of regularized Mahalanobis lengths over 455 reference windows. The comparison holds the mode, background forecasts, carry, precision matrix and reference residuals fixed.

The [offline calculation](check.py) uses [paired levels and forecasts](observations.csv), [mode parameters](modes.npz), [arrival picks](pressure-stations.csv) and [reference errors and metric](precision.npz) to check [scores.csv](scores.csv), [feasibility.csv](feasibility.csv), [feasibility-witness.csv](feasibility-witness.csv).

[Observation archive](https://api.tidesandcurrents.noaa.gov/api/prod/) · [Background](https://onlinelibrary.wiley.com/doi/10.1002/2016JC011979/full)
