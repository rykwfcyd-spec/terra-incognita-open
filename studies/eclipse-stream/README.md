# A streamflow pattern inside the eclipse path weakens outside it

<!-- summary:start -->
**In short.** Most gauges inside the path of totality showed a positive flow score at a selected delay. At the same delay outside the path, the fraction was unexceptional among comparison days.

`self-checked` · `computation` · `data` · `prior work unclear` · [Weather, earthquakes and other data](../../README.md#weather-earthquakes-and-other-data) · [what the labels mean](../../README.md#labels)

The full proofs are written in Japanese.
<!-- summary:end -->

## Result

The fraction of gauges with a positive score falls from 15 of 16 inside the path to 15 of 25 outside. At least that large an outside fraction occurs on 12 of 54 comparison days.

## Method and scope

The timing was chosen inside the August 2017 eclipse path from several responses and offsets. For the outside comparison, keep the discharge window 30 minutes after the peak predicted by a pure delay. A positive score means the fitted pulse amplitude exceeds its median on control days at that gauge. Compare whole days where at least three quarters of the event gauges yield a score.

Adjusting for changes in the daily flow cycle leaves 14 positive scores inside and 13 outside. Outside the path, 26 of 54 days then match or exceed the event fraction. Both evaporation and plant uptake can change flow.

[Selection and scores](GAUGES.md) · [Gauge records](gauges.npz) · [Station list](gauges.csv) · [Calculation](check.py)

[Inside scores](totality-scores.csv) · [Outside scores](partial-scores.csv) · [Daily counts](flank-summary.csv) · [Event components](flank-components.csv)

[USGS flow records](https://api.waterdata.usgs.gov/ogcapi/v0/collections/continuous) · [NASA path](https://eclipse.gsfc.nasa.gov/SEpath/SEpath2001/SE2017Aug21Tpath.html) · [Background](https://onlinelibrary.wiley.com/doi/abs/10.1002/hyp.13419)

## Which pulses fit the Oregon records?

Two Oregon catchments admit both zero extra water and the full irradiance forecast. The forecast adds 1080.19 liters at WS09 and 235.83 liters at WS10 over 48 hours. The same true stage histories fit both explanations if the reference period can be either of the two preceding blocks of two days and stage error can reach 0.005 feet.

The [sharp bounds](ANDREWS.md) also apply to pulses of arbitrary shape below a site-specific height. This comparison uses stage readings from the event to examine which histories fit. The [forecast](andrews.py) uses the [pre-event readings](andrews.npz) and the predicted eclipse geometry.
