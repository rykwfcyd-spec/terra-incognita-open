# A tenth-of-a-degree Celsius scale hidden in Fahrenheit weather records

<!-- summary:start -->
**In short.** US weather observers recorded temperatures in whole degrees Fahrenheit. While the MMTS electronic thermometer was in use, those numbers carry the trace of an earlier rounding to 0.1 °C: some values are about a fifth more common than others, in a pattern that repeats every 9 °F. The trace appears when the MMTS arrives and vanishes when its successor's display replaces it.

`self-checked` · `data` · `no match found` · [Weather, earthquakes and other data](../../README.md#weather-earthquakes-and-other-data) · [what the labels mean](../../README.md#labels)
<!-- summary:end -->

![Size of the Celsius trace for each half year from five years before to five years after a change of instrument. It jumps up when the MMTS replaces the glass thermometers and drops to zero when NIMBUS replaces the MMTS.](figure.svg)

## Question

Volunteers of the US cooperative network wrote down daily highs and lows as whole degrees Fahrenheit. Can the numbers alone show which instrument stood behind them?

## The pattern

If a temperature first passes through steps of 0.1 °C and is then rounded to whole °F, some whole degrees receive six steps and others five. The pattern repeats every 9 °F. Values with (F − 32) mod 9 equal to 1, 3, 5, 6 or 8 become 8% more frequent, the others 10% less. Call this size 1.

In the highs of 1987–2011 the best-fitting frequency, found by a scan that knows nothing about Celsius, is 0.4440 to 0.4445 per °F. Steps of 0.1 °C predict 4/9. Between 1960 and 1979 the scan peaks elsewhere, and from 2012 on the amplitude at 4/9 is below 1%.

The step size can be told apart too. Periods were chosen by a strong pattern in the lows and measured in the highs (458 periods, 2.8 million values):

| frequency per °F | 1/9 | 2/9 | 1/3 | 4/9 | 4/27 |
|---|---|---|---|---|---|
| observed | 3.6% | 2.9% | 3.8% | 11.0% | 0.3% |
| made with 0.1 °C | 2.8% | 2.9% | 4.7% | 12.5% | 0.2% |
| made with 0.2 °C | 3.4% | 18.9% | 10.1% | 14.5% | 0.8% |
| made with 0.3 °C | 3.3% | 2.7% | 5.2% | 15.3% | 19.8% |
| made with 0.5 °C | 18.4% | 16.5% | 16.0% | 16.0% | 0.8% |

## It follows the instrument

NOAA's station history says which thermometer a station used and when. The claim was formed on the first part of that file. Held-out stations are those whose `SOURCE_ID` does not occur in that part. Their ranges were fixed before their history was read: 0.40 to 0.56 for MMTS and within 0.05 of zero for the other two. Here and below, ± is one standard error.

| instrument | stations used to form the claim | held-out stations |
|---|---|---|
| glass maximum and minimum thermometers | 0.012 ± 0.002 | 0.008 ± 0.004 |
| MMTS, electronic | 0.479 ± 0.002 | 0.463 ± 0.003 |
| NIMBUS, its successor | −0.006 ± 0.002 | −0.002 ± 0.003 |

The change happens at the swap. Size in the half year before and after, with 95% intervals:

| swap | stations | changes | before | after |
|---|---|---|---|---|
| glass to MMTS | all | 1,985 | 0.12 (0.09 to 0.15) | 0.41 (0.37 to 0.44) |
| glass to MMTS | held out | 559 | 0.09 (0.03 to 0.15) | 0.44 (0.38 to 0.51) |
| MMTS to NIMBUS | all | 3,197 | 0.27 (0.24 to 0.29) | 0.01 (−0.01 to 0.03) |
| MMTS to NIMBUS | held out | 1,142 | 0.26 (0.22 to 0.31) | −0.02 (−0.06 to 0.03) |

NIMBUS reads [the same type of sensor](https://www.weather.gov/media/directives/010_pdfs/pd01013015curr.pdf) as MMTS. The steps therefore come from the display unit, not from the sensor or the shelter.

The size is a property of the station. Among 2,108 MMTS periods measured to better than 0.1 it runs from 0.06 to 0.87 (10th to 90th percentile), and highs and lows of the same period agree (correlation 0.79).

## Three positions of the pattern

The display showed tenths of °F and the observer wrote a whole number. Different habits would move the pattern along the scale. Of 2,702 stations with a clear position, 2,465 sit where the instructions put them: the display cuts to tenths and the observer rounds a half up. At 166 stations the pattern is shifted by 80°, at 71 by 160°.

Above 0 °F, a shift of 80° could come from the display or from the observer. Below 0 °F the two part ways, because an observer who drops the decimal moves toward zero while the display keeps going down. Stations were sorted by their values at or above 0 °F, and the predicted shape was then fitted below 0 °F. A positive size supports the explanation, a negative one contradicts it.

| shift | explanation | all | held out |
|---|---|---|---|
| none | display cuts, observer rounds a half up | +0.71 ± 0.13 | +0.73 ± 0.15 |
| 80° | display cuts, observer drops the decimal or always rounds up | +0.60 ± 0.15 | +0.28 ± 0.21 |
| 80° | display rounds to nearest | −0.47 ± 0.16 | −0.44 ± 0.20 |
| 160° | display cuts, observer rounds a half down | +0.77 ± 0.16 | +0.12 ± 0.25 |
| 160° | display rounds up | +0.66 ± 0.18 | +0.34 ± 0.27 |

For 80°, both columns speak against a display that rounds to nearest. The size for an observer who drops the decimal or always rounds up is clear over all stations, but among the 53 held-out stations alone it cannot be told from zero.

For 160°, the cause is open. Over all stations both explanations fit equally well, and the 19 held-out stations confirm neither.

The link to the instrument is thus confirmed on separate stations. What moves the pattern at the 237 shifted stations is known less well.

## What it does to averages

With the prescribed reading, passing through 0.1 °C shifts the mean by 0.01 °F. Dropping the decimal would shift it by −0.49 °F, always rounding up by +0.41 °F. At 67 stations whose pattern moved between no shift and 80°, the difference to neighbouring stations changed by −0.01 °F (95% interval −0.20 to +0.20). The shifted stations are therefore not all of one kind. The pattern alone does not license a correction of the mean.

## Station table

[periods.csv](periods.csv) lists 12,823 periods at 7,172 stations: station, instrument, first and last day counted, size of the pattern, its standard error and, for MMTS, the position. The first six months after a change of instrument and the last three months before the next are left out. `size` is measured at the unshifted position, so it is low or negative at stations with position 80 or 160. An empty position means that the pattern is too weak to place. The table tells which instrument a run of values fits; as the section above shows, it does not give a correction.

## Prior work

[Rhines and co-authors (2015)](https://phuybers.sites.fas.harvard.edu/Doc/Rhines_QJRMS2015.pdf) recover the original units and precision of GHCN-Daily values from their distribution. Reading the history of a record from its digits is their idea. Their list of precisions does not contain whole °F reached through 0.1 °C, and they do not discuss MMTS. The difference in mean temperature between MMTS and glass thermometers has been studied since [Quayle and co-authors (1991)](https://www.ncei.noaa.gov/pub/data/ushcn/papers/quayle-etal1991.pdf).

## Data

[GHCN-Daily](https://www.ncei.noaa.gov/pub/data/ghcn/daily/), version of 2026-12-25, and NOAA's station history in the [copy of August 2025](https://web.archive.org/web/20250801145247id_/https://www.ncei.noaa.gov/access/homr/file/phr.psv.zip). `extract.py` and `build.py` turn them into the counts in `data.npz`; `check.py` computes every number above from those counts.
