# On the first of the month, weather records repeat the day before

<!-- summary:start -->
**In short.** In the daily records of US volunteer weather stations, the first of the month repeats both of the previous day's temperatures 28% more often than usual. After a wet day, both temperatures and the rainfall repeat 4.4 times as often. Airport records show a much smaller excess. The contrast is consistent with rows copied or shifted by a day at the turn of the month.

`self-checked` · `data` · `no match found` · [Weather, earthquakes and other data](../../README.md#weather-earthquakes-and-other-data) · [what the labels mean](../../README.md#labels)
<!-- summary:end -->

![Share of wet-day records in which both temperatures and the rainfall equal those of the day before, by day of the month. Volunteers show a spike on day 1. Airports do not.](figure.svg)

## Question

Volunteers of the US cooperative network wrote one line per day on a monthly sheet. On days when they were away, did they leave a gap or copy the day before? And is any day of the calendar repeated more often than chance allows?

## Method

A repeat is a day on which both the daily high and the daily low equal those of the day before. Day 1 of a month is compared with days 5–25 of the same calendar month. Holidays are compared with the same weekday one and two weeks before and after, Sundays with Tuesday to Thursday of the same year. Intervals are 95%, from resampling years. In made-up data in which 2% of stations copy the day before at Christmas, the method returns a clear surplus; without copying it returns none.

## The first of the month

| both temperatures repeated, day 1 against days 5–25 | change |
|---|---|
| volunteers, same as the day before | **+27.9%** (+24.7 to +30.9) |
| volunteers, same as two days before | +3.4% (+0.8 to +6.1) |
| airports, same as the day before | +3.7% (−0.0 to +7.6) |

The surplus is 11,773 repeats among 3.32 million first days, or 0.36%. It is present in every decade from the 1950s to the 2000s, between +19.6% and +34.5%, and it stays at +26.8% without January.

The rainfall comparison uses all stations with all three observations on both days, without the station-history or temperature-unit filters of the temperature comparison. After a wet day, all three equal those of the day before in this share of cases:

| | day 1 | day 2 | days 5–25 |
|---|---|---|---|
| volunteers | **0.128%** (1,144 cases) | 0.027% | 0.029% |
| airports | 0.027% (40 cases) | 0.021% | 0.026% |

For volunteers that is 4.4 times the usual share; for airports it is 1.0 times.

## Which day is wrong

Where the six nearest stations changed by 5 °F or more from one day to the next in both temperatures, they show which line does not fit. After subtracting the natural repeats seen on days 12–18, the surplus divides as follows.

| error | share |
|---|---|
| day 1 alone is wrong: it carries the last day of the old month | 35% |
| the last day alone is wrong: it carries day 1 | 27% |
| the week before is one day early | 27% |
| the week after is one day late | 10% |

When each error is planted in ordinary months, the sorting recognises it in 74% to 86% of cases. So most of the surplus is a single line repeated across the month boundary, and the rest are runs shifted by one day.

## Holidays and Sundays

| volunteers | gaps | repeats |
|---|---|---|
| Christmas | +181.4% (+152.2 to +215.0) | +3.8% (−4.9 to +12.9) |
| Thanksgiving | +189.9% (+171.6 to +209.3) | −5.2% (−13.1 to +3.3) |
| Independence Day | +64.9% (+51.2 to +79.8) | −3.7% (−11.0 to +3.7) |
| Sunday | +114.3% (+105.4 to +123.1) | +0.3% (−0.7 to +1.4) |
| New Year | +116.8% (+94.5 to +142.9) | **+44.6%** (+31.7 to +58.4) |

Volunteers who were away left a gap. The surplus of repeats at New Year belongs to the first of the month, not to the holiday.

## What follows

Quality checks that look for repeated values should treat the month boundary separately: on day 1, 11,773 of 54,044 repeats are surplus. Studies of persistence or of day-to-day change can leave out the step from the last day of a month to the first.

## Prior work

[Viney and Bates (2004)](https://doi.org/10.1002/joc.1053) found untagged weekend totals in Australian rain gauges. [Durre and co-authors (2010)](https://doi.org/10.1175/2010JAMC2375.1) describe the automatic checks of this data set, which flag long runs of equal values and repeated months. A [guideline of the US National Weather Service](https://www.weather.gov/media/directives/010_pdfs/pd01013007curr.pdf) names estimated values and entries under the wrong date as common errors, without a frequency. The surplus on the first of the month is the new observation here.

## Data

[GHCN-Daily](https://www.ncei.noaa.gov/pub/data/ghcn/daily/), version of 2026-12-25, 1950–2010, stations with at least ten years of values: 7,330 volunteer stations and 1,189 airports and similar stations. Values that failed quality control are included. `../hidden-celsius/extract.py` and `build.py` make the counts and the windows in `data.npz`.
