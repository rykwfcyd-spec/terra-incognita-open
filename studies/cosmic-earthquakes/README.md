# Refuted: cosmic rays announce earthquakes two weeks ahead

<!-- summary:start -->
**In short.** A published study linked cosmic-ray changes to earthquakes 15 days later. Outside the start-time scan and overlapping windows, agreement is 50.37% for Oulu and 50.76% for Moscow. Both intervals include chance and exclude the reported 66%.

`refuted` · `data` · [Weather, earthquakes and other data](../../README.md#weather-earthquakes-and-other-data) · [what the labels mean](../../README.md#labels)
<!-- summary:end -->

![Share of five-day intervals in which cosmic rays and earthquakes lie on the same side of their medians. About two thirds in the published windows, about half in all other years.](figure.svg)

## Question

[Homola and co-authors (2023)](https://arxiv.org/abs/2204.12310) divide time into intervals of five days. For cosmic rays they take the absolute change of the mean rate from one interval to the next; for earthquakes the sum of all magnitudes of 4 and above in the interval 15 days later. In a window of 335 intervals they count how often both lie on the same side of their medians. A binomial formula turns the counts into more than 6σ, and the strength rises and falls with a period close to that of the solar cycle. Does the link hold outside the years in which it was found?

## The published counts

| data | paper, same side / opposite | here |
|---|---|---|
| Pierre Auger Observatory, from April 2014 | 202 / 92 | 200 / 94 |
| Oulu neutron monitor, from January 2014 | 220 / 112 | 217 / 116 |
| Moscow neutron monitor, from November 2013 | 218 / 113 | 207 / 126 |

The procedure is reproduced. For Moscow the present version of the data gives a weaker imbalance than the paper.

## The other 48 years

The [published start-time scan](https://arxiv.org/pdf/2204.12310#page=7) covers more than the selected window from November 2013 to November 2018. Leaving just that window out, and comparing each value with the running median of half a year before and after, gives:

| Oulu | intervals | same side (95% interval) |
|---|---|---|
| 1973 to 2026 without the years of the choice | 3,478 | **50.5%** (49.3 to 51.7) |
| 1973–2013 | 2,903 | 50.4% (49.1 to 51.7) |
| November 2018 to December 2026 | 575 | 50.8% (47.9 to 53.8) |
| for comparison: the years of the choice | 351 | 53.4% (49.9 to 57.0) |

Moscow gives 50.7% (49.4 to 52.0) for the other years. In the published windows the share was 66% to 69%. The values are averages over 20 ways to cut time into five-day intervals; the 95% intervals come from shifting the earthquakes by two years or more, which keeps the slow movement of both series.

A link that changes its strength or sign with the solar cycle would make the squared z of separate windows larger than for shifted earthquakes. It does not: 0.99 against 1.12 for Oulu and 1.16 against 1.09 for Moscow.

In made-up series, a correlation of 0.2 between the fast parts is found in 99% of cases with this method.

## The eleven-year cycle appears without earthquakes

Replace the earthquakes by a straight line that rises with time. Near all five periods that the paper lists, windows of nine years then reach P ≤ 10⁻⁵ with the same sign as the real earthquakes:

| start of the window | log₁₀ P, paper | log₁₀ P, straight line |
|---|---|---|
| 1969 | −7.5 | −8.9 |
| 1978 | −5.5 | −15.5 |
| 1988 | −4.4 | −11.0 |
| 1999 | −5.5 | −10.4 |
| 2009 | −8.1 | −5.2 |

The size of the changes in cosmic rays follows the solar cycle. Anything that drifts in one direction agrees or disagrees with it for years.

## What six sigma means here

Two slow series stay on the same side of their medians for long stretches, so the intervals are not independent. In made-up unrelated slow series, 43.7% of the windows exceed 3σ. The paper also searched about nine years of starting times for the largest value. The same search with earthquakes at least two years away from the cosmic rays, where no link is possible, reaches the published value in 0.9% of cases for Moscow and 1.0% for Oulu. For Auger, whose record is short, it is never reached.

The agreement of 2013–18 is thus rare but far from 6σ, and it does not continue in the other years.

## What follows

Excluding the full scan and all overlapping median and lag windows gives 50.37% for Oulu and 50.76% for Moscow. Circular shifts on the concatenated remaining intervals give nominal intervals that include chance and exclude the reported 66%. This tests replication of that effect size. Earlier records were also examined for cycles, so this is a retrospective comparison. When two slowly varying series are compared, the significance should come from shifting one of them in time, not from a binomial formula.

## Data

`data.npz` holds five-day series only; `build.py` makes them. Six-hour rates of the Oulu and Moscow monitors come from the [NMDB database](https://www.nmdb.eu/nest/); thanks go to the Sodankylä Geophysical Observatory of the University of Oulu and to IZMIRAN, Moscow. The scaler data of the Pierre Auger Observatory are on [Zenodo](https://zenodo.org/records/10488964), the earthquakes in the [USGS list](https://earthquake.usgs.gov/fdsnws/event/1/).
