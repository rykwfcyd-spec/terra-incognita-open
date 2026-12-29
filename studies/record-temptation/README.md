# Refuted: weather observers nudge a tied record into a new one

<!-- summary:start -->
**In short.** Did people reading thermometers by eye turn a tied record into a new one, or 99 °F into 100 °F? Decades of US records show neither. For 1950–84 at most 0.2% of the new records could be surplus, although the same observers clearly favoured round numbers.

`refuted` · `data` · [Weather, earthquakes and other data](../../README.md#weather-earthquakes-and-other-data) · [what the labels mean](../../README.md#labels)
<!-- summary:end -->

![Surplus of daily highs by distance from the record of that date. The observed surplus stays near zero at a tie and one degree above. Moving one tie in five would leave a gap at the tie and a peak one degree above.](figure.svg)

## Question

Volunteers of the US cooperative network read a thermometer and wrote down the daily high as a whole number of degrees Fahrenheit. A value equal to the highest ever seen on that date is one degree short of a new record. Did observers give in? If so, ties are missing and records broken by exactly 1 °F are too many. The same temptation could turn 99 °F into 100 °F.

## Method

**Records.** For each day with at least 30 earlier years, take the difference between the value and the record of that calendar day. Compare how often each difference occurs with the differences to the records of the days one week before and one week after. Those are not today's records, so nobody has a reason to touch them. Last-digit habits and the season cancel. A smooth curve through the differences further away removes what is left of the trend.

**100 °F.** The comparison estimates net excess counts. It cannot identify intent or rule out changes to individual readings. Compare the counts around 100 with the counts around 90 at stations and months where both lie at the same place in the upper tail. A general liking for zeros cancels.

Intervals are 95%, from resampling states. On made-up data in which 20% of ties were moved to new records, the method returns −20.1% for ties and +25.5% for records broken by 1 °F. In data without a bias, both stay within 2%. With 10% of 99s moved to 100, it returns −10.3% for 99.

## Records

| observers | ties | records broken by 1 °F |
|---|---|---|
| volunteers until 1949 | −0.0% (−0.9 to +0.9) | −0.6% (−1.5 to +0.4) |
| volunteers 1950–84 | −0.8% (−1.4 to −0.1) | −0.9% (−1.8 to +0.2) |
| volunteers from 1985 | −0.7% (−1.2 to −0.1) | −1.0% (−1.5 to −0.4) |
| airports from 1998, automatic | +0.0% (−1.6 to +1.8) | −1.3% (−3.5 to +0.9) |

Moved ties would have to reappear as records broken by 1 °F. There is no surplus. For 1950–84, with 193,029 ties and 134,171 records broken by 1 °F, the surplus is at most 0.2%. Record lows show no surplus either: −0.8% (−1.6 to −0.1) in the same years.

## One hundred degrees

| observers | 99 °F | 100 °F |
|---|---|---|
| volunteers 1950–84 | −7.9% (−9.4 to −6.8) | −5.6% (−7.0 to −4.6) |
| airports from 1998, automatic | −1.3% (−3.4 to +0.7) | +0.6% (−1.7 to +2.8) |

There are too few 99s, but 100 has no surplus where they should have gone. Comparing 90 with 80 in the same way gives +7.6% (+6.4 to +8.8) at 89. The liking for round numbers differs from one ten to the next by this much, so the gap at 99 says nothing about a special pull of 100.

That liking itself is strong. In 1950–84 volunteers wrote 90 °F 26% more often, and 100 °F 21% more often, than the neighbouring values within 2 °F.

## What follows

A preference for round digits does not imply that people bend values toward a memorable outcome. Counts of record highs from this network need no correction for wishful reading.

## Prior work

[Nese (1994)](https://doi.org/10.1175/1520-0442(1994)007%3C0834:SBIMOO%3E2.0.CO;2) showed that human readings of daily highs and lows favour the last digits 0, 2, 5 and 8, most strongly multiples of ten. [Wergen and co-authors (2012)](https://arxiv.org/abs/1206.4432) computed how rounding produces ties with records in US temperatures. Neither tests whether observers moved ties.

## Data

[GHCN-Daily](https://www.ncei.noaa.gov/pub/data/ghcn/daily/), version of 2026-12-25. Values that failed quality control, values that do not come from whole °F, and station-years that passed through whole °C are left out. `../hidden-celsius/extract.py` and `build.py` make the counts in `data.npz`.
