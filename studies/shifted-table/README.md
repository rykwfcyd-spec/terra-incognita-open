# For decades, New Year's Eve in Romania carried July temperatures

<!-- summary:start -->
**In short.** In eleven Romanian series of daily lows, the value filed under 31 December fits 31 July. Reading empty calendar cells against a list of valid dates explains the month-end shifts. The rule maps 11,444 values to new dates. The repair program records both sources when they conflict.

`self-checked` · `data` · `no match found` · [Weather, earthquakes and other data](../../README.md#weather-earthquakes-and-other-data) · [what the labels mean](../../README.md#labels)
<!-- summary:end -->

![The row for day 31 in a table with one column per month. Five cells are empty. Reading all cells in order against a list of the seven real dates gives 31 December the value of 31 July.](figure.svg)

## Question

In the European climate collection ECA&D, the low of 31 December 1935 at Arad is 12.0 °C. Is that a warm night or a value from another day?

## The rule

It is the value of 31 July. The pattern fits a table with a row for each day of the month and a column for each month. Such a table has empty cells for 30 February, 31 April and other dates that do not exist. In this reconstruction the cells are read one by one, empty ones included, while the dates came from a list without those days. From the first empty cell on, every value in the row slid to a later month.

| row | what the file holds |
|---|---|
| days 1–28, and day 29 in leap years | correct |
| day 30, and day 29 in other years | March is empty; April holds March, May holds April, and so on to December, which holds November |
| day 31 | March, July and October are empty; May holds March, August holds May, December holds July |

The own values of 29 December (outside leap years), 30 December, 31 August, 31 October and 31 December are lost.

## The empty cells give it away

The rule names the dates that must be empty. In the affected years there are 2,907 of them, counting only months for which the same source has the 28th. The only numeric entries are zeros. Their quality flags mark them valid, but the flags cannot distinguish measurements from placeholders. In the years after the affected period, up to 1999, all 1,488 such dates are filled.

Seven of the 2,907 hold a number, and it is 0.0 °C each time: 29 March 1900, at all seven series that reach back to that year. By the rule this date receives the cell of 29 February 1900, a day that did not exist.

In 117 cases ECA&D has filled the empty date from another source. At Targu Jiu and Turnu Magurele this hides the gaps in the years from 1982 to 1993; they show only when each source is read separately.

## The weather agrees

**The right month.** The rule moves values in 21 ways, one for each pair of day and month. For each, the stored lows were compared with the highs of the same day of every month, averaged over that day and the day before. The month named by the rule fits best in all 21 cases, with correlations from 0.45 to 0.73. For the month in the file they lie between −0.12 and 0.12.

**Impossible days.** A daily low cannot lie above the high of the same day. Eight of the series have highs for comparison. Among their shifted values this happens on 869 of 6,417 days (13.5%). After they are put back it happens on 0 of 5,140 days. The dates with a matching high change, so these are separate comparisons.

**Smooth month ends.** The mean change of the low from one day to the next is 2.20 °C on days 5–25. Around month ends it is 4.71 °C as stored and 2.08 °C after repair. Each of the ten independent series shows the same drop.

## Which records are affected

| ECA&D | GHCN-Daily | station | years | shifted values |
|---|---|---|---|---|
| 217 | ROE00100829 | Arad | 1896–1960 | 903 |
| 218 | ROE00100898 | Baia Mare | 1896–1993 | 1,621 |
| 219 | ROE00108889 | Bucharest Baneasa | 1929–1960 | 600 |
| 220 | ROE00100900 | Buzau | 1896–1960 | 903 |
| 221 | ROE00100901 | Calarasi | 1898–1960 | 1,156 |
| 222 | ROE00100902 | Cluj-Napoca | 1921–1960 | 611 |
| 223 | ROE00100903 | Drobeta-Turnu Severin | 1896–1960 | 1,170 |
| 224 | ROE00100904 | Targu Jiu | 1899–1993 | 1,690 |
| 225 | ROE00100905 | Turnu Magurele | 1896–1993 | 1,599 |
| 226 | ROM00015280 | Omu Peak | 1928–1960 | 591 |
| 267 | | Bucharest Filaret, a copy of 219 | 1929–1960 | 600 |

Together these are 11,444 values, of which 9,826 (86%) are flagged as valid in ECA&D. GHCN-Daily holds the same number on all 10,844 shifted dates of the first ten series. The same list for programs is [affected.csv](affected.csv).

## What it does to averages

Where the own value of a date is still available, the stored one differs by 5.1 °C on average, by 5 °C or more on 43% of the days, and by up to 31.0 °C.

| monthly mean of the low, stored minus repaired | Mar | Apr | May | Jun | Sep | Oct | Nov | Dec |
|---|---|---|---|---|---|---|---|---|
| °C | −0.28 | −0.27 | −0.52 | −0.14 | +0.25 | +0.27 | +0.33 | +0.60 |

In the other four months the error is at most 0.07 °C.

The error stops after 1960 in eight series and after 1993 in three. A trend computed across those years contains a step that the weather did not make. Monthly extremes suffer more: one July night can stand as the mildest night of December.

## Repair

[repair.py](repair.py) puts the values back in a file of either collection and sets the lost dates to missing:

    python repair.py TN_STAID000217.txt fixed.txt
    python repair.py ROE00100829.dly fixed.dly

Use a new output filename and keep the original. Only the affected source (E in GHCN-Daily) moves within the affected years. Where a restored value displaces a different source, the output uses the restored value and an adjacent .conflicts.csv stores the station, date and both ECA&D rows or both eight-character GHCN fields. This choice does not establish which source is more reliable. Values keep their quality flags, so flags that were set because a value sat on the wrong date move with it.

## A second table: Galway

At Galway, Ireland (ECA&D 441, GHCN-Daily EIE00101859), the low of 14 July equals that of 13 July in 78 of 79 years between 1861 and 1951, and the high in 77 of 77. On other days this happens in 10% and 14% of cases. On 7–12 July the daily changes of the low follow Dublin's changes of the next day (correlations 0.18 to 0.43) and not those of the same day (−0.16 to 0.06): the lows of that week are entered one day early. `repair.py` does not change this series.

## Prior work

[Durre and co-authors (2010)](https://doi.org/10.1175/2010JAMC2375.1) describe the automatic checks of GHCN-Daily. They look for repeated months and years, and a single day taken from another month passes them. The [list of known issues](https://surfobs.climate.copernicus.eu/userguidance/known_issues_eobs.php) of E-OBS, the gridded data built from ECA&D, does not name these stations.

## Data

[ECA&D](https://www.ecad.eu/dailydata/predefinedseries.php), blended daily minimum temperature, files of 11 December 2026, and [GHCN-Daily](https://www.ncei.noaa.gov/pub/data/ghcn/daily/), version of 2026-12-25. ECA&D offers its data for non-commercial research and education. This folder contains no temperature series: `data.npz` holds counts, sums and correlations made by `build.py`, and `repair.py` works on your own copy of the files. The highs used for comparison come from GHCN-Daily; Targu Jiu and Turnu Magurele have none there for the affected years.
