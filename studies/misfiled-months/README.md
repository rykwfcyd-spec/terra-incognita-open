# Detectors built from a list of possible mistakes find weather sheets filed under the wrong month

<!-- summary:start -->
**In short.** Instead of waiting for a strange value, list the ways a calendar table can be misread and turn each one into a detector. A scan of 38,192 weather stations puts the known Romanian error on top in all ten series and uncovers 14 monthly sheets stored under another month. In Nevada, January 1942 holds July. Existing quality checks flagged 22% of the misplaced temperatures.

`self-checked` · `computation` · `data` · `no match found` · [Weather, earthquakes and other data](../../README.md#weather-earthquakes-and-other-data) · [what the labels mean](../../README.md#labels)
<!-- summary:end -->

![Daily highs at Adaven, Nevada, stored under January 1942. They lie near 32 °C and follow the neighbouring stations of July, not those of January.](figure.svg)

## Question

[Romanian temperatures on the wrong dates](../shifted-table/) came to light because one day of the month looked odd. The rule behind them was worked out afterwards. Can the order be reversed: write down the possible mistakes first, derive a detector from each, and let the detectors find errors that nobody had noticed?

## From a mistake to a detector

A misreading is a map from true dates to stored dates. [misread.py](misread.py) lists 88 of them: day and month exchanged, a table read across instead of down, empty cells read as days, months or days sorted as text, blocks and pairs of months exchanged. Every map yields two tests without further design.

- **Steps.** Weather changes little from one day to the next. Undoing the right misreading makes the steps between neighbouring dates smaller.
- **Season.** Undoing it also brings the values closer to what the station normally has on those dates in other years.

Beside them run 87 sham maps, scrambles that no clerk would produce. A rule counts only where it beats every sham on the same series. Some records improve under the shams too, because their neighbouring days differ more than days further apart.

## The known error comes out on top

The scan covered 38,192 stations and 89,422 series of daily highs, lows and means. In all ten independent Romanian series the row-by-row reading of empty cells ranks first, with scores from 17.6 to 33.9. The best sham on those series reaches 1.7.

## Fourteen sheets under the wrong month

For pairs of months, 1,043 candidates could be compared with up to ten stations within 300 km. The comparison uses only the day-to-day pattern inside a month: means are removed, so the season cannot produce a match. The same sheets compared with ten unrelated months set the threshold. At a correlation of 0.84, 0.84 series are expected to pass by chance; 14 did, in 13 station-years. Temperatures are in °C.

| station | year | filed under | belongs to | mean high stored | neighbours, filed month | neighbours, named month |
|---|---|---|---|---|---|---|
| Otter Falls, Yukon | 2012 | March | September | 12.9 | −0.9 | 13.1 |
| Ejido San Miguel, Mexico | 1985 | November | September | 32.7 | 24.9 | 32.3 |
| Presa Venustiano Carranza, Mexico | 1954 | March | May | 30.9 | 28.5 | 32.7 |
| Tamazunchale, Mexico | 1995 | September | November | 27.2 | 32.5 | 26.4 |
| Tamazunchale, Mexico | 1995 | November | September | 34.4 | 26.4 | 32.5 |
| Guaymas, Mexico | 1984 | September | November | 29.0 | 36.9 | 28.7 |
| Black River Pumps, Arizona | 1999 | October | June | 30.4 | 20.0 | 24.5 |
| Guffey, Idaho | 1918 | October | July | 33.7 | 19.2 | 33.2 |
| Charlotte Hall, Maryland | 1941 | February | April | 21.1 | 5.8 | 21.2 |
| Quitman, Mississippi | 1976 | November | September | 30.1 | 15.3 | 29.3 |
| Mineral Spring, Missouri | 1902 | September | December | 5.0 | 25.5 | 7.2 |
| Adaven, Nevada | 1942 | January | July | 32.1 | 4.7 | 33.5 |
| Willow City, North Dakota | 1894 | September | December | −3.0 | 19.6 | −5.0 |
| East Portal, Utah | 1922 | March | June | 22.4 | 6.7 | 29.0 |

Thirteen of the sheets sit alone and the month they belong to is empty. At Tamazunchale the two months changed places. For every sheet, both the highs and the lows fit the named month better than any of the other eleven. Twelve of these 28 comparisons use an element that played no part in passing the threshold.

Together the sheets hold 819 temperatures under a wrong month. The quality checks of GHCN-Daily flagged 183 of them (22%). At Adaven none of the January highs, near 32 °C, carries a flag. The list for programs is [misfiled.csv](misfiled.csv).

## Rain names the same month

Rain took no part in the search. Ten sheets have at least three rainy days and enough neighbours. In nine of them, the rainy days match the neighbours' rainy days of the named month better than those of any other month. At East Portal the named month comes second of twelve.

## What the detectors cannot see

Each rule was planted for a single year in 828 intact station records.

| planted error | found, with the right rule |
|---|---|
| table read across | 98.3% |
| day and month exchanged | 97.0% |
| half-years exchanged | 84.7% |
| empty cells, row by row | 51.2% |
| two months exchanged | 38.5% |
| days sorted as text | 5.1% |
| ten-day blocks exchanged, days reversed, 29 February added or left out | 0.0% |

Untouched records raise an alarm in 0.2% of cases. Errors that keep neighbouring days together and stay within a month leave both tests blind. Exchanged neighbouring months in summer or winter differ too little in season.

## Expectations fixed before the scan

1. *At least eight of ten Romanian stations come out with the right rule.* Ten do. The planned cut, the largest sham score anywhere, was useless: Mexican series whose neighbouring days differ more than days further apart drive it to 53.9 and one series exceeds it. The cut used here compares each series with its own shams.
2. *The median detection rate for one planted year is at least 80%.* It is 39%.
3. *At least one station outside Romania is confirmed by its neighbours.* The planned correlation included the month means. It passed 4.2% of the named pairs and 3.3% of random pairs, so it decides nothing. With the means removed and the threshold set on unrelated months, 13 stations pass.

## Adding a detector

A new kind of mistake needs one line in `rules()`: the order in which cells were read and the order in which dates were assigned. The tests, the pooling over years and the comparison with shams follow from the map.

    python misread.py scan ghcnd_all.tar.gz scan.pkl
    python build.py scan.pkl ghcnd_all.tar.gz ghcnd-stations.txt ghcnd-inventory.txt FOLDER

## Prior work

[Durre and co-authors (2010)](https://doi.org/10.1175/2010JAMC2375.1) describe the checks of GHCN-Daily. Their duplicate check needs the same values in two months, so a sheet whose own month is empty passes it; outlier and neighbour checks judge single days. [GHCN-Monthly](https://www.ncei.noaa.gov/products/land-based-station/global-historical-climatology-network-monthly) looks for a month that repeats the one before.

## Data

[GHCN-Daily](https://www.ncei.noaa.gov/pub/data/ghcn/daily/), version of 2026-12-25. Values that failed quality control are included. `data.npz` holds the scan scores, the correlations of all candidates, the planted tests and the daily values of the 13 station-years with their neighbours' means.
