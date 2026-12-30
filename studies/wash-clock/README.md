# A river signal follows the change in daylight saving dates

<!-- summary:start -->
**In short.** The dates of the US clock changes moved. At a downstream gauge, dry-day flow patterns shifted farther in the expected direction at the dates actually used than at the alternative dates in nearly every comparison.

`self-checked` · `computation` · `data` · `partly known` · [Weather, earthquakes and other data](../../README.md#weather-earthquakes-and-other-data) · [what the labels mean](../../README.md#labels)
<!-- summary:end -->

## Result

At Three Kids the applied calendar wins 49 of 50 paired season comparisons. The exception is spring 1998.

## Method and scope

Select USGS gauge 09419753. Compare the former April and October dates with the March and November schedule that took effect in 2007. The input spans 1987 through 2025. Dry days require zero unflagged precipitation that day and the day before at Harry Reid airport. Compare standardized half-hour flow curves on matched weekdays a week apart. The peak circular correlation with parabolic interpolation gives advance in minutes, with positive values for earlier peaks. Multiply by the season sign to count a spring advance and an autumn delay positively. Wrap the paired difference to the nearest half-day on either side of zero. Keep a year and season only when both dates have observations.

A single downstream comparison cannot estimate travel times along the reach. A single rain gauge may miss local rain and the contrast does not measure the fraction of water attributable to human use.

The [offline calculation](check.py) starts from [calendar-history.csv](calendar-history.csv). It checks the reported comparison from these inputs. Processing the original observations is a separate step.

[Observation archive](https://waterdata.usgs.gov/monitoring-location/USGS-09419753/) · [Background](https://pubs.usgs.gov/sir/2021/5034/sir20215034.pdf)
