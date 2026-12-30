# How much could inspection delays shift the cherry blossom trend?

<!-- summary:start -->
**In short.** Suppose an observer confirmed that the flowering threshold had not been reached on the preceding working day. Even adverse delays then keep the adjusted trend within the original confidence interval. Missing one more working day removes that guarantee.

`self-checked` · `computation` · `data` · `partly known` · [Weather, earthquakes and other data](../../README.md#weather-earthquakes-and-other-data) · [what the labels mean](../../README.md#labels)
<!-- summary:end -->

## Result

For 4103 dates at 58 stations from 1953 through 2025, the conditional range of advances is 0.8715 to 1.5101 days per decade.

## Method and scope

Average departures from fixed station normals within each year. Regress the annual means on year with an intercept. Compare the maximum possible correction with the original two-sided 95% Student interval half-width. For each date allow the full lag back to the preceding ordinary weekday excluding holidays. Choose the maximum or zero lag separately by the sign of the slope weight. This attains both endpoints because there are no cross-date constraints.

These are bounds on the adjusted point estimate. Historical inspection logs are missing, so the actual delay and its trend remain unknown.

The [offline calculation](check.py) starts from [sakura004.csv](sakura004.csv), [sakura-holidays.csv](sakura-holidays.csv).

[JMA flowering dates](https://www.data.jma.go.jp/sakura/data/ruinenchi/004.csv) · [Japanese holiday calendar](https://www8.cao.go.jp/chosei/shukujitsu/syukujitsu.csv) · [Weekday effects](https://www.rie.kanagawa-u.ac.jp/publication/pdf/syohou033.pdf#page=83)

[JMA observation criteria](https://www.data.jma.go.jp/sakura/data/faq.html)
