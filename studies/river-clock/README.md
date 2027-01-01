# How much of a nighttime flow rise can an upstream release explain?

<!-- summary:start -->
**In short.** A winter release upstream may explain most of the nighttime rise in Boulder Creek. A routing model still attributes about 83% of the contrast to the release after capping predictions and treating missing inputs adversely.

`self-checked` · `computation` · `data` · `partly known` · [Weather, earthquakes and other data](../../README.md#weather-earthquakes-and-other-data) · [what the labels mean](../../README.md#labels)

The full proofs are written in Japanese.
<!-- summary:end -->

## Result

In the clear-winter calculation for 75th Street the estimated release contribution is 15.76 cubic feet per second against a night–day difference of 18.93. The upstream predictor reduces squared error by about 41% in the routing comparison.

## Method and scope

Use hourly trapezoidal flow averages at 75th Street. The compressed input starts on 1987-01-01 in local standard time. Source is positive excess at Orodell from 16 to 24 h over the median from noon to 16 h, requiring four unflagged samples per hour. For each of the preceding, current and following days require valid precipitation at Boulder or Gross Reservoir and no rain or trace at either reporting gauge (GHCN-Daily). Require a NASA POWER all-sky to clear-sky surface shortwave ratio of at least 0.8 on both the current and preceding days. Fit centered changes between successive noon-to-noon records from November through March, holding out one winter at a time. Lags run from 2 to 12 hours and the sum of weights cannot exceed one. The model transfers changes in the upstream evening wave using nonnegative lag weights fitted on other winters. Cap predicted contributions at total flow. For adverse missing inputs, minimize the contrast over the allowed arrival windows. For each clear day subtract the mean from 06 to 18 h from the mean over the remaining hours. Missing previous evenings receive the full observed flow at 06–12 h and zero elsewhere. Missing current evenings receive zero. Compare the modeled night–day difference H with its observed counterpart A, averaging winters equally. In the routing file compare residual sum of squares with basis at gauge 06730200 and compare with the control gauge 06727500. The control uses the same prediction direction.

The attributed share depends on the routing model. This winter comparison does not measure daylight saving effects or isolate all human water use.

The [offline calculation](check.py) refits the model from [hourly inputs](winters.npz). Published summaries include [boulder-route.csv](boulder-route.csv), [boulder-sensitivity.csv](boulder-sensitivity.csv), [boulder-forecast.csv](boulder-forecast.csv), [boulder-jackknife.csv](boulder-jackknife.csv). The reported gains use all eligible pairs, including cloudy days. Processing the original observations is a separate step.

[Orodell telemetry](https://dwr.state.co.us/Rest/GET/api/v2/telemetrystations/telemetrytimeserieshour) · [Observation archive](https://waterdata.usgs.gov/monitoring-location/USGS-06730200/) · [Background](https://journals.ametsoc.org/view/journals/hydr/3/5/1525-7541_2002_003_0591_saspid_2_0_co_2.xml)

[Daily precipitation](https://www.ncei.noaa.gov/products/land-based-station/global-historical-climatology-network-daily) and [solar data](https://power.larc.nasa.gov/)

## Partial advances

[Within-hour advances](partial-volume.md) can reverse a majority attribution without crossing an hour boundary. Hourly totals give a sharp minimum under unrestricted pulse shapes. Finer readings can impose an additional transport cost.
