# Could Lake Erie gauges resolve the Tonga pressure wave?

<!-- summary:start -->
**In short.** A pressure wave crossed Lake Erie in opposite directions on successive days. The first water-level changes did not reverse at both ports. Adding the predicted signal, reversing it or leaving it out can give exactly the same rounded readings at both ports.

`self-checked` · `proof` · `computation` · `data` · `partly known` · [Weather, earthquakes and other data](../../README.md#weather-earthquakes-and-other-data) · [what the labels mean](../../README.md#labels)
<!-- summary:end -->

## Did the first changes reverse?

The pressure-only prediction was a fall at Toledo and a rise at Buffalo on 15 January 2022, with the signs reversed on 16 January. The observed changes in that order were $-1,-1,-4,+8$ mm. The comparison specified before reading the levels required enough sensitivity to detect the predicted response before using sign disagreement against it. That condition failed.

The passage centers were 15:12 and 05:36 UTC. At each port shift the pressure onset by the fitted travel time. Compare the first six-minute report at or after onset with the latest earlier report whose centered three-minute interval ends no later than onset. The [series](response.csv) contains the observations and predictions at six stations from 96 minutes before to 54 minutes after each center.

## A common background

Let $Y_j$ be a published integer millimetre level and $H_j$ the pressure response. A common background $b_j$ must put every $b_j+gH_j$ for the proposed gains $g$ inside the same rounding cell. Away from ties this is possible exactly when the range of $gH_j$ is less than a millimetre. Subtract the midpoint of the extreme signals from $Y_j$. This allows a separate background at each time, fixed across gains.

For all 104 readings at the two ports the largest absolute response was $0.41036282$ mm. Taking $b_j=Y_j$ works for both signs and zero. Across the 305 available readings out of 312 on the full coast, the peak was $0.5272688$ mm. Taking $b_j=Y_j-H_j/2$ works for zero and unit gain. At the peak opposite signs span more than a millimetre, so the stronger statement fails there.

## Sensitivity on earlier days

[The comparison](contrast.py) fits six-minute increments on January one through five using previous levels, pressure and wind stress proxies. It applies the same linear water-level filter to the predicted wave. For each earlier pair of windows at the observed separation it reproduces the event's missing observations, replacing unavailable lagged levels by earlier values and omitting increments with a missing endpoint.

Use the next four days to estimate the covariance of filtered increments, shrinking it thirty percent toward its diagonal. Weight by the inverse covariance times the filtered template, normalized so a unit injection adds one to the score. Use January ten through fourteen to calibrate the score. Subtracting the central ninety-five percent empirical range from the event score gives a range containing zero and one for both ports together and for all stations. Adding a unit template to the control scores exceeds their original ninety-fifth percentile in fewer than seven percent of cases in either comparison. These overlapping controls measure sensitivity under the sampled backgrounds.

## Reconstructing the response

The [source list](inputs.csv) gives the [Iowa Environmental Mesonet](https://mesonet.agron.iastate.edu/request/asos/1min.phtml) minute pressures, [NOAA CO-OPS](https://api.tidesandcurrents.noaa.gov/api/prod/) records and [Lake Erie elevations](https://doi.org/10.7289/V5KS6PHK). The pressure calculation uses the separation of forcing components discussed in [the Lake Erie meteotsunami reconstruction](https://doi.org/10.1002/2015JC010883).

For each passage fit the planar delay maximizing coherent energy of bandpassed airport pressures. Align stations, subtract a thirty-minute Gaussian smooth, remove the pre-arrival offset and taper the median residual. Use the first crossing of a tenth of a hectopascal, 47 and 26 minutes before the respective centers. On the largest connected wet basin of the three-arcsecond grid start at rest and integrate

$$
\eta_{tt}=\nabla\cdot[gh\nabla(\eta+p/(\rho g))].
$$

Here $h$ is depth and $p$ pressure. The stencil uses harmonic face depths and zero boundary flux. Each face exchanges equal and opposite amounts. The largest eigenvalue of the negative spatial operator is at most four times gravity times maximum depth times the sum of inverse squared mesh widths by the row-sum bound. The time step stays below the centered scheme's stability limit. Average the nearest wet cell over three minutes at each report.

Run `python extract.py DIRECTORY` and `python controls.py DIRECTORY` here on the listed files to rebuild the pressure series and control arrays. The grid integration uses Numba. The offline check uses the saved response and recomputes the comparison and rounding margins.
