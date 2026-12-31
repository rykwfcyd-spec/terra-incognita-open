# Can eclipse timing distinguish local cooling from an upwind delay?

<!-- summary:start -->
**In short.** A small spatial variation in local delay can reproduce the onset times predicted from upwind shading. Allowing local thresholds to vary also matches both ends of the predicted interval.

`self-checked` · `computation` · `data` · `prior work unclear` · [Weather, earthquakes and other data](../../README.md#weather-earthquakes-and-other-data) · [what the labels mean](../../README.md#labels)

The full proofs are written in Japanese.
<!-- summary:end -->

## Result

For 273 selected stations during the April 2024 eclipse, the least spatial Lipschitz bound matching the modeled onset shifts is about 0.678 seconds per kilometer.

## Method and scope

Use Iowa Environmental Mesonet five-minute reports from April 8 and NASA eclipse elements. Use 18 h TDT as polynomial origin. Subtract 70.6 seconds for UT and subtract the corresponding sidereal rotation from the hour angle. Find the rising crossing of 15% obscuration. Require at least five valid reports in each window (30 minutes before onset and minutes 20–50 after), including a cloud base at or below 6500 feet in the first window. Use mean prior wind to displace the site by twenty minutes of travel. For onset alone the largest absolute difference of the resulting shifts divided by the station distance is necessary. Taking the minimum of cones with that slope centered on the measured shifts attains it. For both endpoints solve for a time translation giving identical local obscuration at the two displaced times, then use that common value as the threshold. The shifts are signed relative to a common baseline. The extreme pair is BFI and RNT. All fitted thresholds differ from 0.15 by less than 0.0021. The calculation checks crossing directions one second to either side.

Separating the two mechanisms requires independent information about local delays or the paths of the air masses.

The [offline calculation](check.py) starts from [eclipse8.csv](eclipse8.csv).

[Station reports](https://mesonet.agron.iastate.edu/request/download.phtml) · [Eclipse elements](https://eclipse.gsfc.nasa.gov/SEbeselm/SEbeselm2001/SE2024Apr08Tbeselm.html) · [Cloud response](https://www.nature.com/articles/s43247-024-01213-0)

## Three eclipses at the same airports

At 350 airports with repeated observations, a single response delay per airport reproduces both upwind crossings across eclipses on a five-minute reporting grid. With a one-second grid and the same fixed threshold, just 6 airports match. These are predictions for an ideal instrument.

Including airports observed once brings the sample to 681. Allowing one common local threshold to vary, the infimum of the required spatial gradient lies between 0.109890 and 0.109891 seconds per kilometer. A separate fit minimizes the largest delay correction, which must reach about 12.925 seconds. The threshold is fitted to the predicted times.

Actual cloud reports pool earlier measurements. The time until low cloud drops out of the reports is consistent with either a purely local response or the full upwind timing shift in the within-airport regression.

[Derivation and observed comparison](REPEATED.md) · [Station calculations](repeated.py) · [Additional reports](reports.npz)
