# Two measures of convergence

## Sites and time

Take coordinates in kilometers east and north of each radar. At Nashville use (−21.5, −6) relative to KOHX (36.24722° N, 86.56250° W). In Nebraska use (39.5, 13.5) relative to KUEX (40.32083° N, 98.44194° W). Convert degrees to kilometers with 111.2 for latitude and 111.2 times the cosine of radar latitude for longitude.

Use [NASA's 2017 Besselian elements](https://eclipse.gsfc.nasa.gov/SEbeselm/SEbeselm2001/SE2017Aug21Tbeselm.html) with ΔT = 68.4 seconds and zero elevation. On the five-second UTC grid, minimize separation from the shadow axis in the fundamental plane. The times are 18:28:20 for Nashville and 18:00:55 for Nebraska. Use the same UTC times for the other August days. For sunset use the [NOAA equations](https://gml.noaa.gov/grad/solcalc/solareqns.PDF), with fractional year evaluated at noon and zenith angle 90.833°. The date names the local day even when sunset falls on the next UTC date.

Each key denotes a [Level II volume](https://registry.opendata.aws/noaa-nexrad/). Use the first reflectivity and the first Doppler sweep. Time each scan at the Doppler radial nearest the bearing of the center. Keep offsets from −60 minutes inclusive to +40 minutes exclusive. Omit incomplete sweeps. Hold out the evenings of August 14, 16, 17, 18, 19 and 20 for site selection. Take the maximum in each remaining window that has data.

## Paired gates

For a center at range $`D`$ and bearing $`\theta`$ clockwise from north, take the ray at $`\theta+\arcsin(b/D)`$ and the two ranges $`\sqrt{D^2-b^2}\pm h`$. Use the nearest azimuth in each sweep separately, with a maximum angular error of $`400/m`$ degrees for a sweep of $`m`$ radials. Gate centers start at 2.125 km with spacing 0.25 km.

Keep opposite radial velocities, each greater than 1 and at most 25 m/s in magnitude. Exclude gates with RHO above 0.95 and REF above 5 dBZ together. For each gate the weight is (DREF + 7)/12 clipped to [0,1], using the reflectivity on the Doppler sweep. A missing velocity or DREF gives zero. With $`v`$ half the near velocity minus half the far velocity, multiply both weights by $`\mathrm{sign}(v)`$ and by $`(|v|-3)/6`$ clipped to [0,1]. Thus an outward pair subtracts from the average. Count excluded pairs as zero.

## Area average

Average uniformly in $`(b,h)`$ over $`|b|\le10`$, $`h\ge\max(1.5,|b|/\sqrt3)`$ and $`b^2+h^2\le144`$, with distances in kilometers. The score is constant inside each cell cut out by the ray and gate boundaries. Split the two halves at the azimuth midpoints and tolerance edges of both sweeps. For each range boundary $`g=2+j/4`$, the curves in the positive half are

```math
h=\sqrt{D^2-b^2}-g,\qquad h=g-\sqrt{D^2-b^2}.
```

Split again at their intersections with each other and the limits of the domain. Between splits integrate the difference of each successive pair of curves. For a circular arc of radius $`R`$ the primitive is $`(b\sqrt{R^2-b^2}+R^2\arcsin(b/R))/2`$. Changing the assignment of a boundary changes zero area.

## Morning centers

The [station coordinates and 520 scans](mornings.csv) cover 22 WSR-88D radars in the contiguous United States. From the [station list](https://api.weather.gov/radar/stations) take radars with peak obscuration at least 0.91. Test for totality at the radar and every 5° on circles of radii 35, 70 and 100 km. Keep a radar if any test point lies in totality at any six-second step from seven minutes before its radar maximum to seven minutes after, excluding the right endpoint. Sample the mornings as in the prediction below. KCYS lacks August 17 and 19, so use August 15, 16 and 20 there.

On a half-kilometer grid from −100 to 100 km along each axis, take the nearest radial and gate as above. Codes 0 and 1 denote missing data. Let $`v`$ be radial velocity in m/s and $`Z`$ be DREF in dBZ. Give each point weight $`(Z+17)/20`$ clipped to [0.2,1.5], with −8 for missing $`Z`$. Set the weight to zero for missing velocity, $`|v|>24`$, or the combination $`Z>10`$ and RHO above 0.96.

At radar range $`D`$, try offsets $`r=2.5,5,9,14`$ km satisfying $`r+4<D<100-r`$. Displace the grid point by $`r`$ along the radar ray in each direction, rounding the displacement in each coordinate to the nearest grid step. Use squares centered there with half-width $`\mathrm{round}(0.96r)`$ grid steps, including their edges. Average weight and weighted velocity over each square, counting points outside the grid as zero. Divide the latter mean by the larger of the former and 0.001 to get velocities $`u`$ on the far side and $`l`$ on the near side. With $`w`$ the smaller mean weight, score the pair by

```math
\sqrt{\min(1,4w)}\left(\frac{u-l}{2}-0.22|u+l|\right).
```

Take the positive part of the maximum across offsets and scans each day. Smooth horizontally and vertically with weights proportional to $`\exp(-j^2/2)`$ for integer $`|j|\le4`$, reflecting at the edges. Combine the three daily maps with weight 0.6 on their median and 0.4 on their mean. Keep maxima within a centered 29 by 29 square with score above 2.5 and range strictly between 8 and 96 km. Of 426 maxima, 208 have obscuration above 0.995. Excluding the three calibration radars KOHX, KCAE and KHPX and requiring a range of 13 to 50 km leaves 65 centers.

For each center take two rings with radii [1,6) and [6,14) km on the half-kilometer grid. Let $`c`$ be the cosine between the outward direction from the center and the radar ray. For each sign $`s=\pm1`$, average the following over the part of each ring where $`sc\ge0.55`$.

```math
10^{(\min(Z,26)-16)/10}\,\max\!\left(0,\min\left(1,\frac{sv-4}{8}\right)\right)
```

Count missing $`v`$ or $`Z`$, $`|v|>25`$, $`Z<0`$ or RHO above 0.95 as zero. The geometric means over the two signs give the inner and outer scores $`I_t,O_t`$ at scan start $`t`$. For starts 3 to 23 minutes apart on the same morning take the maximum of $`\sqrt{(I_t-I_{t'})_+(O_{t'}-O_t)_+}`$ with $`t<t'`$, or zero for no pair. The median over three mornings is the expansion score.

## Site prediction on a grid

The [65 morning centers](centers.csv) span 12 radars. The prediction uses the sign of the expansion score and its order for breaking ties.

Use a half-kilometer grid in the domain above, starting at $`b=-10`$ and $`h=1.5`$, with $`h>|b|/\sqrt3`$. This gives 588 pairs. Compare each center to five controls at the same range, rotating the bearing by multiples of 60°. Use the same reference time for the six bearings and the observation time of each bearing. A win requires a peak above the maximum over all control bearings and scans in the window.

- On August 17, 19 and 20, reverse the sign for outward movement. Use the distinct volume starts closest to six-minute targets from 30 minutes before to 24 minutes after sunrise at the radar, among starts from −33 to +27 minutes.
- On the six selection evenings use inward movement in the sunset window. For each candidate take the smaller of its morning and evening medians. Retain the highest value per radar, breaking ties by the morning expansion score.
- Predict a strong inward signal for a retained center if this value exceeds 0.0306, expansion is positive and wins occur on a majority of mornings and a majority of evenings. The threshold comes from the upper five percent of Nashville daytime controls.
- For the eclipse, use radial times within seven minutes of maximum at the center. A hit requires both a win and a peak above 0.0306.

[Daily peaks and bounds](radar-ranges.csv) give the target and the largest control. The grid columns use the nearest gate after projection to Cartesian coordinates. At exact range boundaries, near and far use the shorter or longer gate distance throughout. The minimum and maximum columns allow each tied gate to take either value for every pair. Fix the angular choices and evaluate all combinations at the two ranges before averaging the minimum and maximum pair contributions. Apply the same maxima and medians to the resulting bounds. For a lower bound on wins compare lower target scores to upper control scores, and reverse these bounds for an upper bound.

A candidate can win its radar only if its upper rank is at least the largest lower rank there. These bounds fix the choice at all radars except KPAH, where neither possible center meets the eclipse criterion. The unselected KGSP-2 has an upper eclipse bound above the threshold. Its upper rank is below the lower rank of KGSP-0.

## What motion can identify

Even exact trajectories give ground velocity $`U=W+V`$, the sum of wind and motion relative to air. At height $`z_0`$ above the ground take a smooth function $`\psi(z)`$ equal to $`z-z_0`$ nearby and zero near the ground and above the observed layer. For any smooth horizontal field $`b(x,y,t)`$ localized around the site put

```math
A=(\psi'(z)b,-\psi(z)\nabla_{x,y}\cdot b).
```

This field has zero divergence, vanishes at the ground and equals $`(b,0)`$ at $`z_0`$. Replacing $`W,V`$ by $`W+A,V-A`$ preserves trajectories, surface winds and wind divergence while moving the entire horizontal component $`b`$ between wind and self-propulsion at that height. A wind measurement in the scattering layer would constrain this ambiguity. The last radar return also leaves open whether a scatterer landed or turned away.
