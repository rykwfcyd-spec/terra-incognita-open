# When does yesterday’s rain make today count as wet?

<!-- summary:start -->
**In short.** A partly filled bucket can tip in a shower too small to fill it. On later UK records a model carrying water forward predicted wet days better than resetting the bucket, but allowing for showers missed by the comparison gauge reversed the ranking. Two nearby gauges give bounds on how much water had to be there already.

`self-checked` · `proof` · `computation` · `data` · `partly known` · [Weather, earthquakes and other data](../../README.md#weather-earthquakes-and-other-data) · [what the labels mean](../../README.md#labels)
<!-- summary:end -->

## Two ways to predict a wet day

A gauge records a tip when the water reaches a threshold $T$. Does a weather-dependent loss between showers predict detections better than emptying the bucket each time? The two comparisons specified before scoring were absolute errors in the fraction of weak showers detected and in the number of wet days relative to the weighing gauge. The reference count cancels in the second error. Predictions use contemporaneous weather and reference rain.

In Britain the bucket detected 229 of 541 weak showers and registered 740 wet days out of 1540. Starting empty predicted about 115 detections and 676 days. Carrying water with fitted losses gave 248 and 707. Carrying it without loss gave 299 and 737, closest on days. A ridge logistic regression using rain, weather, season, location and recent history beat the fitted bucket on both individual Brier scores.

The bucket registered rain on 49 days when the reference did not, and missed 104 days with reference rain. Replace the probability on each reference-dry day by the training frequency of a tip on such days at that site. The empty model now predicts 754 days and the fitted model 785. This sensitivity comparison reverses the ranking.

In Austria 20 of 746 weak showers registered and 130 of 224 days were wet. The corresponding predictions for empty and fitted buckets were about 8 and 10 detections. Both predicted about 92 days, with less than two thousandths of a day separating them.

## What the model carries forward

Use unflagged records with both gauges and temperature available. Split positive weighing readings at an hour of intervening zeros. Score events with a valid extra reading on each side and at least four degrees Celsius throughout. Weak means positive and below one tip. Score complete days above the same inclusive temperature cutoff. British dates use the start of each half hour in GMT. Austrian dates use the reported ten-minute midpoints during May through October within the [documented operating dates](https://epic.awi.de/id/eprint/35481/1/Vernagtbach_technical_comments_2002-2012.pdf).

[The prediction code](rain_forecast.py) uses a grid of thousandths of a millimetre. The site steps in that unit are 199, 197 and 202 for CHIMN, SHEEP and WADDN, and 96 for Vernagtbach. British inflows use discrepancies between the weighing gauge and a scaled third gauge at the nearest training amounts, including ties. Austrian inflows use net rises capped by reference totals and empirical ratios from large events. Each candidate inflow gets equal weight.

Start each continuous warm record within a site-year uniformly over residual cells. Between events shift mass toward zero by the integrated drying dose times a fitted coefficient in tips. Interpolate fractional shifts between adjacent cells and absorb any excess at zero. Dose per hour is vapour pressure deficit in kPa times one plus wind speed in metres per second divided by three, plus nonnegative solar flux in watts per square metre divided by 200. Select the smallest minimizer of training weak-event Brier loss over zero and $2^{j/3}$ for integer $-30\le j\le9$. For a tip, add inflow and retain the remainder modulo $T$. For daily detection also propagate the mass of paths with no tip yet that day, splitting inflows across midnight by cumulative reference amounts. The empty comparator starts each event at zero.

Among linked weak British showers with complete weather, mean predicted residuals in thousandths of a millimetre were 95, 88, 61 and 24 for gaps of one to three, three to twelve, twelve to twenty-four and at least twenty-four hours, with upper ends excluded. Using the weighing reading directly or the scaled third gauge alone selects zero loss. The fitted coefficient depends on the inflow model.

## How much carry is unavoidable?

A separate sensitivity analysis uses both British reference totals, sorted as $x\le z$, including the padding for the third gauge. Allow inflow in $[\max(0,x-h),z+h]$ with $h=\delta+z/10$. Join consecutive scored events only across warm valid gaps without intervening rain or tips and with third-gauge coverage. Each chain starts with arbitrary residual in $[0,T)$. Allow any loss up to the stored amount between events and no loss within one event.

For a weak event after the first in its chain, count a gain when it tipped but the same inflow into an empty bucket would not. This requires exactly one tip and inflow below $T$. Compare the fraction gaining after gaps below three hours with the fraction after at least a day. Minimize the number of events released from the inflow bounds before taking extrema.

At $\delta=0.05$ mm the minimum is eight releases. For 120 short and 20 long gaps the sharp difference ranges from $2/120$ to $47/120$. At $0.059$ the lower end reaches zero and at $0.0634$ it reaches $-1/120$. At the original allowance the lower end is $16/376$ without padding, $3/527$ with a two-hour split and padding, and zero with both changes. In training the original bounds are $-173/588$ and $240/588$.

[The recursion](bounds.py) keeps the largest attainable upper endpoint for each release count and score. If the incoming residual ranges over $[0,b)$ and inflow over $[L,U]$, observing $m$ tips leaves

$$
[\max(0,L-mT),\min(T,b+U-mT)).
$$

Split one-tip inflows at $T$ to score the two possibilities. The excluded upper endpoint on the lower branch stays excluded. For a release allow all nonnegative inflows below $(m+1)T$. Before the next event arbitrary loss fills the interval down to zero, so a larger upper endpoint subsumes every smaller one. Empty intervals disappear. Adding independent chain scores and costs gives attainable extrema by induction.

At Waddesdon on 15 September 2025, selected after inspecting the data, the sum of the larger comparison reading in each half hour including one on either side of the day was $0.107$ mm. Under a daily cap of $1.1(0.107)+0.05=0.1677$ mm the single $0.202$ mm tip requires at least $0.0343$ mm at midnight. Without the cap a single full tip of inflow starting empty also fits.

## Records

[Stanley et al., COSMOS-UK](https://doi.org/10.5285/dde10e2b-ee1a-4b2b-a247-176db2f7bb31) under the [Open Government Licence](https://eidc.ac.uk/licences/ogl/plain) supplies training years 2020–2023 and evaluation years 2024–2025. [Escher-Vetter, Braun and Siebers, Vernagtbach](https://doi.org/10.1594/PANGAEA.829530) under [CC BY 3.0](https://creativecommons.org/licenses/by/3.0/) supplies 2002–2008 and 2009–2012 respectively. The archive contains selected columns aligned to regular time grids with missing values masked. Run `python extract.py DIRECTORY` here with the [listed source files](inputs.csv) to rebuild it. [Yazaki](https://www.metsoc.jp/tenki/pdf/1974/1974_01_0013.pdf#page=7) discusses evaporation both inside and upstream of the bucket.
