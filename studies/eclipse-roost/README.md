# A brief radar convergence near a Nashville roost

<!-- summary:start -->
**In short.** A radar signal near a site selected from morning movements briefly converged near maximum eclipse. Its peak exceeded the daytime controls and that evening's peak at the same site.

`self-checked` · `computation` · `data` · `prior work unclear` · [Weather, earthquakes and other data](../../README.md#weather-earthquakes-and-other-data) · [what the labels mean](../../README.md#labels)
<!-- summary:end -->

## Result

Near Nashville (KOHX), the eclipse peak of 0.12935 exceeded the largest peak across 30 other daytime windows (0.05724), the same evening's peak (0.08904) and the median of 25 evenings (0.03431). At the Nebraska site (KUEX), the peak of 0.02695 exceeded all 29 available daytime controls but fell below the same evening (0.03350) and the median of 24 evenings (0.03660).

## Which center did the prediction pick?

A rule based on morning and evening movements picked one center per radar from 65 candidates at 12 radars. KUEX-4 was the only selected center with a strong prediction. Its grid score of 0.03366 within seven minutes of maximum eclipse beat the threshold of 0.0306 and all five rotated controls. The next candidate at that radar, KUEX-3, met the baseline strength criteria and missed during the eclipse. At a different radar, KLSX-1 passed the eclipse test outside the selection.

Some grid points lie exactly between two radar gates. Choosing the nearer gate throughout or the farther one throughout changes 9 of 650 individual comparisons. Even allowing either choice separately at each tied gate, KUEX-4 keeps the highest rank at its radar and a peak above 0.033545. It remains the only hit among the selected centers. [Selection rule and bounds](METHOD.md#site-prediction-on-a-grid)

## Method and scope

The prediction uses a grid. The comparison with whole evenings uses a uniform area average chosen after seeing the grid results. Both scores pair opposite radial velocities on one ray through the region around a morning center. Inward motion adds to the score, outward motion subtracts. The longer comparison takes the peak from 60 minutes before to 40 minutes after the reference time in August 2017. [Time, gates and area calculation](METHOD.md)

The radar identifies convergence. Even exact trajectories and surface winds permit [different amounts of motion relative to air](METHOD.md#what-motion-can-identify). Species and landing remain unknown.

[Daily comparisons](check.py) use the [Nashville](area-KOHX-scans.csv) and [Nebraska](area-KUEX-scans.csv) scan scores. The prediction uses the [candidate centers](centers.csv) and [grid scores with bounds](radar-ranges.csv).

[Observation archive](https://registry.opendata.aws/noaa-nexrad/) · [BirdCast](https://birdcast.org/eclipse/) · [Earlier radar analysis of the eclipse](https://pubmed.ncbi.nlm.nih.gov/30429244/)
