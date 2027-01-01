# Coincidence windows and changing delays

The phase deficit persisted at both window widths in 19 of 23 runs. A ±1 ms search trained on the opening second failed in all four remaining runs.

## Fixed comparison

Runs 0 and 35 set the thresholds before the other 23 runs were examined. Use all remaining longdist files in [Weihs et al.](https://zenodo.org/records/7185335) ([CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)). [Counts](widths.csv) are derived from sorted timestamps only. To rebuild, put each side's longdist V files under Alice and Bob in DIRECTORY and run `python widths.py DIRECTORY` here. [File hashes](streams.csv) pin the inputs.

Take complete 50 ms blocks up to the earlier final timestamp before alignment. In the first half of the blocks (round down), histogram all B minus A differences within a microsecond in 1 ns bins. Subtract the modal bin centre from B, breaking ties toward smaller lags. In each remaining block choose the other side's two least populated tenths of the 100 ns cycle in the first 25 ms, breaking ties by earlier phase. Call their union E. In the next 25 ms count local tags and all pairs with those tags at half-widths 3, 6, 12, 24 and 48 ns. Pool counts across blocks before dividing. Do this separately on each side.

Let a be the fraction of local tags in E and q the fraction among pairs. For the adjusted fraction subtract mean control counts in both numerator and denominator, shifting the window by ±10, ±20, ±30 and ±40 microseconds. This assumes a stable accidental rate and no signal at those shifts. A nonpositive denominator fails the adjusted comparison.

If background fraction b and subsequent loss r leave a signal with phase distribution R, and false pairs have fraction c, then for each bin the singles and pair proportions satisfy

$$P_i≥(1-b)(1-r)R_i,\qquad Q_i≥(1-c)R_i.$$

This model assumes the preselection signal has the same local phase distribution in singles and candidate true pairs. For fractions below one a common R exists exactly when the sum of the two rescaled bounds' binwise minima reaches one. Fill probability up to each minimum and split each residual in proportion to the required nuisance masses, ignoring zero residuals. Absolute event counts impose separate constraints. Outside E at least $1-q-c$ of the pairs are true. Thus for $c≤0.1$ and $q<0.9$ the combined missing fraction $1-(1-b)(1-r)$ is at least

$$\max(0,1-0.9(1-a)/(0.9-q)).$$

Indeed $(1-c)/(1-q-c)$ increases with c. Use zero for larger q. This bound treats measured proportions as exact.

Each rule required at least 18 runs passing on both sides. For prediction 6 the deficit a minus the adjusted fraction had to exceed 0.03 at both 3 and 48 ns. Prediction 7 required the raw bound above 0.025 at 48 ns and separately a control average below 10% of pairs at that width. Each criterion passed in the same 19 runs. Runs 6, 7, 8 and 21 failed. The control comparison alone cannot certify the contamination cap.

## Follow-up on the failures

All four had a zero timestamp on B. After this selection, predictions 8 and 9 required at least three recoveries each. Find the modal lag within ±1 ms in the initial second with 10 ns bins, then refine within ±80 ns on the first half at 1 ns. Require absolute delay above 1 microsecond and more than ten times the mean control count on both sides at 3 ns. The second rule additionally required all width criteria. Both scored zero out of four.

In a search chosen after examining run 8, use B seconds 0, 2, 4, 6, 8, 14, 15 and 16 and extend each A interval by three seconds at each end. These are selected peaks. The offline check tests the arithmetic on the saved lags below. Rebuilding them requires the source files. Use the folding idea in [Ho et al., §3, equations 5–6](https://arxiv.org/pdf/0901.3203). Keeping resolution fixed and varying the modulus, correlate centred 100 ns counts modulo 1048576 and 1049600. Maximize adjacent-bin sums on the first circle and use the second to pick among congruent offsets within four seconds. Refine within 250 ns at 1 ns resolution. The resulting B minus A lags in ns are

    -1872235617.5, -1241615457.5, -622136417.5, -620334177.5,
    -1245547617.5, -1872890977.5, -2492206178.5, -3110374498.5.

All lie within 1 ns of a lattice of step 163840 ns through −35937.5 ns. Even allowing 2 ns per peak, no step above 163840.364 ns fits. The first two differences within successive disjoint pairs are X = 630620160 and Y = 1802240. For a step h above that limit their integer multipliers m and n would obey $1≤n≤10$ and $|nX/Y-m|≤4(X/Y+1)/h<1/11$, impossible since $X/Y=3849/11$ in lowest terms. The spacing describes selected lags and does not identify a device mechanism.
