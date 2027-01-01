# Predicting phase at one station from counts at the other

<!-- summary:start -->
**In short.** Keep only phase counts in short blocks at two photon detectors. A prediction using the other station’s phase and a rotation fitted on earlier counts beat three alternatives on later data. Both stations met the error target in 22 of 24 recordings.

`self-checked` · `proof` · `computation` · `data` · `partly known` · [Weather, earthquakes and other data](../../README.md#weather-earthquakes-and-other-data) · [what the labels mean](../../README.md#labels)
<!-- summary:end -->

## A prediction without matching photons

Keep eight counts per station per microsecond, one for each eighth of the 100 ns cycle. Discard which of the ten cycles an arrival belonged to. Does the other station's phase still help? In 24 held-out recordings, using the other station's phase with a fitted rotation gave about twelve percent of the squared error from using the station's own phase.

Use the [Weihs et al. archive](https://zenodo.org/records/7185335), scanblue and scanred runs 100 through 103 for exploration and 110 through 121 for prediction. The following rules were fixed before reading the individual test timestamps. The early and late halves are $[0.001,2.401)$ and $[2.401,4.801)$ seconds. Each station must cover the end and contribute arrivals in both halves. All runs met those conditions.

## Predictors and failures

Give phase bin $j=0,\ldots,7$ mark $z_j=\exp(2\pi i(j+1/2)/8)$. Let $N$ count arrivals and $Z$ sum marks. For each width $w$ in microseconds, take differences between successive nonoverlapping pairs of blocks, aligned to the start of each half. Sum over pairs within that half.

$$
C=\sum\Delta N_A\Delta N_B,\quad F=\sum\Delta Z_A\overline{\Delta Z_B},\quad
S_A=\sum(\Delta Z_A-m_A\Delta N_A)\Delta N_B.
$$

Exchange stations for $S_B$. The $m$ values are early mean marks. With width one, let $G=F/C$ in the early half and $D=(S_A,S_B)/C$ in the late half. Predict $D$ by $P=(Gm_B,\bar Gm_A)$. Both denominators were positive on every run. These differences are [Haar wavelet covariance](https://doi.org/10.1029/2000JD900110) products. The rotation is a fitted predictor.

The first target required at least 19 runs with both counts $C$ over 1500, both mean magnitudes strictly between $0.08$ and $0.17$, $|G|>0.70$ and both absolute errors below $0.08$. **22 passed.** Bob exceeded the error cutoff in scanblue120 and scanred117.

Sum squared errors over both stations and all runs. Compared with predicting zero, predicting the local means, and reversing the rotations, the ratios were $0.14202$, $0.11782$ and $0.10032$. The respective ceilings were $0.22$, $0.25$ and $0.50$.

## What changes with block width?

For independent identically distributed slots with finite fourth moments take $X=Z_A-m_AN_A$ and $Y=N_B$ with fixed $m_A$. Write $V_X,V_Y$ for variances using squared modulus, and $K$ for covariance. For $T$ slots, widths $w,W$ with $2w$ dividing $W$ and $2W$ dividing $T$,

$$
E|S_A(W)-S_A(w)|^2=2T(W+w)(V_XV_Y+|K|^2).
$$

Indeed each contrast uses a vector $h$ with equal positive and negative halves and zeros outside the pair. Centering leaves contrasts unchanged. The mean of each sum is $TK$. In the covariance of products for vectors $h,l$, conjugating the second product, the two cross pairings give $(h\cdot l)^2(V_X V_Y+|K|^2)$. The remaining fourth cumulant multiplies $\sum h_i^2 l_i^2$. Summing over vectors gives the same cumulant term $T$ times at every width pairing, so it cancels. Different widths are orthogonal by alignment. Within a width only equal vectors contribute, giving $2Tw$ or $2TW$.

For the third prediction replace $V_X$ by the early sum of squared distances of marks from their mean divided by $T$, use the other station's early count per slot for $V_Y$, and omit the squared covariance. Pool late squared changes over both directions and all runs. For successive widths 1, 4, 16 and 64 the observed to predicted ratios were about $1.25345$, $0.88545$ and $0.88282$, inside the specified interval $(0.5,1.6)$. The coarsest change exceeded eight times the finest as predicted. The approximation ignores dependence across slots.

## Reproduction

The timestamps come from [G. Weihs et al., Phys. Rev. Lett. 81, 5039 (1998)](https://doi.org/10.1103/PhysRevLett.81.5039). The [CC BY 4.0 licence](https://creativecommons.org/licenses/by/4.0/) covers the source data.

[The extraction](extract.py) reads the big-endian V files under Alice and Bob from the [CC BY 4.0 dataset](https://zenodo.org/records/7185335). Run it with the parent folder as argument. [Source hashes](sources.log) give the run, station, timestamp count and SHA-256 of each input. The derived archive stores eight marginal counts per side and integer cross-products of the two eight-component differences. Multiplying these matrices by the marks or by ones gives every contrast used by [the calculation](check.py).
