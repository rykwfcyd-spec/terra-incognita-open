# Recovering lag covariances from Haar contrasts

<!-- summary:start -->
**In short.** A linear number of block contrasts attains the optimal error order for any offset budget. Changing one width reduces endpoint variance when measurements share a record.

`self-checked` · `proof` · `computation` · `data` · `partly known` · [Weather, earthquakes and other data](../../README.md#weather-earthquakes-and-other-data) · [what the labels mean](../../README.md#labels)

The full proofs are written in Japanese.
<!-- summary:end -->

## Where to start the second record

Let $g(k)=\mathrm{Cov}(X_0,Y_k)$ for two jointly second-order stationary series. Subtract the sum of the second block of width $w$ from the first. Start the pair at 0 for $X$ and at $h$ for $Y$. The expected product of these differences divided by $2w$ is a [Haar cross-covariance](https://doi.org/10.1029/2000JD900110).

[Inversion](width-inversion.md) uses the second differences of triangular sums. Two distinct offsets with all integer widths suffice when $g$ decays. With only powers of two, any finite set of offsets misses some differences between finite nonnegative sequences.

Suppose $g$ vanishes outside $[-K,K]$, with $K$ a positive integer. For $n=2K+1$, [exact recovery](width-finite.md) needs at least $n$ measurements. Offset $K$ and widths $1,\ldots,2K,4K$ attain this minimum. The worst amplification of maximum absolute measurement error into maximum absolute reconstruction error grows linearly in $K$. Restricting offsets to 0 and 1 costs quadratic growth even with every width.

For at most $r$ distinct offsets, $1\le r\le n$, the least possible amplification has order

$$
\min\{n,(n/r)\log(2+\log(n/r))\}.
$$

[Offset placement](width-placement.md) gives both bounds. A [finite design](width-budget.md) attains this order with only $O(n)$ offset and width pairs. Each pair measures one expectation.

## Which widths share the data?

In the [cyclic Poisson model](width-noise.md) of length $T>16K$, replacing the final width $4K$ by $2K+1$ bounds each component variance by a constant times $1/T$ for bounded intensities. All widths use the same record. With the original final width the endpoint variance grows at least as $K/T$ even for independent streams of unit intensity.

[Photon timestamps](width-photons.md) give a separate comparison of sample variances. At $K=64$ the original widths gave about 39 times the variance of adjacent widths after adjusting for count rates. Using different sections for the three adjacent widths gave about 641311 times the variance. The true lag profile is unknown.

## Reproduction

The timestamps come from [G. Weihs et al., Phys. Rev. Lett. 81, 5039 (1998)](https://doi.org/10.1103/PhysRevLett.81.5039). The [CC BY 4.0 licence](https://creativecommons.org/licenses/by/4.0/) covers the source data.

Run `python extract.py DIRECTORY` with the Alice and Bob folders from the [CC BY 4.0 timestamp archive](https://zenodo.org/records/7185335) under DIRECTORY. [Extraction](extract.py) stores gaps between successive occupied time slots, including zeros for repeated reports. [The calculation](check.py) reads the included archive offline. It reports scanblue and scanred runs 122–125, the full set used to choose the thresholds 122–133 and the held-out set 134–140 in that order. The shared-pair correction missed its target on the first eight runs. All three predictions passed on the fourteen held-out runs.
