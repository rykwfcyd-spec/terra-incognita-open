# Long stretches of arrival times recur at a fixed offset

<!-- summary:start -->
**In short.** Five photon timing streams contain thousands of consecutive timestamps repeated with a common shift. For each of the four affected runs, no single delay lets even one in two hundred events in both copies on one side find a partner at the other station.

`self-checked` · `proof` · `computation` · `data` · `partly known` · [Weather, earthquakes and other data](../../README.md#weather-earthquakes-and-other-data) · [what the labels mean](../../README.md#labels)
<!-- summary:end -->

## What repeats?

Five of 50 sorted time streams in the [Weihs et al. long-distance data](https://zenodo.org/records/7185335) contain two stretches of at least a thousand consecutive timestamps related by a translation. In all sixteen qualifying index offsets the midpoint of the admissible translation interval lies within a femtosecond of a multiple of 163840 ns. This precision describes arithmetic on saved numbers. The [experimental timing resolution](https://arxiv.org/abs/quant-ph/9810080) is much coarser.

The longest pair in each stream starts at the following zero-based indices.

* Alice 6 — 26443 and 47896, length 21453.
* Bob 6 — 71342 and 92998, length 21656.
* Bob 7 — 1 and 21531, length 5098.
* Bob 8 — 127303 and 148832, length 19626.
* Bob 21 — 29341 and 50732, length 21391.

The first timing comparison used runs 0 and 35 for exploration. A narrow interstation lag comparison passed in 19 of the remaining 23 runs and failed in 6, 7, 8 and 21. A subsequent wider search found repeats in Bob 6, 8 and 21. Before scanning all translations, the predictions were no qualifying repeats in the 42 streams outside those four runs, and at least one further stream with a repeat on the same grid to within one picosecond. Alice 6 and Bob 7 met the second criterion. The 21 runs outside the four are also the sample listed by [Tsurumaru et al.](https://arxiv.org/abs/2309.11117).

## Searching every translation

For sorted times $t$, index offset $d>0$ and tolerance $\epsilon=10^{-13}$ seconds, a translation fits exactly when the range of $t_{i+d}-t_i$ over the stretch is at most $2\epsilon$. The midpoint of the extremes minimizes the maximum residual.

[The extraction](extract.py) rounds the saved binary64 seconds to integer ticks of size $2^{-56}$ seconds. Multiplication by this power of two is exact. Any thousand positions include a multiple of 500 followed by at least 499 further positions. At that anchor the elapsed times over 499 and 31 steps must each agree with their shifted counterparts within $2\epsilon$ plus two ticks of rounding. The integer cutoff 14416 exceeds that bound in ticks. Sort the longer spans, retain every matching later start, and check the shorter span. Split the surviving differences only where a consecutive change exceeds the same cutoff. All sixteen resulting long stretches pass the full exact rational range test, so none needs shortening. No grid assumption enters this search.

## Can both copies match the other station?

For each longest Bob repeat, choose one real lag for both copies. Count timestamps in each copy having an Alice partner within three nanoseconds and maximize the smaller count. The two sets of matched positions may differ. The predicted ceiling was one in two hundred per copy. In runs 6, 7, 8 and 21 the exact maxima are **20, 10, 18 and 19**. These values remain attainable with all partners distinct. A change of lag between copies or an interval outside the partner's recording time would change the comparison.

[The full search](lag_bounds.py) bins Alice times minus first-copy times relative to the first timestamp at width $w=1.25$ ns. The translation $U$ rounded to the repeat grid is an integer number of bins. Rounding both inputs to $w/1024$, floating arithmetic below 64 seconds and the verified translation residual together cost less than one hundredth of a nanosecond. A hit therefore lies within $3.01$ ns of the common center, or of that center plus $U$ for the second copy. Twice this radius is less than five bins. Six consecutive bins starting at the bin of the left endpoint cover the whole interval. The smaller of the two six-bin pair counts separated by $U/w$ bounds the attainable minimum, including when one event has several partners.

The streamed histograms cover 100314841246 input pairs. Each row above the retention threshold on both sides stores the start bin and its upper bound. [Refinement](refine.py) uses the same rounded coordinates to find candidate pairs and returns to the original times for every exact lag interval. Each pair contributes a closed interval of radius three nanoseconds. A maximum occurs at some left endpoint since sliding a common lag left to the latest active start preserves every active pair. The check counts distinct Bob indices there and exhibits disjoint pairs at the same value. All omitted bounds, including those below the retention threshold, are no larger than the exhibited values.

## Reproduction

The timestamps come from [G. Weihs et al., Phys. Rev. Lett. 81, 5039 (1998)](https://doi.org/10.1103/PhysRevLett.81.5039). The [CC BY 4.0 licence](https://creativecommons.org/licenses/by/4.0/) covers the source data.

[Stream hashes](streams.csv) identify the two sides of 25 runs. Use the big-endian binary64 V files from the [CC BY 4.0 archive](https://zenodo.org/records/7185335), placed directly under Alice and Bob. Run 35 uses alice.dat and bob.dat from the [teaching distribution](https://isy.gitlab-pages.liu.se/staff/janla64/Bell_timing.html). The included excerpts are sorted pairs of segments from runs 6, 7, 8 and 21. The remaining files contain derived counts, bounds and lag coordinates.

From this folder run the following to rebuild the inputs. Histogram generation uses Numba. The offline check reads the retained segments and bounds and evaluates the exact intervals.

```text
python extract.py ARCHIVE TEACHING
python lag_bounds.py ARCHIVE
python refine.py ARCHIVE 6 7 8 21
python check.py
```

## Coincidence windows

[The phase deficit](widths.md) persisted at both widths in nineteen of twenty-three held-out runs. A wider search trained on the opening second recovered none of the four misses. Selected peaks in one missed run lie on a common time grid.
