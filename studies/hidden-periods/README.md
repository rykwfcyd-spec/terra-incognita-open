# Which source periods can stationary records hide?

<!-- summary:start -->
**In short.** Two stationary detector records with independent false positives can hide exactly the sets of least periods that are countable unions of compact sets and closed under positive integer multiples. The records can even be ergodic.

`self-checked` · `proof` · `computation` · `partly known` · [Laws, hidden states and energy](../../README.md#laws-hidden-states-and-energy) · [what the labels mean](../../README.md#labels)

The full proofs are written in Japanese.
<!-- summary:end -->

## Two exact clocks and staggered counts

Use simple events on the whole line with locally finite diffuse mean positive on every open interval. Detect each event independently across events and devices with positive time-dependent probabilities. Each background process is simple, has diffuse locally finite mean and is independent of the source, detections and other backgrounds. Compare full joint record laws with known physical time.

With three detectors the ratio of triple to pair coincidence measures recovers each detection probability. With two, [the ambiguity](poisson-part.md) is confined to a region of independent Poisson input. The possible independent Poisson summands in d count coordinates form [an arbitrary nonempty compact downward closed set](poisson-regions.md). Even the midpoint of two admissible rates can fail, as the [coefficient check](check.py) illustrates.

For [stationary records](stationary-record.md), one law can allow exactly the positive integer multiples of two or three seconds, excluding one second. Constant sources have no least period.

In a separate [staggered window experiment](classification.md) without false positives, if detection can change on both sides, all subinterval counts are conditionally independent Poisson with one common random multiplier. This is mixing over a rate. Extracting an independent Poisson summand instead factors the generating function.

## Prior work

The Mecke identity characterizes Poisson processes. Applying it on a measurable time region localizes which part of the source can move between explanations.

[Source 1](https://stoch.math.kit.edu/img/Last/lastpenrose2017.pdf)
