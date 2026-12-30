# One waveform can hide circulation until high order

<!-- summary:start -->
**In short.** A single time signal changes growth at all sites with distinct fixed sensitivities. The order at which reversing the signal first reveals circulation can increase with the number of sites.

`self-checked` · `proof` · `partly known` · [Networks and what observers can see](../../README.md#networks-and-what-observers-can-see) · [what the labels mean](../../README.md#labels)

The full proofs are written in Japanese.
<!-- summary:end -->

[Proof](PROOF.md) · [A finite set of waveforms at one period](FINITE.md)

## Result

A population spreads over n sites that react to a changing environment with fixed, distinct sensitivities. You choose one waveform for the whole environment and measure only the total growth rate. Does playing it backwards reveal a circulation?

Expand the difference in powers of the strength of the change. If it vanishes through order **2n−3** for all waveforms, migration obeys detailed balance. No lower order suffices in the worst case, whatever the sensitivities. A finite list of smooth waveforms with one fixed period, chosen in advance, is enough.

## How it works

Reversal compares correlations taken in opposite order. A circulation between the two highest polynomial modes of the sensitivities is invisible to shorter products.

## Limits

The criterion uses exact Taylor coefficients and distinct sensitivities.

## What the script checks

[The script](check.py) finds the first nonzero pairing of the extremal circulation for three to twelve sites.
