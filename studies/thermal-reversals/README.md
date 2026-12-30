# Frequency alone can reverse mean heat flow infinitely often

<!-- summary:start -->
**In short.** Drive opposite faces of a symmetric slab a quarter cycle apart. With a fixed amplitude, increasing frequency reverses the mean heat flow infinitely many times.

`self-checked` · `proof` · `partly known` · [Laws, hidden states and energy](../../README.md#laws-hidden-states-and-energy) · [what the labels mean](../../README.md#labels)

The full proofs are written in Japanese.
<!-- summary:end -->

[Proof](PROOF.md)

## Result

Heat both faces of a slab up and down with the same rhythm and the same average, one a quarter period behind the other. The slab is symmetric, but its central layer conducts heat differently when it is warmer. On average heat then flows steadily through the slab.

Which way? It depends on the frequency alone. As the frequency rises the mean flow reverses **again and again without end**. The thickness of the central layer sets the spacing of the reversals, with exactly one near each expected position at high frequency.

## How it works

The mean flow compares the squared temperature waves at the two edges of the central layer. Waves arriving from the two faces interfere there, and their relative phase turns with frequency.

## Limits

The mean flow shrinks exponentially with frequency. The slab follows the Fourier heat equation with conductivity linear in temperature and constant heat capacity.

## What the script checks

[The script](check.py) evaluates the error bound at an explicit thickness and checks that it is smaller than the signal.
