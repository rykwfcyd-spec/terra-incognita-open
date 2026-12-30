# What a complete thermal spectrum misses about nightside heat

<!-- summary:start -->
**In short.** Even complete thermal spectra at every phase can leave the nightside share of the energy budget uncertain. At half the maximum total emission, identical spectra can give shares ranging from about 29% to 71%.

`self-checked` · `proof` · `partly known` · [Laws, hidden states and energy](../../README.md#laws-hidden-states-and-energy) · [what the labels mean](../../README.md#labels)

The full proofs are written in Japanese.
<!-- summary:end -->

[Proof](PROOF.md) · [Bounds for a given observation](BOUNDS.md)

## Result

A planet always shows its star the same face. Suppose you measure its heat at every wavelength and at every point of its orbit. Do you know how much of the absorbed energy reaches the night side?

Not in general. If the planet absorbs half of the most it could radiate, two temperature maps with identical observations can differ in the night-side share by as much as **√2−1**, about two fifths of all the energy. That is the largest possible gap at this level. The proof gives the gap at every level, says when an observation leaves no ambiguity, and computes the range for each observation.

## How it works

An observer in the plane of the orbit sees equatorial regions face on and polar regions edge on. Moving heat between latitudes can keep the observed light fixed while changing the area that radiates.

## Limits

The maps do not change in time, each point radiates as a black body and temperature has a known upper limit. Eclipse mapping is not used. The energy balance is global.

## What the script checks

[The script](check.py) evaluates the extreme maps.
