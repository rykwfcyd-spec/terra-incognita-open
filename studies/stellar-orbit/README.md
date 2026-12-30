# A constant-brightness star can mimic a circular orbit

<!-- summary:start -->
**In short.** A rotating star with fixed dark patches can reproduce the photocenter ellipse and radial velocity of a circular orbit while keeping the total light constant. Finite optimization problems bound the largest amplitude for small light losses.

`self-checked` · `proof` · `computation` · `partly known` · [Laws, hidden states and energy](../../README.md#laws-hidden-states-and-energy) · [what the labels mean](../../README.md#labels)

The full proofs are written in Japanese.
<!-- summary:end -->

[Proof](PROOF.md) · [Worked example](EXAMPLE.md)

## Result

Astronomers find planets by watching a star wobble. A rotating star with dark regions can copy both signs of a circular orbit, the shift of its light and the shift of its spectral lines, while its total brightness stays **exactly constant**.

How large can the false wobble be? When little light is lost, the largest amplitude is proportional to the lost light, with a constant that depends on the tilt of the star. The study gives upper and lower bounds that converge to that constant.

## How it works

A pattern of dark regions is a sum of waves around the star. Smoothing with a positive weight removes the unwanted waves without ever requiring a region brighter than the clean surface.

## Limits

The star rotates rigidly, is seen neither pole on nor edge on, darkens linearly toward its edge and has the same line profile everywhere. Velocities are centroids of the lines. The constant describes the limit of small light loss.

## What the script checks

[The script](check.py) verifies a pair of bounds with integer interval arithmetic. [The example](EXAMPLE.md) gives the command for a tighter pair.
