# A central gap is worst for seeing three transits

<!-- summary:start -->
**In short.** A single interruption in the middle minimizes the chance of detecting three transits. Some periods tie at every placement, and no placement maximizes the chance at all periods.

`self-checked` · `proof` · `partly known` · [Algorithms and computation](../../README.md#algorithms-and-computation) · [what the labels mean](../../README.md#labels)

The full proofs are written in Japanese.
<!-- summary:end -->

## Result

For an observing interval of length two, a gap shorter than one quarter and periods strictly between zero and one, the midpoint is always a minimizer. All placements tie up to period one half and at two thirds.

## Method and scope

Only phases with exactly three transits can lose a detection when the period exceeds one half. Folding the interruption onto the phase circle gives every maximizing position by containment of the shorter arc.

Transits are instantaneous with uniform initial phase and perfect detection outside the gap.

[Proof](PROOF.md) · [Examples](check.py)

[Window functions](https://www.astronomy.ohio-state.edu/gaudi.1/yields.pdf) · [Scaling K2](https://doi.org/10.3847/1538-3881/ab7448)
