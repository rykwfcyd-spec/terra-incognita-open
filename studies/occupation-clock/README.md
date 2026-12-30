# Two predictions can tell time in one machine and fail in another

<!-- summary:start -->
**In short.** One binary record fixes the distribution of predictions in every equilibrium machine. In one such machine two predictions reveal exactly how long the lamp was red between them. In another, even two candidate elapsed times cannot be told apart with certainty. Both use the very same conditional predictions at every state.

`self-checked` · `proof` · `computation` · `partly known` · [Laws, hidden states and energy](../../README.md#laws-hidden-states-and-energy) · [what the labels mean](../../README.md#labels)
<!-- summary:end -->

[Proof and sources](PROOF.md) · [Finite checks](check.py)

A lamp switches between red and blue. Imagine reading from its internal state the probabilities of every future color sequence. Make this reading twice. Without knowing when either reading was taken, can you recover how long the lamp was red in between?

## What the record fixes

For one binary law, [315 readings at a known spacing](PROOF.md#3-identifying-the-prediction-space-and-the-layer-masks) suffice to fix the distribution of a single prediction throughout the class of continuous-time equilibrium machines. Here one is given the joint probabilities of the readings. The prediction can be expressed in 158 real coordinates. It identifies a point on one of 18 circles. Every point in each machine below is distinguished by its predictions.

## A clock from the angular difference

In the [first machine](PROOF.md#4-a-decoder-with-no-time-input) each circle has its own collection of small angular steps, of rapidly decreasing sizes. The two endpoint angles, raised to selected integer powers, reveal whether an even or odd number of steps occurred at each scale, up to an error tending to zero. For a Poisson clock this parity has an average that determines its running time. A different subsequence gives the total time in each circle.

One set of formulas works with probability one on all intervals. Summing the results gives elapsed time and the time in each color. This relies on exact real numbers. Tiny errors can alter an arbitrarily long tail of the readout.

## Losing the clock

Only seven positive angular frequencies are needed in the largest circle space. A [replacement using seven pairs of step sizes](PROOF.md#5-two-other-motions-with-exactly-the-same-predictions) keeps the decay of all the required frequencies exactly right. One version has total jump rate below 29. A second leaves room for a small Brownian motion in every circle.

With Brownian motion, any two positive lags give equivalent laws of endpoint pairs. Even with the lag supplied, the red occupation time cannot be recovered exactly. All the machines have the **same state space, stationary distribution, and conditional predictions at each individual state**, and all are reversible. The transition laws of the predictions differ.

This example also [rules out a method](PROOF.md#6-a-limit-of-the-jump-argument-for-a-finite-exponential) for transferring layer switches to the end of a wait in the first machine. The bounded-rate replacement gives [one finite matrix exponential](../finite-sampling/PROOF.md#4-one-finite-exponential-for-every-allowed-gap) above any prescribed positive delay.

## Finite precision and information

With the [first $`b`$ binary digits](PRECISION.md) of the local angle and the layer at each end, the first machine has optimal mean squared error of order $`1/\sqrt b`$. A new spacing of the tiny angular steps improves this to $`1/b`$ with exactly the same conditional predictions. With the heat replacement there is a positive error floor. This applies both to elapsed time on a fixed positive compact interval and to red occupation at a fixed known lag.

The $`1/b`$ order is optimal for every equilibrium realization of this record as a lower bound, even if the final hidden state is given in full. For elapsed time the lower bound holds for any reversible Markov semigroup in the stated setting. The first clock also achieves that order if allowed to choose which $`b`$ bits to retain from an exact prediction. The necessary input resolution and the output size are different resources.

## Reproduction

Run **python -B check.py** in this folder. The calculation checks the dimensions, decay intervals, interpolation polynomials, rate bounds and a finite parity identity using exact arithmetic. The infinite limit and the claims about all competing machines are proved in [the mathematical argument](PROOF.md).
