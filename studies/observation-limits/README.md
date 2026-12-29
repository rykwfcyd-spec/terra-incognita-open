# How many times must we read a two-color signal?

<!-- summary:start -->
**In short.** A finite equilibrium machine matches the colors of a diffusing particle at every three times. On one schedule of eleven times, probabilities through order seven and nine eight-time patterns determine the whole sampled law. Nine is the minimum when reversible sampling steps with nonnegative spectrum are allowed.

`self-checked` · `proof` · `computation` · `partly known` · [Laws, hidden states and energy](../../README.md#laws-hidden-states-and-energy) · [what the labels mean](../../README.md#labels)
<!-- summary:end -->

[Hidden mechanisms · Part 4 of 6](../../series\hidden-mechanisms/README.md) · [全6編の案内](../../series\hidden-mechanisms/README.ja.md)

[Proof and certificates](PROOF.md)

Can a finite equilibrium jump process imitate a signal generated with diffusion? **Yes for every triple of times, even with arbitrary real gaps.** One chain with 110 states works for all those triples at once.

How many readings per event suffice to determine the entire signal law in continuous-time equilibrium? The answer depends on which times are available.

- With free choice of times, **four is the minimum**. All sets of up to four readings from 67 consecutive, equally spaced sites suffice.
- On the eleven sites specified below, **at most eight readings** per event suffice.

The number of readings in an event and the number of events to measure are different. Suppose every probability involving up to seven of the eleven sites is given. In a larger class of models for sampled data, **exactly nine additional patterns of eight times are necessary and sufficient**. This minimum concerns the sampled law. The lower bound does not require the competing chains to run in continuous time.

## The signal

A hidden particle travels between four circles, one at each corner of a square. Its angle diffuses on each circle. Crossing one edge adds an irrational fraction of a turn, and crossing back subtracts it. Three exits at one corner have rates that depend on the phase. There is a private waiting place at each of the seven locations. Waiting preserves the phase. The lamp is red (A) or blue (B). Its color changes on every edge. Motion within a circle is invisible. The [model definition](PROOF.md#the-target) specifies the rates and the stationary distribution.

The hidden state follows a stationary Markov process. Its color is fixed by the state. The color sequence itself need not be Markov. Equilibrium means a self-adjoint transition operator in the stationary inner product. In continuous time we require a strongly continuous semigroup. In discrete time the one-step operator must also have nonnegative spectrum. A measurement means an exact probability, such as the probability of seeing A at every time in a chosen set. The color may switch any number of times between readings.

## What triples miss

Given the hidden state at the middle reading, the other two readings are independent. In equilibrium we can predict both with the same forward dynamics. To get the triple probability, multiply these predictions and integrate over the states of the chosen middle color with their stationary weights. A finite model can carry the relevant cosine coordinates across two edges while averaging away the sine coordinates separately. The target cancels those same sine terms when they meet. The two mechanisms give identical triple probabilities.

Four equally spaced readings already distinguish these two models. At sites 0, 6, 12 and 18 on the schedule below, the finite chain's probability of four A readings exceeds the target's by between 2.9654 × 10⁻³² and 2.9655 × 10⁻³². This comparison concerns one competing chain.

The [direct calculation](PROOF-2.md#repeating-the-four-site-calculation-on-all-110-states) uses all 110 states. To inspect the finite model, call `r, d, p, colors = examples.rational_chain()` after `import examples`. The generator is r divided by d and the stationary probabilities are p divided by its sum. A 1 in colors means red. This uses a rational approximation to the angle. The proof bounds the error from that approximation and the subsequent probability calculation.

In continuous time the full law forces a uniformly distributed phase with the circle heat law during residence on each of the four circles. A finite chain cannot contain this coordinate. The conclusion concerns the law of the hidden motion within those regions. It gives no way to read the realized phase from the lamp and leaves room for additional hidden variables.

## Four readings on a longer schedule

Choose any positive spacing. Take all sets of up to four sites among 67 consecutive sites with this spacing. The probabilities of red at every chosen site determine the law at all real times. In particular the 110-state chain cannot reproduce all these probabilities.

The [proof for this schedule](PROOF-2.md#four-readings-with-a-longer-schedule) pairs two past readings with two future readings. This reveals the time evolution of all the relevant coordinates. This leaves open how the color partitions some of these coordinates. The rates into the waiting places distinguish the two routes around the square, and the phase shift lets us separate what each route contributes. This recovers the missing color information. The proof gives a sufficient site count of 67. The minimum it establishes concerns readings per event.

## Nine patterns on eleven sites

Use the times

    (0, 2, 4, 6, 8, 9, 10, 12, 14, 16, 18) × τ,    τ = 2⁻¹².

For each subset of at most seven times, suppose we know the probability of red at all those times. To get the nine additional patterns, **leave out three sites** from the list above.

- Leave out 9 and a pair equally far to its left and right. This gives five patterns. The four that retain both endpoints, 0 and 18, are indispensable even if every other eight-site pattern is measured.
- Leave out one of (2, 14, 18), (2, 10, 16), (4, 10, 14) or (6, 10, 18). This gives four more.

For example, omitting 0, 9 and 18 leaves 2, 4, 6, 8, 10, 12, 14 and 16. Measure the probability of red at all eight retained sites. Knowing these nine probabilities and the lower orders gives every color assignment on each retained set by inclusion-exclusion. A shift or reversal counts as the same pattern. This leaves 696 nonempty patterns through order seven. The nine above bring the total to 705.

### A prediction for a missing pair

To see what these data predict, try to find two sites 11 steps apart. The only odd site is 9 and the longest odd gap is 9. Yet agreement on the 705 probabilities determines even the probability of red at both 0 and 11τ. It lies between 0.5521479454 and 0.5521479455. The higher-order data matter here. Two [30-state continuous-time equilibrium chains](PROOF-2.md#why-the-measured-pairs-alone-cannot-predict-this-gap) match the target at every other integer gap through 18. At gap 11 one is above the target and the other below it by exactly 2⁻³¹⁰. Both still lie within the displayed decimal interval.

The [proof](PROOF.md#why-the-nine-patterns-suffice) covers all color probabilities on the entire τ-grid. In continuous time, equilibrium also fixes the color probabilities between grid points.

Even the complete grid law has an exact [4,102-state reversible realization](PROOF.md#preserving-every-word-under-finite-compression) in discrete time. The need for a diffusing coordinate arises when an equilibrium process must also run between those grid points.

The construction puts 512 equally spaced phases on each circle and builds a half-step matrix L. For paths avoiding the three point leaves, set aside uninterrupted waiting. Use five angular offsets per pair of circles to match the remaining mass and the first two Fourier modes. On returns to the same circle, average this rule with its reflection. Paths that visit a point are accounted for separately. With `import examples`, call `examples.grid_half_row(0)` for the first row of L. Divide the integers by 2⁵⁰⁰ to obtain probabilities with [entry error below 2⁻³²⁰](PROOF-2.md#checking-the-angular-rules). The exact step uses L squared with a correction that leaves the color probabilities unchanged.

### Why eight patterns fail

There are 81 distinct eight-site patterns to choose from. The choice matters. Any nine omitting an indispensable pattern fail in the sampled class. For **every** choice of at most eight, a finite reversible chain with strictly positive transition entries and positive eigenvalues matches all the supplied probabilities while changing some other grid probability. This rules out even a nonlinear test using just those data. A [worked counterexample](PROOF.md#reading-one-lower-bound-witness) holds eight patterns fixed and increases the probability of red at all eight even sites from 2 through 16. This [explicit construction](PROOF.md#a-fixed-perturbation-for-this-example) uses 4,142 states, enough for all the counterexamples. Its parameters can be checked without storing the transition matrix. These state counts are upper bounds.

[One choice of parameters](PROOF.md#common-bounds-for-all-counterexamples) works across the entire lower bound. In every case at least one of the nine probabilities changes by more than 2⁻⁴²⁰³. This small bound certifies a strict change for the constructed examples. Other chains can come arbitrarily close to the target.

Within the chosen nine, suppose the lower orders and eight patterns match the target exactly. If the grid law differs, [the missing probability can move in only one direction](PROOF.md#removing-one-of-the-nine). It must rise for any of the five symmetric patterns and fall for any of the other four. The certificates include a chain realizing each change.

### Limits of the counterexamples

A matrix with positive eigenvalues can have a [logarithm with a negative off-diagonal entry](PROOF.md#why-the-candidate-classes-differ). For the four counterexamples that each omit one indispensable pattern, the obstruction goes further. [Even changing the hidden space](PROOF.md#why-the-four-omission-examples-cannot-run-in-continuous-time) cannot realize any of those four complete grid laws in continuous-time equilibrium. The proof uses two waiting places separated by a long interval of red. The lower bound therefore leaves the minimum against continuous-time candidates undecided.

## Finite precision

For the unmeasured gap of 11 steps, there is an [explicit error bound](PROOF-2.md#a-numerical-prediction-bound-at-an-unobserved-gap). If a sampled candidate's 705 probabilities are each within 10⁻¹² of the target's, its probability of two reds 11 steps apart is within 7 × 10⁻⁶ of the target's. This guarantee concerns the true probabilities. Measurement uncertainty must be included when establishing the premise.

Across the 705 nonempty patterns of the eleven-site test, the 110-state model's largest absolute error in the all-A probability is between 1.9411 × 10⁻³¹ and 1.9412 × 10⁻³¹. When comparing the whole distribution of strings for each pattern, the largest total variation is between 2.5675 × 10⁻³⁰ and 2.5676 × 10⁻³⁰.

If the signal is known to be one of these two, each maximum gives a resolution threshold. In the corresponding distance, a guaranteed error strictly below half the maximum lets us distinguish the pair in every case. At half the maximum the midpoint of the predictions is compatible with both.

From independent records of all eleven readings, deciding between the two with error probabilities summing to at most 1/10 [takes more than 1.39 × 10⁴⁷ records](PROOF-2.md#how-close-is-the-triple-model-on-this-schedule), and 4 × 10⁴⁷ suffice.

In continuous-time equilibrium, errors at most ε in the listed probabilities give prediction errors of order at most ε at any fixed number of other times in a bounded window. The constant depends on the design and window. One [linear combination with exact weights](PROOF.md#compression-to-one-nonnegative-number) also identifies the law by vanishing. If only that statistic is known within ε of zero, prediction errors can be of order √ε.

No positive tolerance on these measurements rules out every finite equilibrium jump model. Replace each circle by n equally spaced points and use faster jumps as n grows. The resulting 8n + 6 states give error below 16/n² for **each color assignment** over the original time span, for n at least 5. For example, n = 4096 gives 32,774 states and error below 2⁻²⁰. This is a constructive upper bound on the error per assignment.

## Using the score

[score.json](score.json) gives weights for all 705 probabilities and a constant. In `weights`, each site list is paired with an integer numerator. The common denominator is 2²⁰⁸. The empty list contributes the constant. To evaluate the score you need only [score.py](score.py), the weight file and the Python standard library. After `import score`, call `score.evaluate(probabilities)` with a dictionary keyed by the nonempty site tuples. Use decimal strings or exact fractions for the values. Each value is the probability of red at all sites in the tuple.

The [coefficient certificate](PROOF-2.md#a-coefficient-file-for-direct-evaluation) gives an error bound. If each input probability has absolute error at most η, the returned value is within **2⁻¹⁸⁵ + 2¹⁵ η** of the exact score. A result above this bound rules out the target. A result below the negative of the bound means that the model assumptions and the reported error bound cannot both hold. An interval containing zero leaves equality undecided. With this normalization, the exact score is zero for the target and between 1.30836 × 10⁻⁴⁰ and 1.30837 × 10⁻⁴⁰ for the 110-state chain.

### What to retain

There is a middle option between keeping the whole vector and keeping just the score. Retain the 696 entries through order seven and the score computed from all 705. If the maximum error in those 696 probabilities is ξ and the exact score is at most e, the error at gap 11 is at most **320e + 6100ξ**. For e use the returned value plus the coefficient and input error bound above. Include any measurement uncertainty in ξ. The [prediction argument](PROOF-2.md#prediction-from-the-measured-marginals) also gives a linear bound in e + ξ for continuous-time predictions at fixed order in a bounded window.

For the target and the 110-state chain, suppose each reported probability may be off by up to 10⁻⁴⁰ in either direction, with no constraint tying the errors together. Keeping all 705 numbers guarantees that we can tell the models apart. For this particular pair, the largest all-A difference occurs at six sites, so the 696 lower-order entries alone give the same threshold. If we keep just the weighted sum, two different reports can give exactly the same value. The checker constructs such reports with rational entries. The [two error thresholds](PROOF-2.md#resolution-after-retaining-only-the-rounded-score) explain why the way we retain the measurements matters.

Even if each report must come from [one continuous-time equilibrium process](PROOF-2.md#if-every-report-must-be-a-law), the score can agree at that tolerance. Mix the target with a two-state chain, choosing the component once. A mixing probability between 2.975 × 10⁻⁴¹ and 2.976 × 10⁻⁴¹ makes the reported score equal to that of the 110-state chain. This works for the published weights and for the exact statistic, with the mixing probability chosen for the weights in use.

### An example with bounded errors

To try both models from this folder with NumPy, keep the fractions until the final display.

```python
import score
from examples import all_red_probabilities

target = all_red_probabilities()
finite = all_red_probabilities(finite=True)
sites = (0, 6, 12, 18)
print(float(finite[sites] - target[sites]))
print(float(score.evaluate(target)), float(score.evaluate(finite)))
```

The first line shows the four-reading difference. The next line gives the two scores. The displayed target score is slightly negative because of the rounded weights. It lies inside the error bound.

Now treat the finite model's numbers as a report with error at most 10⁻⁴⁰ per probability. Keep the lower orders and the weighted sum. Continue the example with

```python
from examples import gap11_interval

eta = "1e-40"
value = score.evaluate(finite)
low, high = score.interval(value, eta)
lower = {t: p for t, p in finite.items() if len(t) <= 7}
a, b = gap11_interval(lower, value, eta)
print(low < 0 < high)
print(float((a + b) / 2), float((b - a) / 2))
```

The score interval contains zero. The lower-order entries exclude the target, and the [prediction interval for gap 11](PROOF-2.md#using-the-interval-functions) has radius below 1.2 × 10⁻²⁷. It covers every sampled candidate consistent with the retained data and error bound. The finite model itself agrees with the target on every pair. Compute the radius before converting to floating point, since the endpoints round to the same displayed number.

## Limits

Pattern minimality fixes both the eleven-site schedule and the signal. The number nine counts extra patterns once lower orders are available. It gives neither a universal bound on the number of readings nor a minimum for continuous-time competitors. The result concerns a probability law. A single observed color string does not supply that law.

## What the script checks

Run `python -B check.py` in this folder with Python and NumPy. Use Python 3.10 or later with assertions enabled. The check is offline. It rebuilds the 110-state construction, proves its polynomial identities by exact rational evaluation, certifies the three ranks for the longer schedule, recomputes the word coefficients with rounding bounds, and verifies the certificates for the upper and lower pattern counts. Four of the symmetric patterns are indispensable. The script certifies 36 sets of angular weights, checks the basis behind the four individual counterexamples and covers all 1,353,275 choices of eight that contain those four. It also reconstructs each score coefficient, verifies the prediction bound at gap 11 and evaluates the finite approximation bound. The [proof](PROOF.md) explains how the certificates produce actual chains and how continuous-time equilibrium fixes the phase law.

To check the sufficiency and precision calculations without the compressed files, keep all the Python files, [score.json](score.json) and [gap11.json](gap11.json) together. Run

    python -B -c "import check; check.identification()"

This uses the [direct coefficient argument](PROOF-2.md#a-coefficient-file-for-direct-evaluation) for sufficiency. The full run also checks a second proof that the nine patterns suffice and covers every choice below nine. The shorter command alone cannot verify the minimum pattern count.

## Prior work

[Identification from three observations](https://arxiv.org/pdf/1306.4657#page=3) assumes independent emission laws in the linear-algebraic sense. Here many states have exactly the same emission. [Results on pairs of dwell times](https://nvlpubs.nist.gov/nistpubs/jres/090/jresv90n6p517_A1b.pdf#page=3) use the absence of intervening exits, information absent from three isolated readings. [Rank-based reconstruction](https://arxiv.org/pdf/1101.3712#page=17) assumes a rank bound on competing process functions. The [comparison in the proof](PROOF-2.md#relation-to-earlier-results) also covers positive matrix completion and finite Markov realization.

[Petkov's manuscript](https://hexagonmath.org/pdf/2611.00658v1#page=4) gives a six-label example for which the expected value of a statistic stays a positive distance from all finite equilibrium predictions. For the present signal the finite approximations rule out such a margin for the expectation of any statistic of finitely many readings. The distinction is between exact identification and uniform separation.
