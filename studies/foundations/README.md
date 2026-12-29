# What can a two-color lamp tell us about hidden motion?

<!-- summary:start -->
**In short.** A lamp can give precisely the same color probabilities whether or not a current circulates inside the box. Even the smallest machines that produce the signal can have any finite nonnegative entropy production rate. Knowing independently that the machine is in equilibrium fixes the variance of a hidden rate.

`self-checked` · `proof` · `partly known` · [Laws, hidden states and energy](../../README.md#laws-hidden-states-and-energy) · [what the labels mean](../../README.md#labels)
<!-- summary:end -->

[Hidden mechanisms · Part 1 of 6](../../series/hidden-mechanisms/README.md) · [全6編の案内](../../series/hidden-mechanisms/README.ja.md)

![Two machines with three states, two red and one blue. Both give the same colour probabilities. The first has equal rates in both directions on every link. The second carries a net current of one half.](figure.svg)

[Proof and sources](PROOF.md) · [Offline calculation](check.py)

Suppose we know the probability of every finite sequence of lamp colors at every choice of times. If we also know the machine inside has as few states as possible, can we tell whether it is in equilibrium?

**Even the smallest machines can disagree.** One law for a red and blue lamp needs three states. A machine at equilibrium and a machine carrying a steady current both attain that minimum. In fact every finite nonnegative entropy production rate occurs at this size, with all six directed rates positive and the same stationary weights. Under an independent assumption of equilibrium, the same law determines a variance of hidden transition rates in every finite realization.

## What is being compared?

An **observation law** lists probabilities for a specified set of readings. Here the readings are colors at arbitrary finite sets of times. A run at one choice of times gives just one string. Fix the candidate class as well. Here it consists of stationary continuous-time Markov chains with finitely many states, each displaying one fixed color. All hidden variables are even under time reversal.

A **realization** is a candidate giving precisely that law. Two candidates are **observationally equivalent** if all the specified probabilities agree. A realization is **state-minimal** if no realization in the class has fewer states of positive stationary mass. A property is **forced** if realizations exist and every one of them has the property. A quantity is **identified** when realizations exist and all give it the same value. Asking what is forced only at minimum size restricts the comparison to the minimizers. Two of them with different currents already settle the opening question.

The same quantifier appears in [partial identification](https://tamer.scholars.harvard.edu/sites/g/files/omnuum7756/files/tamer/files/klinetamer-are-aug2022.pdf#page=5) and [data informativity](https://arxiv.org/pdf/1908.00468#page=3). Here a candidate includes a continuous-time clock and a map from hidden states to colors. The [prediction-law study](../all-equilibria/PROOF.md#8-relation-to-prior-work) explains how reversibility constrains the whole set.

## Two machines that pass every color test

Call the red states 1 and 2, and the blue state 3. The following rates are per unit time. All three states have stationary probability 1/3 in both machines.

- At equilibrium, the rates in both directions are 3 between the red states, 2 between state 1 and blue, and 4 between state 2 and blue.
- In the second machine, the rates around the cycle 1 → 2 → 3 → 1 are 15/4, 5 and 5/2. The rates on the same edges in reverse are 9/4, 7/2 and 1.

The second machine sends a net current of 1/2 around the cycle. Its entropy production rate is (1/2) log(125/21) in natural units per unit time. At equilibrium both quantities vanish. The color law is unchanged, even when the time gaps between readings vary. A linear change of coordinates mixes only the two red states and cancels between consecutive readings. The current flows through the same three states needed to produce the color law. The [proof](PROOF.md) gives the transformation and classifies the entire family with uniform stationary weights.

## Why a smaller machine cannot work

Write C(t) for the probability of blue at both time zero and time t. Its value and first two right derivatives at zero are 1/3, −2 and 56/3. A two-state chain with one state of each color would need rates 6 out of blue and 3 into blue. Those rates give a second derivative of 18. One state cannot show both colors. This excludes all smaller machines and makes no assumption of equilibrium.

With colors fixed by the state, take any positive spacing and the exact joint distribution of three consecutive readings. A [matrix built from these probabilities](PROOF.md#3-the-state-minimum-and-the-complete-uniform-family) has rank three. This rules out smaller machines.

What if a state can display either color at random? In a standard hidden Markov model, **four readings in distribution suffice for the same lower bound**. Compare events on the first two readings with events on the last two. The [matrix for these disjoint pairs](PROOF.md#realization-and-dimension) still has rank three. This argument avoids treating a single random reading as two independent ones.

Knowing the minimum size leaves open which machine generated the record. Among the uniform three-state realizations, taking a reverse rate arbitrarily close to zero makes the entropy production arbitrarily large while the entire observed law stays fixed.

## What equilibrium adds

Pick a time at stationarity, condition on red, and ask for the total rate from the actual hidden state into blue. This is a random variable because the red state is hidden. **Its mean is 3 and its variance is 1 in every finite equilibrium realization of this law**, including ones with additional states. In the circulating example the mean is still 3 and the variance is 4.

How much freedom remains? The [sharp bounds for this lamp](../all-equilibria/PROOF.md#61-the-exact-range-of-a-third-moment) determine exactly which distributions of the rate occur when the stationary masses are free. Even fixing that distribution leaves room for different mean numbers of jumps.

The extra information comes from a three-time probability. Under detailed balance, given the hidden present, the states one short step before and after have the same conditional distribution and are independent. The probability of blue on both sides of red, divided by the squared step and the probability of red, therefore tends to the second moment as the step shrinks. Without detailed balance it measures a product of two different predictions.

The two arguments meet at a fixed spacing. Given red in the middle, take the covariance of the indicators of blue one step before and after. For this law, multiplying that covariance by 4/27 gives the determinant of the [three-reading matrix](PROOF.md#5-a-property-forced-under-equilibrium). Its positivity rules out two states. Equilibrium lets us read the covariance as the variance of a hidden prediction.

For a second calculation, start at an ordinary stationary instant conditioned on red. The probability of **staying red throughout** the next interval has second derivative 10 at zero. The probability of **red at the end** has second derivative 28 because blue visits and returns count too. Both first derivatives are −3. The [proof](PROOF.md#5-a-property-forced-under-equilibrium) explains why the curvature for uninterrupted red gives the same average product of forward and reversed rates as the three-time measurement.

The small-gap argument assumes a whole range of times. There is a second route. If equilibrium is known, the [joint law at five consecutive readings](PROOF.md#five-readings-for-the-equilibrium-example) at any one positive spacing suffices for this example. Reflected pairs of three-reading events fit in those five readings. They determine how the equilibrium model predicts colors at every spacing, so we can take the small-gap limit. The spacing must be known to infer rates in physical units. A machine running twice as fast and read twice as often gives the same sampled words.

How many of the five readings have to be used together? [Pairs at every lag can still miss a difference](PROOF.md#what-pairs-miss-in-equilibrium). A second three-state equilibrium chain has only one red state. Every pair probability is the same, yet the conditional rate variance is zero. At three states exactly two color laws fit all those pairs, depending on which color has a single state. Uniform weights force blue to have one state. To determine the entire law in finite equilibrium, it suffices to know the blue marginal, the probabilities of blue at both ends of gaps of one through four steps, and one triple. That triple is blue, red, blue at consecutive readings. So three readings at a time are necessary and sufficient here, using several choices of times.

Equilibrium alone still allows different three-state machines. If we require both equilibrium and uniform stationary weights at minimum size, the rates are fixed up to swapping the red states. These implications concern an independently specified model class. The colors by themselves cannot certify equilibrium.

**Is the unique smallest machine inside every larger one?** Keep equilibrium and uniform weights, and allow more states. In [a fifteen-state realization](PROOF.md#a-unique-minimum-need-not-be-a-factor) the rates into blue from red states are 5/2 and 5. Their variance is still one. The smallest machine would require rates 2 and 4. No grouping of the fifteen states can give the smaller machine while preserving both the colors and the predictions from each hidden state.

**What if reversing time may exchange states?** Join the circulating machine to its mirror image by a two-way link between their blue states. The [six-state machine](PROOF.md#if-reversal-may-exchange-states) has the same color law, and reversing time is the same as exchanging the two halves. The variance is now 17/8. The value 1 needs detailed balance with every state kept in place.

There is also a way to change the experiment. Let an extra sensor distinguish red state 1 from red state 2 without altering the dynamics. The rate from state 1 into blue is 2 in the equilibrium example and 1 in the circulating example. The [short-gap formula](PROOF.md#changing-the-observations) now determines every rate. Merely adjusting the sampling times in response to previous colors leaves the two machines indistinguishable.

We could even use the sensor **only at the start**. Compare the chances of seeing blue after the same fixed delay, starting from one red state or the other. For any positive delay the gap between those probabilities in the circulating machine is exactly twice the gap in the equilibrium machine. This comparison requires the probabilities for the two starting states.

## Prior work

Classifying all smallest hidden machines behind a given process is part of the realization problem stated by [Picci and van Schuppen](https://ir.cwi.nl/pub/2049/2049D.pdf#page=2). For equilibrium machines, Klein asked whether every stationary process with reflection positivity comes from a symmetric Markov process. [Arveson](https://www.isibang.ac.in/~soumyashant/misc/collected-works-of-arveson/1980s/1986_Markov_operators_and_OS-positive_processes.pdf#page=60) constructed discrete-time processes that do not. These studies start with a law that has an equilibrium realization and ask what all its realizations share. The [comparison](PROOF.md#the-realization-problem-and-symmetric-extensions) gives the definitions.

[Gilbert](https://doi.org/10.1214/aoms/1177706199) bounded the length of record that determines the law of a hidden chain with a known number of states. [Ito, Amari and Kobayashi](https://doi.org/10.1109/18.119690) settled by linear algebra when two finite chains look the same. The [proof](PROOF.md#equivalence-and-identification) relates both results to this lamp.

[Petkov's Theorem 3.1](https://hexagonmath.org/pdf/2611.00658v1#page=3) also gives a minimal equilibrium realization for this law. Its [rank condition](PROOF.md#equilibrium-at-minimum-size) holds with two colors and rank three. The question here is how different the machines of that same minimum size can be.

[Bruno, Yang and Pearson](https://pmc.ncbi.nlm.nih.gov/articles/PMC1088360/) already noted that models with identical statistics can differ on detailed balance. Their rank counts independent transitions between the two colors. Here it is one, while the rank of the past and future probability matrix is three. The [visit densities](PROOF.md#durations-start-at-a-switch) give an equivalent equilibrium chain even without a direct link between the red states.

[Amann, Schmiedl and Seifert](https://arxiv.org/pdf/1001.0528v1#page=2) already determined a region where equilibrium and nonequilibrium three-state models can agree on the two-color law. This example falls inside that region. [Siekmann, Section 3.4.2](https://arxiv.org/pdf/2510.26728v1#page=21) gives rate formulas for precisely this type of three-state model. Fixing the stationary weights to be equal recovers the family here.

[Ehrich](https://arxiv.org/pdf/2105.08803v2#page=14) observed numerically in a four-state discrete-time model that the upper range of entropy production appeared unbounded as one edge became nearly one-way. Here we prove the divergence and the full range for a continuous-time model at the minimum number of states.

Applying [Larget's canonical construction](PROOF.md#a-unique-canonical-matrix-and-different-generators) gives exactly the same matrix for both machines. It contains negative off-diagonal entries. This unique description of the observations cannot itself serve as a matrix of transition rates.

[Kienker](https://pubmed.ncbi.nlm.nih.gov/2471201/) established the color-preserving similarity argument for aggregated chains. [Gassiat, Cleynen and Robin](https://arxiv.org/pdf/1306.4657#page=3) prove hidden Markov model identifiability under assumptions including linearly independent emission distributions. The two red states here have identical emissions. The discrete-time similarity studied by [Weiss and Nadler](https://proceedings.mlr.press/v37/weiss15.pdf#page=4) applies at every sampling interval with the same change of coordinates.

[Fredkin and Rice](https://nvlpubs.nist.gov/nistpubs/jres/090/jresv90n6p517_A1b.pdf#page=2) measure a visit from entry. In our equilibrium reference the rate of entering blue just after a red visit begins is 10/3. At a typical instant conditioned on red it is 3. [Dobrynin and Stroujkova, supplement S5](https://arxiv.org/pdf/2611.24898v1#page=16) give the rate-product identity for the probability of no switch. Here we condition on red and can also obtain the average product from three readings at shrinking gaps. [Skinner and Dunkel](https://arxiv.org/abs/2105.08681) minimize entropy production subject to observed statistics. [Aznagulov](https://arxiv.org/abs/2609.14623) studies exact thermodynamic realization of a prescribed process. The [comparison in the paper](PROOF.md#7-relation-to-prior-work-and-terminology) substitutes our rates into the earlier formulas and separates the parametrization from the conclusions about entropy production and variance.

## What the script checks

Run `python check.py` in this directory with Python 3.10 or later. The script uses only the standard library and exact rational arithmetic for the generators, stationarity, equivalence, minimum size, current and hidden moments. It checks the identities behind the whole uniform family as well as the individual examples. The proof explains how these finite calculations imply equality at every time and which conclusions require equilibrium.
