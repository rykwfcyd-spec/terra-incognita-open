# How much memory can four or five readings force?

<!-- summary:start -->
**In short.** An equilibrium machine shows one symbol at a time. With two colors, four readings can rule out every finite machine and five can rule out every countable one. Both thresholds are sharp. With three colors, even a positive rational distribution of four readings can force a continuous angle. We bound the error on longer records.

`self-checked` · `proof` · `computation` · `partly known` · [Laws, hidden states and energy](../../README.md#laws-hidden-states-and-energy) · [what the labels mean](../../README.md#labels)
<!-- summary:end -->

[Three readings](TRIPLES.md) · [Twelve symbols](PROOF.md) · [Memory and time](MEMORY.md) · [Three colors](THREE-COLORS.md)

Imagine an observer given the probabilities of all strings of four consecutive symbols from a stationary source. They know nothing about longer strings. Suppose the source is a Markov chain in equilibrium, so that an internal transition and its reverse have the same stationary probability. Could a finite machine in equilibrium have supplied these data?

Sometimes none could. Every four-symbol string can have positive probability while **every** equilibrium explanation stores a continuous angle.

## Three colors are enough for a continuous angle

[An example on three colors](THREE-COLORS.md) uses just 81 positive rational numbers with common denominator 829440. The change of color tells us whether the angle has moved forwards, stayed still or moved backwards. The three probabilities encode the two coordinates on a circle. Every equilibrium explanation shares this process, so no countable equilibrium chain can supply the four readings. [The binary case](COUNTABLE.md) shows that three colors are minimal.

In the entire process so determined, [the past and future including the present](HALVES.md) each recover the angle. No countable hidden Markov chain can make the whole process even without equilibrium. Without the shared letter, the two sides have only constants exactly in common, but adjacent blocks of length $`n`$ have mutual information $`\tfrac12\log n+O(1)`$ nats. With just the four-symbol distribution and no equilibrium constraint a finite three-letter register suffices.

## Even a binary alphabet can exclude all finite equilibrium models

There is also a [strictly positive binary four-reading law](INFINITE.md) with no finite equilibrium explanation. It can be arbitrarily close to four independent fair bits. A single symbol is trivial and three consecutive readings always admit a finite equilibrium chain. This makes **two symbols and four readings** minimal on both axes.

The proof maximizes an explicit linear statistic of the sixteen word probabilities. The next-color predictions of a maximizer move along ordered paths. Near the center the best shift over four steps is positive. Farther along it becomes negative. Short cycles miss the gain at the center, and even a very rare end of a finite path cannot cross the interval with the opposite shift.

- [Symmetry under exchanging the colors](SYMMETRIC.md) guarantees a finite equilibrium explanation. [A symmetric candidate](EDGE.md) illustrates the obstruction.
- [Every feasible binary four-reading law](COUNTABLE.md) has a countable equilibrium explanation. For the infinite example one can even have finite stationary entropy, yet the worst-start distance stays one at every finite lag in every equilibrium realization.
- [At positive tolerance](RATE.md) the optimal state count is logarithmic in inverse tolerance. The mixing time has at least that order.
- [A distinct family with finite minimizers](BINARY.md) forces exactly $`2N+1`$ states while all sixteen word probabilities stay uniformly positive. Its limit has a finite explanation.

## A fifth bit crosses the countable boundary

[Five readings are necessary and sufficient](FIVE.md) for a binary law to exclude every countable equilibrium explanation. Even distributions unchanged by swapping the colors and arbitrarily close to five independent fair bits can force a continuous angle. The two signs of a step, changing color and staying, act by different reflections. Two successive different reflections turn the angle by an irrational fraction of a circle.

The key is [a statistic of five bits](FIVE.md#2-the-statistic-available-at-five) that penalizes the failure of an **unweighted** neighbor average to follow a wave, as well as large amplitudes and unpredictable branching. [A global inequality](WAVES.md) singles out one irrational orbit. [The convergence proof](WAVES-NEWTON.md) constructs the wave and the derivatives of its bounding function together. A [six-bit construction](SIX.md) uses a [positive eigenfunction](JACOBI.md) and two-step return probabilities.

With five-bit TV and reversal budgets summing to $`\epsilon`$, this example has [optimal state count of order $`\epsilon^{-1/4}`$ and fastest mixing of order $`\epsilon^{-1/2}`$](WAVE-MEMORY.md). The largest possible error of a whole $`n`$-bit distribution, $`n\ge6`$, has order $`\min(1,n\sqrt\epsilon)`$, tending to one if $`n\sqrt\epsilon\to\infty`$. See [the angle estimates](WAVE-CONTROL.md), [extrapolation](WAVE-HORIZON.md), [a step change invisible to first order in the five bits](WAVE-TANGENT.md) and [how to detect the resulting drift](WAVE-DETECTION.md).

## How far do four binary readings extend?

For [one fixed binary law](FOLD.md), all equilibrium explanations share the very same infinite path with a loop at one end. This fixes every longer observed word probability. [Both the state count and mixing time](FOLD-RATE.md) can be reduced to logarithmic order at positive tolerance. From the repository root, reproduce the numerical inequalities and all sixteen probability intervals with Python and its standard library. [The certificate](CERTIFICATE.md) explains the bounds between samples.

    python -B studies/four-readings/check.py

Write $`\epsilon`$ for the sum of the TV budget on four readings and the one-step reversal relative entropy budget. At every length $`n\ge5`$ the largest possible TV discrepancy from the determined law has order
```math
    \min\{1,\sqrt{n\epsilon}+n\epsilon^\alpha\},
                    \qquad \alpha\simeq0.96510.
```
It tends to one for $`n\epsilon^\alpha\to\infty`$. The [upper estimate](HORIZON.md) resolves two ratios deep along the path, the loss of stationary mass and the shrinkage of prediction spacing. The [lower bound](DETECTION.md) detects both a small change near the beginning of the path and rare interchanges of distant edges, using only bits.

## A twelve-symbol example

At each time draw a layer uniformly from $`0,1,2`$. Carry an angle, initially uniform in turns. Add $`\sqrt2`$ turns on moving from layer 1 to layer 2, subtract it on the reverse edge, and keep the angle otherwise. Emit the layer and two independent signs given the current angle. The sign means are its cosine and sine. This specifies the data exactly. [The formula and proof](PROOF.md#2-the-four-letter-distribution) show that averaging over nine starting angles gives every four-symbol probability, even though no finite equilibrium chain generates them.

The first and third positions measure squared predictions at the middle state, by reversal and conditional independence. The fourth measures a cross term between predictions at adjacent states. Their combination forces a squared rotation error to vanish. Positivity and the dense rotations then pin the predictions to the unit circle.

## How much memory does a tolerance buy?

Measure the discrepancy $`e`$ between four-reading distributions in total variation. Measure time asymmetry $`s`$ by the relative entropy between the stationary internal transition and its reverse. Let $`\epsilon=e+s`$ denote the sum of the two budgets. In the twelve-symbol example, for small positive $`\epsilon`$,

- the minimum state count has order $`\epsilon^{-1/4}`$,
- the fastest mixing time from the worst initial state has order $`\epsilon^{-1/2}`$,
- the least mutual information between internal states $`n`$ steps apart is $`(\tfrac14\log(1/\epsilon)-\tfrac12\log(1+n))_++O(1)`$ in nats, uniformly in $`n`$.

Here mixing uses TV threshold $`1/4`$, ignoring null sets of initial states. One finite chain achieves the three estimates together, including all lags. Either budget may be zero. In particular the data can be matched **exactly** for any positive time asymmetry budget.

With $`r`$ angles and $`d`$ turns on suitable layer edges, the mixing exponent is $`r/(r+d)`$, the state exponent is $`rd/(2(r+d))`$, and the coefficient of $`\log(1+n)`$ is $`d/2`$. Thus every rational mixing exponent strictly between zero and one occurs. See [the mixing argument](PROOF.md) [simultaneous memory and time bounds](MEMORY.md) and [how to exchange observation error and time asymmetry](REPAIR.md). The exchange applies to strictly positive, reversal-symmetric stationary records of any fixed length.

## Why the fourth reading matters

With three consecutive observations every equilibrium record on a finite alphabet has a finite equilibrium realization. If its allowed pairs and triples form a strongly connected aperiodic graph, some such machine mixes in bounded time. Otherwise the shortest mixing time at error $`e`$ has order $`1/e`$, even allowing arbitrary stationary dynamics. [The exact criterion](TRIPLES.md) uses a nonnegative factorization at each middle symbol. In particular none of the intermediate powers above occurs at three positions.
