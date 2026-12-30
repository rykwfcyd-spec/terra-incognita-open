# How much memory can four readings force?

<!-- summary:start -->
**In short.** A machine in equilibrium shows one symbol at a time. The probabilities of four readings in a row can force every such machine to store a continuous angle, even with three colors and rational probabilities. Three readings never can. Allowing a small error makes a finite machine possible, and we find how its memory and mixing time must grow.

`self-checked` · `proof` · `computation` · `partly known` · [Laws, hidden states and energy](../../README.md#laws-hidden-states-and-energy) · [what the labels mean](../../README.md#labels)
<!-- summary:end -->

[Three readings](TRIPLES.md) · [Twelve symbols](PROOF.md) · [Memory and time](MEMORY.md) · [Three colors](THREE-COLORS.md)

Imagine an observer given the probabilities of all strings of four consecutive symbols from a stationary source. They know nothing about longer strings. Suppose the source is a Markov chain in equilibrium, so that an internal transition and its reverse have the same stationary probability. Could a finite machine in equilibrium have supplied these data?

Sometimes none could. Every four-symbol string can have positive probability while **every** equilibrium explanation stores a continuous angle.

## Three colors are enough for a continuous angle

[An example on three colors](THREE-COLORS.md) uses just 81 positive rational numbers with common denominator 829440. The change of color tells us whether the angle has moved forwards, stayed still or moved backwards. The three probabilities encode the two coordinates on a circle. Every equilibrium explanation shares this process, so no countable equilibrium chain can supply the four readings.

## A twelve-symbol example

At each time draw a layer uniformly from $`0,1,2`$. Carry an angle, initially uniform in turns. Add $`\sqrt2`$ turns on moving from layer 1 to layer 2, subtract it on the reverse edge, and keep the angle otherwise. Emit the layer and two independent signs given the current angle. The sign means are its cosine and sine. This specifies the data exactly. [The formula and proof](PROOF.md#2-the-four-letter-distribution) show that averaging over nine starting angles gives every four-symbol probability, even though no finite equilibrium chain generates them.

The first and third positions measure squared predictions at the middle state, by reversal and conditional independence. The fourth measures a cross term between predictions at adjacent states. Their combination forces a squared rotation error to vanish. Positivity and the dense rotations then pin the predictions to the unit circle.

## How much memory does a tolerance buy?

Measure the discrepancy $`e`$ between four-reading distributions in total variation. Measure time asymmetry $`s`$ by the relative entropy between the stationary internal transition and its reverse. Let $`\epsilon=e+s`$ denote the sum of the two budgets. In the twelve-symbol example, for small positive $`\epsilon`$,

- the minimum state count has order $`\epsilon^{-1/4}`$,
- the fastest mixing time from the worst initial state has order $`\epsilon^{-1/2}`$,
- the least mutual information between internal states $`n`$ steps apart is $`(\tfrac14\log(1/\epsilon)-\tfrac12\log(1+n))_++O(1)`$ in nats, uniformly in $`n`$.

Here mixing uses TV threshold $`1/4`$, ignoring null sets of initial states. One finite chain achieves the three estimates together, including all lags. Either budget may be zero. In particular the data can be matched **exactly** for any positive time asymmetry budget.

With $`r`$ angles and $`d`$ turns on suitable layer edges, the mixing exponent is $`r/(r+d)`$, the state exponent is $`rd/(2(r+d))`$, and the coefficient of $`\log(1+n)`$ is $`d/2`$. Thus every rational mixing exponent strictly between zero and one occurs. See [the mixing argument](PROOF.md) and [simultaneous memory and time bounds](MEMORY.md).

## Why the fourth reading matters

With three consecutive observations every equilibrium record on a finite alphabet has a finite equilibrium realization. If its allowed pairs and triples form a strongly connected aperiodic graph, some such machine mixes in bounded time. Otherwise the shortest mixing time at error $`e`$ has order $`1/e`$, even allowing arbitrary stationary dynamics. [The exact criterion](TRIPLES.md) uses a nonnegative factorization at each middle symbol. In particular none of the intermediate powers above occurs at three positions.

## Limits

The results concern the exact distribution of a short record. Estimating that distribution from a finite sample is a separate problem. The constants in the orders above are not determined.

## What the script checks

[The script](check.py) recomputes all 81 three-color probabilities in rational arithmetic.
