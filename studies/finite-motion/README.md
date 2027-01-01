# How a two-color record can force a prescribed finite motion

<!-- summary:start -->
**In short.** The lamp is red during a walk on a pentagon and blue in each vertex’s private room. Entry rates are equal and return rates differ. For continuous-time equilibrium models with one color per state, the exact probabilities of all strings of nineteen readings at any fixed positive spacing force the entire ten-state chain. The construction extends to any finite reversible chain with positive stationary masses, with the reading count set by its size.

`self-checked` · `Lean` · `proof` · `computation` · `partly known` · [Laws, hidden states and energy](../../README.md#laws-hidden-states-and-energy) · [what the labels mean](../../README.md#labels)

The full proofs are written in Japanese.
<!-- summary:end -->

[Hidden mechanisms · Part 2 of 6](../../series/hidden-mechanisms/README.md) · [全6編の案内](../../series/hidden-mechanisms/README.ja.md)

![Five red vertices in a ring, each with a private blue room. All walking and entry rates are one. The return rates from the rooms are 1 to 5, which makes the vertices distinguishable.](figure.svg)

[Proof](PROOF.md) · [Offline calculation](check.py)

A particle walks on a pentagon. The lamp stays red at every vertex. Could another equilibrium model reproduce the lamp's behavior without containing that walk? **We can make this impossible** by giving each vertex a private blue waiting room with its own return rate.

## The pentagon

From vertex $i$ the particle jumps to each of its two neighbors at rate one. It also enters room $i$ at rate one. From there it returns only to $i$, at rate $i$ for $i=1,\ldots,5$. Start in equilibrium. Each vertex has probability $60/437$. The five rooms have probabilities $60/437,30/437,20/437,15/437,12/437$.

Choose **any positive sampling interval**. Suppose we know the exact probability of every possible string of **19 consecutive colors**. One run of 19 readings gives just one such string.

- **How many states?** At least **10** in a finite [state-emitting hidden Markov model](PROOF.md#6-the-finite-state-lower-bound), even out of equilibrium. Given the hidden path, the color draws are independent and each depends only on the state at that time. The pentagon with its rooms attains ten.
- **Which motion?** Under the continuous-time equilibrium conditions below, the current hidden state determines a state of the **whole ten-state chain**. Conditional on uninterrupted red over an interval, the vertex follows the prescribed walk there.

At spacing one, **9 consecutive readings suffice** if their full joint distribution is known. [The calculation](PROOF.md#why-nineteen-is-a-sufficient-count) uses all 16 four-letter strings. The shortest window remains undetermined here. Both guarantees assume exact probabilities. A [six-state equilibrium chain](#how-close-a-smaller-model-can-come) is within total variation distance 0.000281 of the 19-reading law at spacing one.

## What the color law forces

Take any reversible continuous-time chain on $m$ red vertices with positive stationary masses. Keep all its rates. Give each vertex a private blue room, with a common entry rate $d>0$ and pairwise distinct return rates $\lambda_i>0$. At any fixed positive spacing, the joint distribution at $4m-1$ consecutive times forces a minimum of $2m$ states and, under the following assumptions, the motion itself.

The competing process must be stationary, time-homogeneous and Markov on a standard Borel space. Each state determines its color. Its transition semigroup must be strongly continuous and self-adjoint on the space of square-integrable functions under its stationary law. This uses ordinary detailed balance, with no relabeling under time reversal. The state space may be infinite.

The [Lean proof](lean/README.md) starts from the three inner product identities at delays $0,h,2h$. It derives agreement at every delay and, when the map preserves colors and the constant function, equality of all color string probabilities. [Section 2](PROOF.md#2-why-one-spacing-suffices) derives the identities from the observed block.

The hidden states then fall into $2m$ measurable parts. Even given the full present state, probabilities of future parts depend only on the present part and follow our chain. This is a **Markov factor**. A spell is an uninterrupted interval of one color. We use the factor's [right-continuous version](PROOF.md#5-which-motion-occurs-during-red).

[The partition](PROOF.md#4-why-the-coordinates-are-a-partition) is unique up to sets of stationary probability zero. To locate a hidden state, multiply the row of its conditional word probabilities for a fixed basis by a specified inverse matrix. In a [minimum-size equilibrium model](PROOF.md#a-shorter-argument-at-minimum-size) each part is one state. Yet in the [pentagon](PROOF.md#8-the-pentagon-and-an-exact-finite-rank-certificate), all five vertices remain possible at a red reading in any finite color string.

## How the waiting states are separated

For each color string, or word, consider its probability given the current state. The first letter is the current color. The two single letters give two linearly independent functions in the constructed model. Extending all words by one letter increases the dimension of their span until it reaches $2m$. The [reason](PROOF.md#2-why-one-spacing-suffices) is that if growth stops, the span already contains the return rates raised to powers zero through $m-1$ on blue. These separate the rooms by linear combinations. The private links then give every red coordinate. So words of $2m-1$ letters suffice.

Read two such words from a common time, one into the past and one into the future. In equilibrium their joint probability is the inner product of their probability functions. Moving the starts one step apart gives the inner products with a one-step prediction. Two steps apart gives the squared norm of that prediction when the two words are the same. The longest placement needs $2m-1$ letters on each side and one unused sample between them. For the pentagon this is **9 + 1 + 9 = 19**.

These inner products [determine the squared distance](PROOF.md#3-identifying-a-subspace-in-an-arbitrarily-large-model) of each one-step prediction from the span. It is zero in the constructed chain, hence also in the competitor. The transition on this space agrees in both models. Unique positive self-adjoint roots give agreement at all rational multiples of the spacing. Monotonicity of $`\langle g,P_tg\rangle=\|P_{t/2}g\|^2`$ then gives agreement at all intervening times. This step needs no continuity assumption on the full hidden space.

These same inner products let us [choose a basis and recover the rates](PROOF.md#reading-the-pentagon-back-from-the-color-probabilities). Keep a word when its probability function is linearly independent of those already kept. The order of the return rates fixes the vertex numbering. To express rates per unit of time, we must know the sampling interval. Otherwise doubling the rates and halving the interval would give the same readings in distribution.

To obtain a partition, we must also separate the rooms while preserving nonnegativity. In the constructed chain, start in blue room $j$ and require red after a short time $h$, blue after a further $h$, then uninterrupted blue for time $t$. Divide this probability by $h^2$ **before** letting $h$ tend to zero. The limit is $d\lambda_j e^{-\lambda_j t}$, from the rates of the two switches and survival in the room. Weight it by $t e^{-\lambda_i t}$ and integrate over positive $t$. Multiplying by $4\lambda_i/d$ gives

$$
\frac{4\lambda_i\lambda_j}{(\lambda_i+\lambda_j)^2}
=1-\left(\frac{\lambda_i-\lambda_j}{\lambda_i+\lambda_j}\right)^2 .
$$

It is one at room $i$ and smaller everywhere else. Iteration isolates that room in the limit. For the red vertex, start on red and divide the probability of reaching that room at time $h$ by $`d\,h`$. As $h$ tends to zero this ratio tends to one at the linked vertex and zero elsewhere on red. In every matching equilibrium model the resulting functions are nonnegative, mutually orthogonal and sum to one. They therefore indicate actual parts of the state space.

## Why the return rates matter

In the pentagon keep the entry rate one and make every return rate one. The color now switches at rate one from every state. Just two states reproduce every color probability, however the particle moves on the pentagon.

Restore the distinct return rates. Compare the walk with a particle frozen at a uniformly chosen vertex, keeping its room. A third model has six states. It leaves its one red state at rate one and chooses a fresh room uniformly on each visit to blue. All three models have the same joint law for a blue duration and the next red duration.

Now start at entry into a uniformly chosen room and measure two successive blue durations $S,U$, separated by a red spell. The mean of $e^{-S-U}$ is $5041/10000$ with fresh choices, $20161/39600$ for the walk and $9329/18000$ for the frozen particle. [This comparison](PROOF.md#what-the-spell-lengths-explain-on-their-own) uses complete durations. Using two visits to one color follows [Flomenbom and Silbey](https://arxiv.org/pdf/q-bio/0703013#page=17). The theorem needs only colors on the grid.

## Why continuous time matters

A [different reversible ten-state chain](PROOF.md#why-a-reversible-discrete-step-is-insufficient) matches the stationary masses and every color probability on the integer grid. No color-preserving grouping recovers the required transitions. Every one-step probability exceeds $1/1000$ and every eigenvalue is positive. Yet any reversible continuous-time generator for this step would require a rate of $-100/10101$ from vertex 1 to room 2. Halving the step six times under equilibrium would give a transition probability below $-1/50000$ at time $1/64$. The original continuous-time walk still realizes the same color law.

## Why equilibrium matters

[Two eleven-state models](PROOF.md#what-changes-without-reversibility) have identical stationary masses and match the pentagon's color probabilities at **all times**. Split a red vertex into two equal copies. Dividing every incoming rate equally preserves equilibrium. Merging the copies recovers the required factor.

Now vary the split by arrival source, then reverse time in stationarity. Merging still gives the right path distribution. The copies now enter blue at rates $3/2$ and $1/2$. In the pentagon every red vertex enters blue at rate one. One time unit later the probability of blue exceeds $2/5$ from one copy and is below $3/10$ from the other. [Their average](PROOF.md#what-projection-keeps-in-the-split-example) gives exactly the original vertex's prediction. Every red vertex predicts less than $7/20$, so none matches the first copy. No color-preserving grouping gives the required predictions conditional on the full present state.

Both models assign the same probability to **blue, red, blue**. In the reversed model, the chance that the previous color was blue is the same at both red copies. The chance that the next color is blue differs. Replacing the past prediction by a second copy of the future prediction gives too large a probability.

If time reversal may exchange hidden states, the conclusion changes. Join the reversed split chain to its time reversal at one blue room. The resulting [irreducible 22-state chain](PROOF.md#what-changes-without-reversibility) has this broader symmetry and the pentagon's color law at all times. Its red-to-blue rates still include $3/2$ and $1/2$, ruling out the ten-state factor.

## How close a smaller model can come

Ten states are needed for the exact law. A much smaller machine can come close. [One equilibrium chain with six states](PROOF.md#a-six-state-equilibrium-chain-with-nearly-the-same-law), three red and three blue, has the same red probability $300/437$. At spacing one its joint law of 19 readings differs from the pentagon's by **0.0002808** in total variation. That is the largest difference in probability over all events determined by the 19 colors. For nine readings the distance is 0.0001435.

Suppose each record consists of 19 readings and the records are independent. To tell these two machines apart with the two error probabilities summing to at most $1/10$, **more than 9000000 records are needed and 27000000 are enough**.

Models with at most nine states still stay a [positive distance](PROOF.md#a-six-state-equilibrium-chain-with-nearly-the-same-law) from the pentagon's 19-reading law. The example shows that the least such distance is below 0.000281.

## Reproducing the example

Run `python check.py` in this folder with Python 3.8 or later. The script uses only the standard library and works offline. It checks the rates, selectors and comparisons above.

At spacing one the four-letter words span five dimensions per starting color. Using only the probabilities of the 512 nine-letter strings, the script checks every choice of five of the eight words starting in each color. All 56 choices work in each color. Taking the first five for each color in alphabetical order ($A$ for red, $B$ for blue) recovers the same five edges and return rates as the longer window.

For the 19 readings the script checks 100 word pairs in each of three placements. It computes the probabilities in time order and by pairing past with future, using [different series](PROOF.md#enclosures-used-in-the-calculation) with rational bounds.

As a check, the script computes lower bounds for all $2^{19}=524288$ complete records. Conditioning on the state at the middle sample splits each calculation into two shorter ones. The total falls short of one by less than $10^{-124}$. That bounds the error in summing the lower bounds for any selection of records.

With the starts at times 8 and 10 the ten-by-ten probability matrix has determinant strictly between $10^{-94}$ and $10^{-93}$, hence rank ten. The left words lie in times 0 through 8 and the right words in 10 through 18. Sum over the color at time 9. Conditional on the hidden state at time 9, the two sides are independent. Each state contributes a column of left conditional probabilities times a row of right conditional probabilities, weighted by its mass. This has rank at most one, so at least ten states are needed.

The script also [reconstructs the chain](PROOF.md#reading-the-pentagon-back-from-the-color-probabilities) from the color probabilities. The reconstruction routine receives no rates or stationary masses. It recovers the same five return rates for the walk and the frozen model. For the walk it finds the five pentagon edges. For the frozen model it finds none. The script applies the inverse matrix recovered from the walk's 19-reading law to conditional word probabilities from two other models. It merges the two copies in the equilibrium example. For the discrete chain it returns a negative entry, which a partition cannot have.

For these examples the script checks the returned decimal numbers by treating them as exact fractions. Every recovered rate and mass differs from its target by less than $10^{-70}$. In each row of the recovered inverse matrix the absolute errors sum to less than $10^{-60}$. With exact conditional word probabilities, this changes each output by less than $10^{-59}$. Rounding to the nearest integer recovers the part of the hidden state in every qualifying equilibrium model, outside a set of stationary probability zero.

The stationary probability of red at all 19 integer times from 0 to 18 is **0.002370524374**. The probability of red throughout that interval is **0.000000010455**. Both are rounded to twelve decimal places. Blue visits between samples account for the difference.

This difference carries information about the vertices. Let $q_k$ be the probability that the first $k$ samples are red. The [five-by-five matrix](PROOF.md#the-same-color-at-successive-readings) with entries $q_{i+j+1}$ for $0\le i,j<5$ has rank five. Using the probability of uninterrupted red over $[0,i+j]$ in each entry gives rank one.

## Prior work

[Chen](https://github.com/Yuteng-Chen/openrsi-physics-solutions/blob/df20d0bc5238e96afb2a99517884f1068d9b7dab/PC-90064/proof.md#1-extrapolating-a-short-block) gives the same sample count for extending the grid law among finite equilibrium models of unrestricted size. With rank ten and two colors this is $2(10-2)+3=19$. Given the positive selectors, [Kuang's factorization](https://github.com/fykuang02/PC-90064/blob/e83ee16f0572f6a0c8faa8e602e8c9d3884b89c5/README.md#factorization-and-exact-minimum) also gives the equilibrium minimum in the finite irreducible setting. Its proof supplies the nonnegative embedding there.

The paired links fit [Bruno, Yang and Pearson's canonical form](https://www.pnas.org/doi/10.1073/pnas.0409110102). The selector shares a mechanism with [an earlier waiting-rate construction](https://github.com/rykwfcyd-spec/terra-incognita-open/blob/12a131fc15797eedf7654f283635120f616718d6/studies/hidden-dissipation/proofs/vanishing-dissipation.md#L136-L154). [Petkov](https://hexagonmath.org/pdf/2611.00658v1#page=12) uses interpolation and [reflected inner products](https://hexagonmath.org/pdf/2611.00658v1#page=17) to constrain equilibrium realizations. In the [finite reduction](PROOF.md#a-finite-realization-and-a-partition-with-prescribed-transitions) a partition can give a finite model by averaging transitions. Here the different return rates under one common blue label force the prescribed motion in every matching equilibrium model, including those on infinite spaces. [Section 9](PROOF.md#9-scope-relative-to-earlier-results) compares the results in detail.

## Exact readout under a dissipation allowance

For a finite equilibrium machine with n positive-mass states and c connected components of the same-color graph, any positive dissipation budget admits a [replacement](ROOTS-NO-EXACT-MOTION.md) with at most n+2(n−c) states and exactly the same color path law. No function of the current state on any one-color subset can display a nontrivial stationary Markov motion conditional on remaining there throughout every window with exponential survival.

At equilibrium, with [predictive dimension at most two per color](ROOTS-REFINEMENT-TWO.md), the [cycle criterion](ROOTS-REFINEMENT-CYCLE.md) counts the extra states needed to break a distinction. A ring of m ≥ 3 colors can have a unique minimal equilibrium machine of 2m states, retain its distinctions through 3m−1 states and lose them all at 3m. A [bounded-state limit](ROOTS-REFINEMENT.md) explains why approximate path readout can persist when dissipation tends to zero. Compare [Petkov, equilibrium compression theorems](https://hexagonmath.org/pdf/2611.00658v1).
