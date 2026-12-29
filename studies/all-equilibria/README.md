# What do all equilibrium machines behind one record share?

<!-- summary:start -->
**In short.** Two hidden machines can make exactly the same predictions, with the same frequencies, yet jump at different rates. We characterize the possible prediction distributions for a given record in equilibrium. When the record fixes a distribution on finitely many points, the directions of motion between those points decide whether every machine must contain the same chain.

`self-checked` · `proof` · `partly known` · [Laws, hidden states and energy](../../README.md#laws-hidden-states-and-energy) · [what the labels mean](../../README.md#labels)
<!-- summary:end -->

[Hidden mechanisms · Part 6 of 6](../../series\hidden-mechanisms/README.md) · [全6編の案内](../../series\hidden-mechanisms/README.ja.md)

[Proof and sources](PROOF.md) · [Offline calculation](check.py)

Can two hidden machines agree on the chance of every future reading from every type of state, yet move differently between those types? **Yes.** Two versions of [the same lamp](PROOF.md#61-the-exact-range-of-a-third-moment) have identical prediction lists with identical frequencies. One makes six hidden jumps per unit time on average, the other $21/4$. We give a test for when this ambiguity disappears and all the machines must contain a particular chain.

## Which prediction laws occur?

The input is the probability law of a stationary record with finitely many letters, continuous in probability. An equilibrium machine is a stationary continuous-time Markov process on a standard Borel space. A state determines the displayed letter. The transition operators are strongly continuous and self-adjoint in the stationary inner product. Time reversal leaves the states in place.

For each hidden state list the probabilities of all future strings of readings, starting now, with rational time gaps. Sampling the state at a stationary time makes the list random. Its **prediction law** is the distribution of that single list. [Theorem 1](PROOF.md#1-setting-and-results) characterizes every possible such law, even for a diffusion or a process with infinitely many jumps in finite time. Both of the following are required, and together they suffice.

- For each pair of strings, the mean product of their entries equals the observed probability of reading one string backwards into the past and the other forwards into the future, from a shared present. Include the empty string with probability one.
- At a sequence of positive rational waits tending to zero, one can draw two lists with the proposed distribution. Exchanging them leaves their joint law unchanged. Given the first list, the conditional mean of each entry of the second equals the probability in the first list of that string after the wait, with the initial letter summed out.

The product condition ties the lists to the specified record. The second condition tests whether motion can connect them. The theorem supplies a machine on the space of lists. An original machine's lists need not themselves evolve as a Markov process.

## Proving that a fact is shared

When the predictions span a finite-dimensional space, the possible laws form a compact convex set described by the second moments and one inequality for every **continuous monotone vector field**. Monotonicity means that the change in the field has nonnegative inner product with the displacement between the two points.

For a continuous function of the list, [Theorem 3](PROOF.md#4-certificates-computation-and-approximate-records) gives the best upper and lower bounds on its mean using quadratic forms and monotone fields. For polynomial functions on each letter block, sequences of semidefinite programs converge to the endpoints. If the set is nonempty and the endpoints agree, all machines give that value. A degree bound for reaching a given precision is unavailable here.

For a finite jump chain that fits a fixed spanning grid with small error and small dissipation, [equation (12)](PROOF.md#4-certificates-computation-and-approximate-records) controls the estimate for a **fixed certificate**. It uses predictions from the chain with the forward and backward rates averaged. The bound can worsen by a constant times the fourth root of the sum of error and dissipation. The constant may depend on the certificate, target and grid.

## How far the hidden rate can vary

At a typical red time in the [foundations lamp](../foundations/README.md), the rate into blue has mean $3$ and second moment $10$. [Section 6.1](PROOF.md#61-the-exact-range-of-a-third-moment) gives its complete range of distributions. Every probability law on $[0,6+\sqrt{10}]$ with those two moments occurs, and no others do. The third moment fills exactly

$$
 [100/3,\ 42].
$$

Every value is attained by a three-state equilibrium chain if stationary weights may vary. At the lower endpoint the red rates are $0,10/3$. At the upper endpoint they are $6-\sqrt{10},6+\sqrt{10}$ and there are no jumps between red states. Positivity and the first two moments alone give the lower bound. The upper bound uses the dynamics inside red.

For red rates $1,3,5$ the stationary masses of the three red states are $1/12,1/2,1/12$. One can redistribute the symmetric flows between them without changing the mean change of rate from any state. This gives the two different jump counts above. The same record also has a machine whose rate moves continuously while red.

## When a whole chain is forced

A Markov factor groups hidden states so that, even given the full current state, the future group probabilities depend only on the present group. The group must determine the displayed letter.

Let $r$ be the number of independent predictions. [Theorem 4](PROOF.md#5-proof-of-theorem-4) says that an $r$-state chain is a factor of every machine exactly when only one prediction law is possible and it is supported on exactly $r$ points. If the record forces a unique law on **more** points, a further condition is needed.

[Theorem 6](PROOF.md#71-when-predictions-must-move-as-a-markov-chain) gives the test. At each point, list the neighbors to which some compatible symmetric flow can send positive mass. The displacements to those neighbors must be linearly independent at that point. If the test fails, splitting one point constructs a machine whose prediction process is not Markov. Given a finite list known to contain all possible points, linear programs and ranks suffice to decide the question.

In [two examples](PROOF.md#72-two-eight-point-laws-of-rank-seven), four corners show a common letter and four probes have separate letters. Each record fixes eight prediction points in dimension seven. With no motion inside the room the entire eight-state chain is forced. When the two signs of a corner can change separately, a simultaneous change can have the same effect on predictions. A nine-state example then defeats the factor. Each conclusion follows from the exact joint distribution at seven successive readings at any fixed positive spacing.

## A sensor whose switching rates come in pairs

[Dobrynin and Stroujkova](https://arxiv.org/pdf/2611.24898v1#page=5) give a four-state equilibrium realization for a binary sensor when the mean switching rate $m$ is below $s$, the geometric mean of their two switching rates. [Section 7.3](PROOF.md#73-a-switching-sensor) determines the possible distributions of the hidden switching rate in this regime. In **every finite equilibrium machine** for this law, each edge changing color joins states whose total rates of switching color multiply to $s^2$.

For example, one sensor uses rates $1$ and $4$. Another machine has rates $4/5$ and $17/5$ in one color, paired with $5$ and $20/17$ in the other. Both products are $4$. The entire record has the same law. Four states are necessary and sufficient, yet no common finite chain is forced. The exact joint distribution of five successive readings at any fixed positive spacing suffices.

## A test from independent triples

Can we tell from three snapshots that **every** compatible finite jump machine dissipates? Take the same sensor family with different parameters, $a=d=19$ and $b=c=1$. Start in stationarity and read the color at $0,1/25,2/25$. Each pair of readings could separately have come from a two-state equilibrium chain. The two lags together exclude every equilibrium machine.

Here is a rule for independent repetitions. Compare the first color to the middle one and the middle one to the last. Score the triple $4$ if neither comparison changes color, $-8$ if just one does, and $16$ if both do. No switch times are needed.

- In equilibrium the mean score is nonnegative. For this sensor it is below $-3/4$.
- With $8192$ independent stationary triples, reject equilibrium if the sample mean is below $-3/8$. The probability of rejecting any equilibrium machine and that of missing this sensor sum to less than $1/20$. Overlapping windows of a single trajectory do not give this guarantee.

[Section 7.4](PROOF.md#74-dissipation-from-three-readings) gives the lower confidence bound for the hidden entropy production rate at any positive spacing and sample size. For the exact triple law in the example, that rate must exceed $25/6$ nats per unit time. The section also gives the minimum per-step cost of two observed frequencies in discrete time. For fixed frequencies with positive finite cost, every finite continuous-time chain pays extra per interval. Even allowing arbitrarily many states and arbitrarily fast jumps leaves a positive gap. The proof uses the hidden state halfway between observations.

## What two colors and two time directions can distinguish

Take any connected equilibrium lamp with two red states and one blue state, and different rates from the red states into blue. [Theorem 5](PROOF.md#6-proof-of-theorem-5) shows that another equilibrium machine always gives the same record without containing that three-state chain. Two colors can force a four-state chain by the [two-vertex case of the pentagon construction](../finite-motion/PROOF.md#theorem-and-construction).

[Seven sites on a line](PROOF.md#7-what-each-condition-contributes) alternate four different probe letters with a common room letter. The middle room has distinct future predictions, yet nonnegative combinations of those predictions cannot isolate it. Reflected products recover the missing constraint. Three pairs of probes cannot be connected in just two jumps through a room. This forces the seven-state chain.

## Why the monotone inequality is needed

In [another room](PROOF.md#7-what-each-condition-contributes) a change of coordinates gives a new machine with internal rates $104/49,10/49,33/49$. The opposite turn preserves all second moments and keeps each word prediction nonnegative. But a rate would be $-6/49$. An explicit continuous monotone field gives $5/7$ where the inequality requires a nonpositive value. This excludes that prediction law while leaving the original machine possible.

## Prior work

[Partial identification](https://tamer.scholars.harvard.edu/sites/g/files/omnuum7756/files/tamer/files/klinetamer-are-aug2022.pdf#page=5) and [data informativity](https://arxiv.org/pdf/1908.00468#page=3) already ask what is common to all models consistent with observations. The [earlier equilibrium test](https://github.com/rykwfcyd-spec/terra-incognita-open/blob/a29d04cfe005baa087645faa6c6bc1917dba3268/studies/equilibrium-test/proofs/tension.md) uses the same moment and monotone-field constraints to test existence. [Section 8](PROOF.md#8-relation-to-prior-work) explains the overlap, how to retain a prescribed prediction law, and why a finite reduction need not be a factor of every original machine.

## What the script checks

Run `python -B check.py`. It uses exact fractions and the standard library. It compares generators on the prediction space for the lamps, the room with a split corner and the sensor. It also checks the endpoint formulas, both jump counts, the discrete-time flow ratios, the independent-triple bounds, the diffusion drift, the room rotations and the separating fields. The 64 three-state examples use every connected case on the parameter grid in `three_states`. The general statements are proved in [the paper](PROOF.md).
