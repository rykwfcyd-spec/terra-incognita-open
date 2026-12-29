# How much can observations tell us about hidden mechanisms? — A detailed guide

[All six studies](README.md) · [日本語](guide.ja.md)

[Foundations](../../studies/foundations/README.md) · [Finite motion](../../studies/finite-motion/README.md) · [Forced diffusion](../../studies/forced-diffusion/README.md) · [Observation limits](../../studies/observation-limits/README.md) · [Resource tradeoffs](../../studies/resource-tradeoffs/README.md) · [All equilibria](../../studies/all-equilibria/README.md)

*A red and blue lamp is the only visible part of a machine. Which features of the machine must be there?*

Even a machine with the fewest possible states can hide a steady current. If we know independently that the machine is in equilibrium, some two-color signals tell us much more. One requires a particular random walk. Another requires a hidden angle to diffuse. The difference lies in **which probabilities we know and which machines we allow**.

The [foundations paper](../../studies/foundations/PROOF.md#7-relation-to-prior-work-and-terminology) places them alongside hidden Markov realization, identification and stochastic thermodynamics.

**Start with the general question.** The [prediction-law study](../../studies/all-equilibria/README.md) separates the frequencies of hidden predictions from the motion between them. In the [lamp example](../../studies/all-equilibria/PROOF.md#61-the-exact-range-of-a-third-moment), the third moment of the switching rate at an ordinary red time can take every value from $100/3$ to $42$ in equilibrium. Even after fixing the entire distribution of this rate, two machines make respectively $6$ and $21/4$ jumps per unit time on average. [Theorem 6](../../studies/all-equilibria/PROOF.md#71-when-predictions-must-move-as-a-markov-chain) tells when a finite set of prediction points instead forces a whole chain.

The question about all compatible models also occurs in [partial identification](https://tamer.scholars.harvard.edu/sites/g/files/omnuum7756/files/tamer/files/klinetamer-are-aug2022.pdf#page=5) and [data informativity](https://arxiv.org/pdf/1908.00468#page=3). The [existing equilibrium test](https://github.com/rykwfcyd-spec/terra-incognita-open/blob/a29d04cfe005baa087645faa6c6bc1917dba3268/studies/equilibrium-test/proofs/tension.md) already gives moment and monotone-field conditions for existence. Here one can also ask which prediction distributions occur, which dynamics every realization must contain, and how the resources change when the accuracy or the clock changes.

[Six studies](#how-the-six-studies-fit-together) · [Timing visits](#what-if-the-observer-times-complete-visits) · [Finite windows](#why-a-finite-window-can-determine-the-entire-law) · [One long record](#can-one-long-record-decide-between-the-models) · [Reproduction](#how-to-read-and-reproduce-the-results)

## Begin with a pentagon

A particle jumps from each vertex to either neighbor at rate one per neighbor. Every vertex shows red. If that is the whole device, a motionless red lamp gives the same record.

Here a rate $q$ from a given state means a transition probability $q\,\delta+o(\delta)$ over a short time $\delta$. The process starts in stationarity, so its distribution stays the same over time. Equilibrium adds a stronger condition. Hidden trajectories have the same law when played backwards with the state labels unchanged. In a finite jump chain this means that on each edge the mean number of jumps per unit time is the same in both directions.

Now give each vertex a private blue waiting room. Entry always has rate one. The return rates to the five home vertices are one through five. A long stretch of blue favors a slow room. Two blue visits separated by red carry information about how the particle moved while red. If every room returns at rate one instead, two states suffice, one for each color.

With distinct return rates, fix **any one positive spacing** and supply the joint distribution of **19 consecutive colors**. Even a finite state-emitting hidden Markov model with random emissions needs at least **10 states**. Under continuous-time equilibrium with colors determined by the state, the entire ten-state chain can be recovered as a function of the hidden state of any realization. This function is a Markov factor. Knowing the current part of the partition suffices to predict its future parts even given the full hidden present.

The spacing here is a [known duration](../../studies/foundations/PROOF.md#five-readings-for-the-equilibrium-example). Multiplying all jump rates by the same factor and dividing the spacing by it leaves every sampled word probability unchanged. The [reconstruction](../../studies/finite-motion/PROOF.md#reading-the-pentagon-back-from-the-color-probabilities) therefore uses the duration to convert the matrix logarithm into rates per unit time.

The partition in a given equilibrium model is [unique up to sets of zero probability](../../studies/finite-motion/PROOF.md#4-why-the-coordinates-are-a-partition). Yet no finite color string tells us which vertex the particle occupies at a red reading. Every vertex can reach every other in any positive time with positive probability, so all five are still possible.

At [unit spacing](../../studies/finite-motion/PROOF.md#why-nineteen-is-a-sufficient-count), the full **nine-reading distribution** already suffices for this pentagon. The 19-reading guarantee works at every positive spacing. In the nine-reading calculation, the input is a list of 512 probabilities, one per possible string. Neither window length is asserted to be the shortest possible for this example.

There are two distinct kinds of incomplete information here. A single series of 19 readings is one outcome from the required distribution. And even the event “all 19 readings are red” allows a brief blue visit between readings. At unit spacing the [pentagon calculation](../../studies/finite-motion/README.md#reproducing-the-example) gives probability **0.002370524374** of red at all 19 readings and **0.000000010455** of red throughout the interval from time 0 through 18. Both are rounded to twelve decimal places. The [full enumeration](../../studies/finite-motion/PROOF.md#enclosures-used-in-the-calculation) bounds all 524,288 word probabilities from below with total shortfall below $10^{-124}$.

The state count depends on having those probabilities exactly. A [six-state equilibrium chain](../../studies/finite-motion/README.md#how-close-a-smaller-model-can-come) is within total variation distance **0.000281** of the pentagon's law of 19 readings at unit spacing. Telling the two apart from independent 19-reading records, with error probabilities summing to at most $1/10$, takes more than 9 million records.

## How the six studies fit together

The continuous-time equilibrium conclusions use stationary, time-homogeneous Markov processes with deterministic colors. On general state spaces the papers specify a standard Borel space and a strongly continuous self-adjoint transition semigroup in the stationary inner product. Time reversal leaves the state labels unchanged. The state-count bound in the pentagon study and the discrete-time lower bound on patterns have their own candidate classes.

### 1. Identical observations can hide different currents

[Foundations](../../studies/foundations/README.md) · [Classification and proof](../../studies/foundations/PROOF.md)

An observation law assigns probabilities to the specified readings. A realization is an allowed model giving exactly that law. Models with the same law are observationally equivalent. A property is forced when the class of realizations is nonempty and every member has it. A quantity is identified if it takes one value throughout that nonempty class. Minimality requires an objective. For a finite chain we count states with positive stationary mass. For a general process a finite count requires a finite set carrying all the mass.

Here are [two machines with exactly the same color law](../../studies/foundations/PROOF.md#2-an-exact-family-with-the-same-observed-law). States 1 and 2 are red and state 3 is blue. Each state has stationary probability $1/3$ in both machines. Read the edges in the order $1\to2\to3\to1$.

- In the equilibrium machine the rates are $3,4,2$ and the reverse rates on those edges are the same.
- In the circulating machine the rates are $15/4,5,5/2$ and the corresponding reverse rates are $9/4,7/2,1$. Each edge carries a net current of $1/2$ per unit time.

A change of coordinates on prediction functions doubles the difference between their two red entries while preserving the sum and the blue entry. It converts one generator into the other and cancels from every color probability.

This law needs exactly three states among finite continuous-time chains with deterministic colors. The [lower bound](../../studies/foundations/PROOF.md#3-the-state-minimum-and-the-complete-uniform-family) already follows from the joint law at three readings at any fixed positive spacing. Even in a hidden Markov model with random emissions, [two disjoint pairs of readings](../../studies/foundations/PROOF.md#realization-and-dimension) give the same lower bound on state count from the four-reading distribution.

In the continuous-time example with the stationary distribution fixed and uniform, three-state machines can have any finite nonnegative entropy production rate. This rate measures the relative entropy per unit time between the hidden path law and its reversal.

If equilibrium is known independently, the [joint law at five consecutive readings](../../studies/foundations/PROOF.md#five-readings-for-the-equilibrium-example) at one fixed positive spacing determines the law at all times. It fixes the variance of the rate into blue, conditional on red, at one in every finite equilibrium realization. Imposing equilibrium and uniform weights at minimum size determines the rates up to the names of the red states.

Yet even with equilibrium and uniform weights, this unique minimum need not be a factor of a larger machine. In a [fifteen-state realization](../../studies/foundations/PROOF.md#a-unique-minimum-need-not-be-a-factor), eight red states enter blue at rate $5/2$ and two at rate 5. The variance is still one. A factor onto the smallest machine would require each red state to have rate 2 or 4. The pentagon's common factor therefore tells us more than uniqueness at minimum size.

Would a faster camera settle which machine we have? Even adaptive timing cannot separate two identical color path laws. A [sensor that distinguishes the two red states](../../studies/foundations/PROOF.md#changing-the-observations) reveals a rate into blue of 2 versus 1 from state 1. Even if the sensor is used only at the start, we can compare the probabilities of blue after a fixed delay from the two red states. At any positive delay the absolute difference is twice as large in the circulating machine.

### 2. A state count and a map of the states answer different questions

[Finite motion](../../studies/finite-motion/README.md) · [General construction](../../studies/finite-motion/PROOF.md#theorem-and-construction)

The pentagon is one example of a construction for any finite reversible chain with positive stationary weights. For an underlying chain on $m$ vertices, the private waiting rooms give a state minimum of $2m$. The joint law at $4m-1$ consecutive readings suffices for both the count and the equilibrium factor conclusion. The rank gives the lower bound on state count. Positivity turns linear predictions into indicators of actual regions. At [minimum size in equilibrium](../../studies/finite-motion/PROOF.md#a-shorter-argument-at-minimum-size) the partition identifies the whole chain, since each region has exactly one state of positive mass.

The [two 11-state models](../../studies/finite-motion/PROOF.md#what-changes-without-reversibility) illustrate the role of equilibrium. They have the same stationary weights and give the same pentagon process in distribution after two copies of a vertex are merged. The copies enter blue at rates 1 and 1 in the equilibrium model, but at rates $3/2$ and $1/2$ in the other. No color-preserving grouping in the latter model gives the required predictions from the full hidden present. Every red vertex of the pentagon would require rate 1. Even after one time unit the probability of blue is below $7/20$ from every red vertex of the pentagon and above $2/5$ from one red copy of the second model. The other copy gives a probability below $3/10$. Averaging the two predictions with equal weights restores the original probability at every time. A factor requires agreement from each hidden starting state separately.

Why can these two claims differ? In equilibrium, once a proposed grouping gives the stationary law of the required Markov chain, [the factor identity follows](../../studies/foundations/PROOF.md#a-unique-minimum-need-not-be-a-factor). Comparing one step with two steps shows that averaging within the groups loses no information about the next group. This argument rules out even agreement in law after grouping the fifteen states above. In the second 11-state model the hidden transitions violate detailed balance.

### 3. A finite prediction space can require a continuous motion

[Forced diffusion](../../studies/forced-diffusion/README.md) · [Statement and assumptions](../../studies/forced-diffusion/PROOF.md#1-statement)

Replace the pentagon by a square with a circle at each corner, three exits at one corner and private waiting places. A trip around the square rotates the angle. The color law has **46 independent linear prediction directions**. Under continuous-time equilibrium, the joint distribution at **91 consecutive readings** with any one positive spacing forces a circle coordinate in each of four regions. For each fixed set of times and almost every starting state in such a region, conditional on no change of color, the coordinate has the joint laws of Brownian motion on the circle. An interval starting in a waiting place can also have constant color.

Here [survival in a color](../../studies/forced-diffusion/PROOF.md#61-the-survival-semigroup) requires that color at both endpoints and on a countable dense set of times in between. This agrees with no switch for right-continuous paths. The choice of version matters. A [change at an independent uniform time](../../studies/finite-motion/PROOF.md#5-which-motion-occurs-during-red) can interrupt a red spell while leaving every distribution at finitely many fixed times unchanged. The Brownian conclusion specifies joint laws at fixed times conditional on survival.

The coordinate is uniform on its circle conditional on the region at stationarity. No countable model in equilibrium can supply it. In a pure jump realization with finite exit rates, even on an uncountable space, the probability of staying in the same hidden state is positive. In the conditional heat law the probability of exactly the starting angle at a later time is zero. Even when infinitely many jumps are allowed, the [energy argument](../../studies/forced-diffusion/PROOF.md#when-the-endpoint-condition-is-automatic) excludes a purely jump form under the regularity assumptions there. The strongly local part of the energy must be nonzero.

Outside equilibrium the answer depends on which edges are allowed.

- **Every positive rate has a positive reverse rate.** An [explicit chain with 262150 states](../../studies/forced-diffusion/PROOF.md#8-a-finite-realization-without-equilibrium) gives the entire law. Any such finite continuous-time realization needs [at least 56 states](../../studies/forced-diffusion/PROOF.md#appendix-b-why-reciprocal-finite-chains-need-at-least-56-states). This lower bound uses agreement at all times. The pairing between past and future predictions has rank 46, yet the two spaces of [predictions conditional on hidden states](../../studies/forced-diffusion/PROOF.md#why-a-finite-chain-needs-extra-functions) must each have dimension above 46.
- **One-way edges are allowed.** A [different finite chain](../../studies/forced-diffusion/PROOF.md#appendix-c-what-one-way-edges-allow) gives the entire law with exactly 46 linearly independent future predictions. Its entropy production rate is infinite. Its state count is unspecified.

Now change the sensor. Suppose it reports [all 14 locations separately](../../studies/forced-diffusion/PROOF.md#if-the-location-is-also-reported), keeping only the angle hidden. No finite stationary continuous-time chain can reproduce that law at every time, even with one-way edges. Knowing the locations isolates an oriented circuit of the square. After normalization the corresponding operator needs a unit-modulus eigenvalue with an irrational angle in turns. For a finite nonnegative matrix with bounded powers, every unit-modulus eigenvalue is a root of unity.

The convention for equilibrium matters too. Put the finite chain for the two-color law beside its stationary time reverse and join the two copies of one waiting room by a two-way link. Both copies predict the same colors from that room, so the color law is unchanged. If reversing time may [exchange the two copies](../../studies/forced-diffusion/PROOF.md#if-reversal-may-change-the-hidden-state), this irreducible chain of 524300 states has the resulting symmetry without any diffusion. The lamp behaves the same way. A [six-state chain](../../studies/foundations/PROOF.md#if-reversal-may-exchange-states) with that symmetry changes the variance of the hidden rate from 1 to 17/8. The conclusions about every equilibrium realization need reversal that keeps each hidden state in place.

### 4. The number of readings and the number of patterns are different

[Observation limits](../../studies/observation-limits/README.md) · [Target and schedule](../../studies/observation-limits/PROOF.md#the-target)

Use the **same square law**. The order of a marginal counts how many times must be read together in an event. In [Rydén's terminology for an aggregated chain](https://doi.org/10.2307/3215346), order counts the minimum number of hidden states. Here we count readings. If timing is free and candidates are in continuous-time equilibrium, **four is the minimum**. A single 110-state equilibrium jump chain matches every triple of real times, with no restriction on the gaps. In the other direction, fix any positive spacing. Knowing [all marginals of order at most four on 67 consecutive sites](../../studies/observation-limits/PROOF.md#four-readings-with-a-longer-schedule) determines the entire color law. It matters that we can move the four readings around.

Why is a fourth reading helpful? Place two pairs of readings on opposite sides of a gap. Their joint probabilities supply the inner products for predictions involving two readings per side. Here those predictions span all 46 directions. This argument alone still leaves the effect of a color filter undetermined on eight directions. The proof uses the waiting rates and the way the corners are connected to recover that effect. The 91-reading window is a general dimension bound. The 67-site result uses details of this square.

The two descriptions use different angular origins. To convert the [schedule paper's model](../../studies/observation-limits/PROOF.md#the-target) to the [diffusion paper's model](../../studies/forced-diffusion/PROOF.md#2-a-reference-process-and-its-finite-linear-representation), keep corner 0 fixed and add the rotation angle at corners 1, 2 and 3 and their waiting copies. The twist moves from the edge going from 3 to 0 to the edge going from 0 to 1. The exits at corner 0 and every color stay unchanged. A means red and B means blue.

#### Which nine patterns suffice on eleven sites?

A shorter schedule asks for higher orders. Here allow any stationary Markov chain on the grid with deterministic colors and a reversible one-step transition having nonnegative spectrum. Every continuous-time equilibrium model gives such a step, since its half step is self-adjoint and its square is the full step. The converse can fail.

On a [particular schedule of 11 times](../../studies/observation-limits/README.md#nine-patterns-on-eleven-sites) drawn from a grid with spacing $2^{-12}$, all probabilities involving at most seven sites together with nine specified eight-site probabilities determine every word probability on the grid. For continuous-time equilibrium they also determine the probabilities between grid points.

A pattern specifies the times at which to require red (called A in the schedule paper). Translation and reversal leave its probability unchanged. There are 696 distinct patterns through order seven after these identifications. Adding nine makes 705.

Nine is the minimum number of extra eight-site patterns **in this sampled class**, with all the lower orders supplied. Among 81 distinct choices of a single eight-site pattern, [four are indispensable](../../studies/observation-limits/PROOF.md#four-indispensable-patterns). Even measuring those four and four more cannot suffice. In [one worked counterexample](../../studies/observation-limits/PROOF.md#reading-one-lower-bound-witness), the eight chosen probabilities remain fixed, as do all lower orders, while the probability of red at all even indices from 2 through 16 increases.

The difference between the two candidate classes matters here. A given transition matrix can lack an equilibrium generator even when a different continuous-time equilibrium machine gives the same color law, as in the [pentagon example](../../studies/finite-motion/PROOF.md#why-a-reversible-discrete-step-is-insufficient). For the four counterexamples that each omit one indispensable pattern, [the obstruction applies to the whole grid law](../../studies/observation-limits/PROOF.md#why-the-four-omission-examples-cannot-run-in-continuous-time). Even changing the hidden space cannot give a continuous-time equilibrium realization of those laws. The proof leaves open whether a different continuous-time equilibrium law can agree on just the measured patterns. Nine patterns suffice in continuous-time equilibrium. These arguments do not give the minimum in that class.

#### Predicting a pair that was never measured

For example, the schedule uses indices $0,2,4,6,8,9,10,12,14,16,18$. The only odd index is 9, so no measured pair has gap 11. Even so, under the stated assumptions the [probability of two reds 11 steps apart](../../studies/observation-limits/PROOF.md#why-the-nine-patterns-suffice) must lie between **0.5521479454** and **0.5521479455** if the supplied probabilities agree exactly. One can check this prediction by estimating the pair probability on a separate schedule.

Does the gap-11 prediction just interpolate a correlation curve? Even if we measured **every other integer gap from 1 through 18**, pairs alone would allow [two 30-state equilibrium chains](../../studies/observation-limits/PROOF.md#why-the-measured-pairs-alone-cannot-predict-this-gap) whose gap-11 probabilities lie on opposite sides of the square's exact value. Their pair probabilities match the square's at all those other gaps. The two deviations are exactly $\pm 2^{-310}$. Both predictions are inside the displayed decimal interval.

There is even a 30-state equilibrium chain matching the square's pairs at **all real times**. It has one red state. To see what it misses, write $p$ for the stationary probability of red, $m(t)$ for the probability of red at both 0 and $t$, and $u_t(x)$ for the chance of red at time $t$ from state $x$. Write $R_s$ for the event of red at time $s$. The [conditional variance calculation](../../studies/foundations/PROOF.md#5-a-property-forced-under-equilibrium) gives, in equilibrium,

$$
 \Pr(R_{-t},R_0,R_t)-m(t)^2/p
       =p\,\mathrm{Var}(u_t(X_0)\mid R_0).
$$

For one red state the right side vanishes. In the square the two red corners have exit rates 4 and 64, so for short positive times the variance is positive. This separates the 30-state chain from the square. The 110-state chain still matches every triple.

The [error bound for this unmeasured pair](../../studies/observation-limits/PROOF.md#a-numerical-prediction-bound-at-an-unobserved-gap) uses all 705 inputs. If their **true** probabilities each differ from the target by at most $10^{-12}$, the pair probability differs by at most $7\times10^{-6}$. For an experimental comparison, include input uncertainty when establishing that premise and allow for the error in the separate pair estimate as well.

#### What survives when only the score is kept?

An [exact weighted sum with a constant](../../studies/observation-limits/PROOF.md#compression-to-one-nonnegative-number) is nonnegative and vanishes precisely for the target grid law in the sampled class.

Suppose exactly one of the nine inputs is missing. Keep all lower orders and the other eight at their target values. Any different grid law then has a positive score. Only one term can change, so its weight determines [the direction of the change](../../studies/observation-limits/PROOF.md#removing-one-of-the-nine). The missing all-red probability must rise for any of the five patterns symmetric under reversal and fall for the other four. Each possibility occurs.

The [coefficient file](../../studies/observation-limits/score.json) approximates one such choice of weights. The accompanying [evaluator](../../studies/observation-limits/score.py) uses only the Python standard library. If each input has absolute error at most $\eta$, the [calculation](../../studies/observation-limits/README.md#using-the-score) differs from its exact score by less than $2^{-185}+2^{15}\eta$. A value above this bound excludes the target. A negative value of magnitude larger than the bound would contradict the model assumptions or the error guarantee. An interval containing zero leaves the question open. With this normalization the 110-state chain scores about $1.31\times10^{-40}$.

One can also keep the 696 lower-order probabilities and the score computed from all 705. If those 696 true probabilities are each within $\xi$ of the target and the exact score is at most $e$, then the [gap-11 probability error](../../studies/observation-limits/PROOF.md#a-numerical-prediction-bound-at-an-unobserved-gap) is at most $320e+6100\xi$. When using the evaluator, add its error bound to the reported score to get an upper bound $e$.

One four-site probability distinguishes **this particular pair**. At grid indices 0, 6, 12 and 18 the 110-state chain makes four reds [slightly more likely](../../studies/observation-limits/PROOF.md#how-close-is-the-triple-model-on-this-schedule) than the diffusion does. The difference is between $2.9654\times10^{-32}$ and $2.9655\times10^{-32}$. The [calculation on all 110 states](../../studies/observation-limits/PROOF.md#repeating-the-four-site-calculation-on-all-110-states) checks the same gap using a Poisson clock. Both calculations use the same chain. The distinction survives even if the reported probability can err by $10^{-40}$ in either direction, since twice that error is smaller than the gap.

With the same tolerance on each entry and no constraint tying the errors together, [retaining only the weighted sum](../../studies/observation-limits/PROOF.md#resolution-after-retaining-only-the-rounded-score) can leave this pair indistinguishable. The checker exhibits two rational input lists with exactly the same computed score. For this pair the largest probability difference occurs on six sites, so the 696 entries through order seven alone retain the separation threshold of the full vector. The nine extra patterns address a test against an entire class of models. From independent records of the eleven readings, telling the pair apart with error probabilities summing to at most 1/10 [takes more than $1.39\times10^{47}$ records](../../studies/observation-limits/PROOF.md#how-close-is-the-triple-model-on-this-schedule).

The loss from keeping only the score persists even if [each report must be the law of one equilibrium process](../../studies/observation-limits/PROOF.md#if-every-report-must-be-a-law). Keep the 110-state law unchanged. In the other report use the target except with a probability between $2.975\times10^{-41}$ and $2.976\times10^{-41}$ of selecting a two-state process at the outset. The mixture can match the first report's score with every input still within $10^{-40}$ of the target. The mixing probability depends on which weights are used.

The [example with a bounded input error](../../studies/observation-limits/PROOF.md#using-the-interval-functions) treats the numbers from the 110-state chain as reports with tolerance $10^{-40}$ per entry. The score interval contains zero. The 696 lower orders exclude the target. Keeping them and the score also gives a gap-11 prediction interval of radius below $1.2\times10^{-27}$. The pair probability for every compatible sampled model lies in that interval. For the 110-state chain it equals the target value exactly.

#### A finite approximation on the same schedule

The [schedule calculation](../../studies/observation-limits/PROOF.md#a-reproducible-finite-substitute) places $n\ge5$ points on each circle. On the interval from grid index 0 to 18 the error in any one assignment of colors at designated times is below $16/n^2$. With $n=4096$ there are 32,774 states and each such error is below $2^{-20}$. Total variation of the entire path needs a separate estimate. The rotation in this calculation is interpolated on the edge from 3 to 0.

### 5. Approximation has a cost

[Resource tradeoffs](../../studies/resource-tradeoffs/README.md) · [Least activity theorem](../../studies/resource-tradeoffs/PROOF.md#4-the-least-mean-number-of-hidden-jumps)

State count, the Shannon entropy of a stationary state, mean jump rate and entropy production measure different resources. Activity counts even jumps invisible to the lamp. Entropy production compares the hidden path with its time reversal. A short visit to a rarely occupied state can have a small effect on snapshots and a large effect on the probability of a switch.

For a [finite-dimensional symmetric target](../../studies/resource-tradeoffs/PROOF.md#symmetric-targets) of prediction dimension $r$ with $d$ colors, a joint law at $2(r-d)+3$ consecutive times with fixed positive spacing suffices for the activity theorem. Grid error means total variation distance between those joint laws, the largest discrepancy in probability over events. The infimum of mean jump rates among exact equilibrium jump realizations equals the best limiting mean rate among finite continuous-time jump machines as both grid error and hidden entropy production tend to zero.

#### Why both the state count and the mean jump rate diverge for the diffusing square

The square's [linear representation](../../studies/forced-diffusion/PROOF.md#2-a-reference-process-and-its-finite-linear-representation) has a self-adjoint nonpositive generator and orthogonal color projections. The constant function has norm one. The representation therefore meets the hypotheses with $r=46$ and $d=2$, giving the same 91 readings. The [jump obstruction](../../studies/forced-diffusion/PROOF.md#7-jump-obstructions-and-a-boundary-example) makes the exact infimum infinite. A sequence of finite jump machines whose grid error and hidden entropy production both vanish must have mean jump rate tending to infinity. A bounded subsequence would contradict the equality of infima.

A [direct argument for the square](../../studies/forced-diffusion/PROOF.md#why-the-mean-jump-rate-must-grow) shows that both the mean jump rate and the number of occupied states tend to infinity. In the proof, each hidden state is represented by its predictions for 46 words. A common activity bound $M$ would give limiting predictions with probability at most $Mt$ of changing in time $t$. In this limit let $D$ be the chord distance between the two angles when both predictions belong to the same specified corner, and zero otherwise. The first two harmonics give $\mathbb E[D^2]$ asymptotic to a positive multiple of $t$ and $\mathbb E[D^4]=O(t^2)$. But Cauchy–Schwarz gives $(\mathbb E[D^2])^2\le Mt\,\mathbb E[D^4]$. The left side is of order $t^2$ and the right side at most of order $t^3$.

A common **state bound** would leave only finitely many angles in the limit. Some must differ since the mean squared distance is positive. If the least positive distance is $b$, then $D^4\ge b^2 D^2$, again incompatible with the two orders above.

The [general path approximation theorem](../../studies/resource-tradeoffs/PROOF.md#3-how-many-states-suffice-for-a-chosen-approximation) guarantees finite equilibrium approximations. In the [diffusion paper's approximation](../../studies/forced-diffusion/PROOF.md#what-a-finite-equilibrium-chain-can-approximate), put $n$ points on each circle, including the waiting circles, and interpolate the rotation on the edge from 0 to 1. For $n\ge5$ this gives $8n+6$ states and full color path error $O_T(n^{-2})$ in total variation on any fixed $[0,T]$. The observed switch rate stays exactly the same. The invisible steps along the circles cost order $n^2$ jumps per unit time.

The grid error can even be **zero throughout** if we allow positive dissipation. For sufficiently large even $n$, an [exact finite realization of the diffusing square](../../studies/forced-diffusion/PROOF.md#appendix-a-how-little-dissipation-suffices-for-exact-agreement) has $16n^2+24n+6$ states, positive entropy production of order at most $n^{-2}$ and mean jump rate of order $n^2$. It matches every set of times. Thus the infimum of entropy production among exact finite realizations is zero, and no finite realization attains it. The activity theorem explains why the growing jump rate cannot be replaced by a bounded one. It does not specify the optimal growth rate.

#### Brief flashes between readings

In the same symmetric setting, take a sequence of finite jump machines with vanishing grid error and hidden entropy production. Agreement then extends in the limit to any fixed number of readings in a bounded time interval. The [criterion for full paths](../../studies/resource-tradeoffs/PROOF.md#b7-one-probability-without-rate-bounds) needs one more probability. At any one fixed positive duration, the chance of no change anywhere in the interval must approach its target value. Under the stated hypotheses this is also sufficient for convergence in total variation of the color paths on every fixed interval. Equal endpoint colors allow intervening switches.

For example, start with a lamp switching at rate 1. Add an independent device that occasionally reverses which color is displayed. It turns on at rate 1 and off at rate 999. The two machines are in equilibrium. At times 0, 1/2 and 1 the distance between the color distributions is about **0.000870223**. Over that same unit interval the distance between the full paths is [between **0.617816** and **0.632489**](../../studies/resource-tradeoffs/PROOF.md#b11-a-finite-bound-for-the-opening-example). A pair of quick successive switches can reveal an inversion missed by all three readings.

What if the probabilities are only approximate? Measure time in grid steps. Let $\epsilon$ be the sum of the joint grid error and the candidate's hidden entropy production rate. For a finite stationary chain, [Theorem O](../../studies/resource-tradeoffs/PROOF.md#appendix-k-finite-path-bounds-from-one-extra-observation) gives a choice of **one** additional quantity $b$.

- Use the excess of the mean visible switch rate over the target, or zero if the rate is lower.
- Alternatively, fix a positive duration and use the shortfall of the probability of no switch below the target, or zero if the probability is higher.

On any fixed interval the path error in total variation is $O(\sqrt\epsilon+b)$. If the target colors themselves are Markov the bound improves to $O(\epsilon+b)$. No common bound on hidden rates is needed. Even if both extra observations agree exactly, a target with memory can require the [square-root term](../../studies/resource-tradeoffs/PROOF.md#k8-sharp-errors-even-when-an-additional-observation-is-exact). For example, a [four-state target and a five-state chain](../../studies/resource-tradeoffs/PROOF.md#k9-enclosing-a-cancellation-with-five-states) in equilibrium can agree on the mean switch rate and the chance of no switch for one time unit, yet differ in the probability of uninterrupted black during the first $1/1024$ unit.

#### What one continuously observed interval adds

Another option uses the same grid and a single extra mean. Watch the lamp throughout one short interval. Give a zero score if the color changes. Otherwise weight the observation by the colors read at fixed offsets before and after the interval. [Theorem Q](../../studies/resource-tradeoffs/PROOF.md#appendix-m-weighting-a-constant-interval-by-the-colours-on-either-side) gives the weights from the target's inverse Gram matrix and an upper limit on the duration. If the mean falls short of its target by $b$ (take $b=0$ for an excess), the path error is $O(\epsilon+b)$ even for targets with memory.

On [four equally likely states](../../studies/resource-tradeoffs/PROOF.md#m3-a-score-on-the-four-sites-of-l6), let $\sigma=\pm1$ be the constant color during $1/6$ time unit, with $p,q$ the signs read $\log 2$ time units before and after. The score on that event is

$$
 2\left(1+\frac{(64p-5\sigma)(64q-5\sigma)}{9}\right).
$$

Two equilibrium chains agree on every triple of readings. The probabilities of a constant interval differ by about $0.000060$. The score means differ by about $0.08958$, but the absolute score can reach $1060$. A larger mean difference alone gives no assurance that fewer records suffice. This use of continuous observation is distinct from the [score computed from 705 discrete events](#what-survives-when-only-the-score-is-kept).

#### Exact agreement at every sample time

Return to the pentagon. Its [stationary weights](../../studies/finite-motion/PROOF.md#8-the-pentagon-and-an-exact-finite-rank-certificate) are $60/437$ at each red vertex and $60/(437i)$ in blue room $i$. With rates 3 and $i$ out of these states, the mean jump rate is $1200/437$. Half of those jumps change color.

Let a finite continuous-time competitor have entropy production at most $s>0$. Require exact agreement for every word at unit spacing. [Theorem G](../../studies/resource-tradeoffs/PROOF.md#appendix-e-exact-samples-of-an-arbitrary-finite-equilibrium-chain) applies because the pentagon chain is finite, irreducible and reversible. With $\Delta=2$ it supplies competitors whose mean jump and color switch rates each approach the corresponding pentagon rate plus two as $s$ tends to zero. Their path distance on $[0,1]$ tends to $1-e^{-1}$. How many states are needed to keep this distance above a fixed threshold in $(0,1)$? With no activity cap, [Theorem E](../../studies/resource-tradeoffs/PROOF.md#appendix-c-exact-samples-and-hidden-switches) gives a lower bound of order $(\log(1/s))^2$. Theorem G with a sufficiently large $\Delta$ achieves that order. At $s=0$ the pentagon factor already fixes the entire right-continuous color law.

#### A different square and two costs with the same exponent

The resource study uses a square with twelve leaves at each corner. It occasionally loses its phase. Take its binary reading and a rotation of $\sqrt2-1$ turns. A general window for this model has 271 readings, since $r=136,d=2$. Among equilibrium continuous-time chains on at most $m$ states, the [smallest error on that grid](../../studies/resource-tradeoffs/PROOF.md#53-precision-and-stationary-memory) is of order $m^{-6}$. To make both error probabilities at most $1/4$ when testing this specified rotation against those chains, the [duration of a single stationary record](../../studies/resource-tradeoffs/PROOF.md#9-how-long-must-one-watch) must be of order $m^{12}$. This order suffices at any fixed spacing and remains necessary even with all switch times. Those exponents concern this rotation model.

The power $m^{-6}$ also occurs in [the earlier study of this rotation law](https://github.com/rykwfcyd-spec/terra-incognita-open/blob/12a131fc15797eedf7654f283635120f616718d6/studies/hidden-dissipation/proofs/dissipation-scale.md#L1-L15). There one requires exact agreement at all times and minimizes the entropy production rate. Here we can set the entropy production rate to zero and minimize the error. [Theorem 4](../../studies/resource-tradeoffs/PROOF.md#53-precision-and-stationary-memory) explains both powers. In the stated time units, with allowed grid error $\xi$ and dissipation rate at most $s$, the least number of states has order $(\xi+s)^{-1/6}$ as $\xi+s$ decreases to zero. At $\xi=0$ the construction matches all times. At $s=0$ the same error order holds even for full paths on a fixed positive interval.

#### Several internal steps per reading

Keep the second square and report all 104 locations, including waiting sites. Use a *discrete* stationary chain with the same transition at every step of duration $h=1/k$, for a positive integer $k$, and fixed state labels. Require the relative entropy of the stationary one-step flow against its reverse to be at most $h s$ with $s=h^4$, counting every step. For the rotation by $\sqrt2-1$ turns, [matching every word at spacing $h$](../../studies/resource-tradeoffs/PROOF.md#10-a-different-experiment-at-the-same-observation-times) takes order $h^{-2/3}$ states. Matching every word [only at integer times](../../studies/resource-tradeoffs/PROOF.md#appendix-i-keeping-a-separate-waiting-site-for-every-position) takes order $h^{-1/2}$. The same internal clock is used in both comparisons.

**Does the machine use all those states often?** For [another fixed irrational angle and a specified sequence of step sizes](../../studies/resource-tradeoffs/PROOF.md#appendix-j-total-state-count-and-the-mass-on-frequently-used-states), keep the 104 labels, integer readings and the same cost rule. The minimum number $M$ of occupied states grows as $(\log(1/h))^2$. A chain with order $M$ states can put stationary probability tending to one on just $O(M^{1/4})$ of them. The state count defined in the foundations study includes even the rare states.

### 6. When the prediction law determines the hidden motion

[All equilibria](../../studies/all-equilibria/README.md) · [Theorems and proofs](../../studies/all-equilibria/PROOF.md#1-setting-and-results)

Take a stationary snapshot and replace the hidden state by its list of future word probabilities. The set of all one-time laws of this list is convex and compact. [Theorem 1](../../studies/all-equilibria/PROOF.md#1-setting-and-results) requires the reflected second moments of the record and exchangeable pairs of lists with prescribed conditional means at arbitrarily short times. Together they suffice, including for infinite prediction dimension. In finite dimension the pair condition can be replaced, in the presence of the moments, by inequalities for continuous monotone fields.

If the record fixes a unique prediction distribution on finitely many points, look at the possible neighbors at each point under all compatible symmetric flows. A common finite chain is forced exactly when the displacements to those neighbors are linearly independent at each point. Independence is automatic if the number of points equals the prediction dimension. With more points it matters. [Two records of rank seven](../../studies/all-equilibria/PROOF.md#72-two-eight-point-laws-of-rank-seven) each fix eight prediction points. One forces the eight-state motion. For the other, a nine-state machine makes the prediction process fail the Markov property.

[Two colors cannot force a connected three-state equilibrium chain](../../studies/all-equilibria/PROOF.md#6-proof-of-theorem-5) with unequal red rates into the single blue state. The two-vertex variant of the pentagon forces a four-state chain. In a [seven-site line](../../studies/all-equilibria/PROOF.md#7-what-each-condition-contributes), linear combinations of future predictions with nonnegative coefficients cannot isolate the middle room. Reflected products supply the missing constraint.

**A sensor from another study.** In the equilibrium-compatible regime $m<s$ of [Dobrynin and Stroujkova](https://arxiv.org/pdf/2611.24898v1#page=5), the binary record fixes a product. Across every color-changing edge in any finite equilibrium realization, multiply the two endpoints' total rates of switching color. The result is always $s^2$, even when both individual rates change. [The derivation](../../studies/all-equilibria/PROOF.md#73-a-switching-sensor) also determines the full range of rate distributions and shows that five consecutive readings in distribution suffice.

**Three readings per run.** For [another setting of the sensor](../../studies/all-equilibria/PROOF.md#74-dissipation-from-three-readings) each pair law on its own fits a two-state equilibrium machine. Combining two lags forces positive dissipation regardless of the number of hidden states. With $8192$ independent stationary triples the sum of the probabilities of missing this sensor and rejecting an equilibrium machine is below $1/20$. For two specified frequencies the minimum per-step dissipation in discrete time can be computed exactly. Whenever that minimum is positive and finite, there is a uniform extra cost per interval in continuous time, even over arbitrarily many states and arbitrarily high rates.

## What if the observer times complete visits?

A visit begins at a color change. Looking at a stationary lamp during a red visit gives a different starting distribution. In the [three-state reference](../../studies/foundations/PROOF.md#7-relation-to-prior-work-and-terminology), the two red states at entry have probabilities $1/3$ and $2/3$. At a stationary instant conditional on red, each has probability $1/2$. The initial rates of switching to blue are therefore $10/3$ and $3$, respectively.

[Fredkin and Rice's Theorem B](https://pmc.ncbi.nlm.nih.gov/articles/PMC6644979/) gives conditions under which joint densities of adjacent visits determine those of longer sequences. In the three-state reference the decay rates within each color are distinct and all their coefficients in the duration density are nonzero, as required. The pentagon misses these conditions because all five red vertices have the same rate into blue. Only one exponential appears in the red duration density.

Three machines give the **same joint distribution for adjacent visits**. In one the particle walks on the pentagon. In another it stays at its starting vertex between blue visits. In the third it chooses a room afresh at each entry to blue, with probability $1/5$ per room. Start at a stationary switch to blue and measure the lengths $S,U$ of two blue visits separated by one red visit. The [mean of $e^{-S-U}$](../../studies/finite-motion/PROOF.md#what-the-spell-lengths-explain-on-their-own) separates all three.

$$
 \underbrace{\frac{5041}{10000}}_{\text{fresh choice}}
 <\underbrace{\frac{20161}{39600}}_{\text{walk}}
 <\underbrace{\frac{9329}{18000}}_{\text{fixed vertex}} .
$$

The last mean includes all five starting vertices with equal weight at blue entry. A single frozen trajectory stays with one room. On the grid, an [explicit reconstruction](../../studies/finite-motion/PROOF.md#reading-the-pentagon-back-from-the-color-probabilities) uses only color probabilities. In a numerical check the same calculation recovers all five red edges of the walk and no red edges in the frozen model.

### Are separate duration distributions enough?

Suppose complete red and blue visits alternate independently, each duration drawn from a finite mixture of exponentials. Give red components rates $\lambda_i$ and entry probabilities $\alpha_i$, blue components rates $\mu_j$ and entry probabilities $\beta_j$. One state per component suffices. Use rates

$$
 q_{R_i B_j}=\lambda_i\beta_j,\qquad q_{B_j R_i}=\mu_j\alpha_i
$$

and no jumps within a color. At each switch the next component is drawn afresh. Stationary weights proportional to $\alpha_i/\lambda_i$ and $\beta_j/\mu_j$ give detailed balance and the correct length bias at a typical instant. This construction appears in [the proof of Theorem 9 in an unrefereed manuscript](https://github.com/ipitchford/hidden-dissipation-floor/blob/v1.1.0-candidate/PAPER.tex#L416-L431).

- In the three-state example, every blue visit begins in the same state. Its duration is independent of the subsequent choice of red state. The Markov property at entry gives independent complete visits, an instance of the [gateway condition](https://arxiv.org/pdf/q-bio/0501029#page=7). [Two red components and one blue](../../studies/foundations/PROOF.md#durations-start-at-a-switch) suffice. This gives another equilibrium machine with no direct jumps between red states.
- In the pentagon, separate durations would need one red component and five blue. Independence would give six states, contradicting the minimum of ten.
- In the diffusing square, the [total color exit rate](../../studies/forced-diffusion/PROOF.md#2-a-reference-process-and-its-finite-linear-representation) is constant within each location even while the angle moves. Two red and five blue main locations each give one rate. Waiting copies add just one rate per color. Independence would give a nine-state equilibrium realization, which the diffusion theorem excludes.

Thus complete visits can each have simple distributions even when their dependence forces a continuous motion at equilibrium.

## Why a finite window can determine the entire law

A **word** specifies colors at designated times. With the hidden present given, its future probability is a function of the hidden state. Two such functions have an observable inner product in equilibrium. Reflect one word into the past and ask for it jointly with the other word. Conditional independence of the past and future gives a product, and reversibility makes the backward prediction equal to the forward one. Averaging over the present gives the [inner product formula](../../studies/foundations/PROOF.md#6-what-the-past-and-future-determine-more-generally).

### Where equilibrium enters

For blue, red, blue at three consecutive readings, write $p^-$ and $p^+$ for the probabilities of blue one step back and ahead given the hidden middle state. Write $1_R$ for its red indicator. The [general formula](../../studies/foundations/PROOF.md#5-a-property-forced-under-equilibrium) is $\mathbb E[1_R p^-p^+]$. In the [nonequilibrium 11-state example](../../studies/finite-motion/PROOF.md#what-changes-without-reversibility) the two copies $x,y$ have the same backward prediction, the average of their two forward predictions. The unsplit states have equal backward and forward predictions. Replacing the past by another future overestimates the probability by

$$
 \mathbb E[1_R(p^+)^2]-\Pr(BRB)
    =\frac{\pi_1}{4}(p_x^+-p_y^+)^2>0,
$$

where $\pi_1$ is the total mass of the copies. Here $B$ means blue and $R$ red. The measured probability is identical for the two machines.

### Pairing words at three separations

Here is how a finite window can be enough even with no size bound on an equilibrium competitor. In the target, start with the $d$ color indicators. Form longer words by specifying a new color one step before each existing word, and keep the span of their prediction functions. Once the space stops growing it is invariant. Let $s$ be the first depth at which the final dimension $r$ is reached, counting the initial indicators as depth zero. Each strict increase adds at least one dimension, so $s\le r-d$. The [finite construction](../../studies/finite-motion/PROOF.md#2-why-one-spacing-suffices) and [diffusion construction](../../studies/forced-diffusion/PROOF.md#4-why-one-grid-of-91-times-is-sufficient) prove separately that a single positive spacing gives the required dimension.

Put two words of at most $s$ steps on opposite sides, with a gap of zero, one or two grid steps between their starting times. These placements fit in $2s+3$ readings. Shared starts fix the inner products and give an isometric map $J$ from the target prediction space into the candidate's space. The map preserves the constant and commutes with imposing a color at the start, since that operation keeps or erases each word. With $B$ and $K$ the respective one-step operators, the other placements give $J^*KJ=B$ and $J^*K^2J=B^2$. Thus

$$
 \|KJf-JBf\|^2=\langle f,B^2f\rangle-\|Bf\|^2=0.
$$

This rules out an additional component invisible after projection. Self-adjoint half steps are positive semidefinite since each is a square. Uniqueness of positive square roots, repeated halving and continuity then give [agreement between samples](../../studies/finite-motion/PROOF.md#3-identifying-a-subspace-in-an-arbitrarily-large-model). This count agrees with [Chen's fixed-window argument](https://github.com/Yuteng-Chen/openrsi-physics-solutions/blob/df20d0bc5238e96afb2a99517884f1068d9b7dab/PC-90064/proof.md#1-extrapolating-a-short-block) for sampled laws with finite continuous-time realizations in the [specified class](https://github.com/OpenRSI-Foundation/physics-commons/issues/1009). His $k=r-d+1$ counts letters. Using the upper bound $s\le k-1$ gives $2s+3\le 2k+1$. For two colors the bound gives five readings at rank three, 19 at rank ten and 91 at rank 46. The pentagon and diffusion proofs allow equilibrium competitors on general state spaces.

### Reconstruction in word coordinates

Choose a basis of words by retaining a new word when the Gram determinant stays positive. Let $\Gamma_j$ be the three matrices of paired events for that basis at separations $j=0,1,2$. Because $\Gamma_1=\Gamma_0 B_{\rm word}$, the [matrix of one step in word coordinates](../../studies/forced-diffusion/PROOF.md#4-why-one-grid-of-91-times-is-sufficient) and its generator at spacing $h$ are

$$
 B_{\rm word}=\Gamma_0^{-1}\Gamma_1,\qquad
 Q_{\rm word}=h^{-1}\log B_{\rm word}.
$$

The [pentagon reconstruction](../../studies/finite-motion/PROOF.md#reading-the-pentagon-back-from-the-color-probabilities) uses an orthonormal basis. Its one-step matrix $\Gamma_0^{-1/2}\Gamma_1\Gamma_0^{-1/2}$ is the same operator in that basis. Its eigenvalues are positive, so the logarithm uses real values. The last equality to check is $\Gamma_2=\Gamma_1^\top\Gamma_0^{-1}\Gamma_1$. It expresses the zero squared norm above. The resulting matrices act on predictions. A word basis need not correspond to individual hidden states.

**Does a unique matrix identify the machine?** In the [three-state example](../../studies/foundations/PROOF.md#a-unique-canonical-matrix-and-different-generators) Larget's construction gives the same canonical matrix for the whole family with uniform stationary weights. Its second column is $(-26,-12,-20)^\top$. The first and third entries are off the diagonal, so their negative signs rule out a Markov generator in these coordinates.

The [same construction for the pentagon](../../studies/finite-motion/PROOF.md#the-same-color-at-successive-readings) shows why the observation convention matters. Let $q_k$ be the probability that $k$ consecutive readings at unit spacing are red. Form the five-by-five matrix with entries $q_{i+j+1}$ for $0\le i,j<5$. Its determinant lies between $10^{-31}$ and $2\times10^{-31}$, so it has rank five. Replace $q_k$ by the probability of uninterrupted red from 0 to $k-1$. Now the entries are $(300/437)e^{-i-j}$, an outer product of rank one. A blue visit and return between readings makes the sampled calculation sensitive to the five different rooms.

### Comparing the two window bounds

**Why do 19 and 91 also appear in classical word comparison?** If both sampled models have linear representations of dimensions at most $r$, the [weighted automaton bound](https://lmcs.episciences.org/908/pdf#page=5) gives $2r-1$ readings without assuming equilibrium. More generally [subtract the two word probabilities](../../studies/resource-tradeoffs/PROOF.md#c1-what-the-samples-fix) in a direct sum of dimensions $r$ and $m$. Starting at the initial row, the span obtained by appending letters stops growing by length $r+m-1$. If the final column pairs to zero with every row up to that length, all words agree. This tests the sampled laws. For two colors and $m=r$ the number equals $2(r-d)+3$. The equilibrium argument above allows a competitor of unrestricted dimension and recovers probabilities between readings.

**When is the length sharp?** The [moment construction](../../studies/resource-tradeoffs/PROOF.md#22-losing-one-reading-or-one-order-in-the-error) gives a worst case for every $r\ge d\ge2$ and every fixed spacing. An equilibrium target of dimension $r$ and an equilibrium competitor of dimension $r+1$ agree for one fewer reading and disagree at $2(r-d)+3$ readings. For example, at $r=3,d=2$ two models agree on all four-reading words and differ by $1/1728$ in the probability of the marked color at both ends of five readings. Hence no shorter consecutive grid suffices for exact recovery for every target of the given dimension and alphabet size when the competitor's dimension is unrestricted. A particular law, a different schedule or a more limited question can require fewer readings. In the pentagon at unit spacing, the sixteen words of four letters already span the prediction space, so three steps on either side give $2\cdot3+3=9$ readings.

### When does one more reading improve a path estimate?

For the [three-state lamp](../../studies/foundations/PROOF.md#what-pairs-miss-in-equilibrium), **two different color laws** match every pair at every lag with just three states. Both admit equilibrium realizations. When only one state is red, the variance of the rate into blue given red is zero. When only one state is blue, it is 1 at equilibrium. One triple resolves this difference. In finite equilibrium the entire law follows from the blue marginal, blue pairs at gaps of one through four steps and a consecutive blue-red-blue triple. The measurements use five grid sites but at most three readings per event.

Now allow finite stationary continuous-time chains with entropy production rate at most $s$. Require exact agreement for **all** choices of times up to the specified order, including arbitrarily short gaps. For the same lamp, agreement on triples allows worst-case path error of order $\sqrt{s}$ as $s\downarrow0$ on any fixed positive interval. Agreement on four readings bounds it by $O(s)$.

Here is how to apply [Theorem P](../../studies/resource-tradeoffs/PROOF.md#appendix-l-how-many-freely-spaced-readings-constrain-path-error). Count the dimensions of successive spaces of predictions. Start with the current color indicators, allow any delay before the first reading, then add a color condition at the present and repeat. Write $m_*$ for the smallest number of readings, including a current one, needed to span the target space. The path bound $O(s)$ uses $2m_*$ readings.

If delaying words of length $m_*-1$ already supplies all directions, the count for equilibrium identification can drop to $2m_*-1$. Indeed two such words supply the three inner-product matrices above. A single color at the center gives the inner products with a color projection inserted. Its squared norm on each vector is given by that same projection, so the zero-residual argument also works for arbitrary equilibrium state spaces. The quantitative path estimate here concerns finite candidates. The theorem proves sharpness of both counts for targets admitting a finite equilibrium realization with all off-diagonal rates positive.

- For the lamp the two indicators and a delayed blue prediction span three dimensions by the [positive determinant](../../studies/foundations/PROOF.md#3-the-state-minimum-and-the-complete-uniform-family). Thus $m_*=2$. Its reference has all six rates positive. The theorem gives the sharp counts three and four above.
- For the diffusing square the [successive dimensions](../../studies/observation-limits/PROOF.md#four-readings-with-a-longer-schedule) are $2,30,38,46$. Two readings including the present span 38 dimensions. Delaying them gives all 46. Thus $m_*=3$. The general argument gives five readings for equilibrium identification and six for the $O(s)$ path guarantee. The square has no finite equilibrium realization, so the sharpness clause does not apply. Its special geometry brings equilibrium identification down to four. This does not give the linear path bound from four readings.

### Recovering a hidden motion

**Why require a continuous-time equilibrium process?** A [different ten-state transition matrix](../../studies/finite-motion/PROOF.md#why-a-reversible-discrete-step-is-insufficient) reproduces every pentagon word at unit spacing. It is reversible and its eigenvalues are positive. Nevertheless, the only possible reversible generator has an entry $-100/10101$ between distinct states. After six successive positive square roots, the putative transition probability from red vertex 1 to blue room 2 at time $1/64$ is below $-1/50000$. The chain agrees on the grid but has no map giving even the sampled pentagon as a color-preserving Markov factor. This illustrates the distinction between the two candidate classes in the observation limits study.

There is one more step to a hidden motion. An isometry can fail to preserve pointwise products, as the [two equilibrium machines](../../studies/foundations/PROOF.md#5-a-property-forced-under-equilibrium) illustrate. The finite study constructs [nonnegative indicators](../../studies/finite-motion/PROOF.md#4-why-the-coordinates-are-a-partition). The diffusion study uses [inequalities from the exits](../../studies/forced-diffusion/PROOF.md#53-the-pointwise-relation) to turn two linear predictions into a unit complex number and its square. Only then can the decay of the two modes imply the [entire heat law](../../studies/forced-diffusion/PROOF.md#62-two-harmonics-determine-all-the-rest).

## Can one long record decide between the models?

Return to the **diffusing square**. Suppose we see every color switch from one stationary start. Compare the specified target with [stationary pure jump Markov models](../../studies/resource-tradeoffs/PROOF.md#1-experiments-and-conventions) on standard Borel spaces. Exit rates are finite almost everywhere, and only finitely many jumps occur in bounded time from stationarity. Require mean activity and hidden entropy production at most $A$ and $S$ per unit time, respectively. Both budgets are finite and nonnegative. They apply to the stationary population and allow mixtures. State count and mixing speed have no common bounds. The test can randomize its decision.

Here the [long-record theorem](../../studies/resource-tradeoffs/PROOF.md#12-the-exact-obstruction-to-reliable-testing-with-two-budgets) gives a sharp distinction. The observed law has finitely many switches on bounded intervals and is ergodic under a unit shift. Indeed the [finite realization](../../studies/forced-diffusion/PROOF.md#11-normalizing-the-finite-chain-and-comparing-laws) is irreducible, so its unit-time matrix has positive entries. Its stationary process is mixing and so is the color record.

How much weight can an allowed mixture put on a process giving the exact target law? For an exact jump realization with finite activity $a$ and finite entropy production rate $\sigma$, a weight $\beta\in(0,1]$ is possible if $\beta a\le A$ and $\beta\sigma\le S$. One may put the remaining weight on a motionless state. Write $w$ for the supremum of all such weights, or zero if none is feasible.

- **If $S=0$**, the worst-case error of an optimal test tends to zero as duration grows. Zero entropy production forces detailed balance because the relative entropy of the stationary jump flow against its reverse vanishes. Finite activity makes the transition semigroup strongly continuous. For a stationary machine of activity $a$, the chance of a jump in time $t$ is at most $at$. Jensen's inequality gives $\|P_t f-f\|_2^2\le4\|f\|_\infty^2 at$ for bounded functions. Continuity extends by contraction and density. The diffusion result rules out any exact equilibrium jump realization of finite activity, even at an enlarged finite activity budget. Thus the matching weight $w$ of the theorem is zero. The same holds for $A=0$ since the target changes color.
- **If $A>0$ and $S>0$**, errors cannot vanish uniformly. Let $a,\sigma$ be the positive finite rates of the finite realization. With probability $\beta=\min(1,A/a,S/\sigma)$, choose it at the start. Otherwise choose a motionless state. This competitor satisfies both budgets. A test accepting the target with probability $p$ under its own law has errors at least $1-p$ on the target and $\beta p$ on this competitor. The larger error is at least $\beta/(1+\beta)$ at every duration.

For any fixed $S>0$, a sufficiently large finite $A$ even allows an exact competitor with no mixing at the start. Choose a member of the exact family above with $\sigma_n\le S$ and take $A$ at least its mean jump rate. The two color distributions are identical at every duration, so the best maximum error is $1/2$ by a fair random guess and the matching weight is one.

As duration grows, the best sum of the two error probabilities tends to $w$, while the best maximum tends to $w/(1+w)$. These statements concern one start and a worst case at each duration.

**Suppose we read only at a fixed spacing $\tau>0$.** The same theorem replaces $w$ by $w_\tau$, defined by matching every sampled word. Every exact path match is a grid match, so $w_\tau\ge w$. For this square the criterion for vanishing errors stays the same. The target mixes at every positive spacing. If $S=0$, matching even the [91-reading distribution](../../studies/forced-diffusion/PROOF.md#1-statement) would force diffusion in an equilibrium jump model, an impossibility. If $A=0$, even two readings can differ in color under the target and must agree under every candidate. If both budgets are positive, the mixture above still works. The competing jump models run continuously between readings.

## How to read and reproduce the results

Run these commands from the repository root. The observation limits calculation uses NumPy, five compressed certificates, the [score coefficients](../../studies/observation-limits/PROOF.md#a-coefficient-file-for-direct-evaluation) and the [gap-11 certificate](../../studies/observation-limits/gap11.json). Leave Python assertions enabled. The other five use only the standard library. A compatible environment is Python 3.12 with NumPy 2.4.3.

    python -B studies/foundations/check.py
    python -B studies/finite-motion/check.py
    python -B studies/forced-diffusion/check.py
    python -B studies/observation-limits/check.py
    python -B studies/resource-tradeoffs/check.py
    python -B studies/all-equilibria/check.py

To check sufficiency and precision without the five compressed files, use [the shorter calculation](../../studies/observation-limits/README.md#what-the-script-checks). From the `studies/observation-limits` directory with all six Python files, `score.json` and `gap11.json`, run

    python -B -c "import check; check.identification()"

The full run above is needed for the minimum of nine patterns.

The calculations give examples and finite certificates. The proofs explain why they apply to every candidate in the specified class. None of these exact distributional inputs is supplied by a single experimental run.

## Source and attribution

The [repository license terms](../../README.md#license) cover the code under MIT and the text under CC BY 4.0. Each study's `study.json` names the AI systems used and provides the status, prior work, limitations and evidence for its claims. All six studies are marked `self-checked`.

## Related studies

[Predictive dimension and state count](https://github.com/rykwfcyd-spec/terra-incognita-open/tree/main/studies/six-state-equilibrium) and [decompositions at a single cut](https://github.com/rykwfcyd-spec/terra-incognita-open/tree/main/studies/fourteen-causes) illustrate distinct ways to measure hidden complexity. [Sampling interval](https://github.com/rykwfcyd-spec/terra-incognita-open/tree/main/studies/rotation-states), [dissipation in finite machines](https://github.com/rykwfcyd-spec/terra-incognita-open/tree/main/studies/hidden-dissipation) and [regular dwell times](https://github.com/rykwfcyd-spec/terra-incognita-open/tree/main/studies/dwell-variance) give examples of the interaction between timing and resource requirements.
