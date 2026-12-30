# A fast-mixing binary record forces maximal hidden dependence in equilibrium

[Overview](README.md) · [Exact constants](check.py)

## 1. A separation on the same physical clock

For stationary variables at two times define $`\alpha(t)`$ as the supremum of
$`|\Pr(A\cap B)-\Pr(A)\Pr(B)|`$ over events at the two respective times, and $`\beta(t)`$ as the total variation distance of their joint law from the product of their laws. Use total variation with maximum one. We will attain the largest possible values already at two endpoints, hence also for the entire past and future. For the visible record define $`\psi(t)`$ as the supremum of

```math
 \left|\frac{\Pr(A\cap B)}{\Pr(A)\Pr(B)}-1\right|
```

over **all** positive-probability past events through time zero and future events from $`t`$ onward.

**Theorem.** There is a stationary red/blue record $`Y`$ with prediction rank 158 having the following properties.

1. Its visible dependence satisfies $`\psi_Y(t)\le (187753/168)\exp(-t/212)`$.
2. There is a bounded-rate equilibrium jump realization. For **every** continuous-time equilibrium realization $`X`$, even on an arbitrary standard Borel space, $`\alpha_X(t)=1/4`$ and $`\beta_X(t)=1`$ for all $`t>0`$. Its hidden spectral gap is zero. The two hidden endpoints have infinite mutual information even though the mutual information of the two observed halves is at most $`\log 158`$.
3. Drop detailed balance, keeping the same clock and all observation times. There is an irreducible countable-state realization with bounded rates converging uniformly exponentially in total variation to stationarity. No finite continuous-time chain with deterministic labels realizes this record, even without detailed balance.
4. For any known spacing $`h>0`$, matching the exact distribution of 315 consecutive readings in continuous-time equilibrium already implies property 2. Yet at any fixed spacing there is a **finite strictly positive reversible discrete-time chain** giving every word. There is even a common finite matrix exponential for all gaps above any prescribed positive delay, which may depend on the delay.

Equilibrium means a strongly continuous self-adjoint Markov semigroup on stationary $`L^2`$ with reversal fixing the hidden state. The letter is a function of the current state. The example in 2 is ergodic and correlations of **fixed** square-integrable functions converge to zero. The events approaching the supremum in $`\alpha`$ can depend on the lag. The countable construction in 3 uses one-way edges and no finite entropy-production bound.

## 2. The circle machine

Use the following continuum version of [the finite factor construction](../forced-factors/PROOF.md#4-the-machine), without the full reset. Write $`m`$ for normalized Haar measure on $`\mathbb T=\{z:|z|=1\}`$ and $`\gamma=(3+4\mathrm i)/5`$. This is an irrational rotation. If $`\gamma`$ were a root of unity then $`\gamma+\bar\gamma=6/5`$ would be a rational algebraic integer.

There are four square layers numbered $`0,1,2,3`$, each with a phase $`z\in\mathbb T`$. A circuit in increasing order sends $`z`$ to $`\gamma z`$. Only the edge from $`3`$ to $`0`$ changes phase, and its reverse undoes the change. Square edges have conductance one. Five probe layers $`v=4,\ldots,8`$ have coordinate $`s\in\mathbb T`$. Write $`b(z)=1-\mathrm{Re}\,z`$. Use the following pairs $`(L,a)`$ in layer order,

```math
 (3,b),\quad(3,2-b),\quad(5,b),\quad(5,b^2),\quad(5,6-b-b^2).
```

A probe edge joins $`(0,z)`$ to $`(v,z^L)`$ with conductance density $`a(z)`$ relative to $`m(dz)`$. Every profile is nonnegative. In the reverse direction, conditional on a move to $`0`$ from $`s`$, the $`L`$ roots are drawn with probabilities $`a(z)/(L\bar a)`$ where $`\bar a=\int a\,dm`$. Their sum is one since every profile has degree less than $`L`$.

The total incident main-edge densities with respect to the uniform phase on **each** layer are

```math
 u=(10,2,2,2,1,1,1,3/2,7/2).
```

Set $`\lambda_v=v+1`$. At a main site in layer $`v`$ take main edges at total rate $`\lambda_v`$, distributing the rate in proportion to the indicated conductances, and enter a private waiting copy at rate $`\lambda_v`$. A copy returns to the same site at rate one. Layers $`0,2`$ are red and the other main layers blue. A waiting copy has the opposite color. Every jump changes color. The stationary weights of a main layer and its copy are $`u_v/\lambda_v`$ and $`u_v`$, each times $`m`$, divided by

```math
 M=\sum_v u_v(1+1/\lambda_v)=187753/5040 .
```

The edge measures are symmetric. The exit rate is at most 18, so one may take independent Poisson opportunities of rate 20 and use transition $`I+G/20`$ for the generator $`G`$ just defined, including stays.

## 3. The entire machine is a factor

### What the words determine

On each square layer take the trigonometric polynomials of degree at most seven. On the probes with three roots take degree two in $`s`$ and on those with five roots degree one. Use the same choices independently on the waiting layers. This space $`V`$ has real dimension $`2(4\cdot15+2\cdot5+3\cdot3)=158`$. All masks and waits preserve it by the frequency calculation in [Section 5 of the finite study](../forced-factors/PROOF.md#5-why-the-rank-stays-fixed). Only multiples of $`L`$ survive the average over roots. The layer totals are constant, as required for that calculation.

Here are the steps giving the full span and the order properties needed below. Write $`D`$ for the diagonal part of $`G`$ and $`F=G-D`$. Since all moves flip color, $`F`$ is the limit of cross-color waits divided by time, and $`e^{tD}`$ is the limit of products of same-color compressions of short waits. Write $`P=\lim_{t\to\infty} e^{t(D+I)}`$. It projects onto the waiting copies. The product $`PF e^{tD}FP`$ acts on copies in layer $`v`$ by $`\lambda_v e^{-2t\lambda_v}`$. At $`t=1/(2\lambda_v)`$ this is uniquely maximal there. Normalized powers select the waiting-layer projection $`W_v`$ and $`FW_vF/\lambda_v`$ selects the main layer. These are limits of positive operations on $`V`$.

A square circuit produces rotation by $`\gamma`$ up to a scalar. The distinct powers $`\gamma^k`$ for $`-7\le k\le7`$ permit frequency selection by interpolation. The probe indicators give $`b,b^2`$ at layer $`0`$, hence frequencies one and two. Averaging $`bz^2`$ onto the three-root probe and returning gives a nonzero multiple of $`bz^3`$, supplying three and four. Averaging $`bz^4`$ onto the five-root probe and returning gives $`bz^5`$ up to scale, supplying five and six. Return from the squared profile with $`s`$ to obtain seven. Conjugation and matching edges give all square functions. Multiples of $`L`$ transfer to all probe modes. Thus the prediction space equals $`V`$.

By [the finite-window isometry](../forced-factors/PROOF.md#2-transporting-the-linear-predictions), any matching equilibrium machine has an isometry $`J`$ from $`V`$ into its own functions, intertwining masks and waits. It suffices to match 315 successive readings. The restricted layer projections preserve the order defined by $`Jf\ge0`$. Their images of the constant are disjoint nonnegative orthogonal functions summing to one, hence indicators. Every $`Jf`$ is bounded because it is a finite combination of conditional probabilities. Applying the projections to bounding constants plus or minus $`f`$ proves that these projections under $`J`$ are the actual layer masks.

### A double zero replaces two distinct zeros

On a square layer put $`Z_k=J(z^k)`$ with the layer restriction understood. The identity $`Z_0=1`$ and unit conditional second moments follow by isometry. Write $`Z=Z_1`$. Translates of $`b`$ and $`b^2`$ have nonnegative images by positive transfers along the square and the edges from probes. The integer powers of $`\gamma`$ are dense on the circle. Take a common full-measure set for this countable family and use continuity in the rotation parameter $`\theta`$ to obtain

```math
 1-\mathrm{Re}(e^{-\mathrm i\theta}Z)\ge0,\qquad
 \tfrac32-2\mathrm{Re}(e^{-\mathrm i\theta}Z)
       +\tfrac12\mathrm{Re}(e^{-2\mathrm i\theta}Z_2)\ge0 .
```

The first bound and the norm force $`|Z|=1`$. Taking $`\theta=\arg Z`$ in the second gives $`\mathrm{Re}(\bar Z^2 Z_2)\ge1`$. The norm forces $`Z_2=Z^2`$.

For $`k=3,6`$ take the probe with $`(3,b)`$ and for $`k=5`$ the one with $`(5,b)`$. The real and imaginary parts of the image of $`s^{k/L}`$ are bounded. Transfer the bounding inequalities to the square as above and rotate, obtaining for a finite $`C`$,

```math
 \left|Z_k-\tfrac12(e^{-\mathrm i\theta}Z_{k+1}
                      +e^{\mathrm i\theta}Z_{k-1})\right|
       \le C(1-\mathrm{Re}(e^{-\mathrm i\theta}Z)).
```

At $`\arg Z`$ the right side has a double zero. Both the value **and the derivative** of the complex expression on the left must vanish. This gives $`Z_{k+1}=Z Z_k`$ and $`Z_{k-1}=\bar Z Z_k`$. The order $`3,5,6`$ recovers all remaining powers.

On a probe the normalized map from square functions to the probe is positive in the transported order, unital on those layers, and sends $`z^L`$ to $`s`$. The bounds $`\mathrm{Re}(\bar w z^L)\le1`$ transfer for all unit $`w`$ by a countable dense subset. Thus the image of $`s`$ has modulus one by its norm. The inequality

```math
 2-2\mathrm{Re}(\bar w^j z^{Lj})\le j^2(2-2\mathrm{Re}(\bar w z^L))
```

transfers for retained powers. At $`w`$ equal to the transported first character it forces the $`j`$th character to be its $`j`$th power, again by the norm. The same argument applies along the matching edge to each waiting copy. We now have a measurable layer and phase map $`\phi`$ such that $`Jf=f\circ\phi`$ for all $`f\in V`$.

### Conditional transitions for every power

Only the low harmonics have so far been identified. We verify the factor for **all** bounded functions. Write $`\Phi f=f\circ\phi`$ and use $`P_t`$ for the competing semigroup. For $`f\in V`$, the bounded finite-dimensional evolution gives

```math
 P_t\Phi f=\Phi f+t\Phi Gf+O_f(t^2)
```

in essential supremum. Fix the initial layer and phase $`u`$. For a destination layer let $`\nu`$ be the subprobability of its phase $`y`$ at time $`t`$, conditional on the full initial hidden state. All estimates below are uniform up to null sets.

- On the same layer, $`\nu(1)=1-dt+O(t^2)`$ and $`\nu(y)=u(1-dt)+O(t^2)`$, with $`d`$ the total exit rate for this layer. Hence $`\nu(|y-u|^2)=O(t^2)`$ and $`\nu(y-u)=O(t^2)`$. The expansion $`y^k=u^k+k u^{k-1}(y-u)+O_k(|y-u|^2)`$ for positive $`k`$ gives the same first-order stay formula for every power. Negative powers follow by conjugation.
- For a move to a prescribed phase $`w`$ at a possibly variable rate $`q`$, $`\nu(1)=tq+O(t^2)`$ and $`\nu(y)=tqw+O(t^2)`$. Thus $`\nu(|y-w|^2)=O(t^2)`$. Since the mass is $`O(t)`$, $`\nu(|y-w|)=O(t^{3/2})`$. All powers have the required first-order terms. A nonadjacent layer has only $`O(t^2)`$ mass.
- For a return from a probe at $`s`$ to the square, the target roots satisfy $`y^L=s`$. The known $`L`$th power gives $`\nu(|y^L-s|^2)=O(t^2)`$. For any integer $`k=Lq+j`$, $`0\le j < L`$, the inequality $`|y^k-s^q y^j|\le |q|\,|y^L-s|`$ reduces its integral to the known integral of $`s^q y^j`$ with error $`O_k(t^{3/2})`$. This determines all return moments without supposing that the competitor is a jump process.

Consequently the generator of $`P_t`$ on $`L^2`$ acts on $`\Phi f`$ by $`\Phi Gf`$ for every layerwise trigonometric polynomial. These polynomials are uniformly dense in continuous functions on the disjoint circles, and $`G`$ is bounded on that space. The probe averages are continuous because the finite sum over roots does not depend on a choice of branch. Closedness of the generator extends the identity to all continuous $`f`$. Uniqueness of solutions of the semigroup evolution equation gives $`P_t\Phi f=\Phi e^{tG}f`$. Testing on a countable dense set determines the probability kernels, hence this identity holds for bounded Borel $`f`$.

### Which distribution of phases occurs?

The pushforward law is reversible for $`G`$ by the intertwining. The finite jump measures on distinct layers balance by differentiating at zero for their bounded functions. Along a matching square edge, the phase laws normalized within the two layers are therefore related by the matching rotation. A circuit makes the conditional law invariant by $`\gamma`$. Every nonconstant Fourier coefficient must vanish, so this law is Haar. The reverse flow from each probe has constant total rate, and the forward pushforward of $`a(z)m(dz)`$ by $`z^L`$ is $`\bar a\,m`$. This determines the probe laws, and the matching waiting edges determine the copies. Layer masses already follow from the indicators. Thus $`\phi`$ has the distribution in Section 2 and the **whole** circle machine is a Markov factor.

## 4. Dependence that cannot be removed in equilibrium

Define the circle variable $`A`$ to be $`z^{15}`$ on the square and $`s^{15/L}`$ on each probe, with identical definitions on copies. It is uniform in each layer. It changes only on the twisted edge, by $`\gamma^{15}`$ or its inverse. The factor has a bounded-rate construction, so for each lag $`t`$ the pair satisfies

```math
 A_t/A_0\in\{\gamma^{15j}:j\in\mathbb Z\}
```

almost surely. Under independent endpoints this event has probability zero. Thus $`\beta_X(t)=1`$ and the relative entropy of the joint law with respect to the product is infinite in every realization.

Take $`B_k=\{\mathrm{Re}\,A^k\ge0\}`$, of probability $`1/2`$. There are positive integers $`k`$ for which $`\gamma^{15k}`$ is arbitrarily close to 1. The expected number of changes of $`1_{B_k}`$ during time $`t`$ in the factor is at most $`20t`$ times the Haar measure of the symmetric difference of a semicircle and its rotation by $`\gamma^{15k}`$. This follows by stationarity and the uniform phase on the two layers of the twisted edge, where the rate across the edge is constant. That bound tends to zero along a sequence. The two endpoint events then have covariance tending to $`1/4`$, the maximum by Cauchy–Schwarz. The unit mean-zero characters $`A^k`$ likewise have Dirichlet energies tending to zero, ruling out a spectral gap.

For the factor itself any function of zero energy must agree across almost every matching edge. Invariance under the irrational rotation on the square forces constancy there by the Fourier argument. All probe and copy values then agree with that constant. By the spectral theorem the semigroup converges strongly to the constant projection as $`t\to\infty`$. This concerns fixed functions. It is consistent with both suprema above.

## 5. What the record can remember

An event in the entire future has a conditional probability $`f`$ given the starting state that lies in $`V`$, by the cylinder formula and a monotone class argument. The same holds for a past event by reversibility. On a layer of conditional dimension $`d=2k+1`$, each Fourier coefficient of a nonnegative $`f`$ has magnitude at most its conditional mean. Thus $`\|f\|_\infty`$ is at most $`\max_v(d_v^{\rm dim}/p_v)\,\mathbb E f`$, where $`p_v`$ here denotes the stationary mass of a layer, including copies separately. Consequently

```math
 \|f\|_2^2\le C(\mathbb E f)^2,\qquad
 C=\max_v d_v^{\rm dim}/p_v=187753/168.
```

### A gap on the prediction space

Multiply the Dirichlet energy by the normalization $`M`$ and call the result $`\mathcal E`$. It is the sum of the integrated squared differences over undirected edges with the conductance densities in Section 2. Use $`\|\cdot\|`$ for the norm in Haar measure on one layer. Put $`c=\int f_0\,dm`$.

For a group of probes with the same $`L`$, fix $`s`$ and average over the $`L`$ roots. Denote that average by $`E`$. Write $`g=f_0-E f_0`$. Minimizing the energy contributions of these probes over their values at $`s`$ gives

```math
 \Big(\sum_a \bar a\Big) E |g|^2 -
 \sum_a\frac{|E((a-\bar a)g)|^2}{\bar a}
 \ \ge\;
 \left(\sum_a\bar a-\sum_a\frac{\mathrm{Var}(a)}{\bar a}\right)E|g|^2 .
```

Here $`\sum a`$ is constant and the first two moments of each profile are the circle moments, since twice its degree is less than $`L`$. The bracket equals $`1`$ for the three-root probes and $`58/21`$ for the five-root probes. In the latter case the variances are $`1/2,17/8,37/8`$ with means $`1,3/2,7/2`$.

Conditional averaging over $`L`$ roots keeps just the multiples of $`L`$. No nonzero frequency of absolute value at most seven is a multiple of both three and five. Adding the two bounds and integrating therefore gives

```math
 \|f_0-c\|^2\le \mathcal E_{\rm probes}.
```

For the other square layers a path of at most two edges from layer $`0`$ and Cauchy–Schwarz give $`\|f_v-c\|^2\le3\mathcal E`$. For a probe,

```math
 u_v\|f_v-c\|^2\le 2\mathcal E_{v,0}+2\|a\|_\infty\|f_0-c\|^2 .
```

Summing $`u_v\|f_v-c\|^2`$ on the main layers gives at most $`(10+3\cdot6+6+6+6+10+14)\mathcal E=70\mathcal E`$. In the stationary variance use $`c`$ as comparison constant, $`1/\lambda_v\le1`$, and bound each waiting-copy square by twice the main square plus twice the matching-edge square. This yields

```math
 M\,\mathrm{Var}_\pi(f)\le (3\cdot70+2)\mathcal E=212\mathcal E .
```

Thus the spectral gap on $`V`$ is at least $`1/212`$.

For two events on opposite sides of a gap $`t`$, their joint probability is $`\langle f,e^{tG}g\rangle_\pi`$ for the respective conditional probabilities. Subtracting the means, the gap and the norm bounds give the stated $`\psi`$ inequality, uniformly even for very rare events. As an additional check, products of predictions on a layer have degree at most twice its retained degree. Uniform quadrature on $`2k+1`$ phases in that layer integrates them exactly. Thus a common mixture of 158 independent past and future pairs works at a cut by the same argument as [the finite case](../forced-factors/PROOF.md#a-cut-costs-only-the-rank). Data processing bounds the mutual information of the two halves by $`\log 158`$.

## 6. A countable machine that forgets its state

Drop detailed balance. Keep the **same continuous clock**, uniformizing at rate 20. In the discrete chain of opportunities, a stay is one step. We introduce a finite memory of a planned route, visible only to the hidden machine.

### Choosing the routes

Write $`r=\gamma^2`$. For each $`\ell=1,\ldots,7`$ let $`d_\ell`$ be the first positive integer such that $`\mathrm{Re}\,r^{\ell d_\ell} < 0`$. These exist by irrationality. Form

```math
 B(X)=\prod_{\ell=1}^7
 (1-2\mathrm{Re}(r^{\ell d_\ell})X^{d_\ell}+X^{2d_\ell}),
 \qquad \frac{B(X)}{B(1)}=\sum_{j=0}^{K}w_j X^j .
```

All coefficients are nonnegative and sum to one after normalization. The $`\ell`$th factor vanishes at $`r^\ell`$. Thus

```math
 \sum_j w_j\gamma^{(2j-K)\ell}=0\qquad (1\le|\ell|\le7).
```

The list of $`d_\ell`$ is $`(1,1,3,2,1,2,4)`$, so $`K=28`$. This is a positive quadrature on finitely many points of a dense orbit. No rounding of angles is required.

### Monitoring a planned route

Start in the idle mode. Whenever idle at main layer $`0`$ at the start of a step, choose $`j`$ with probabilities $`w_j`$, independently of the actual move. The planned route is $`j`$ forward circuits followed by $`K-j`$ reverse circuits of the square. Monitor the next $`4K`$ steps, including the step on which the plan was chosen.

- Use exactly the original transition rule while following the plan. Keep the chosen plan and progress in the hidden state. Do not initiate further plans during an attempt.
- At the first mismatch, including a stay, retain the actual destination and become idle immediately. When idle outside layer $`0`$, simply use the original transition.
- At a complete match, replace the final phase on main layer $`0`$ by an independent uniform eighth root of unity and become idle.

The trial probability, conditional on its chosen plan and initial phase, is the same for every plan. The four successive origin layers on either orientation visit each square layer exactly once, with respective required step probabilities $`\lambda_v/(20u_v)`$. Thus a single specified circuit has probability $`p=3/1600000`$ and success probability is $`p^K`$. Every success spells exactly the same alternating colors including all intermediate steps. A transition advancing an active trial from its first completed step to its second has no reverse transition to the earlier active flag. A mismatch would clear the flag. Thus the stationary hidden entropy production of this construction is infinite.

**Why the complete record is unchanged.** From every idle state the probability of any finite word of opportunity colors agrees with that of the original chain. Use induction on the number of future steps. The assertion is immediate at zero steps. Away from the starting layer use the common one-step rule. At a trial, compare with the original chain carrying the same independent plan without any phase replacement. After a mismatch use the induction hypothesis. If the word ends before the trial completes and no mismatch occurred, no observed output has changed. For a complete match starting at $`z`$ the original future prediction is a degree-seven polynomial in the final phase $`z\gamma^{2j-K}`$. The conditional plan weights on the matched paths are still $`w_j`$, even after prescribing all the intermediate colors, since all success probabilities and all these colors agree. Averaging that polynomial gives its constant term. A fresh uniform eighth root has the same average. The shorter suffix starts idle, so induction applies again. This argument includes words ending exactly at the replacement and, by summation, all subsequences of opportunity times.

### Uniform recurrence and stationarity

Starting from any state, the first step can be a stay, clearing any active plan. In at most three more steps reach idle main layer $`0`$ via a shortest route, first leaving a copy if necessary. A probe returns to $`0`$ with a fixed positive total probability. Pad unused steps by stays. Each of the four required steps has probability at least $`1/200`$ uniformly in phase. From there a complete plan has probability $`p^K`$, so with $`D=4+4K=116`$ the step kernel $`R`$ satisfies

```math
 R^D(x,\cdot)\ge 200^{-4}p^K \,\nu(\cdot)
```

for every state, where $`\nu`$ is uniform on the eight fresh idle phases at layer $`0`$. This minorization gives a contraction in total variation every $`D`$ steps by a factor at most $`1-200^{-4}p^K`$. Completeness of probability measures in that distance gives a unique stationary law for $`R^D`$, also invariant for $`R`$ by uniqueness, and uniform exponential convergence. The bound proves positivity of a rate of convergence. Its small numerical value gives no useful short mixing time.

Take the countable set of states reachable from the support of $`\nu`$ by finite sequences of positive-probability moves. It is countable because each state has finite branching. It is closed and irreducible by the minorization. To match the stationary colors, initially give each layer its original mass, use idle mode, and choose phases uniformly on the eighth roots in that layer. This initialization can also be made on the larger circle state space with all flags allowed. The at-most-seventh powers integrate exactly, so the induction gives the original stationary opportunity-color law. Convergence to the unique stationary distribution, supported on the reachable countable set, preserves that law by shifting every finite observation window forward. Finally take independent Poisson opportunities of rate 20. The continuous-time chain has bounded rates and converges uniformly exponentially by averaging the discrete bound over a Poisson count. Conditioning on those counts gives the original color law at all physical times.

### Why no finite chain can do this

We include the argument to distinguish a genuinely countable realization from an oversized finite presentation. It uses the [rotation argument for nonnegative matrices](https://github.com/rykwfcyd-spec/terra-incognita-open/blob/a29d04cfe005baa087645faa6c6bc1917dba3268/studies/rotation-states/proofs/rotation-memory.md).

Suppose a finite stationary continuous-time candidate agrees at all times. Drop null states. On its span of future predictions there is a linear map onto $`V`$ sending each word to its reference prediction. It is well defined because any vanishing combination of candidate predictions has zero joint pairing with every past word. In the reference these pairings are the inner products with spanning vectors. The map commutes with waits and masks.

On $`V`$ let $`C`$ select layer $`0`$, traverse the square and return there, dividing out the four rate factors, and vanish on all other layers. It acts by a rotation on layer $`0`$. The positive operations above approximate $`C`$ in finite-dimensional norm by nonnegative combinations of products of waits and masks. Nested limits can be diagonalized on a basis of $`V`$. The corresponding candidate matrices are nonnegative. Their stationary averages against $`1`$ agree with those of the approximants in the reference and are bounded. Positive stationary weights in a finite model bound each entry. A convergent subsequence gives a nonnegative matrix $`D`$ still intertwining on the candidate prediction span. Thus it has the eigenvalue $`\gamma`$ or its conjugate, since the quotient does. For every positive integer $`k`$ the candidate stationary average of $`D^k1`$ equals that of $`C^k1`$, the mass of layer $`0`$. Thus all powers are bounded entrywise. The spectral radius is exactly one. The unit eigenvalues of a finite nonnegative matrix of spectral radius one are roots of unity by the Perron–Frobenius theorem applied to irreducible diagonal blocks. This contradicts the choice of $`\gamma`$.

## 7. The role of the clock and of the comparison class

[Finite sampling, Theorems 1 and 2](../finite-sampling/PROOF.md#1-statements) apply because the reference process is uniformizable. Section 4 gives a simple stationary eigenspace. Hence one obtains the finite reversible samplers and the eventual matrix exponential in property 4. A continuous-time equilibrium candidate matching the stated finite window has the circle factor. In particular it cannot be countable, since the phase is uniform.

For a control, add a constant-conductance edge from each phase at layer $`0`$ to a single new site, of any positive conductance density. Return uniformly, give the site a waiting copy and normalize the outgoing rates and masses by the changed incident conductances as in Section 2. This is an equilibrium realization with a full redraw. All layers reach the new site by a uniformly positive probability in a bounded number of uniformized steps with stays allowed. The resulting equilibrium machine is uniformly ergodic by the same minorization argument. Merely having irrational phase shifts in the model would therefore be insufficient.

### Relation to previous results

[Berbee and Bradley, Theorem 1.1](https://ir.cwi.nl/pub/1854/1854D.pdf#page=4) construct a countably valued discrete-time process with exponentially decaying upper mixing excess ($`\psi^*-1`$) without a representation by their irreducible Markov chains. The comparison differs in both directions. Here the output is binary and has two-sided ratio control. It **does** have a uniformly ergodic countable Markov representation. The obstruction concerns every continuous-time equilibrium representation on the same clock.

[Bradley's survey, Section 1](https://arxiv.org/pdf/math/0511078#page=2) gives the mixing coefficients. [Bradley on reversible chains](https://arxiv.org/abs/1403.4895) discusses gap equivalences under Harris recurrence. We use direct event and energy estimates because the forced process has countable orbits of zero stationary mass. [Berkes and Borda](https://arxiv.org/abs/2204.00274) study random walks generated by rotations and contrast notions of convergence. The slow characters and singular orbits are standard mechanisms. The reason every equilibrium representation inherits them here is the phase and transition identification in Section 3.

The [rotation study](https://github.com/rykwfcyd-spec/terra-incognita-open/tree/a29d04cfe005baa087645faa6c6bc1917dba3268/studies/rotation-states) separates countable driven and equilibrium realizations, using phase redraws. The [diffusion study](../forced-diffusion/PROOF.md#1-statement) forces a Brownian coordinate on intervals of survival in a color. The present example identifies an entire bounded-rate jump factor at all times, with neither a gap nor absolute regularity, from exponentially mixing predictions. The planned circuits erase a hidden variable in the driven model while preserving even the colors read during the attempt.

### Reproduction

Run **python -B check.py** in this folder. The code evaluates the Fourier averages, the constants in the visible gap bound, and the circuit weights over the rational numbers. It checks all signed nonconstant harmonics through order seven. The infinite state-space claims follow from the kernels and proofs above. The only choice of irrational rotation tested is the specified one, and the route exponents use the first negative real parts, with no search for a favorable mixing estimate.
