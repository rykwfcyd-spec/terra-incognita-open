# How well can two equilibrium readings tell time?

<!-- summary:start -->
**In short.** Only two readings of a stationary reversible process are available. The sharp worst-case mean squared error for a lag in a fixed positive interval is asymptotically twice the squared upper endpoint divided by the information budget in nats. A finite uniform chain reaches it. Every optimal sequence must lose information at an asymptotically constant rate. For walks on finite abelian groups, worst mean squared error times log state count has limit inferior at least 3.1004 when the upper lag is one.

`self-checked` · `proof` · `partly known` · [Laws, hidden states and energy](../../README.md#laws-hidden-states-and-energy) · [what the labels mean](../../README.md#labels)
<!-- summary:end -->

[Proof and sources](PROOF.md) · [Earlier occupation problem](../occupation-clock/README.md)

Read a machine once, walk away and read it again. There is no record of its jumps. The time between readings is somewhere in a fixed interval $`[a,B]`$ with $`0<a<B`$. The machine is a stationary reversible Markov process. You can design it and the estimator for that interval.

## The best possible error

Let $`b`$ be the number of bits. Minimize the worst mean squared error over the interval. Its [sharp asymptotic value](PROOF.md#1-two-extreme-budgets-give-the-same-constant) is

```math
 \frac{2B^2}{b\log 2}(1+o(1)).
```

All the internal states of the machine can fit into $`b`$ bits. A system with unlimited states and a perfect second reading cannot beat the leading constant if the first reading carries at most $`b`$ bits of mutual information about the initial state. Bias is allowed.

## What every optimal clock forgets

For a sequence attaining this value, at time $`s`$ the information shared between the initial reading and the current state must be approximately $`b(1-s/B)`$ bits up to $`B`$, with an error small relative to $`b`$. Even if the earliest possible final reading is quite late, the [information loss](PROOF.md#rigidity-at-equality) is constrained starting at time zero.

## How to reach the bound

[Small random steps in the hyperbolic plane](PROOF.md#3-distance-in-a-negatively-curved-plane) have no preferred direction. There is so much more room far away that the distance from the starting point grows approximately linearly with time. The ratio of its variance to its mean approaches two. The distance therefore serves as a clock.

[Fold the plane](PROOF.md#4-folding-onto-finitely-many-triangle-labels) into a finite collection of triangle labels connected in three random matchings. For a typical trajectory, the two labels determine the displacement of the triangle centers before the number of possible destinations becomes too large. A counting argument supplies a single choice of matchings for all candidate times. Finally [split the triangles into equal-area cells](PROOF.md#5-a-finite-uniform-chain-within-the-budget). This gives a finite symmetric jump chain. Its rate and the work needed to read it are unrestricted.

## What changes away from equilibrium

Now permit a steady entropy production rate up to $`\sigma`$ in a finite chain. Write $`M`$ for the number of available states, $`K=\log M`$ and $`L=B-a`$. Reading two exact states gives [the following optimal asymptotic risk](STATES.md), also with uniform stationary weights,
```math
 \frac{BL}{M}\coth\left(\frac{L}{2M}
                   \left(\sigma+\frac{K}{B}\right)\right)(1+o(1)).
```
For $`\sigma=o(M)`$ this is equivalent to $`2B^2/(K+B\sigma)`$. At unlimited rates it is $`BL/M`$. An oriented ring with a period slightly longer than $`L`$ reaches the latter bound. The proof applies even to chains that make many quick revisits to a state.

## Limiting the message instead of the whole machine

If only the initial message has at most $`M`$ values, and the final state is read exactly, the [answer changes](DISSIPATION.md). With unlimited internal states in the design, the optimum is asymptotic to
```math
 \frac{2B^2}{K+B\sigma}+\frac{L^2}{12M^2}.
```
If only mutual information at the start is limited to $`K`$ nats, replace $`12`$ by $`2\pi e`$. When $`\sigma`$ is of order $`M^2`$, the error from the motion and the error from the first reading **add**. One way to prove this is to hide the location of the first reading in a long stationary path, then give the estimator the path itself as auxiliary information.

## What if jumps are scarce?

Keep the first-message limit and full final state. Impose at most $`A`$ jumps on average per unit time and let $`A`$ grow at any speed. Define $`0<u\le1`$ by
```math
 2u\mathrm{atanh}u=(\sigma+K/B)/A.
```
For unlimited entropy production take $`u=1`$. The [optimal error](ACTIVITY.md) is asymptotic to $`B/(Au^2)`$ plus the same coding term as above. The two terms must still be added when they are comparable.

At equilibrium, a single jump can update many coordinates. Send the index of one that happens to be at its rare endpoint. At the final reading look only at the selected coordinate. Its conditional motion is biased even though the entire chain is reversible. This construction can require far more than $`M`$ states.

## Limiting both the state count and the jump rate

With $`n=AB`$, fix $`k=K/n>0`$ and $`s=\sigma/A\ge0`$. [The exact variational formula](CAPACITY.md) gives the leading risk as $`B^2/(n C(k,s))`$. Only the Fisher information at one lag of a finite chain enters the supremum. Pricing its stationary entropy and average rate gives the same value as requiring a uniform final design with a hard state count and a rate cap in every state.

The [joint bounds](JOINT.md) determine $`C(k,s)=u(k+s)^2`$ when $`(1+u)/(1-u)`$ at that argument is an integer. The noninteger value is open in general. Near equilibrium the [local game](GAME.md) restricts likely destinations and the [route argument](ROUTES.md) requires many paths to merge. Even in a product, [mergers have to occur within the active factors](CAPACITY.md#5-can-independent-clocks-supply-the-missing-mergers).

For reversible optimal clocks the binary decision made on each edge must [survive later noise](RECIPROCITY.md). The squared response of one decision to a second move has total mass $`1-u^2`$ and is asymptotically reciprocal. Under a per-state rate cap the [local sign experiments](NEIGHBORHOODS.md) even have symmetric relative entropies in the limit. A separate [counterexample to a tree quotient conjecture](../tree-quotient/PROOF.md) shows why equality in related infinite-walk entropy bounds does not justify assuming a single tree.

For [commuting moves and other clocks admitting two independent observations with a common continuation](CONTINUATION.md), the asymptotic lower bound on the worst mean squared error times the log state count is at least 3.1004 when the upper lag is one. Such clocks also miss the joint bound at every finite positive limiting ratio of the log state count to the jump budget.

## What a single efficient lag implies

Scale the longest lag to one and the per-state rate cap to $`n`$. At equilibrium set $`(\log M)/n\to u\log q`$ with $`u=(q-1)/(q+1)`$ and fixed $`q>1`$. If the Fisher information reaches $`nu^2(1+o(1))`$ at lags tending to one, the [same machine](EXPERIMENT.md) has information asymptotic to $`nu^2/s`$ at **every** fixed shorter lag $`s>0`$. Two readings at lag $`s+h/\sqrt n`$ are locally equivalent to one observation from $`N(uh,s)`$. Even the conditional distribution of the unobserved trial count has a prescribed Gaussian limit. If an optimal worst-case estimator exists asymptotically, three independent copies suffice for one estimator attaining the time-dependent precision throughout compact interior intervals.

## Restrictions along a path

There is a [single symmetric kernel](INTERACTION.md) valid for a range of lags and starting sites of an asymptotically efficient clock. After centering at the law seen from one end of a typical jump, the change in law across the jump is an approximate unit-eigenvalue direction in the covariance identity. Mixing the two endpoint laws increases the corresponding eigenvalue.

With the **extra** assumption that this kernel can be chosen positive semidefinite on zero-mass vectors, [a stopping-time restriction](STOPPING.md) holds. The conditional probability of a past jump's binary event avoids the interior between $`1/(1+q)`$ and $`q/(1+q)`$ throughout the later observation segment up to negligible errors. Crossing the midpoint requires an approximately opposite jump in the associated Hilbert space. Positivity for general optimal clocks remains open.

## Can intermediate tree states change the ratio?

Consider a stationary reversible walk in moving coordinates on a regular tree with $`b`$ forward branches. Let its harmonic distributions of directions be arbitrary finite-entropy densities relative to the uniform views, with finite mean entropy in the chosen coordinates. If each move changes likelihoods by just $`q`$ and $`1/q`$, [the only possible move](TREE-POTENTIAL.md) between distributions is to the uniform view from a neighboring vertex. Thus $`q=b`$. Even an [approximation](TREE-LIMIT.md) with tight relative entropies forces this ratio. An [entropy inequality](TREE-ENERGY.md) relates the condition to how long two independently sampled directions stay together. The cut and the density values may vary with the state.

## Reproduction and scope

The evidence is analytic. The [proof](PROOF.md) specifies a family, a decoder, probability bounds on misreadings and the cost of making the state space finite. It derives the lower bound from an [information inequality](../occupation-clock/PRECISION.md#2-an-information-bound-for-a-time-measurement) proved for arbitrary reversible semigroups. [The script](check.py) evaluates the information inequality for a symmetric two-state clock.
