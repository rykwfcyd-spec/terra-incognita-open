# Two predictions can contain all the occupation times, or fail to give even the elapsed time

[Overview](README.md) · [Finite checks](check.py)

## 1. What is common and what can change

An equilibrium machine has a stationary probability, a strongly continuous self-adjoint Markov semigroup on its $`L^2`$ space, and a deterministic red or blue label at each state. State spaces are standard Borel. A **prediction** is the vector of conditional probabilities of all finite future color words given the present state, including words beginning at the present. Use rational gaps for the coordinates. In finite prediction dimension a finite basis gives equivalent coordinates. These probabilities do not condition just on the observed colors.

**Theorem.** A single binary observation law of prediction dimension 158 has the following properties.

1. All its equilibrium machines have the **same distribution of the prediction vector**. This distribution has no atoms. Even agreement of the joint law at 315 consecutive times of one known positive spacing suffices among continuous-time equilibrium machines.
2. In one equilibrium machine the prediction is an injective function of the state. From **two** such predictions one Borel function recovers the elapsed time, the time spent in each color and in fact the time spent in each of 18 identifiable layers. It does not receive the times as input. In a stationary construction there is one probability-one event on which this holds on all finite intervals of nonnegative time.
3. In another equilibrium machine the state space, stationary law and prediction function are identical. At every positive lag the joint law of the two states has density bounded above and below by strictly positive constants relative to independent stationary states. Thus even two distinct positive elapsed times cannot be perfectly distinguished. Even given a fixed lag, the red occupation time is not a measurable function of the two predictions.
4. There is also a realization with bounded total jump rates, on exactly the same prediction states. In particular one common finite self-adjoint exponential works above any prescribed positive delay by [the finite sampling theorem](../finite-sampling/PROOF.md#4-one-finite-exponential-for-every-allowed-gap).

These statements concern exact laws and real-valued predictions. In particular they are not an inference procedure on a finite string of observations. The discontinuity in the clock readout matters.

## 2. The layers and the rotations

Use the nine main circles and their private copies from [the hidden dependence study](../hidden-mixing/PROOF.md#2-the-circle-machine). Here there is new motion inside **every** circle, including the copies. We specify the model to fix all normalizations.

The four main square layers $`0,1,2,3`$ carry $`z\in\mathbb T`$. Consecutive layers around the square are connected by matching edges of conductance one, relative to normalized Haar measure. The edge $`3\to0`$ multiplies $`z`$ by $`\gamma`$, defined below. The reverse undoes this. The other square edges leave $`z`$ alone. For probes $`v=4,\ldots,8`$ the coordinate is $`s=z^{L_v}`$, with profiles

```math
 (L_v,a_v)=(3,b),(3,2-b),(5,b),(5,b^2),(5,6-b-b^2),\qquad b=1-\mathrm{Re} z .
```

These edges from $`0`$ have conductance density $`a_v(z)`$ relative to Haar measure on $`z`$. In reverse, choose each root of $`s`$ with probability $`a_v(z)/(L_v\bar a_v)`$, where $`\bar a_v`$ is the Haar mean. The probabilities sum to one by averaging the frequencies over the roots. Put $`L_v=1`$ for the square and use the same $`L_v`$ on each corresponding copy.

The total incident main-edge densities are

```math
 u=(10,2,2,2,1,1,1,3/2,7/2).
```

At main layer $`v`$, take main edges at rate $`\lambda_v=v+1`$ in proportion to the conductances and enter the corresponding copy at rate $`\lambda_v`$ without changing its coordinate. A copy returns at rate 1 with the coordinate unchanged. Write $`d_v=2\lambda_v`$. All layer changes flip the color. Main layers 0 and 2 are red, the other main layers are blue, and each copy has the opposite color to its main layer. For indexing give the copy of $`v`$ the number $`v+9`$. The stationary weights are proportional to $`u_v/\lambda_v`$ on the main layer and $`u_v`$ on the copy, times Haar measure. Detailed balance holds on every edge. The label "copy" now describes the matching rule, not a frozen angle.

Put

```math
 n_j=2^{j^2},\quad \theta_j=\pi/(15 n_j),\quad
 \gamma=\exp\left(\frac{2\pi\mathrm i}{15}\sum_{j\ge1}1/n_j\right),\qquad j\ge1 .
```

The binary expansion of the sum has ones at the positive squares and unbounded gaps, so it is irrational. In particular powers of $`\gamma`$ are dense. Also $`(\gamma^{15})^{n_j}\to1`$ since the earlier terms give integral turns and $`\sum_{k>j}n_j/n_k\to0`$.

### Motion within a layer

Partition the positive integers by $`I_w=\{j\ge1:j-1\equiv w\pmod{18}\}`$. For each $`j\in I_w`$ run an independent rate-one Poisson process on **time spent in layer $`w`$**, with independent equiprobable signs on its points. At each point displace the local angle by $`\pm L_w\theta_j`$. The absolute sum of all displacements on a bounded time interval has finite expectation since $`\sum_j\theta_j<\infty`$. The process is constructed between layer changes using these drivers and the bounded rates of the edges. One can first sample the next layer holding time independently, run the angle process for that time and only then sample the edge according to the resulting phase. Independent increments give the Markov property. Equivalently one may use independent Poisson opportunities of rate 18 for the layer changes with extra stays.

The angular semigroup acts on character $`k`$ in layer $`w`$ by $`\exp(-t c_{w,k})`$, where

```math
 c_{w,k}=\sum_{j\in I_w}(1-\cos(k L_w\theta_j)).
```

It is symmetric and strongly continuous by the Fourier basis. Adding the bounded reversible generator of layer changes gives the required equilibrium semigroup, also seen by expanding over the ordered Poisson opportunities. All nonconstant modes have strictly positive decay rate in each layer. For $`0<|k|L_w\le7`$,

```math
 0\lt c_{w,k}\le\frac{49\pi^2}{450}\sum_{j\ge1}2^{-2j^2}<1.            \qquad\text{(1)}
```

## 3. Identifying the prediction space and the layer masks

Use on each square layer the trigonometric polynomials of degree at most seven. Use degree two in the local phase on probes with three roots and degree one on probes with five roots. Use the same spaces separately on their copies. Write $`V`$ for the direct sum, of real dimension $`2(4\cdot15+2\cdot5+3\cdot3)=158`$. Its invariance under the generator and color projections follows from the angular eigenvalues and the following edge rules. The transfer to layer 0 of $`s^q`$ from a probe gives a multiple of $`a_v(z)z^{L_v q}`$. In reverse only multiples of $`L_v`$ in the product $`a_v(z)z^k`$ survive. In absolute value the degrees before taking multiples are bounded by eight on the three-root edges and nine on the five-root edges. Matching edges preserve frequencies.

Write $`Q`$ for the restriction of the generator and $`E_c`$ for the two color masks. Put

```math
 D=\sum_c E_c Q E_c,\qquad F=Q-D,\qquad P=\lim_{t\to\infty}e^{t(D+I)}.
```

$`D`$ has eigenvalues $`-d_v-c_{v,k}`$ on main layers and $`-1-c_{v+9,k}`$ on copies. Now $`P`$ projects just onto the constants on the separate copies. Both $`F`$ and $`e^{tD}`$ are limits of positive operations in the colors and waits. Use the off-color blocks divided by time, and powers of the sum of the same-color blocks at time $`t/n`$, respectively. These facts also apply in the order transported from any matching equilibrium model.

Let $`h_v,o_v`$ denote the copy and main indicators. On $`h_v`$ the operator $`P F e^{tD}F P`$ has eigenvalue $`\lambda_v e^{-td_v}`$ and it vanishes on the complement of the copy constants. At $`t=1/d_v`$ this eigenvalue strictly exceeds all the others, by maximizing $`x e^{-x/d_v}`$. Normalized powers applied to $`1`$ yield $`h_v`$, and $`Fh_v/\lambda_v=o_v`$. For **linear span**, spectral interpolation in $`D`$ gives all main-layer projections by the disjoint intervals in (1) and the projection $`P_H`$ onto all copy functions. From a main function on $`v`$, $`P_H F`$ carries the same function to its private copy. Thus the projections onto individual copy layers can also be obtained by a round trip through the corresponding main projection, dividing by $`\lambda_v`$.

The span now contains all frequencies. Circuits of the square give the irrational rotation whose first fifteen character eigenvalues for $`-7\le k\le7`$ are distinct. They permit frequency selection by interpolation. The two profiles $`b,b^2`$ give the first two frequencies. Transferring $`z^2`$ to the probe $`(3,b)`$ and returning gives a nonzero multiple of $`bz^3`$, supplying powers three and four. Use $`z^4`$ and $`(5,b)`$ next to obtain five and six. Returning the first power of the local phase from $`(5,b^2)`$ supplies seven. Conjugation, transport around the square and transfer of $`z^{L_v q}`$ to a probe give every required function, including the copies. This proves the rank.

### Why the images are supported on the right layers

For any matching equilibrium realization, the [finite-window isometry](../forced-factors/PROOF.md#2-transporting-the-linear-predictions) transfers $`V`$ into bounded functions, intertwining all masks and waits. The rank gives the stated $`2\cdot158-1`$ readings. This uses the fixed-window argument of [Chen](https://github.com/Yuteng-Chen/openrsi-physics-solutions/blob/df20d0bc5238e96afb2a99517884f1068d9b7dab/PC-90064/proof.md#1-extrapolating-a-short-block). In what follows identify vectors with their images. The layer indicators just obtained are nonnegative by their **positive** constructions. Orthogonality and their sum $`1`$ make them indicators of a partition.

Spectral interpolation alone would not prove the support property for the other functions. The following argument uses both sides of the private edge.

- A copy eigenfunction $`f`$ with decay $`r<2`$ satisfies $`|e^{tD} f|\le\|f\|_\infty e^{tD}1`$. On every main layer the right side decays at least as fast as $`e^{-2t}`$, so $`f`$ vanishes there. Therefore all copy vectors are supported on the union $`H`$ of the copy sets.
- For such a vector $`f`$, $`|F f|\le \|f\|_\infty F1_H`$ is supported on the main sets. These images span the main subspace by the private matching. Consequently $`P_H`$ really is multiplication by $`1_H`$ on the transported space.
- A main eigenfunction in layer $`v`$ has decay strictly below $`d_v+1`$, so the first argument excludes main sets with index greater than $`v`$. The positive operator $`F P_H F`$ acts on this vector by $`\lambda_v`$. Applied to $`1`$ it has value $`\lambda_w`$ on main set $`w`$ and vanishes on $`H`$. Its powers on $`1`$ have the corresponding powers of these values. Bounding the powers applied to $`f`$ by $`\|f\|_\infty`$ times the powers applied to $`1`$ excludes $`w<v`$ as well.
- Finally $`P_H F`$ carries the main vectors to the correct individual copy sets by the same bound using the corresponding main indicator.

It follows that every layer projection is actual multiplication on this space. This proves the support assertion even with nontrivial motion on all copies.

### Recovering a point on the circle

For completeness here is the angular argument of [the earlier circle model](../hidden-mixing/PROOF.md#3-the-entire-machine-is-a-factor). It only uses the cross blocks and the established layer masks. Write $`Z_k`$ for the images of the square characters on one square layer, $`Z=Z_1`$. Rotating the nonnegative profiles $`b,b^2`$ gives

```math
 1-\mathrm{Re}(e^{-\mathrm i\theta} Z)\ge0,\qquad
 3/2-2\mathrm{Re}(e^{-\mathrm i\theta} Z)
      +\mathrm{Re}(e^{-2\mathrm i\theta} Z_2)/2\ge0
```

simultaneously for all real $`\theta`$ almost surely, by a countable dense set of angles. Each retained character has conditional squared norm one. The first bound gives $`|Z|=1`$. At $`\theta=\arg Z`$ the second bound and the norm force $`Z_2=Z^2`$.

For $`k=3,6`$ use the three-root probe with profile $`b`$, and for $`k=5`$ the five-root probe with that profile. Transfer bounds on the real and imaginary parts of the probe character $`s^{k/L_v}`$ to layer 0 and rotate, then transport around the square. Up to an irrelevant unit complex factor this gives

```math
 \left|Z_k-\tfrac12(e^{-\mathrm i\theta}Z_{k+1}
                         +e^{\mathrm i\theta}Z_{k-1})\right|
 \le C(1-\mathrm{Re}(e^{-\mathrm i\theta}Z)).
```

The right side has a double zero at $`\arg Z`$. The expression inside the absolute value and its derivative both vanish there. Hence $`Z_{k+1}=Z Z_k`$ and $`Z_{k-1}=\bar Z Z_k`$. The order $`3,5,6`$ gives all powers.

The positive transfer from square functions to probe functions, normalized to send the layer constant to the layer constant, sends $`z^{L_v}`$ to $`s`$. Transfer the bounds on all rotated real parts and use the squared norm again to get a genuine first character there. For the higher powers transfer

```math
 2-2\mathrm{Re}(\bar u^j z^{L_vj})
 \le j^2 (2-2\mathrm{Re}(\bar u z^{L_v})),\qquad |u|=1 ,
```

then set $`u`$ equal to the transported first character and use the norm. The private edges give the same result on the copies. All predictions therefore evaluate at points of the specified circles. The evaluations are distinct by the indicators and the first characters.

**The law of those points.** For two different layers, the joint mass of a move in time $`h`$, divided by $`h`$, has prescribed limiting first marginal on the source, given by its stationary law times the appropriate row rate. This follows by applying the expansion $`e^{hQ}=I+hQ+O(h^2)`$ to the destination indicator. For a matching edge the same expansion on the destination character and the pointwise identities show that the integral of the squared distance from its required image against this rescaled measure tends to zero. Indeed $`|y-u|^2=2-2\mathrm{Re}(\bar u y)`$ for unit phases, and the matching first-order terms cancel. This applies also to the directed power map from 0 into a probe. The expansions hold uniformly almost everywhere because the space is finite dimensional with a bounded basis.

Reversibility exchanges the two marginals. Consequently the normalized phase laws on square layers are transported around the circuit by the given rotations. Invariance under $`\gamma`$ forces Haar measure by Fourier coefficients. The pushforward of $`a_v(z)`$ times Haar measure under $`z\mapsto z^{L_v}`$ is $`\bar a_v`$ times Haar measure. Since the total return rate from a probe is constant this fixes the probe laws, and private edges fix the copies. Layer weights already follow from the indicators. This proves uniqueness of the prediction distribution. It has said nothing about which high frequencies can move **within** a layer.

## 4. A decoder with no time input

From the prediction take the folded phase $`A=z^{15}`$ on square layers or $`A=s^{15/L_v}`$ on probes, with the same definitions on copies. It is unchanged on every layer switch except the twist, which multiplies it by $`\gamma^{15}`$ or its inverse. On every microscopic jump of index $`j`$ it is multiplied by $`\exp(\pm\mathrm i\pi/n_j)`$, regardless of the layer.

Let $`T_w(r)`$ be the total time in layer $`w`$ up to $`r`$. Write $`S_j(u)`$ for the signed count of the driver of index $`j`$ by its own time $`u`$, and $`N_j`$ for its unsigned count. For any interval $`[r,t]`$ put $`D=A_t/A_r`$. Then with $`w(j)`$ the residue class of $`j-1`$,

```math
 D=(\gamma^{15})^m\exp\left(\mathrm i\pi\sum_{k\ge1}
      \frac{S_k(T_{w(k)}(t))-S_k(T_{w(k)}(r))}{n_k}\right),          \qquad\text{(2)}
```

where $`m`$ is the net twist count. All earlier indices $`k<j`$ disappear in $`D^{n_j}`$ since $`n_j/n_k`$ is even. At $`j`$ the sign of each count is immaterial. For any finite horizon $`B`$,

```math
 \mathbb E\sum_{j\ge1}\sum_{k>j} (n_j/n_k) N_k(B)
 =B\sum_{j\ge1}\sum_{k>j}2^{j^2-k^2}<\infty .
```

For example the inner sum is bounded by $`\sum_{d\ge1}2^{-(2j+1)d}`$. Hence the later indices make an error tending to zero almost surely, uniformly over intervals up to $`B`$. The twisted factor tends to one uniformly there as well, since the number of layer changes is finite. Thus for $`j\in I_w`$

```math
 D^{n_j}=(-1)^{N_j(T_w(t))-N_j(T_w(r))}+o(1).                   \qquad\text{(3)}
```

On each fixed residue class the independent processes satisfy almost surely

```math
 \lim_{M\to\infty}\frac1M\sum_{j\in I_w(M)}
             (-1)^{N_j(v)-N_j(u)}= e^{-2(v-u)}
 \quad\text{uniformly for }0\le u\le v\le B ,                 \qquad\text{(4)}
```

where $`I_w(M)`$ consists of its first $`M`$ indices. At rational arguments use the strong law and the Poisson generating function. To pass to all arguments use a finite rational mesh of $`[0,B]`$ with integer $`B`$. The cost of moving either endpoint within a mesh interval is at most twice the average count on that interval, converging to twice its length simultaneously on each fixed mesh. Let the mesh tend to zero and intersect the events for all positive integer horizons and all layers.

Uniformity matters because the occupations depend on the drivers through the choice of edges. Equations (3) and (4) give the Borel formula

```math
 \boxed{\displaystyle
 T_w(t)-T_w(r)=-\tfrac12\log\left(\lim_{M\to\infty}\frac1M
                  \sum_{j\in I_w(M)}\mathrm{Re} D^{n_j}\right).}   \qquad\text{(5)}
```

One can assign zero on inputs where a limit fails to lie in $`(0,1]`$ or fails to exist. Sum the outputs to recover the elapsed time, or sum on the red layers to recover red occupation. This construction uses the actual prediction function on the canonical state space, defined everywhere by the finite representation.

**Dependence.** For two independent stationary states the ratio is uniform. The complex averages in (5) have squared $`L^2`$ norm $`1/M`$ by orthogonality and thus cannot have a positive limit on a set of positive measure (use Fatou). The stationary pair at any fixed lag is therefore singular relative to independence. Its absolute regularity coefficient is one and its mutual information is infinite.

In fact the maximal covariance of two events is $`1/4`$ as a supremum at every fixed lag. Squaring (3) gives $`D^{2n_j}\to1`$. Use the same semicircle test on $`A^{2n_j}`$ at the two times, with probability $`1/2`$ each by Haar uniformity. Their disagreement probability tends to zero by excluding a small arc about the boundary before taking the limit. These centered indicators also rule out a positive spectral gap. This does not assert the existence of a fixed nonconstant invariant. In fact vanishing energy forces a constant on each layer by the strictly positive nonzero Fourier decay rates, and then one constant by the connected edges.

## 5. Two other motions with exactly the same predictions

Only finitely many angular decay rates occur on $`V`$. We give one replacement without a diffusion and one with a strictly positive diffusion on every layer.

For a fixed layer $`w`$ write

```math
 v(\theta)=(1-\cos(k\theta))_{k=1}^7,\qquad
 m_w=\sum_{j\in I_w}v(\theta_j),\qquad q=(k^2)_{k=1}^7.
```

The coordinate $`kL_w`$ of $`m_w`$ is $`c_{w,k}`$ when $`k`$ is a required positive local character. The first seven vectors in this series are linearly independent. Indeed $`(1-\cos(k\theta))/(1-\cos\theta)`$ is a polynomial of degree $`k-1`$ in $`\cos\theta`$, with nonzero leading coefficient by the Chebyshev recurrence. The seven arguments are distinct. Thus the coefficients on the first seven terms can be perturbed slightly in **any** direction of the moment vector without losing positivity.

In fact **seven pairs of jumps per layer suffice**, with every total rate per pair between $`1/2`$ and $`3/2`$. Order the indices on this layer as $`j_i`$, and put $`x_i=\cos\theta_{j_i}`$ and $`a_i'=1-x_i`$. Choose $`\sigma=0`$ for the bounded-rate model or $`\sigma=a_7'/4`$ for the model with heat, separately on each layer. Change the weights on the first seven from one to one plus the entries of

```math
 [v(\theta_{j_1})\ \cdots\ v(\theta_{j_7})]^{-1}
 \left(\sum_{i>7} v(\theta_{j_i})-\sigma q\right).                   \qquad\text{(6)}
```

Discard all later angular jumps and add Brownian motion with generator $`\sigma L_w^2\partial_\phi^2`$ on the local phase. This realizes the target moments exactly. To bound the correction, let $`\ell_i`$ be the Lagrange polynomials on $`x_1,\ldots,x_7`$. The quotients in the independence proof extend at 1 with values $`k^2`$. Thus correction $`i`$ is

```math
 \frac{\sum_{j>7}a_j'\ell_i(x_j)-\sigma\ell_i(1)}{a_i'} .
```

By $`2y/\pi\le\sin y\le y`$ for $`0\le y\le\pi/2`$, even consecutive global indices have ratio of $`1-\cos\theta`$ at most $`(\pi^2/4)2^{-6}<1/16`$. Consequently $`\sum_{j>7}a_j'\le a_7'/15`$. For $`x_7\le x\le1`$, each factor $`|(x-x_k)/(x_i-x_k)|`$ in $`\ell_i(x)`$ is at most $`16/15`$, since the numerator is at most $`a_k'`$ and the denominator at least $`(15/16)\max(a_i',a_k')`$. The correction has magnitude at most $`(16/15)^6(1/15+1/4)<1/2`$. This proof avoids numerical inversion at extremely close nodes. In the bounded-rate realization the total rate is at most $`18+7(3/2)<29`$.

All three machines have the same restriction $`Q`$, masks, constant and layer measures. Every conditional word probability as a function of **each** present state therefore agrees at every list of gaps. For $`\sigma=0`$ this is a bounded-rate jump machine. It still has a continuum of states, as every equilibrium machine must.

### Heat removes the decoder

Take the construction with $`\sigma>0`$. At a fixed lag $`t>0`$ the hidden kernel has a density bounded above and bounded away from zero relative to stationarity.

For the upper bound group all finite-rate moves, including the angular ones, into Poisson opportunities of common rate $`R`$. Each opportunity kernel is stationary, as are the heat operators between opportunities. Conditional on $`n`$ opportunities and their times, the longest heat interval is at least $`t/(n+1)`$. The heat density on each of the 18 circles is bounded above relative to the total stationary law by $`C(1+\sqrt{(n+1)/t})`$ by summing its Fourier series. The operators on its left and right preserve this bound. Averaging over the Poisson count gives a finite constant.

For the lower bound, for each pair of layers choose one finite edge path of positive flux between them, allowing zero edges. Restrict to that number of opportunities with all the spacings bounded below by a positive number depending on $`t`$ and the path. This event has positive probability. The wrapped Gaussian in each spacing is bounded below by a positive multiple of Haar measure, uniformly over that compact range of spacings. Integrate each chosen edge against the preceding Haar measure. It has strictly positive total mass even for the profiles that vanish at particular phases. The last heat interval gives a uniform positive density on the destination layer. There are only finitely many pairs. This proves the lower bound and in particular uniform convergence to stationarity by iterating a fixed-lag minorization. Mutual information is finite at every positive lag.

The two-time laws at distinct positive lags are equivalent, ruling out an exact elapsed-time decoder even for two candidate lags. Fix $`t`$ and restrict both endpoints to a particular red main layer. No opportunity in $`(0,t)`$ gives red occupation $`t`$ with a positive density on those endpoints. Going to its private blue copy and back with the three spacings bounded below gives red occupation strictly less than $`t`$ with a positive density on the very same pairs. A single function of the endpoints cannot give both answers almost surely. This proves the theorem. $`\square`$

## 6. A limit of the jump argument for a finite exponential

The following obstruction concerns **that reference evolution**, even though the record has a bounded-rate replacement. Denote its semigroup by $`P_t`$ and generator by $`G`$. Let $`J`$ be any bounded self-adjoint positive kernel (positivity in order) with bounded row sums such that $`G-J`$ generates a positivity preserving semigroup.

On every pair of **different** layers $`J`$ is dominated by the actual cross-layer jump kernel. To see this, $`P_h-e^{h(G-J)}=hJ+o(h)`$ in the strong operator sense by bounded perturbation and strong continuity. Also $`P_h/h`$ restricted from one layer to a different layer converges strongly to the corresponding jump block by the same expansion around the independent within-layer semigroups with killing. Compare on nonnegative functions on the two layers. This argument does not use indicator functions as a core for $`G`$.

Suppose an off-layer block of $`J`$ from $`v`$ to $`w`$ has positive total flux. For $`b>0`$ consider the event of endpoint pairs starting in $`v`$, ending in $`w`$, for which (5) assigns **all** of time $`b`$ to $`v`$ and zero to the other layers. The stationary pair measure of $`P_b`$ gives this event zero mass. A layer change at exactly the final time has probability zero. But the measure of $`P_b J`$ gives it positive mass. Use no layer change until $`b`$, then the indicated block. The no-change evolution leaves Haar measure in $`v`$ up to a strictly positive factor. By domination, the final move does not change the folded phase except possibly by a single twist, which leaves (5) unchanged.

Thus for no regular $`R_\delta`$ of row norm $`o(\delta)`$ can

```math
 P_b(I-\delta J+R_\delta)\ge0
```

hold as $`\delta\downarrow0`$, by testing the event above. Kernel order gives positivity of the stationary pair measure on all measurable events, by the rectangle test and the monotone class theorem.

**Count bound for the order comparison.** Suppose $`J P_u\ge e^{-Cu}P_u J`$ in kernel order for $`0\le u\le b`$ and some finite $`C\ge0`$. Then the first moment of the count dominates a positive multiple of $`P_b J`$ by the marked expansion. Indeed expand $`P_b`$ around the semigroup generated by $`G-J`$, inserting $`J`$ at ordered times. Marking one insertion weights each term by its count. Summing the two series on either side of that mark gives $`\int_0^b P_s J P_{b-s}\,ds\ge b e^{-Cb}P_b J`$ by the order comparison. Boundedness of $`J`$ gives factorial bounds for both series. But the first moment is a count-weighted sum of positive kernels whose unweighted sum is $`P_b`$. It vanishes on every event of zero $`P_b`$ pair measure, a contradiction. This argument applies to the entire $`J`$, including any within-layer blocks, independently of the bound on the count.

Consequently every $`J`$ passing either test must be block diagonal by layer. Every kernel dominated in absolute order by a polynomial in it with nonnegative coefficients then also preserves layers. Such a kernel cannot send the layer indicators to their global means. Thus neither test can supply a layer-changing kernel on this reference space.

## 7. Relation to other results

- [Watanabe's work on semi-selfdecomposable laws](https://doi.org/10.1007/s004400000059) studies singularity and absolute continuity for distributions constructed from weighted Poisson counts. [Doeblin's condition and convolution on the circle](https://link.springer.com/article/10.1007/s00025-026-02676-7) relates Fourier behavior to mixing and nonsingular convolution powers. Singular infinitely divisible laws and Fourier tests for lack of mixing are established phenomena.
- [Bayer and Teichmann, Corollary 2](https://people.math.ethz.ch/~jteichma/tchakaloff120405.pdf#page=3) gives a general positive finite quadrature result for finitely many integrable functions. Here one may first normalize the Lévy weights by $`1-\cos\theta`$. Formula (6) is a direct finite-basis construction that reserves room for a specified positive diffusion component.
- [Pemmasani](https://arxiv.org/abs/2611.14587) considers which generator information the distribution of occupation times of a finite chain determines. The question here concerns pathwise recovery of the times in a single interval from the conditional predictions at its two endpoints.
- [The previous circle construction](../hidden-mixing/PROOF.md) supplies the edge geometry and the double-zero argument identifying the phases. It forces a full transition law for those phases in every equilibrium machine. The new motion on the private copies requires a different support argument. Here only the one-time prediction law is forced. The new contrast combines an exact simultaneous decoder of 18 occupation times with its failure on **the same prediction space with the very same conditional word functions**.

At the $`j`$th power test the phase error is amplified by $`2^{j^2}`$. The [finite-precision argument](PRECISION.md) treats the resulting estimation problems separately. This proof leaves open whether one can recover the order of all switches from two such predictions.
