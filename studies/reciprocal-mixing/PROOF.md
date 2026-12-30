# The cost of forgetting an unobservable phase

[Overview](README.md) · [Exact arithmetic](check.py) · [The lamp](../hidden-mixing/PROOF.md)

## 1. Results

Fix the binary record of [the circle machine](../hidden-mixing/PROOF.md#2-the-circle-machine). Keep its physical time unit. A hidden machine is stationary and its color is a deterministic function of the present state. A stationary jump process with law $`\pi`$ and rates $`q`$ has entropy production per unit time

```math
 \sigma=\sum_{\{i,j\}}(F_{ij}-F_{ji})\log(F_{ij}/F_{ji}),
 \qquad F_{ij}=\pi_iq_{ij}.
```

Sum once per unordered pair, omitting absent edges. Use natural logarithms. Reversal fixes every hidden state. Write $`\beta(t)`$ for total variation between the joint law of the hidden endpoints and its product law, $`\alpha(t)`$ for the supremum of absolute covariances of endpoint indicators, and $`I(t)`$ for endpoint mutual information. Let

```math
 t_{\rm mix}=\inf\{t:\sup_i\|P_t(i,\cdot)-\pi\|_{\rm TV}\le1/4\}.
```

**Theorem 1 (construction).** For each $`0 < d\le1`$ the exact record at **all times** has an irreducible countable realization with reciprocal support, exit rates at most 20, uniform exponential convergence, and

```math
 0<\sigma\le40d^2,\qquad t_{\rm mix}\le C/d^2,\qquad
 H(\pi)\le\log(1/d)+C'.
```

The constants are finite and independent of $`d`$. At budget $`s\downarrow0`$ this gives mixing time $`O(1/s)`$ and stationary information at most $`\frac12\log(1/s)+O(1)`$.

**Theorem 2 (obstruction).** Fix any spacing $`h>0`$. Take stationary hidden machines, even on changing standard Borel spaces, for which

- the law of 315 successive readings spaced by $`h`$ tends to that of the lamp,
- at each fixed lag $`u>0`$ the two-point hidden law and its reversal approach each other in total variation.

Then at **each fixed** $`t>0`$,

```math
 \alpha(t)\longrightarrow1/4,\qquad
 \beta(t)\longrightarrow1,\qquad I(t)\longrightarrow\infty .
```

The largest stationary atom tends to zero. In particular the hypotheses hold for stationary nonexplosive countable jump chains of finite mean activity with $`\sigma\to0`$ and the stated observation error tending to zero. No common rate bound is needed. Every such sequence has $`t_{\rm mix}\to\infty`$. Thus a fixed upper bound on mixing time has a strictly positive dissipation cost, even allowing sufficiently small errors in **one fixed finite window**.

The hidden process is assumed Markov and time homogeneous throughout. The second condition in Theorem 2 concerns its two-point distributions, not the symmetry of the *observed* colors. We prove that result first. A [quantitative extension](QUANTITATIVE.md) gives logarithmic information costs and polynomial bounds on mixing time for countable chains with specified reversal and observation budgets.

## 2. Taking an equilibrium limit despite changes of state space

We give the argument since weak convergence of a sequence of Markov processes need not preserve the Markov property. Also the jump rates could diverge, so strong continuity at zero must be recovered.

### A compact set of tests

Fix the finitely many lags of interest, including $`h`$ and $`t`$. Let $`D`$ be the countable set of positive elements of the rational vector space they generate in $`\mathbb R`$. On each machine start with the constant 1 and the color indicators. Generate a countable list of formal tests using products and applications of $`P_u`$ for $`u\in D`$, with all finite nestings. They take values in $`[0,1]`$. Map a stationary state to the list of values in a compact metrizable cube. Pass to a weakly convergent subsequence of the resulting laws, with limit $`\mu`$. All joint moments of finitely many tests converge.

On the linear span of coordinate tests in $`L^2(\mu)`$ define $`T_u`$ by sending the coordinate of $`f`$ to that of the test $`P_u f`$. The span is a unital algebra up to almost sure equality, since the product identities pass to the limit. It is dense by polynomial approximation. The contraction inequality passes to the limit for every finite linear combination, proving that $`T_u`$ is well-defined even on classes of zero norm. It extends as a contraction. Stationarity, $`T_u1=1`$ and $`T_uT_v=T_{u+v}`$ pass on the dense span. Positivity follows by testing $`\langle f^2,T_u g^2\rangle\ge0`$ on the algebra and approximating nonnegative functions by squares, first continuously and then in $`L^2`$. The two-point assumption implies self-adjointness by testing products of bounded functions at the two times. In particular $`T_u=T_{u/2}^2`$ is positive semidefinite.

The same procedure preserves joint laws of any fixed finite list of tests at any fixed times with increments in $`D`$. Indeed mixed moments are computed by products and successive applications of the kernels, from right to left. These are precisely our tests. Moment convergence on compact cubes determines weak convergence.

### Removing instantaneous loss

Put $`T=T_h`$. For rational $`q>0`$, the positive semidefinite root is unique, so $`T_{qh}=T^q`$. All $`T_u`$ commute and $`0\le T_v\le T_u`$ in quadratic-form order for $`v>u`$, since their difference is $`T_u(I-T_{v-u})`$. Squeezing between rational multiples gives $`T_u=T^{u/h}`$ for every $`u\in D`$ by spectral calculus. The same powers at all positive real times are Markov operators by approximation.

For clarity, the limit $`E=\lim_{s\downarrow0}T^{s/h}`$ in the strong operator topology may differ from $`I`$. It is the orthogonal projection off the kernel of $`T`$. It is Markov and its range is $`L^2(\mathcal A)`$ for a sub-$`\sigma`$-field. To see this, a bounded fixed function $`f`$ satisfies $`E(f^2)\ge(Ef)^2=f^2`$ by positivity and the quadratic inequality for $`E((f-c)^2)`$ for rational $`c`$. Integration gives equality. Polarization closes bounded fixed functions under products. Polynomial approximation and bounded monotone limits give their generated measurable functions in the range when square integrable. Images of bounded functions are dense in the range by truncation and contraction. One can take a countable dense family of such images to generate $`\mathcal A`$ modulo null sets, since the cube is metrizable. Realize this space by their joint values on a countable product of real intervals. On the range, the powers with identity at time zero form a strongly continuous self-adjoint Markov semigroup. Operators on these standard probability spaces have probability kernels up to null sets, for instance by disintegrating their two-point laws.

### Why the colors survive

The exact grid law in the limit is enough. Here is the finite-window argument, including the possible zero eigenspace. Form predictions of consecutive grid words, including the first mask at the present time. The empty word gives 1. In the reference their span reaches dimension $`r=158`$ by length $`r-1`$ because a plateau is invariant under every operator $`E_a T`$ with $`E_a`$ a color mask. Their full span is the continuous prediction space. Indeed the sum of $`E_a T`$ is $`T`$, invertible on the reference space, so invariance includes masks and the logarithm of $`T`$ there. In the limit space the Gram matrix through length $`r`$ agrees by time reversal, using at most $`2r-1`$ readings with the central color shared. Empty words are handled by summation. Thus the first plateau persists and the isometry sending these predictions to their limit counterparts intertwines $`E_a T`$ and $`T`$ on that finite span. The restriction of $`T`$ to the span is invertible, so the span lies in the range of $`E`$ and includes the color indicators. The masks preserve the span since $`T`$ is onto there.

We have obtained a continuous-time equilibrium realization on the reduced space with the exact stated window. Its colors and all finite combinations of grid predictions belong to the reduced space. This applies whether or not the individual machines were reversible. By [the full factor theorem](../hidden-mixing/PROOF.md#3-the-entire-machine-is-a-factor) its layer and phase are the specified circle machine in distribution, including their conditional Markov transitions.

### A fixed decoder and the consequences

Choose once and for all linear combinations of reference grid predictions through length 157 that give each layer indicator and its restricted first phase character (real and imaginary parts). In every candidate evaluate those **same** linear combinations of conditional word probabilities. Call the resulting bounded vector $`Z`$. At any fixed times its joint law converges to that of the layer and restricted phases of the circle machine. In fact every subsequence has a further subsequence giving this same limit by the compact construction, the finite-window isometry and the factor theorem. No fitting to individual machines or choice of their coordinates is involved. Access to conditional probabilities given the hidden state is used for this statement, not for the 315-reading hypothesis.

The limit vector has no atoms. Compactness would transport a subsequence of atoms of mass bounded below to an atom of the limit. Thus even the largest hidden atom tends to zero. For $`\beta`$ and $`I`$, data processing first permits keeping only the vectors at two times. Total variation and relative entropy are lower semicontinuous under joint weak convergence of both measures on compact metric spaces. This follows from testing by continuous functions, for entropy using the variational formula $`\sup_f\{\int f\,dP-\log\int e^f\,dQ\}`$. Here the limiting two-time law is singular to the product by [the countable rotation orbit](../hidden-mixing/PROOF.md#4-dependence-that-cannot-be-removed-in-equilibrium). For $`\alpha`$, one can approximate the two indicator functions by continuous tests between zero and one in the limiting marginal $`L^1`$. Such tests never exceed $`\alpha`$ in absolute covariance by integrating their level sets. The limit has $`\alpha=1/4`$. This proves the three assertions. Since the average distance of a transition law from stationarity is $`\beta`$, a uniformly bounded mixing time is excluded.

For stationary countable jump chains the relative entropy of a path of duration $`u`$ against its reversal is $`u\sigma`$. Holding factors cancel and the jump contributions are the logarithms of the stationary flow ratios. Negative terms are integrable since $`x\log(y/x)\le y`$ when $`0 < x < y`$, and mean activity is finite. Finite entropy production then controls positive terms too. Data processing and Pinsker's inequality give the required two-point convergence. This proves Theorem 2.

## 3. Two ways of traversing a path

The remainder proves Theorem 1. Here is the idea. Add a physical corridor between every two phases of layer 0. Walking through it gives a new phase, which would usually spoil the record. We subtract the same excursions along real square edges in linear coordinates of the ordinary states. The subtraction is small against the strictly positive transitions on those edges. Both walks may reverse any number of times. They have the same colors, and crossing the square routes in mixture gives exactly the same predicted future as a fresh phase. Returning through the entrance gives the old phase on both sides. Both features matter when every edge must be reciprocal.

### Base states and a comparison measure

Uniformize the [reference machine](../hidden-mixing/PROOF.md#2-the-circle-machine) at rate 20 and write $`R=I+G/20`$. Take $`\gamma=(3+4\mathrm i)/5`$, $`\zeta=\exp(2\pi\mathrm i/15)`$. On square layers use phases

```math
 z=\gamma^n\zeta^j,\qquad x=(n,j)\in\mathbb Z\times\mathbb Z/15 .
```

On the probes use $`z^L`$ with $`L=3`$ or 5, taking $`j`$ modulo $`15/L`$. Copies have the coordinates of their main states. The twisted edge changes $`n`$ by one, and no probe changes $`n`$. All the required roots exist on this countable set. We do not assume a stationary probability for $`R`$ there.

Let $`c_v`$ be the unnormalized mass of a layer in the reference, namely $`u_v/\lambda_v`$ on the main layer and $`u_v`$ on its copy. The square main values are $`10,1,2/3,1/2`$. Give $`n`$ mass proportional to $`(1-d/2)^{|n|}`$ and independently take $`j`$ uniform on the applicable residues. Write $`\nu`$ for this probability on the square coordinates. The comparison weights $`\rho_i`$ on base states are $`c_v`$ times the corresponding probability on coordinates. They balance $`R`$ on every edge except the twist. This includes the probes because each fiber has $`L`$ equally weighted preimages and the return probabilities are proportional to the same profiles. On the twisted edge the absolute log imbalance is at most $`-\log(1-d/2)\le d`$.

The prediction space $`V`$ consists of degree-seven trigonometric polynomials separately on square and copy layers, and degrees two and one in the probe coordinates and their copies for $`L=3,5`$ respectively. The masks and $`R`$ preserve this space. The discrete initial law proportional to $`\rho`$ integrates every function of $`V`$ just as the stationary reference does, since $`15>7`$, $`5>2`$ and $`3>1`$.

### Routes

Set $`J=28`$, $`L_*=4J=112`$, $`m=L_*-1=111`$. For $`p=0,\ldots,J`$ take the route of $`p`$ positive circuits followed by $`J-p`$ negative circuits. Write $`k_p=2p-J`$ and $`S_k(n,j)=(n+k,j)`$. The route starts at $`(0,x)`$ and ends at $`(0,S_{k_p}x)`$, where both zeros stand for the main center layer. The [exact weights](../hidden-mixing/PROOF.md#choosing-the-routes) $`w_p`$ are positive, sum to one and satisfy

```math
 \sum_p w_p\gamma^{\pm \ell k_p}=0\quad (1\le\ell\le7).
```

Thus transporting a layer-0 prediction by this mixture, from either end, gives its mean under $`\nu`$. At each fixed position of a fixed route the map from starting coordinates to current coordinates is bijective, being an integer shift of $`n`$.

Use two sets of corridors, each with interior positions $`l=1,\ldots,m`$.

- A **physical** corridor $`(x,y)`$ has endpoints $`(0,x)`$ and $`(0,y)`$, one for each ordered pair including equal endpoints. Positions have the alternating colors of a route. They are new states.
- A **signed** corridor $`(p,x)`$ follows the specified square route. Its interior positions are coordinates in a linear change of basis, constructed below, carried on the ordinary square states. The two endpoints are the base states of this route.

Write $`A`$ for the adjacency matrix of the interior line of $`m`$ positions, with ones to immediate neighbors. Use $`A_s,A_r`$ for its direct sums on signed and physical corridors. Let $`C_s,C_r`$ act on base functions, copying the value at each endpoint to the adjacent interior position and setting all other positions to zero. Let $`B_s,B_r`$ act in the other direction, vanishing away from main layer 0. At $`(0,x)`$ their values on respective interior functions $`f,g`$ are

```math
 \begin{split}
 (B_s f)(0,x)&=\sum_p w_p\big[f(p,x,1)+f(p,S_{-k_p}x,m)\big],
 \\ (B_r g)(0,x)&=\sum_y \nu(y)\big[g(x,y,1)+g(y,x,m)\big].
 \end{split}
```

Both have total row weight two there. Covering both ends will permit reverse transitions.

## 4. Making every rate physical

Let $`N=4096`$, $`b=2^{-30}`$, $`a=bd`$. In coordinates consisting of base, signed, and physical functions, in that order, use the operator

```math
 K_0=\begin{pmatrix}
 R&-aB_s&aB_r
 \\ aC_s&bA_s&0
 \\ aC_r&0&bA_r
 \end{pmatrix}. \qquad\text{(1)}
```

The negative sign applies only in linear coordinates. We now exhibit an ordinary nonnegative matrix, including its values off this space.

### Coordinates on the ordinary states

Replace each base state $`i`$ by $`N`$ states $`(i,h)`$ of its color, $`h\in\{0,1\}^{12}`$. Their average coordinate is the base value. Associate each pair $`(p,l)`$ to a distinct nonconstant Walsh character $`\chi_{pl}(h)=(-1)^{v_{pl}\cdot h}`$, for example using the 12-bit representations of $`1+mp+(l-1)`$. This is possible since $`29\cdot111 < N`$. At a square main site $`i`$ in layer $`v`$ use the characters for $`(p,l)`$ that visit this layer. There is exactly one $`x=x(i,p,l)`$ putting this route at $`i`$ there. Encode a base function $`f`$ and signed values $`u`$ as

```math
 f(i)+c_v^{-1/2}\sum_{(p,l)\ {\rm here}}\chi_{pl}(h)\,u(p,x(i,p,l),l). \qquad\text{(2)}
```

Elsewhere encode only $`f(i)`$. Decode by averaging and by $`\sqrt{c_v}`$ times the average against each relevant character. Use the identity on physical corridors. Orthogonality makes decoding after encoding the identity. Any unused character is killed by decoding. Masks commute with these operations since a position always has the color of its carrier.

Let $`K`$ denote (1) decoded on input and encoded on output, acting on functions of the ordinary and physical states. The base block contributes $`R(i,i')/N`$ to an ordinary entry. The signed interior block contributes only along square edges. For each character at the row there are at most two neighbors and each contribution has magnitude at most $`5b/N`$ since $`\sqrt{c_{v'}/c_v}\le\sqrt{20}`$. The two signed boundary blocks together contribute only along square edges and have absolute value at most $`16Na/N`$ per entry. Indeed the ingress has at most $`2\cdot29`$ terms with coefficients of magnitude at most $`\sqrt{10}\,a/N`$, and the egress at most $`N`$ of magnitude at most $`\sqrt2\,a/N`$. Thus, measured in units $`1/N`$, separate bounds for the interior and boundary perturbations are $`16Nb`$ and $`16Na`$. Every relevant $`R(i,i')`$ is at least $`1/200`$ and $`16Nb\le 1/(32\cdot200)`$. It follows that all ordinary entries on the original support stay positive, with

```math
 K((i,h),(i',h'))\ge R(i,i')/(2N).
```

No other ordinary transition is created. Physical corridors have positive nearest-neighbor entries $`b`$, entrance weights $`a\nu(y)`$ for the other endpoint $`y`$, and exits of weight $`a/N`$ to each copy of their adjacent endpoint. In particular the whole support is reciprocal.

### Normalization

Put

```math
 g=(I-bA)^{-1}a(e_1+e_m).
```

The nonnegative series gives $`a b^{55}\le g_l\le a/(1-2b)<2a`$. Use this same vector on every corridor. The vector $`(1,g,g)`$ in (1) is fixed, because $`B_s g=B_r g`$. Its encoding $`H`$ has physical values $`g_l`$ and ordinary values between $`1/2`$ and $`3/2`$, since $`2\sqrt2 Na<1/2`$. Define

```math
 P_{ij}=K_{ij}H_j/H_i .
```

This is a transition matrix. The final generator is $`20(P-I)`$. This normalization does not change any support or colors.

## 5. Every word, including observations halfway through an excursion

Start in the ordinary copies of a given base state $`i`$, with copy probabilities $`H(i,h)/N`$. They sum to one. For a finite sequence of colors at successive opportunities, the probability is obtained by applying the corresponding masks and $`K`$ steps to the terminal vector $`H`$ and taking the ordinary average at $`i`$. Indeed the factors $`H`$ telescope, and masks commute with diagonal normalization. By (2) this is exactly the base component computed with (1) and terminal $`(1,g,g)`$.

We show by induction on remaining length that this component equals the original $`R`$ prediction. Expand until the next visit to the base block in (1), or until the word ends. A direct base step is $`R`$ and uses a shorter prediction. On an excursion out of the base, fix its entrance end and its entire sequence of interior positions, with **any** number of changes of direction. The masks agree for the two corridor kinds, since the layers along every route alternate and both endpoints are red. Coefficients apart from the entrance weights and the opposite signs are identical.

- For a word ending inside, the same $`g_l`$ is used, and both entrance weight systems from the chosen end sum to one.
- For a return through the entrance, the suffix starts at the same $`i`$ in both terms. The induction hypothesis applies there.
- For a crossing, the shorter suffix is a function in $`V`$. Its weighted value at the other end of the signed routes, in either direction, equals its average at a fresh $`\nu`$ endpoint by Section 3.

Thus all paired excursions cancel in the base component. The terminal base value without any steps is one before the final mask, beginning the induction. This proves the statement for all finite words, also after summing out omitted readings. A rule that only cancels monotone traversals of a completed route would not suffice.

Use a base initialization proportional to $`\rho`$ and the stated copy probabilities. The resulting colors have the stationary reference law by quadrature on $`V`$. The hidden initialization need not be stationary. We next pass to the actual stationary law.

## 6. Mixing, stationarity and entropy production

### A common component in 172 steps

An ordinary move has probability at least $`R(i,i')/(8N)`$ per destination copy after normalization. A shortest route to an ordinary main center takes at most three steps. A probe may return to any of its allowed roots, since only the layer of arrival matters. Including a departure from a waiting copy and padding with stays, the necessary layer choices have $`R`$ probabilities at least $`1/200`$. From a physical corridor reach the nearest ordinary end in at most 56 steps with probability at least $`b^{55}/2`$. The product telescopes to $`b^{l'} a/g_l`$ summed over terminal ordinary copies, where $`l'\le55`$ is the number of interior edges.

Consequently at step 60 there is probability at least $`b^{55}1600^{-60}/2`$ of being at some ordinary center. From any such state cross a physical corridor left to right in 112 steps. The contribution to any specified ordinary center copy $`(y,h')`$ is at least

```math
 a^2 b^{110}\nu(y)/(4N).
```

Multiplying gives $`P^{172}\ge\kappa d^2\mathbf1\,\omega`$ for a constant $`\kappa>0`$, with $`\omega`$ the $`\nu`$ law on ordinary center states and uniform copies. All states can be reached from those centers. For probes use any preimage with positive weight, which exists by the positive sum over the roots. Thus the chain is irreducible. Contraction every 172 steps gives a unique stationary probability, also stationary for $`P`$, and total variation error at step $`k`$ at most $`(1-\kappa d^2)^{\lfloor k/172\rfloor}`$. Averaging over a rate-20 Poisson count gives an exponential bound and $`t_{\rm mix}\le C/d^2`$, for instance by bounding the step error by $`\exp(\kappa d^2-\kappa d^2 k/172)`$.

Shifting the initialized records forward by arbitrarily many steps in Section 5 therefore gives the same colors under the true stationary law $`\pi`$. Independent Poisson opportunities now give all the prescribed continuous-time laws.

### A reference density that controls the real stationary flows

Give the ordinary copies weights $`\rho_i/N`$ and each physical interior state $`(x,y,l)`$ weight $`c_0\nu(x)\nu(y)`$. Call the resulting weights $`r`$. Real corridor edges, including the endpoints, balance exactly for $`K`$ under $`r`$. On ordinary states temporarily omit the signed boundary blocks in (1). Every matrix entry then balances up to the ratio of the integer weights. In fact in (2) the two factors $`c_v^{-1/2}`$ and $`\sqrt{c_{v'}}`$ give the same coefficient $`\sqrt{c_v c_{v'}}`$ after row weighting in either direction. The interior line is symmetric, and the physical neighbors of a signed step are also neighbors on the square. This argument still applies for negative contributions since all terms for the same entry have the same ratio. The base part has this ratio too. Restoring the boundary blocks gives a relative change in each direction of magnitude at most $`d/31`$ by Section 4. Hence for all edges

```math
 \left|\log\frac{r_iK_{ij}}{r_jK_{ji}}\right|\le
 d+2d/30\le 2d .
```

The same expression is the log imbalance $`A_{ij}`$ for $`P`$ with weights $`m_i=r_i H_i^2`$.

It remains to justify replacing the unknown $`\pi`$ by this comparison in the entropy calculation. Draw a stationary step $`(i,j)`$ of $`P`$. Write $`U_i=\log(\pi_i/m_i)`$ and

```math
 L_{ij}=\log\frac{\pi_iP_{ij}}{\pi_jP_{ji}}=A_{ij}+U_i-U_j.
```

The negative part of $`L`$ has expectation at most one by $`x\log(y/x)\le y`$ for $`x < y`$. Since $`A`$ is bounded, the negative part of $`U_i-U_j`$ is integrable. Its positive and negative parts have equal integrals, possibly initially infinite, since for every real threshold the upcrossing and downcrossing probabilities agree by stationarity. Integrating over thresholds proves both finite and their equality. In particular $`\mathbb E L=\mathbb E A`$ without any prior integrability hypothesis on $`U_i`$.

Self steps add zero. With $`F_{ij}=20\pi_iP_{ij}`$ for distinct states, use $`(x-y)\log(x/y)\ge2(x-y)^2/(x+y)`$ and Cauchy–Schwarz to get

```math
 \sigma=\sum_{\{i,j\}}(F_{ij}-F_{ji})A_{ij}
 \le \sqrt{\sigma/2}\sqrt{\sum_{\{i,j\}}(F_{ij}+F_{ji})A_{ij}^2}
 \le \sqrt{\sigma/2}\sqrt{80d^2}.
```

Thus $`\sigma\le40d^2`$. Equality to zero would give a countable equilibrium realization, impossible by [the forced Haar phase](../hidden-mixing/PROOF.md#which-distribution-of-phases-occurs).

## 7. How much stationary memory is used?

A direct estimate from the very long time between crossings would lose a factor two in the logarithmic bound. Instead use a coordinate of zero drift along the square.

The stationary row $`\pi/H`$ is a left fixed vector of $`K`$, absolutely summable for fixed $`d`$. Apply that row to encoded functions (2). Let $`p`$ denote its component acting on base functions. Thus $`p_i=\sum_h\pi(i,h)/H(i,h)`$, a positive measure of mass at most 2. Let $`p_0`$ denote its restriction to ordinary main layer 0. Solving the two interior left equations in (1) by the geometric series gives, for every bounded base $`f`$,

```math
 p(I-R)f=
 \xi\left[2p_0(1)\nu(f_0)
  -\sum_x p_0(x)\sum_q w_q
     \big(f_0(S_{k_q}x)+f_0(S_{-k_q}x)\big)\right],\quad
 \xi=a^2[(I-bA)^{-1}]_{1m}>0. \qquad\text{(3)}
```

Indeed the two same-end terms have identical diagonal entries of the inverse line matrix and cancel. Opposite-end terms have the common entry displayed. In particular $`\xi`$ is a fixed positive multiple of $`d^2`$.

Set $`y=n+v/4`$ on square layer $`v`$, $`y=n`$ on probes, and copy the main value on waits. The two square moves at each main square site change $`y`$ by $`\pm1/4`$ with equal probabilities, including across the twist. All other moves preserve $`y`$. Thus $`R y^2-y^2\le1`$. The bounded functions $`f=\min(y^2,M)`$ satisfy $`Rf-f\le1`$ too, by considering whether the original value is truncated. In (3) this bounds the sum of the two shifted integrals above by

```math
 2p_0(1)\nu(n^2)+2/\xi=O(d^{-2}).
```

Monotone convergence and $`(n+k)^2+(n-k)^2\ge2n^2`$ give $`p_0(n^2)=O(d^{-2})`$. The stationary ordinary mass is comparable with $`p`$. From every ordinary state there is a common positive probability in three steps of being at an ordinary center with integer coordinate differing by at most three. Integrating this event under $`\pi`$ bounds the second moment on all ordinary states by $`O(d^{-2})`$.

The physical component of the left row is $`a p B_r (I-bA_r)^{-1}`$. Multiplying it by $`g_l`$ recovers the physical part of $`\pi`$. Since $`g_l\le2a`$ and the row sums of the inverse are bounded, that part has mass $`O(d^2)`$, and the integral of $`n_x^2+n_y^2`$ over it is $`O(a^2)(p_0(n^2)+p_0(1)\nu(n^2))=O(1)`$. This accounts for both integer coordinates on a physical corridor.

Use the normalized weights $`r`$ of Section 6 as a coding distribution. Its normalization is constant in $`d`$. For an ordinary state the negative log weight is at most $`\log(1/d)+C_1+d|n|`$. For a physical state it is at most $`2\log(1/d)+C_2+d(|n_x|+|n_y|)`$. All finite labels and copy indices contribute only constant terms. Cauchy–Schwarz and the preceding bounds show that the cross entropy is at most $`\log(1/d)+O(1)`$. Shannon entropy is no larger. This completes Theorem 1.

## 8. Relation to previous work and scope

- [Aznagulov](https://arxiv.org/abs/2609.14623) treats exact realization and dissipation with a finite state budget. [Dobrynin and Stroujkova](https://arxiv.org/abs/2611.24898) obtain positive lower bounds on dissipation for certain time-symmetric records. The [finite study in this project](https://github.com/rykwfcyd-spec/terra-incognita-open/tree/a29d04cfe005baa087645faa6c6bc1917dba3268/studies/hidden-dissipation) includes nonattainment with zero or positive infimum.
- The closest [countable example](https://github.com/rykwfcyd-spec/terra-incognita-open/blob/a29d04cfe005baa087645faa6c6bc1917dba3268/studies/rotation-states/proofs/rotation-dissipation.md) already has reciprocal edges and infimum zero. Its equilibrium machine redraws the phase with positive probability, and uniform mixing can persist as the dissipation vanishes. Here every equilibrium model retains a singular orbit. We create the redraw while preserving all intermediate readings and prove that keeping a fixed mixing time now has positive cost. The [previous countable construction for this very lamp](../hidden-mixing/PROOF.md#6-a-countable-machine-that-forgets-its-state) has infinite entropy production.
- Linear changes of basis that encode signed calculations in stochastic automata are classical, for example [Turakainen](https://www.jstor.org/stable/2036989). The point of (1)–(2) is cancellation at *every* word with reciprocal support and a uniform microscopic log-imbalance estimate. We use no acceptance threshold.
- [Backhausz and Szegedy, Theorem 1.2](https://arxiv.org/pdf/1811.00626#page=4) give compactness for actions of operators. Our countable family of tests is a direct compactness argument for a semigroup with colors. The recovery of strong continuity on the part containing the labels, and the transfer of a forced phase from a noisy fixed window, are essential here. [Kolchinsky, Ohga and Ito](https://artemyk.github.io/assets/pdf/papers/Kolchinsky_Ohga_Ito_ThermodynamicBoundOnSpectralPerturbations.pdf) compare spectra under thermodynamic perturbation. Here the candidates may even have different state spaces.
- The lower bound at fixed mixing time in Theorem 2 is qualitative: it gives neither the growth rate of the optimum as the allowed dissipation falls nor an algorithm for estimating it from a short empirical trace. Exact distributions of 315 readings and one random string of that length are different inputs.

Run **python -B check.py** for the finite identities, including backtracking and rejection of a one-direction perturbation of the weights. The infinite sums, the compactness argument and equality for arbitrary words are established above.
