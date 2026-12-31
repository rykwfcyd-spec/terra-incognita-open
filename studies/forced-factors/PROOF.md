# A binary record of fixed rank can force an arbitrarily large Markov chain

[Overview](README.md) · [Exact examples](check.py)

## 1. What is forced

**Theorem A.** For every positive integer $`m`$ there is a stationary two-color record with all of the following properties.

- Its prediction rank is **158**. At a cut through the present, a mixture of **158** products of a past law and a future law suffices for every choice of times at once. No smaller mixture suffices.
- It is produced by an irreducible equilibrium chain on **$`158m`$** states. Every equilibrium realization has that chain as a color-preserving Markov factor, uniquely up to null sets in the given coordinates.
- To get this conclusion, it suffices to match the **joint distribution of 315 consecutive readings** at any one known spacing $`h>0`$. There is no bound on the state space, rates or prediction rank of the competing realization.

Thus even the minimum number of common causes at a single cut gives no finite upper bound on the size of the chain shared by all equilibrium realizations.

**Theorem B.** Add one site that erases the angle and its waiting copy. The resulting rank is **160**. Every equilibrium realization has exactly the same stationary distribution of prediction vectors. The minimum equilibrium realization on **$`158m+2`$** states is unique up to relabeling. For $`m\ge2`$ there is **no** common color-preserving Markov factor, even given the entire color law. An irreducible reversible realization with just **one** more state witnesses the failure.

The decisive distinction is whether each state has a unique way to distribute its outgoing flow over the neighbors that can actually occur. Section 3 proves the general criterion. It also specifies when a single extra state suffices to defeat a proposed factor.

### Conventions

An equilibrium realization has a stationary probability on a standard Borel space, a deterministic finite-valued letter map and a strongly continuous self-adjoint Markov semigroup $`P_t`$ on stationary $`L^2`$. Time reversal fixes the hidden state. We identify functions up to stationary null sets. A finite factor with generator $`G`$ and stationary law $`p`$ is a map $`\phi`$ of the present state with law $`p`$, preserving the letter, such that for all $`t\ge0`$ and functions $`f`$,

```math
 P_t(f\circ\phi)=(e^{tG}f)\circ\phi .
```

All factor states have positive mass. For a general factor use its transition semigroup in this identity. A factor of a finite realization has a finite stationary support. A common factor is one fixed stationary lettered machine that is a factor of every realization in the class. We are given probabilities, not a sample sequence from which to infer $`\phi`$.

## 2. Transporting the linear predictions

With $`E_a`$ the letter indicators acting by multiplication, a prediction is the function

```math
 g_w=E_{a_0}P_{u_1}E_{a_1}\cdots P_{u_k} E_{a_k}1
```

for a word $`w`$ with gaps $`u_i\ge0`$. Their closed linear span is the prediction space. Its dimension $`r`$ is the rank of the matrix of joint probabilities of reversed past words and future words sharing their start. Indeed the matrix is the Gram matrix by the Markov property and reversibility. The ones function is in this space. The space is invariant under masks and waits, using a sum over the initial letter for a wait. Equal record laws therefore give a canonical isometry $`J`$ between their prediction spaces which takes predictions to predictions and intertwines masks and waits. It need not preserve arbitrary products or inequalities.

In finite dimension take a real orthonormal basis, write $`x`$ for its vector of values at a hidden state and $`Q`$ for the symmetric generator on predictions. Thus $`P_t x=e^{tQ}x`$ componentwise. A finite basis can be chosen from linear combinations of words, so $`x`$ is bounded. Let $`\mathcal M`$ be the set of stationary laws of $`x`$ among equilibrium realizations. Coordinates are fixed across machines by $`J`$. Each prediction, including each letter, is a fixed linear function of $`x`$. See [the characterization by exchangeable pairs and monotone fields](../all-equilibria/PROOF.md#1-setting-and-results). The criterion below only needs the definition of $`\mathcal M`$.

### A finite window

For completeness use the [finite-motion argument](../finite-motion/PROOF.md#2-why-one-spacing-suffices). In a rank-$`r`$ target with two active colors, the span on the grid after $`k`$ steps starts at dimension two and grows until it is invariant under both masks and $`B=e^{hQ}`$. Polynomial interpolation on the distinct eigenvalues of $`B`$ recovers $`Q`$, hence all waits. So $`k=r-2`$ steps suffice. For words of at most this length on either side, separate the starts by $`j=0,1,2`$ steps, marginalizing unused times. All entries $`\langle g_u,B^j g_v\rangle`$ are fixed by $`2k+3`$ readings. For a matching machine with $`K=P_h`$, the three identities give an isometry $`J`$ onto the span of its selected words, intertwining masks, with

```math
 J^*KJ=B,\qquad J^*K^2J=B^2.
```

Expanding the squared norm of $`KJf-JBf`$ gives zero. Since $`P_{h/2}=P_{h/4}^2`$ is positive semidefinite, uniqueness of the positive square root gives intertwining at half the spacing on the reducing subspace. Iteration and strong continuity give all times. The [Lean proof](../finite-motion/lean/README.md) takes the three Gram identities on the prediction space as input. Thus the selected span already contains every prediction and the two records agree. This uses exactly the count in [Chen, Theorem 1 and Section 1](https://github.com/Yuteng-Chen/openrsi-physics-solutions/blob/df20d0bc5238e96afb2a99517884f1068d9b7dab/PC-90064/proof.md#1-extrapolating-a-short-block). No minimality of this grid for the examples is needed.

## 3. When a finite common factor exists

**Theorem C.** Suppose at least one equilibrium realization exists. A finite common factor exists exactly under the following two conditions.

1. There is only one law in $`\mathcal M`$, with finite support $`x_1,\ldots,x_N`$ and masses $`p_i>0`$.
2. Put $`j\in D_i`$ when $`c_{ij}>0`$ for some symmetric array $`c_{ij}=c_{ji}\ge0`$ ($`i\ne j`$) satisfying

```math
 \sum_{j\ne i}c_{ij}(x_j-x_i)=p_iQx_i. \qquad\text{(1)}
```

For every $`i`$, the vectors $`x_j-x_i`$ for $`j\in D_i`$ are linearly independent.

In condition 1 finite support entails finite rank by the Gram identity, so the criterion also excludes infinite rank. Condition 2 can be checked by finite linear programs and rank tests once the distribution in 1 is known. It gives no general algorithm to decide 1. The factor has exactly $`N`$ states. Its off-diagonal rates are $`c_{ij}/p_i`$ and its map is the prediction vector. One may use any basis with the drift in (1) transformed accordingly.

**Finite reduction.** Given any machine with a finite prediction law, let $`S_i`$ be its prediction classes. As in [Petkov, Lemma D.2](https://hexagonmath.org/pdf/2611.00658v1#page=18), put

```math
 c_{ij}(t)=t^{-1}\langle 1_{S_i},P_t1_{S_j}\rangle,\qquad i\ne j .
```

These quantities are nonnegative and symmetric. They are bounded as $`t\downarrow0`$, since

```math
 \tfrac12\sum_{i\ne j}c_{ij}(t)|x_i-x_j|^2
 =t^{-1}\sum_a\langle x^{(a)},(I-P_t)x^{(a)}\rangle
```

has a finite limit by the finite-dimensional evolution of the coordinate functions $`x^{(a)}`$. The distinct $`x_i`$ have positive minimum separation when $`N>1`$. Integrating $`(P_t x-x)/t`$ on each class shows that every limit array solves (1). Conversely every solution of (1) gives a reversible chain on these $`N`$ points. Its generator acts correctly on the coordinate functions, which already include constants and are invariant under letter masks in their span. Consequently it gives the same predictions, including their distinct values at the stated points, and the same record.

**Necessity.** If a common finite factor exists then iterating its intertwining relation through the letters shows that the predictions are functions of that factor, with the same law in every machine. This gives 1. The factor needs at least $`N`$ states and must itself be obtainable from the $`N`$-point reduction. Hence it has exactly $`N`$, distinct predictions, and its map is prescribed by them.

There is an array in (1) positive on every permitted edge, by averaging one witness for each of finitely many edges. If independence fails at $`i`$, choose nonzero coefficients $`a_j`$ on $`D_i`$ with $`\sum a_j(x_j-x_i)=0`$. Split state $`i`$ into two states of mass $`p_i/2`$, each with prediction $`x_i`$. Assign the two symmetric edge flows to $`j`$ as

```math
 (c_{ij}+\eta a_j)/2,\qquad(c_{ij}-\eta a_j)/2
```

with $`\eta>0`$ small enough to preserve strict positivity. Keep all other edges. The drift equations still hold at both copies and at every other vertex. The same coordinate argument gives the same record. Yet the two copies have different rates into at least one prediction class. Their derivatives at zero exclude the required factor.

**Sufficiency.** Independence gives a unique array, so $`c_{ij}(t)\to c_{ij}`$. On $`S_i`$ let $`u_j(t)=t^{-1}P_t1_{S_j}`$ for $`j\ne i`$. Off $`D_i`$ these nonnegative functions tend to zero in $`L^1(S_i)`$, since their integrals do. On $`S_i`$,

```math
 \sum_{j\ne i}u_j(t)(x_j-x_i)=t^{-1}(e^{tQ}-I)x_i\longrightarrow Qx_i.
```

Remove the vanishing terms and apply a left inverse to the remaining independent columns. This gives $`u_j(t)\to c_{ij}/p_i`$ in $`L^1(S_i)`$ even when the hidden state space is infinite. Row sums give the diagonal. For the pullback $`\Phi`$ of functions on the points, $`P_t\Phi-\Phi e^{tG}=o(t)`$ from the finite-dimensional sup norm to stationary $`L^1`$. Telescope at $`t/k`$ and use contraction of the two semigroups in the corresponding norms. The error at $`t`$ is at most $`k\,o(t/k)\to0`$. This proves the factor identity without assuming that partition indicators are in an $`L^2`$ generator domain. $`\square`$

In particular, if the number of atoms equals the rank, the evaluation vectors are a basis and independence follows. This recovers [Theorem 4 of the all-equilibria study](../all-equilibria/PROOF.md#5-proof-of-theorem-4). At larger support sizes, uniqueness of the *symmetric* flow alone need not imply the row condition.

## 4. The machine

Write $`n=15m`$, $`\delta=\pi/n`$, $`\omega=e^{2\mathrm i\delta}`$, $`c=\cos\delta`$ and $`U_n=\{z:z^n=1\}`$. Define

```math
 b(z)=c-\mathrm{Re}(e^{-\mathrm i\delta}z).
```

On $`U_n`$ it lies in $`[0,2)`$ and vanishes exactly at $`1,\omega`$. The two zeros are essential.

**Main sites.** There are four layers $`v=0,1,2,3`$ of sites $`(v,z)`$ with $`z\in U_n`$. Join consecutive layers on a square by matching edges of conductance one. The edges from $`3`$ to $`0`$ take $`z`$ to $`\omega z`$, and the other three match equal angles. Edges are undirected.

Attach five further layers to layer $`0`$. In a layer with parameters $`(L,a)`$, the sites are indexed by $`s\in U_{n/L}`$. Join $`(0,z)`$ to $`(v,z^L)`$ with conductance $`a(z)`$, omitting zeros. In order, the five choices for $`v=4,\ldots,8`$ are

```math
 (3,b),\quad (3,2-b),\quad
 (5,b),\quad (5,b^2),\quad (5,6-b-b^2).
```

For Theorem B only, add layer $`9`$ with $`(L,a)=(n,1)`$, a single site. Call this the reset. The layers with $`L=3,5`$ keep the power $`z^L`$ and only forget which root it came from.

Let $`D_v`$ be the total main-edge conductance at a site in layer $`v`$. This is constant in each layer. At layer $`0`$ it is $`10`$ without the reset and $`11`$ with it, and it is $`2`$ on the other three square layers. For an attached layer it is $`L`$ times the circle mean of $`a`$, since the averaging over $`L`$ roots kills all the nonconstant frequencies of $`a`$. Each $`D_v`$ is positive. The square traverses every phase and all attached sites have neighbors, so the graph is connected.

**Rates and colors.** Put $`\lambda_v=v+1`$, $`d_v=2\lambda_v`$. The rate along a main edge of conductance $`a`$ from layer $`v`$ is $`\lambda_v a/D_v`$. Give every site a private waiting copy, entered at rate $`\lambda_v`$ and returning at rate one. The unnormalized stationary weights of a main site and its copy are $`D_v/\lambda_v`$ and $`D_v`$, respectively. This checks detailed balance on every edge. Main sites in layers $`0,2`$ are red and all other main sites blue. Copies have the opposite color. Every jump changes color. The number of sites including copies in Theorem A is

```math
 2(4n+2n/3+3n/5)=158m.
```

## 5. Why the rank stays fixed

Let $`V`$ consist of trigonometric polynomials independently on each layer and on its waiting layer. Use degree at most $`7`$ on the square, degree at most $`2`$ in $`s`$ on the three-root layers, degree at most $`1`$ in $`s`$ on the five-root layers, and constants at the optional reset. The real dimension without the reset is

```math
 2(4\cdot15+2\cdot5+3\cdot3)=158 .
```

The reset adds two. The dimensions are exact even at $`m=1`$ because the frequencies on each layer remain distinct modulo its grid size.

Let $`G`$ be the full generator. The space is invariant under colors and $`G`$. In the direction from layer $`0`$ toward an attachment, applying the off-diagonal block to $`s^q`$ gives a scalar times $`a(z)z^{Lq}`$ of degree at most seven. In reverse one averages $`a(z)z^k`$ over $`z^L=s`$. For $`L=3`$ only multiples of three of absolute value at most eight can survive, giving degree at most two in $`s`$. For $`L=5`$ the corresponding bound is nine, giving degree at most one. Matching edges act by rotations, and all diagonal terms are layer constants.

### Obtaining the layer projections

We detail the order argument because signed interpolation alone would give too little information. Let

```math
 L_0=\sum_{a\ \mathrm{color}} E_a G E_a,\qquad F=G-L_0,\qquad
 P=\lim_{t\to\infty} e^{t(L_0+I)} .
```

$`L_0`$ is diagonal with entries $`-d_v`$ and $`-1`$, hence $`P`$ projects onto all waiting copies. All three operations $`F,e^{tL_0},P`$ are limits built from nonnegative sums and products of masks and waits. Use the cross-color derivative at zero for $`F`$ and the limit of $`(\sum_a E_a e^{tG/k}E_a)^k`$ for $`e^{tL_0}`$. On the waiting layer of $`v`$,

```math
 P F e^{tL_0} F P=\lambda_v e^{-td_v} I .
```

At $`t=1/d_v`$ the multiplier is uniquely largest there because $`x e^{-x/d_v}`$ is maximal at $`d_v`$. Divide by that multiplier and take high powers to obtain the whole waiting-layer projection $`W_v`$. The projection onto main layer $`v`$ is $`F W_v F/\lambda_v`$. This is the private-wait construction of [finite motion](../finite-motion/PROOF.md#1-a-positive-operation-for-each-waiting-state) and [forced diffusion](../forced-diffusion/PROOF.md#3-what-the-words-span), here with no within-color motion.

### Generating all frequencies

The prediction span is invariant under the displayed operations. Starting from $`1`$ gives all layer indicators. Projections on both ends of $`F`$ isolate an edge block. A trip around the square supplies the cyclic shift on layer $`0`$ up to a positive scalar. In the complexified linear span, sums of these shifts with character weights select each frequency since $`n\ge15`$. Use of complex coefficients here only concerns the span.

1. From the attached indicators obtain $`b,b^2`$ at $`0`$, hence the frequencies $`1,2`$ and their negatives.
2. Average $`b(z) z^2`$ toward the three-root layer with profile $`b`$. Only the term of power three survives, with nonzero coefficient. Returning this $`s`$ gives $`bz^3`$, hence powers $`3,4`$.
3. Average $`b(z) z^4`$ toward the five-root layer with profile $`b`$ to obtain $`s`$. A return gives $`bz^5`$, hence $`5,6`$. Averaging $`z^5`$ toward the five-root layer with profile $`b^2`$ gives $`s`$ times a positive constant. Returning it gives $`b^2 z^5`$, which includes power $`7`$.
4. Take conjugates, transport around the square, and average $`z^{Lq}`$ toward each attachment to get every required power of $`s`$. Matching moves supply the copies.

Thus $`V`$ is exactly the prediction span. Section 2 gives the asserted sampling window.

### A cut costs only the rank

In a layer of degree $`k`$ replace its uniform grid by the $`2k+1`$ equally spaced roots contained in it, keeping the total layer mass. Such subgrids exist since the sizes are $`15m,5m,3m`$, and the optional singletons need no change. Products of any two predictions have degree at most $`2k`$ on that layer, so their averages are unchanged. Conditional on the original hidden site, the past and future are independent and have the same outward prediction laws. Mix these products using just the selected sites and new weights. This gives every joint probability across the cut with the same mixture, including when the shared present is specified. The Gram rank rules out a smaller mixture. These selected sites need not be closed under a trip around the square.

## 6. How an angle becomes a point of the grid

Transport $`V`$ by $`J`$ to an arbitrary matching equilibrium realization. An operation on $`V`$ built as a limit of nonnegative sums and products of masks and waits preserves the order defined by $`Jf\ge0`$. Indeed each finite expression transfers to positive operators in the candidate and the positive cone is closed in $`L^2`$. This applies to all layer projections from Section 5. Their images of $`1`$ are nonnegative, pairwise orthogonal and sum to $`1`$, so they are indicators of a partition. For a real prediction-space vector $`f`$, $`Jf`$ is bounded by some $`M`$, being a finite linear combination of probabilities. Apply a layer projection to $`M1\pm f`$. The projected image vanishes outside the corresponding set. Summation over layers proves that $`J`$ intertwines the layer masks. We use complex coordinates in conjugate pairs below.

### The first two powers

On any square layer let $`Z_k`$ be the image of $`z^k`$ on that layer, $`Z_0=1`$, $`Z_{-k}=\overline{Z_k}`$. Isometry gives conditional second moments $`\mathbb E|Z_k|^2=1`$. By the positive operations at the ends of the edge blocks and the circuit, images of every cyclic translate of $`b,b^2`$ are nonnegative. Write $`Z=Z_1`$. This puts $`Z`$ in the polygon

```math
 \mathrm{Re}(e^{-\mathrm i(2j+1)\delta} Z)\le c,\qquad j=0,\ldots,n-1 .
```

The half-planes cut out exactly the convex hull of $`U_n`$, since consecutive boundary lines meet at its vertices. Hence $`|Z|\le1`$, and its second moment forces $`Z\in U_n`$ almost surely.

At a vertex $`Z`$, choose the two adjacent normal angles $`\theta=\arg Z\pm\delta`$. The transported square of the corresponding profile gives

```math
 0\le c^2-2c\mathrm{Re}(e^{-\mathrm i\theta}Z)+
 \tfrac12+\tfrac12\mathrm{Re}(e^{-2\mathrm i\theta}Z_2).
```

Average the two inequalities. Since $`2c^2-1=\cos(2\delta)>0`$, this gives $`\mathrm{Re}(\bar Z^2 Z_2)\ge1`$. The conditional mean of $`|Z_2-Z^2|^2`$ is therefore at most zero.

### How zeros identify the remaining powers

For $`k=3,6`$ use the three-root attachment with profile $`b`$. For $`k=5`$ use its five-root counterpart. The function $`s^{k/L}`$ on that attachment has bounded image under $`J`$. Apply the positive edge block to a bounding constant times its layer indicator plus or minus its real or imaginary part. On layer $`0`$ this bounds the transported real and imaginary parts of $`b(z)z^k`$ by a constant times the transported $`b`$. The same bounds hold after any square rotation and transport to any square layer, keeping track of a scalar phase of modulus one. In particular both parts vanish wherever the corresponding rotated $`b`$ vanishes.

At a vertex $`Z`$ this happens for the two adjacent normals, hence

```math
 2c Z_k=e^{-\mathrm i\theta}Z_{k+1}+e^{\mathrm i\theta}Z_{k-1},
 \qquad \theta=\arg Z\pm\delta .
```

Subtract and add to get $`Z_{k+1}=Z Z_k`$ and $`Z_{k-1}=\bar Z Z_k`$. First $`k=3`$ propagates the known $`Z_2`$ to $`Z_3,Z_4`$. Then $`k=5`$ gives $`Z_5,Z_6`$, and $`k=6`$ gives $`Z_7`$. No assumption that $`J`$ preserves multiplication has been used.

### The attachments and waiting layers

The reverse edge from a probe to layer $`0`$, divided by its constant total rate, is positive in the transported order and sends $`1`$ on the square layer to $`1`$ on the probe. It sends $`z^L`$ to $`s`$. Apply it to the half-plane inequalities for $`z^L\in U_{n/L}`$, now justified by the pointwise identities on the square. The image $`S`$ of $`s`$ lies in the corresponding polygon. Its unit second moment again forces membership in $`U_{n/L}`$. For the second power on a three-root layer, the inequalities

```math
 2-2\mathrm{Re}(\bar u^2 z^{2L})
 \le 4(2-2\mathrm{Re}(\bar u z^L)),\qquad u\in U_{n/L},
```

transfer linearly. At $`u=S`$ they give $`\mathrm{Re}(\bar S^2 J(s^2))\ge1`$, with layer restrictions understood. The norm forces equality of the powers. On a waiting layer the matching move from the copy to its main site transfers all the same inequalities, including
$`2-2\mathrm{Re}(\bar u^k z^k)\le k^2(2-2\mathrm{Re}(\bar u z))`$ for each retained $`k`$. Singleton layers are already identified.

Every prediction vector is now an evaluation at a site of the target. The evaluations are distinct by the layer indicators and first powers. It remains to prove which sites occur, with which masses, and what transitions they must have.

## 7. From possible sites to the whole chain

Apply the finite reduction of Section 3 to any prediction law that occurs. It gives a reversible chain on some subset of the sites with the prescribed action on $`V`$. Consider **any** such chain.

*Layer totals.* The layer indicators give the rate to every other layer at each occupied site. There is no movement within a layer. Indeed, apply the drift equation to its first character extended by zero off the layer. The known departure term cancels the target diagonal term, leaving

```math
 \sum_{y\ne x\ \text{in the same layer}} q_{xy}(z_y-z_x)=0 .
```

After multiplication by $`\bar z_x`$, every summand of positive rate has strictly negative real part. For a probe use its own character $`s`$, and singleton layers need no argument.

*Matching edges.* For a square edge, a waiting edge or a move from $`0`$ into an attachment, the normalized average of the first character at its destination, when the total rate is positive, is a prescribed point of modulus one. A convex combination of unit complex numbers has modulus one only when they all agree. Thus these moves are fixed, including the angular shift and the power map. For the reset the destination is a single site.

*Reverse edges.* Reversibility restricts each probe's return to the at most $`L`$ roots of $`z^L=s`$. For $`L=3,5`$ the prescribed action on the powers $`0,\ldots,L-1`$ of the destination determines all rates on these roots by the invertible Fourier matrix. A missing root counts as rate zero. This argument also covers roots at which the outgoing profile vanished.

Without the reset all rows therefore agree with the target, and the occupied subset is closed. Irreducibility gives the full set and its unique stationary law. With the reset the graph excluding it and its copy is still connected. All moves on this graph are fixed. Some nonreset site is occupied since its layer indicator has positive integral. Hence every nonreset site is occupied, and detailed balance fixes their mass ratios. The reset and its copy have known positive masses from their layer indicators, so normalization determines all masses. Detailed balance now gives the entire reset row as well. Thus in both cases the stationary prediction law and the reversible flow on its support are unique.

### What survives a split

For Theorem A check condition 2 of Theorem C. In a linear relation among outgoing differences, application to each destination-layer indicator gives sum zero separately for that layer. This removes every single-destination group. For a return to layer $`0`$ from a probe the same Fourier matrix applied to that group removes the remaining coefficients. This proves the full factor assertion.

With the reset and $`m\ge2`$ its row to layer $`0`$ is positive on every phase. Put coefficient $`+1`$ on the subgroup of 15th roots and $`-1`$ on its translate by $`\omega`$, zero elsewhere. These sets are disjoint. All powers from $`-7`$ through $`7`$ have equal sums over the two sets. The coefficients therefore annihilate the prediction differences. Theorem C splits the reset and defeats the common factor without changing the record. Use $`\eta`$ equal to half the common flow on one reset edge, keeping the expanded chain connected. The waiting copy can stay single. Each realization needs at least as many states as there are distinct predictions. At that minimum the prediction classes are single states and the unique reversible flow above determines every rate. This proves Theorem B. $`\square`$

For $`m=1`$ the reset example instead has rank equal to its state count. This locates the role of the extra space in the counterexample.

## 8. Checks and prior work

### Reconstructing a previous example independently

Consider the [seven sites in Section 7 of All equilibrium machines](../all-equilibria/PROOF.md#7-what-each-condition-contributes), with four distinct ports alternating with three rooms of one color on a path. Adjacent rates are one in each direction. A room's four exit-rate functions are the right derivatives of predictions of each port with the room mask at the start. They are nonnegative in any realization, by the positive short-time limit on predictions. Call them $`a,b,c,d`$. The linear relations $`a+c=b+d=1`$ in a room transfer by isometry. Their shared-start Gram matrix is fixed by the record. In particular the entries $`ac,bd`$ have mean zero, so exactly one member of each pair is one and the other zero. This gives four candidates. Each of their masses equals the Gram entry of its two selected ports. Only $`ab,cb,cd`$ have positive mass, each $`1/7`$. The four individual port predictions are the port indicators. Together there are seven distinct evaluations, each of mass $`1/7`$.

For a second route to the rates, take the four port indicators and the first three exit functions as columns of $`V_0`$. With $`G_0`$ the path generator, let $`M=V_0^\top V_0`$ and $`A=V_0^\top G_0V_0`$. These are the Gram matrix and its lag derivative multiplied by seven. They can equally be obtained by reversing one word, waiting, and using the exit derivatives. In a new order let $`X`$ be the evaluation matrix on the recovered atoms. The script solves for $`X M^{-1} A X^{-1}`$ over the rationals. Both inverses exist. The resulting rates are exactly those of the path in the new order. Theorem C now gives the factor, since the seven evaluation vectors form a basis. This reconstruction uses neither eigenvectors nor a call to the earlier implementation.

### What the computations certify

Run **python -B check.py** from this folder with assertions enabled. The script uses the standard library. The path calculation uses exact rational arithmetic. The polygon calculation uses the first three multiples $`n=15,30,45`$, including the rank-equals-size boundary, and the full reset at $`n=30`$, the first nontrivial split. No grid was selected for good conditioning.

In the polygon cases put $`w=e^{\mathrm i\pi/n}`$. The generator has entries rational in $`w`$. For each stated prime $`p`$ the script checks that the residue used for $`w`$ has exact order $`2n`$ and that the layer denominators are invertible. Since $`p`$ does not divide $`2n`$, this is a root of the cyclotomic polynomial of order $`2n`$ modulo $`p`$. Reduction therefore takes identities over the corresponding localized cyclotomic ring to identities in the finite field. A minor nonzero after reduction proves nonvanishing in characteristic zero. It is enough to reduce the original word columns before elimination, since their reductions already attain the rank lower bound.

The program constructs the full sparse generator, closes the constant under generator and color mask, separates all evaluation rows, and tests the outgoing differences at every site. The upper bound on rank, positivity of the real rates, and the dependence at the reset are proved above. Vanishing in a finite field alone would prove none of them. The reset calculation also builds the two different outgoing rows in a 319-state model and checks the generator intertwining on the reduced basis. For $`n=30`$ the even and odd powers of $`\omega`$ are the two cosets. Varying the base rate $`10/30`$ by half its value gives rates $`1/2,1/6`$ to phase $`1`$ at the two copies. The equal conditional predictions follow over the reals from the exact sums of characters in Section 7.

### Where the conclusion differs from earlier ones

- [Benvenuti and Farina, Theorem 16](https://sites.math.rutgers.edu/~sussmann/papers/res-farina-tutorial-positive-realization.pdf#page=10) report positive realizations of unbounded minimum size at fixed transfer-function degree. The [rotation example in Terra Incognita](https://github.com/rykwfcyd-spec/terra-incognita-open/blob/a29d04cfe005baa087645faa6c6bc1917dba3268/studies/rotation-states/proofs/rotation-memory.md) has a fixed cut size and an exact growing minimum, including competitors outside equilibrium. Its phase grid can be shifted as a whole while preserving all degree-two quadratures and the circuit. Our size lower bound concerns equilibrium. It specifies the same state map and all its transition rates across arbitrary equilibrium realizations.
- [White, Mahony and Brushe](https://users.cecs.anu.edu.au/~u4033888/Mahony_Robert/2000_WhiMahBru-J13.pdf#page=4) give lumpability conditions for a supplied hidden Markov model. [Bian and Abate, Theorem 6](https://arxiv.org/pdf/1701.04547#page=10) distinguish trace equivalence from bisimulation. The failure of identical predictions to guarantee identical rates into prediction classes is a related distinction. Here the quantifier ranges over every equilibrium realization of a single stationary law. The split preserves detailed balance, all predictions and the unique minimum.
- [Petkov, Lemma D.2](https://hexagonmath.org/pdf/2611.00658v1#page=18) supplies the finite reduction, and explicitly distinguishes it from strong lumpability. The possible-edge and row condition of Section 3 identifies exactly when all hidden states in each class must have the same transition law on classes. [Petkov's polygon argument](https://hexagonmath.org/pdf/2611.00658v1#page=17) also uses tight second moments and planar half-spaces. [The diffusion study](../forced-diffusion/PROOF.md#53-the-pointwise-relation) uses angular positivity and two harmonics to force motion during survival. Here short fibers have two jobs. Their weighted averages close a fixed prediction space, while the known powers distinguish every possible return within each fiber. The two adjacent zeros propagate the identities between powers.
- [Vanluyten, Willems and De Moor](https://doi.org/10.1016/j.sysconle.2007.10.004) study equivalent hidden state representations and uniqueness under additional conditions. The comparison here uses the article abstract. Even uniqueness at the minimum leaves open whether a larger equilibrium realization maps onto it.

The input consists of exact laws on a known physical clock. A single reading can leave the hidden phase ambiguous. The smallest possible fixed rank for Theorem A remains open.
