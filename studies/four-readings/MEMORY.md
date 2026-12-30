# The fastest forgetting, the smallest state space and the whole information curve

[The four readings](PROOF.md)

## 1. Three simultaneous optima

Use the fixed four-reading distribution with $`r`$ angles and $`d`$ rotations from [the mixing theorem](PROOF.md#2-the-four-letter-distribution). Allow stationary Markov candidates at four-reading TV error at most $`\epsilon`$ and one-step entropy production at most $`\epsilon`$. This includes reversible chains at the stated observation error. Set

```math
            K=\epsilon^{-d/(2(r+d))},\qquad
            T=K^{2r/d}=\epsilon^{-r/(r+d)}.
```

Write $`I(n)=I(X_0;X_n)`$ in nats, also at $`n=0`$. For a discrete stationary law $`I(0)`$ is its Shannon entropy. For general laws use relative entropy of the pair against the product, allowing infinity.

**Theorem.** Every candidate satisfies

```math
             I(n)\ \ge\;
        \left(r\log K-\frac d2\log(1+n)\right)_+-C,
                        \qquad n=0,1,2,\ldots .                   \qquad\text{(1)}
```

In particular at least $`cK^r`$ states are necessary. There is **one finite reversible candidate** for each sufficiently small $`\epsilon`$ with at most $`C K^r`$ states, worst-start mixing time at most $`CT`$, and

```math
             I(n)\ \le\;
        \left(r\log K-\frac d2\log(1+n)\right)_++C
                       \qquad\text{at all those lags}.             \qquad\text{(2)}
```

The constants are independent of time and $`\epsilon`$. Thus the minimum state count is of order $`\epsilon^{-rd/(2(r+d))}`$ and the least stationary entropy is

```math
                    \frac{rd}{2(r+d)}\log(1/\epsilon)+O(1).
```

The same devices attain the fastest mixing order. The information estimate is additive. At and past $`T`$ it bounds information by a constant, without specifying a small residual.

## 2. Bounded holes in two lattices

In this section $`K\ge1`$ can be any real. Regard $`\Theta`$ as a fixed real representative of the matrix of turns. Consider the covolume-one lattice

```math
  \mathcal L_K=\{(u/K,\ K^{r/d}(\Theta u-p)):
                         u\in\mathbb Z^r,\ p\in\mathbb Z^d\}.
```

Its shortest nonzero vector has length bounded below uniformly in $`K`$, directly by [the simultaneous lower bound (3)](PROOF.md#2-the-four-letter-distribution). A nonzero first component gives a lower bound by the maximum of $`|u|_\infty/K`$ and $`c_*K^{r/d}|u|_\infty^{-r/d}`$. With first component zero the claim is immediate.

We recall a simple covering argument. A Euclidean Voronoi cell of a covolume-one lattice with shortest vector at least $`c`$ contains a ball of radius $`c/2`$. It has volume one by translation tiling up to null sets. By convexity it contains the cone from any point in it to a central perpendicular disk of radius $`c/2`$. Thus its radius is bounded by a constant depending only on $`c`$ and the dimension. If the covering radius is at most $`R`$, the dual shortest vector is at least $`1/(2R)`$, since the hyperplanes at integer pairings with a nonzero dual vector have spacing its reciprocal. Applying the covering argument again gives a uniform covering radius for the dual as well.

The dual consists of the vectors

```math
                  (K(v-\Theta^* w),\,K^{-r/d}w),
                          \qquad v\in\mathbb Z^r,\ w\in\mathbb Z^d .
```

Approximating $`(Kx,0)`$ in this lattice shows that **every** torus turn is within $`C/K`$ of an integer combination of the $`\theta_j`$ of coefficient sum in absolute value at most $`C K^{r/d}`$. The sign can be absorbed in the coefficients.

## 3. Nearly uniform directions down to scale $1/K$

Use the reversible comparison chain $`R`$ of [the mixing proof](PROOF.md#small-entropy-production) on the same stationary law, with its recovered bounded vector $`Z`$. In this section $`K=\epsilon^{-d/(2(r+d))}`$. Let $`\mu`$ be the distribution of $`Z`$, and use the Euclidean metric on the bounded complex polydisk. For each row rotation $`\rho`$ the transportation distance $`W_1(\mu,\rho\mu)`$ is $`O(\sqrt\epsilon)`$.

Indeed, on any specified oriented edge $`ij`$ the law of $`Z`$ at departure is within $`O(\sqrt\epsilon)`$ in TV of its conditional law on layer $`i`$, because the transition to $`j`$ has conditional probability $`1/m+O_2(\sqrt\epsilon)`$. The analogous estimate at arrival uses reversal. Each edge has probability bounded below. The two edge endpoints match after the specified rotation in mean distance $`O(\sqrt\epsilon)`$ by [the squared discrepancy (5)](PROOF.md#3-recovering-a-rotation-from-a-short-window). The edges through layer zero therefore identify all the conditional laws to this accuracy in $`W_1`$, and the twisted edges give the assertion for the mixture. This uses only couplings and the triangle inequality.

By Section 2, the $`W_1`$ error for **any** turn is at most $`C(K^{-1}+K^{r/d}\sqrt\epsilon)=O(1/K)`$ by successive rotations, which preserve distance. Hence we can couple $`Z`$ to a vector $`V`$ with the rotationally averaged law of $`Z`$ so that

```math
                        \mathbb E|Z-V|\le C/K .                  \qquad\text{(3)}
```

For instance average couplings over finite uniform rotation grids and pass to a subsequential weak limit on the compact polydisk. Write $`V_l=R_l e^{2\pi\mathrm i Y_l}`$ with $`Y`$ Haar uniform on the torus, independent of the radii. At zero coordinates draw the missing angles uniformly. Generate these coupled variables conditionally on $`X_0`$ independently of future steps.

As in (5) of the mixing proof the expected distance of $`Z_l`$ from the square $`[-1,1]^2`$ is $`O(\sqrt\epsilon)`$. Thus $`V_l`$ has expected distance $`O(1/K)`$. At radius $`1+u`$ with $`0<u\le\sqrt2-1`$, a fraction at least $`c\sqrt u`$ of the directions lie at distance at least $`c u`$ outside the square, by the quadratic bound on $`1-\cos`$. It follows that

```math
             \mathbb E (R_l-1)_+^{3/2}\le C/K,\qquad
             \Pr(|Z_l|<1/2)\le C K^{-2/3}.                      \qquad\text{(4)}
```

For the second assertion use $`\mathbb E R_l^2=1+O(\epsilon)`$ and bounded radii. Indeed

```math
 \tfrac34\Pr(R_l<1/2)\le\mathbb E(1-R_l^2)_+
 = 1-\mathbb E R_l^2+\mathbb E(R_l^2-1)_+
 \le O(\epsilon)+C\big(\mathbb E(R_l-1)_+^{3/2}\big)^{2/3}.
```

The radii of $`Z`$ have this same law.

## 4. Two diffusive estimates and the information lower bound

Work first under $`R`$. Let $`L_n\in\mathbb Z^d`$ count the signed traversals of the $`d`$ twisted layer edges, using $`+1`$ in the forward direction and $`-1`$ on its reverse. Write $`\rho(L_n)`$ for the product of the corresponding rotations. Then

```math
 \mathbb E|L_n|^2\le C n,\qquad
 \mathbb E|Z(X_n)-\rho(L_n) Z(X_0)|^2\le C n\epsilon .           \qquad\text{(5)}
```

To see the second bound in one coordinate use the self-adjoint contraction on complex functions

```math
      (B f)(x)=\int \overline{\rho_{i(x),i(y),l}} f(y)\,R(x,dy).
```

The norm bound follows by Jensen, and the conjugation on reversal gives self-adjointness. The mean squared discrepancy in that coordinate is $`2\langle Z_l,(I-B^n)Z_l\rangle`$. Apply $`1-x^n\le n(1-x)`$ on $`[-1,1]`$ and the one-step estimate. For the first bound use the same twist with factor $`e^{\mathrm i t g(x,y)}`$ for the antisymmetric increment $`g`$ of a single count. Apply the inequality to the constant function, divide by $`t^2`$ and let $`t\to0`$. The counts are bounded for fixed $`n`$.

Divide the torus in each coordinate into $`M=\lfloor K\rfloor`$ equal intervals and let $`D`$ be the bin vector of $`Y`$ in (3), so $`H(D)=r\log M`$. We show for $`0\le n\le T`$

```math
                H(D\mid X_n)\le \tfrac d2\log(1+n)+O(1).         \qquad\text{(6)}
```

First supply $`L_n`$ at cost at most $`(d/2)\log(1+n)+O(1)`$ by (5). For example compare to probabilities proportional to $`\exp(-|l|^2/(1+n))`$ on $`\mathbb Z^d`$, whose normalizing sum is $`O((1+n)^{d/2})`$.

Given this extra information compute $`\widetilde Z=\rho(L_n)^{-1} Z(X_n)`$. By (3) and (5) its expected distance from $`V`$ is $`O(1/K)`$ since $`\sqrt{T\epsilon}=1/K`$. Send one bit indicating whether all $`R_l\ge1/2`$. On that event the angular errors between $`Y`$ and the arguments of $`\widetilde Z`$ in turns have expected sum $`O(1/K)`$, choosing arbitrary arguments at zero. Indeed on this event the angular distance in each coordinate is bounded by a constant times the complex distance. The cyclic bin offsets from the estimated bins therefore have bounded mean absolute sum. Their conditional entropy is bounded by comparison to a fixed two-sided geometric law in each coordinate. On failure use $`r\log M`$ nats, weighted by probability $`O(K^{-2/3})`$ from (4). This proves (6).

For the actual candidate couple its stationary path and that of $`R`$ up to $`n`$ by a maximal coupling, adding the same conditional construction of $`D`$ on agreeing paths. The failure probability is at most $`\sqrt{n\epsilon}/2=O(1/K)`$ by the path bound. The conditional entropy in (6) increases by at most $`\log 2+O(r\log M/K)`$, revealing the failure bit and allowing arbitrary $`D`$ on failure. On agreement use that conditioning on the bit cannot increase the averaged conditional entropy in the comparison law. Finally $`D`$ is generated from $`X_0`$, so data processing gives (1) for $`n\le T`$. For larger $`n`$ use nonnegativity. This proves all lower claims.

## 5. Several coarse grids whose errors cancel

For the construction use an auxiliary scale $`K`$ first, later taken to be a sufficiently large constant times $`\epsilon^{-d/(2(r+d))}`$. Write $`T=K^{2r/d}`$ again. We construct a bounded number of rational turn matrices $`\Theta_b`$ and positive weights $`\lambda_b`$ summing to one such that

```math
      \sum_b\lambda_b\Theta_b=\Theta,\qquad
       \|\Theta_b-\Theta\|\le C K^{-1-r/d}.                     \qquad\text{(7)}
```

Use real representatives throughout (7). The rows of each $`\Theta_b`$ generate a finite torus subgroup $`\Gamma_b`$ of cardinality comparable to $`K^r`$. These subgroups will have uniform mixing estimates. An arbitrary independent rounding of every entry would not guarantee all these properties at this state count.

Choose a fixed simplex in the space of real $`d`$ by $`r`$ matrices with zero in its interior. For each vertex $`Z`$ choose $`r`$ points of $`\mathcal L_K`$ within bounded distance of the columns of

```math
                              (M I_r,\ -M Z)
```

with the blocks stacked vertically, using the covering bound of Section 2. Here $`M`$ is a sufficiently large constant independent of $`K`$. Write the integer columns as $`U,P`$ so that

```math
             U/K=MI_r+O(1),\qquad K^{r/d}(\Theta U-P)=-MZ+O(1).
```

Then $`U`$ is invertible and $`\Theta_b=P U^{-1}`$ satisfies

```math
                  K^{1+r/d}(\Theta_b-\Theta)=Z+O(1/M).
```

Take $`M`$ large enough that the perturbed simplex still contains zero in its interior. Its barycentric coordinates give (7).

Fix one such matrix $`\Theta_b`$. Its integer frequency lattice

```math
            \Lambda_b=\{k\in\mathbb Z^r:\Theta_b k\in\mathbb Z^d\}
```

contains $`U\mathbb Z^r`$. Its index in $`\mathbb Z^r`$ is at most $`|\det U|\le C K^r`$. Every nonzero member has length at least $`cK`$ by (3) of the mixing proof and (7), so the index is at least $`c'K^r`$ by packing. This lattice annihilates exactly the group generated by the rows. More explicitly, the subgroup $`\Gamma_b`$ has annihilator $`\Lambda_b`$, is $`\Lambda_b^*/\mathbb Z^r`$, and has size $`[\mathbb Z^r:\Lambda_b]`$. These finite duality identities also follow by writing the integer matrix of a lattice basis in Smith normal form. The star on a lattice here denotes its Euclidean dual. By scaling the covering argument of Section 2, the lifted grid $`\Lambda_b^*`$ has covering radius $`O(1/K)`$.

### Frequency separation on each finite group

There is a uniform $`c>0`$ such that

```math
                 \|\Theta_b k\|_{\mathbb T^d,\infty}
                       \ge c K^{-r/d}\qquad(k\notin\Lambda_b).  \qquad\text{(8)}
```

In fact replace $`\Theta`$ by $`\Theta_b`$ in $`\mathcal L_K`$. This is a shear by the bounded matrix $`K^{1+r/d}(\Theta_b-\Theta)`$, so the new shortest vector has length at least a constant $`c_0>0`$. The lattice has horizontal vectors with columns $`(U/K,0)`$, spanning the entire horizontal space with lengths bounded independently of $`K`$. For any lattice vector with nonzero vertical part $`y`$, reduce the horizontal components of its first $`L+1`$ multiples, starting at zero, modulo these columns in a bounded parallelepiped. For a fixed sufficiently large $`L`$, two reductions are within $`c_0/2`$ by packing. Subtract the resulting lattice vectors. Their vertical difference is $`l y`$ with $`1\le l\le L`$ and must have norm at least $`c_0/2`$. Apply this to $`y=K^{r/d}(\Theta_b k-p)`$ with nearest integer $`p`$. This proves (8).

Use the layer walk of Section 2 of the mixing proof with turns $`\Theta_b`$ on $`\Gamma_b`$, without any rounding or extra noise. Write its kernel as $`P_b`$ on layer and phase. Characters correspond to $`k`$ modulo $`\Lambda_b`$. Their points $`\Theta_b k`$ on the $`d`$-torus are separated at scale $`K^{-r/d}=T^{-1/2}`$ by (8), including separation from zero. By [the matrix contraction (4)](PROOF.md#2-the-four-letter-distribution), for every $`n\ge1`$,

```math
 \sum_{k\bmod\Lambda_b,\,k\ne0}\|T_b(k)\|^n
          \le C (T/n)^{d/2} .                                  \qquad\text{(9)}
```

Indeed within distance $`s`$ of zero there are at most $`C s^d T^{d/2}`$ nonzero points by packing, with none for $`s<cT^{-1/2}`$. Integrate this bound against $`2cn s\exp(-cn s^2)\,ds`$. Fourier inversion gives a transition probability at most

```math
                       C\big((1+n)^{-d/2}+K^{-r}\big)            \qquad\text{(10)}
```

to any specified state, including $`n=0`$ by increasing $`C`$. The zero mode has entry $`1/m`$ for $`n\ge1`$ before dividing by $`|\Gamma_b|`$. Thus by (9) for $`n\ge C_1 T`$ every transition is at least half its stationary probability if $`C_1`$ is sufficiently large.

## 6. Changing grids without a first-order bias

Use the state $`(b,i,x)`$ of grid index, layer and phase, with stationary weight $`\lambda_b/(m|\Gamma_b|)`$. The original phase and layer walk on each grid defines a reversible kernel $`P`$ preserving the index. A second reversible kernel $`S`$ preserves the layer and changes the grid as follows.

For each grid let $`C_b`$ be the central Voronoi cell of $`\Lambda_b^*`$, with radius $`O(1/K)`$, symmetric up to null sets. Couple a uniform continuous torus point $`y`$ to a uniform grid point $`x`$ by taking $`v`$ uniform on $`C_b`$, independently, and rounding $`y+v`$ to its nearest lifted lattice point modulo one. Denote the conditional kernel from $`y`$ by $`H_b`$. Given $`y`$, the residual $`y+v-x`$ in the central cell is uniform there, because translation preserves the uniform law modulo the lattice. Consequently the short lifted displacement $`x-y`$ has conditional mean zero and length $`O(1/K)`$. Given $`x`$, the reverse displacement also has mean zero by central symmetry about $`x`$ and has the same bound. The uniformity of $`x`$ follows from translation by grid points.

In $`S`$, given grid $`b`$ and point $`x`$, draw the conditional continuous point $`y`$ in this coupling. Choose an independent grid index $`b'`$ with law $`\lambda`$ and draw $`x'`$ from $`H_{b'}(y,\cdot)`$. This is reversible because given $`y`$ the two marked grid points are identically and independently distributed in stationarity. Given $`b,x,b'`$ the displacement $`x'-x`$ is centered and of size $`O(1/K)`$ by the two directions just proved.

Use the step

```math
                 J P J,\qquad J=(1-1/T)I+S/T .
```

It is reversible. Redraw the original signs at the end of every step using the new phase, including fresh initial signs under stationarity. The result is a finite Markov chain with at most $`C K^r`$ occupied states. In particular $`y`$ is only an integration variable defining a finite transition matrix.

### Four-reading error

Condition on a sequence of four layers, each sequence having probability $`m^{-4}`$. Compare to exact turns $`\Theta`$ from the same initial phase $`x`$. Lift the displacement errors to real vectors, summing the small deviations of the turns and the optional grid changes. Through the three steps their second moments are $`O(K^{-2-2r/d})`$, since each of six possible changes occurs with probability $`1/T`$, costs $`O(1/K)`$ in distance, and the turn errors satisfy (7).

For the linear term in a Taylor expansion of the four emission probabilities, the derivatives on the exact trajectory are functions only of the initial phase and layer sequence. Every change of grid has conditional mean displacement zero even given the indices. Each turn error depends only on the current grid index and the specified layer edge. The evolution of the indices, given the layer sequence, is independent of the initial phase **conditional on the initial index**, with stationary marginal $`\lambda`$ at every stage. The grid average of each derivative at the initial phase is exactly the same Haar integral for every index, since the Fourier degree is bounded and every nonzero vector in $`\Lambda_b`$ has length at least $`cK`$. The same holds for the zeroth-order terms. Thus all first-order contributions from turns vanish by (7). The fixed smooth emission probabilities bound the remaining error by $`O(K^{-2-2r/d})`$. Summing over the fixed alphabet gives this TV error. Choosing the constant multiplier in $`K`$ sufficiently large makes it at most $`\epsilon`$.

### Mixing and information on the same chain

Over $`\lceil C_2 T\rceil`$ steps, for $`C_2>2C_1+4`$, the event of precisely one use of $`S`$, in the first half, has probability bounded below independently of $`K`$. It draws a fresh index with law $`\lambda`$. After that use at least $`C_1T`$ full steps of $`P`$ remain. The uniform lower bound after (10) gives a common positive fraction of the whole stationary distribution from every start, also after redrawing signs. Repeating this interval a fixed number of times proves worst-start mixing in $`O(T)`$ steps.

For $`1\le n\le T`$ reveal the pattern of uses of $`S`$ in the $`2n`$ opportunities. It is independent of the initial state. If it has $`J_0`$ uses, the $`n`$ moves of $`P`$ split into at most $`J_0+1`$ runs. A longest run has length $`l\ge n/(J_0+1)`$. Given the pattern, all intermediate marked grid states still have the same stationary distribution because each kernel preserves it. The endpoint information is at most that across this run by data processing. It is legitimate to omit the signs since they are independently redrawn and do not influence the grid transitions.

Across the run the initial entropy is at most $`r\log K+O(1)`$. By (10) the conditional entropy of the end given the start is at least $`(d/2)\log(1+l)-O(1)`$ since $`l\le T`$. Revealing the pattern only increases the available information and $`\mathbb E J_0=2n/T\le2`$. Taking expectations using $`\log(1+l)\ge\log(1+n)-\log(1+J_0)`$ gives (2). At $`n=0`$ use the state count. At $`n>T`$ use monotonicity from $`\lfloor T\rfloor`$. Multiplying $`K`$ by the fixed constant in the construction changes the claimed bounds by $`O(1)`$ in information and fixed factors in state count and time. $`\square`$

## 7. Prior ingredients and scope

The lattice rescaling is the classical correspondence between badly approximable systems and bounded lattice trajectories, reviewed for example by [Kleinbock, Section 1](https://arxiv.org/pdf/math/9808057#page=4). We supplied the required covering estimates directly. Separation and counting of torus frequencies have a precedent in [Prescott and Su](https://arxiv.org/abs/math/0309011). The centered rounding used in Section 6 uses [a uniform Voronoi dither as in Erez and Zamir](https://web.mit.edu/6.454/www/www_fall_2004/latticedecoding/erez_zamir_lat_dec.pdf#page=2), followed by the conditional reverse of the same coupling when leaving a grid. The entropy bounds use only comparison with explicit coding distributions and data processing.

The claims here concern the conversion of **one fixed distribution of four readings** into simultaneous sharp orders for the number of hidden states and fastest mixing, and a two-sided information curve up to an additive constant. They do not determine the constant term or a unique optimal device.
