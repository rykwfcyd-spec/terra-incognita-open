# Four consecutive readings can prescribe any rational mixing exponent between zero and one

[Overview](README.md) · [Three readings](TRIPLES.md)

## 1. Result

Read one letter from a stationary hidden Markov chain at each integer time. Use the standard Borel setting and the internal mixing time of [the triple theorem](TRIPLES.md#1-exact-criterion-and-dichotomy). An observation is a deterministic function of the present state. The **data** are a distribution $`p`$ of four consecutive letters. At error $`\epsilon`$ we allow total variation distance at most $`\epsilon`$ from that distribution. No observation at any other lag or longer word is prescribed.

**Theorem.** For any two positive integers $`r,d`$ there is a fixed, strictly positive four-letter distribution on an alphabet of size $`(d+2)4^r`$ with the following properties.

1. It comes from a stationary, mixing, reversible process. In every exact reversible realization the state determines a layer and $`r`$ angles. These evolve by the **same** Markov kernel in every realization, even conditional on the full current hidden state. At every finite lag the joint law of the hidden endpoints is singular relative to the product of their marginals. No finite reversible realization is possible.
2. Among reversible chains at error $`\epsilon`$ the infimum of internal mixing time satisfies

```math
                   t_{\rm opt}(\epsilon)\asymp
                           \epsilon^{-r/(r+d)}.                   \qquad\text{(1)}
```

   The upper bound uses finite reversible chains. The lower bound permits arbitrary state spaces and even drops detailed balance if

```math
              D(\pi(dx)P(x,dy)\ \|\ \pi(dy)P(y,dx))\le\epsilon.  \qquad\text{(2)}
```

   Stationarity is still required. The error and reversal budgets can independently be decreased for the lower bound.

Here mixing of the source means decay of correlations for any two fixed square-integrable tests. It does not mean uniform convergence in total variation. Constants in (1) may depend on $`r,d`$ and the fixed rotations. Every rational strictly between zero and one occurs. The [triple theorem](TRIPLES.md) excludes every such exponent for reversibly realizable three-letter targets.

Without a reversal restriction the same positive four-letter distribution has a fixed fast finite realization. Use the previous three letters as state, draw the next from the prescribed conditional law and shift. Stationarity follows from consistency and every three-step transition is positive. One cannot infer slow hidden mixing here without some restriction on the dynamics.

## 2. The four-letter distribution

Use $`\mathbb T=\mathbb R/\mathbb Z`$ for angles in turns, identifying a turn $`x`$ with $`e^{2\pi\mathrm i x}`$ when using complex coordinates. Let $`\Theta`$ have $`d`$ rows $`\theta_j\in\mathbb T^r`$ and require for a constant $`c_*>0`$

```math
 \Delta(k)=\max_{1\le j\le d}\|k\cdot\theta_j\|_{\mathbb T}
                 \ge c_* |k|_\infty^{-r/d},
                  \qquad 0\ne k\in\mathbb Z^r.                  \qquad\text{(3)}
```

The norm on turns is distance to an integer. Section 6 supplies such matrices for all $`r,d`$.

Use $`m=d+2`$ layers $`0,\ldots,d+1`$. The oriented turn $`a_{ij}`$ is zero except for $`a_{1,j+1}=\theta_j`$ and its negative on the reverse edge. Let $`\rho_{ij}`$ be the corresponding vector of unit complex numbers. Multiplication of phase vectors is componentwise. Start with an independent uniform layer and Haar phase $`z\in\mathbb T^r`$. From $`(i,z)`$ choose a uniform layer $`j`$, independently, and go to $`(j,\rho_{ij}z)`$. At every reading emit the layer and $`r`$ pairs of signs. Given the layer and phase, draw all signs independently with

```math
        W_l=S_l+\mathrm i T_l,\qquad
        \mathbb E[S_l\mid z]=\mathrm{Re}z_l,\qquad
        \mathbb E[T_l\mid z]=\mathrm{Im}z_l .
```

Include the fresh signs in the state. Reversibility follows by reversing the layer edge and the rotation, with the same two independent emission laws attached to its ends. Every word has positive probability since on each fixed layer path the exceptional initial phases where a required sign has zero probability have Haar measure zero.

These prescriptions specify $`p`$ by four emissions and three steps. Equivalently average their product over the initial torus and multiply by $`m^{-4}`$ for a fixed layer sequence. Each one-coordinate emission has Fourier degree at most two. Thus the integral is **exactly** the average over ninth roots in every coordinate, since the product has degree at most eight. No limit is needed to specify the finite input.

For any $`k\in\mathbb Z^r`$, on functions of the form $`h(i)z^k`$ the underlying transition acts by the Hermitian layer matrix

```math
                 T(k)_{ij}=m^{-1}\exp(2\pi\mathrm i k\cdot a_{ij}).
```

Its operator norm for $`k\ne0`$ satisfies

```math
                         \|T(k)\|\le 1-c\Delta(k)^2 .             \qquad\text{(4)}
```

Indeed $`I-T(k)`$ has quadratic form $`\sum_{ij}|h_i-\rho_{ij}^k h_j|^2/(2m)`$ in ordinary Euclidean coordinates. The edges through zero control all $`h_i-h_0`$. The triangle through the edge maximizing (3) then controls $`\Delta(k)|h_0|`$ by a constant times the square root of the form. This bounds the form below by $`c\Delta(k)^2\|h\|^2`$. At the negative end the diagonal $`1/m`$ and absolute off-diagonal row sum $`1-1/m`$ bound every eigenvalue below by $`-1+2/m`$. This proves (4). The zero mode averages the layers in one step. Trigonometric polynomial density and contraction give convergence of powers on each fixed $`L^2`$ function to its mean. The signs are redrawn, so this holds for the full source as well.

## 3. Recovering a rotation from a short window

First take a reversible candidate at TV error $`e_0`$. Write $`i(x)`$ for its displayed layer and $`W_l(x)`$ for the displayed complex signs. Define

```math
 Z_l(x)=\mathbb E[\overline{\rho_{i(x),i(X_1),l}} W_l(X_1)\mid X_0=x],
 \quad
 p_j(x)=\Pr(i(X_1)=j\mid X_0=x),\quad
 U_l(x)=m\,\mathbb E[1_{\{i(X_1)=0\}}W_l(X_1)\mid X_0=x] .
```

All these functions are bounded by fixed constants, with $`|Z_l|\le\sqrt2`$. In the source $`Z_l=U_l=z_l`$ and $`p_j=1/m`$. In **any** reversible candidate,

```math
 \begin{split}
  |\mathbb E |Z_l|^2-1|+\mathbb E |U_l-Z_l|^2+
                  \sum_j\mathbb E |p_j-1/m|^2 &\le C e_0,
 \\ \mathbb E |Z_l(X_1)-\rho_{i(X_0),i(X_1),l} Z_l(X_0)|^2
                                                    &\le C e_0 . \qquad\text{(5)}
 \end{split}
```

To check the first line, any product of two conditional expectations of functions of the present and next readings can be averaged by putting the first test on the present and **previous** readings. This uses reversibility and conditional independence and takes three readings. In the second line the only new term after expansion is the cross term. Given $`X_0,X_1`$, the prediction at $`X_0`$ can use the previous reading while the prediction at $`X_1`$ uses the following one. The factor $`\rho`$ is observed at the two central positions. Thus it is a bounded four-letter expectation. All the squared discrepancies vanish in the source. This proves (5), with error linear in TV.

At zero error the conditional next layer is uniform and $`Z`$ follows the stated deterministic phase update. In particular the conditional law of $`Z`$ at each layer is the same by the edges from zero, and it is invariant under each $`\theta_j`$. Also $`Z_l=U_l`$ lies in the square with real and imaginary parts in $`[-1,1]`$ since $`p_0=1/m`$. The subgroup of turns generated by the rows is dense by (3). Indeed Haar measure of its closure has zero Fourier coefficients at all nonzero frequencies by translation invariance and (3), so that closure is the full torus. Invariance and the square constraint therefore give $`|Z_l|\le1`$ almost surely, by intersecting a countable dense set of rotated squares. The second moment forces $`|Z_l|=1`$. The invariant law on the torus must be Haar. These identities give the claimed Markov factor. The phase ratio at any finite lag belongs to a finite set, an event of product probability zero. This proves assertion 1.

For use with growing frequencies we need only

```math
  \mathbb E A(Z)^2\to1,\qquad
                    A(z)=\min(1,|z_1|,\ldots,|z_r|).              \qquad\text{(6)}
```

Indeed take any convergent subsequence of the laws of the two adjacent layer and $`Z`$ pairs in their fixed compact range. Equation (5) passes the rotation relation to the limit. The next layer is uniform independently of the current pair in the limit by Cauchy–Schwarz applied to $`p_j-1/m`$. The distance of $`U_l`$ to the square tends to zero in mean square because its two real coordinates have absolute value at most $`m p_0`$. Thus the preceding square and invariance argument applies to the limit. Every limit gives (6). This step requires no rate for approaching the circle.

## 4. A slowly changing test in every candidate

Keep the reversible comparison error $`e_0\le C_0\epsilon`$ with $`C_0`$ fixed. For $`k\ne0`$ use

```math
       f_k(z)= A(z)\prod_l (z_l/|z_l|)^{k_l},
```

set to zero if any coordinate vanishes. Its modulus is at most one. Its Lipschitz constant is at most $`C_r |k|_\infty`$, by subtracting the amplitudes first, then weighting the angular difference by the smaller amplitude. For nonzero $`z,w`$ in one coordinate use
$`\min(|z|,|w|)|z/|z|-w/|w||\le2|z-w|`$.
Write $`f=f_k(Z)`$. From (5),

```math
                 \mathbb E|f(X_1)-f(X_0)|^2
                    \le C(|k|_\infty^2\epsilon+\Delta(k)^2).    \qquad\text{(7)}
```

Moreover if $`b_i=\mathbb E[1_{\{i(X_0)=i\}} f(X_0)]`$, then

```math
                  |b_j-\rho_{ij}^k b_i|\le C |k|_\infty\sqrt\epsilon .
```

In fact replace $`f(X_1)`$ on the edge $`ij`$ by $`\rho_{ij}^k f(X_0)`$ at that mean absolute cost. At the start use $`p_j=1/m+O_2(\sqrt\epsilon)`$ and at the end use the reversed probability $`p_i`$. The original two edge integrals are therefore within that error of $`b_j/m`$ and $`\rho_{ij}^k b_i/m`$. The triangles through zero yield

```math
                    |\mathbb E f|\le
                     C |k|_\infty\sqrt\epsilon/\Delta(k).        \qquad\text{(8)}
```

This prevents a near resonance from giving a nearly constant test.

Choose $`K=\lfloor c_2\epsilon^{-d/(2(r+d))}\rfloor`$. Among the images under $`\Theta`$ of the $`(K+1)^r`$ integer vectors in $`[0,K]^r`$, two fall in the same box of a partition of the $`d`$-torus into $`\lfloor K^{r/d}\rfloor^d`$ equal boxes. Their difference gives $`0<|k|_\infty\le K`$ and $`\Delta(k)\le C K^{-r/d}`$. By (3) and (8), fixing $`c_2>0`$ sufficiently small ensures $`|\mathbb E f|\le1/8`$. By (6) its variance is at least $`7/8`$ eventually. Its energy (7) is $`O(\epsilon^{r/(r+d)})`$.

For every integer $`n\ge1`$ the reversible chain has

```math
            \mathbb E|f(X_n)-f(X_0)|^2
                       \le n\,\mathbb E|f(X_1)-f(X_0)|^2
```

by $`1-x^n\le n(1-x)`$ on $`[-1,1]`$ and self-adjoint spectral calculus. At $`n=\lfloor c_3\epsilon^{-r/(r+d)}\rfloor`$ for small $`c_3>0`$ the real part of the covariance with conjugation is at least $`3/4`$. For a bounded complex test of modulus at most one the absolute covariance is at most $`2d(n)`$. This proves the lower bound for reversible candidates.

### Small entropy production

For a candidate satisfying (2) replace $`P`$ by $`R=(P+P^*)/2`$ with the stationary adjoint. The TV error of the four-letter law for $`R`$ is at most $`5\epsilon/2`$. This uses the [path symmetrization in the resource study, equation (5)](../resource-tradeoffs/PROOF.md#2-what-a-finite-grid-supplies). To verify it in discrete time, the geometric mean of the forward and reversed stationary path measures of three steps has mass at least $`e^{-3\epsilon/2}`$ by Jensen and the relative entropy chain rule. It is dominated by their arithmetic mean and by the path measure of $`R`$, by multiplying the single-step arithmetic-geometric mean bounds on densities relative to $`R`$. The arithmetic mean has observed error at most $`\epsilon`$ by reversal of the target. The common submeasure proves the stated estimate.

At $`n`$ steps the relative entropy of the original path against that of $`R`$ is at most $`n\epsilon/2`$ by convexity and the chain rule. Pinsker bounds their TV distance by $`\sqrt{n\epsilon}/2=o(1)`$ for the chosen $`n`$. Apply the preceding slow test for $`R`$ as a bounded function on the same hidden space. Its mean is unchanged, and its endpoint covariance changes by $`o(1)`$. This proves the lower bound including (2).

## 5. Finite chains with matching mixing time

Take an integer $`N>8`$ and use the uniform phase grid $`(\mathbb Z/N)^r`$, read in turns by dividing by $`N`$. Keep the layers, with uniform next layer, and the original sign emissions. On each edge round each component of $`N a_{ij}`$ independently to one of its two bracketing integers with probabilities giving exactly the unrounded mean. Use opposite shift laws on reversed edges. Add independent noise in grid units in every coordinate with probabilities $`1/4,1/2,1/4`$ on $`-1,0,1`$. All randomizations are fresh. The resulting layer and phase kernel is reversible with respect to the uniform law. Adding the signs and dropping zero stationary mass states preserves reversibility.

Given the layer sequence, couple to the original exact shifts started from the same grid point. The deviations in a lift to real turns through three steps have mean zero and size at most $`6/N`$ per coordinate. The product of the four required emission probabilities is a fixed smooth periodic function with uniformly bounded second derivatives. Taylor expansion and cancellation of the linear term give $`O(N^{-2})`$ error. The grid average with exact shifts already equals the Haar average by the degree bound in Section 2. The fixed finite alphabet gives TV error $`O(N^{-2})`$. Choose $`N=\lceil C\epsilon^{-1/2}\rceil`$ with a sufficiently large fixed $`C`$.

To bound the worst starting error let $`k`$ range over integer representatives of the grid frequencies, $`-N/2\le k_l<N/2`$. Let $`T_N(k)`$ be the layer matrix on mode $`k`$ before redrawing signs. In comparison to $`T(k)`$ its entries have the extra factors of the characteristic functions of the rounding errors and of the added noise. The noise factor is

```math
               \prod_l \cos^2(\pi k_l/N)\le e^{-c |k|_\infty^2/N^2}.
```

The other factors have modulus at most one. Row and column sums of absolute values therefore bound $`\|T_N(k)\|`$ by this same upper bound. Also $`\|T_N(k)-T(k)\|\le C |k|_\infty^2/N^2`$ by centering the perturbations and the real Taylor remainder for the complex exponential. Combine with (4), separating whether $`C |k|_\infty^2/N^2`$ is at most half of the loss in (4) or larger. With a new $`c>0`$ this gives

```math
        \|T_N(k)\|\le\exp\{-c (|k|_\infty^2/N^2+\Delta(k)^2)\},
                           \qquad k\ne0 .                       \qquad\text{(9)}
```

There is no logarithmic loss from summing the modes. Write $`D_N=N^{-r/(r+d)}`$. Send $`k`$ to

```math
        v_k=(k/N,\Theta k-\mathrm{nint}(\Theta k))\in\mathbb R^{r+d},
```

using any nearest integers. For different $`k,k'`$ their distance is at least

```math
 \max\{|k-k'|_\infty/N,\ c_* |k-k'|_\infty^{-r/d}\}
                   \ge c_4 D_N .
```

This includes distance from $`v_0=0`$. Disjoint balls give at most $`C_4(j+1)^{r+d}`$ vectors within distance $`(j+1)c_4 D_N`$ of zero for $`j\ge1`$. Consequently (9) gives

```math
          \sum_{k\ne0}\|T_N(k)\|^{2n}
          \le C_4\sum_{j\ge1}(j+1)^{r+d} e^{-c_5 n D_N^2 j^2}.
```

For any fixed starting layer and grid point the squared $`L^2`$ error of the density relative to stationary uniform mass is bounded by $`m`$ times the left side, by finite Fourier orthogonality. Indeed the initial layer row is a point mass of Euclidean norm one on every frequency, the zero mode is exact after the first step, and converting to a density costs a factor $`m`$ in the squared norm. For $`n=\lceil C_5 D_N^{-2}\rceil`$ with $`C_5`$ sufficiently large, the TV distance is at most $`1/4`$ by Cauchy–Schwarz. Conditional signs are freshly correct after any positive step, so the same bound holds for the full state. This proves the upper half of (1). $`\square`$

## 6. Choosing the angles without assuming an existence theorem

Here is an elementary version of the number-field construction for badly approximable systems. Set $`D=r+d`$ and take the monic polynomial

```math
                    \prod_{j=1}^D (x-6j)-2 .
```

It is irreducible by Eisenstein at two and has $`D`$ real distinct roots. At the two endpoints $`6j\pm1`$ the products before subtracting two have opposite signs and magnitude at least $`5^{D-1}`$. Order the roots increasingly. For the first $`d`$ roots, let $`B`$ be the matrix of powers $`0,\ldots,d-1`$ and $`C`$ that of powers $`d,\ldots,D-1`$, with one root per row. Take $`\Theta=B^{-1}C`$ modulo one. For $`k\ne0`$ choose integers $`p`$ so $`p+B^{-1}C k`$ has maximum norm $`\Delta(k)`$, hence $`|p|_\infty\le C_6 |k|_\infty`$.

The polynomial with successive coefficients $`(p,k)`$ is nonzero of degree less than $`D`$. Its evaluations at the first $`d`$ roots have size $`O(\Delta(k))`$ and the other $`r`$ at most $`O(|k|_\infty)`$. Their product is a nonzero integer, for example by the integral resultant with the monic irreducible polynomial. Thus $`1\le C_7\Delta(k)^d |k|_\infty^r`$, proving (3).

## 7. Relation to earlier arguments

- [Hensley and Su](https://arxiv.org/abs/math/0102206) study walks with several rotations on the circle. [Prescott and Su, Theorem 2 and Definition 4](https://arxiv.org/pdf/math/0309011#page=3) use badly approximable matrices and Fourier frequency separation for torus walks. Their metric is discrepancy. A finitely generated walk from one point on the continuum torus remains singular at every finite time. The upper construction here adds grid noise and controls worst-start total variation on a finite grid. The number-field argument in Section 6 is used only to give explicit input data.
- [The earlier hidden phase](../hidden-mixing/PROOF.md) forces a circle factor from a binary continuous-time record, with finite prediction dimension and very fast visible forgetting. [The quantitative extension](../reciprocal-mixing/QUANTITATIVE.md) gives power bounds with different exponents. Here the alphabet and time experiment change. Reading the layer makes the rotation observable on an edge, and the four positions give its squared prediction error directly.
- [Gilbert's length question](https://doi.org/10.1214/aoms/1177706199) concerns determination of a full output law at given finite dimensions. We impose no upper bound on a competitor's hidden dimension. In particular the elementary finite shift realization in Section 1 shows that the restriction on reversal is essential.
- The results here are the forced factor from a positive four-position distribution, the common lower and upper power for fastest mixing over competing hidden models, and the contrast with the full triple dichotomy.
