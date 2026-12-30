# Three colors suffice to force an angle

[Overview](README.md) · [Three readings](TRIPLES.md) · [Twelve-symbol example](PROOF.md)

## 1. A rational four-letter law

**Theorem.** There is a distribution of four consecutive readings on three colors with all 81 probabilities positive rational numbers such that

- it has a mixing stationary reversible realization,
- in every stationary reversible realization the state determines the color and a uniform angle, with the same joint transition rule even conditional on the full state,
- therefore it determines the entire observed process within this class, and no countable equilibrium chain can supply the four readings.

Three readings cannot do this with any finite alphabet by [the finite triple theorem](TRIPLES.md). As throughout, equilibrium means that the hidden stationary edge is symmetric, with the reading a function of the present state.

The word law can be given entirely in integers. Write the colors as $`0,1,2`$ modulo three. For a specified four-word, take the three consecutive differences $`a,b,c`$ modulo three, represented in $`\{-1,0,1\}`$. In lexicographic order of $`(a,b,c)`$, starting at $`(-1,-1,-1)`$, take the corresponding number in this list, and divide by $`829440`$:

```math
\begin{split}
 &19823,\ 7622,\ 20975,\ 6470,\ 4160,\ 6650,\ 21875,\ 6650,\ 20975,
 \\ &7622,\ 3008,\ 6650,\ 4160,\ 3200,\ 4160,\ 6650,\ 3008,\ 7622,
 \\ &20975,\ 6650,\ 21875,\ 6650,\ 4160,\ 6470,\ 20975,\ 7622,\ 19823 .
\end{split}                                                     \qquad\text{(1)}
```

This is the probability of the specified word including its first color. Each number is used three times. We give the generating formula below. No infinite-precision input is needed for the obstruction.

## 2. Three directions

Start at an independent uniform color $`i`$ and uniform unit complex number $`z=x+\mathrm i y`$. Define

```math
     R=\frac{7-24\mathrm i}{25},\qquad
     p_0(z)=\frac{1+x}{6},\qquad
     p_a(z)=\frac{20-4x-3ay}{48}\quad (a=\pm1).
```

Draw $`a`$ with these probabilities and move to $`(i+a,R^a z)`$. Only the color is observed. The three probabilities sum to one. The two moving probabilities are at least $`15/48`$ and the holding probability vanishes at just one point. Each word at each length has positive probability because it excludes at most finitely many starting phases.

Multiplication by $`R`$ sends the vector $`(4,3)`$ to $`(4,-3)`$. Hence

```math
                      p_+(z)=p_-(Rz)                              \qquad\text{(2)}
```

on the entire plane. The forward map preserves the initial product measure and (2) proves detailed balance. No positive power of $`R`$ is one. Otherwise $`R+R^{-1}=14/25`$ would be a rational algebraic integer, hence an integer. In particular the threefold forward move rotates each color by an irrational turn.

Here and below mixing refers to vanishing correlations of any pair of fixed square-integrable functions as the separation grows. A function fixed by the transition operator must be equal across almost every edge by the form of $`I-P`$. It is constant on each color by invariance under $`R^3`$ and the Fourier series on a circle, and constant across colors by the forward move. An eigenfunction at $`-1`$ would have opposite values along each edge by the form of $`I+P`$ and hence would vanish by the positive holding probability almost everywhere. For a self-adjoint contraction these two facts imply mixing by the spectral theorem and dominated convergence. No uniform spectral gap is used.

To reproduce (1), write $`p_j(u)=d_j+v_j\cdot u`$ in real coordinates. For the three prescribed differences use $`v=v_a`$, $`w=R^{-a}v_b`$, $`t=R^{-a-b}v_c`$. The probability is

```math
       \frac13\left(d_a d_b d_c+
               \frac{d_a w\cdot t+d_b v\cdot t+d_c v\cdot w}{2}
             \right).                                           \qquad\text{(3)}
```

Indeed the initial phase has mean zero, second moment matrix $`I/2`$ and zero cubic moments. This is a direct rational formula for each entry. In fact every longer word probability is rational too, by taking the constant Laurent coefficient in the product of the conditional probabilities along its prescribed moves, with $`x=(z+z^{-1})/2`$, $`y=(z-z^{-1})/(2\mathrm i)`$.

## 3. Recovering the rotation without extra signs

In a competing equilibrium chain let $`A_t`$ denote the next color minus the current color at step $`t`$ in the above representatives. Use

```math
 g(a)=6\,1_{\{a=0\}}-1+8\mathrm i(1_{\{a=-1\}}-1_{\{a=1\}}),
 \qquad Z_t=\mathbb E[g(A_t)\mid X_t],
```

where $`X_t`$ is the full hidden state. This inverts the three probabilities exactly. The conditional probabilities of the three differences are $`p_a(Z_t)`$ for every competitor. The recovered coordinate need only lie in the triangle where these probabilities are nonnegative. In the constructed chain $`Z_t=z_t`$.

Given $`X_t`$, the previous difference read **backwards** supplies an independent second estimate with the same mean. Thus the law of three readings gives $`\mathbb E|Z_t|^2`$ by taking the product of the estimates with one conjugated. Similarly the four readings give the identity

```math
\begin{split}
 \mathbb E|Z_{t+1}-R^{A_t} Z_t|^2
    =2\mathbb E|Z_t|^2
       -2\mathrm{Re}\mathbb E
              [\overline{g(A_{t+1})}\,R^{A_t}g(-A_{t-1})].
\end{split}                                                      \qquad\text{(4)}
```

Condition on the central edge to justify the product. Equation (1) now forces

```math
      \mathbb E Z_t=0,\qquad \mathbb E|Z_t|^2=1,\qquad
                           Z_{t+1}=R^{A_t} Z_t\quad\text{a.s.}   \qquad\text{(5)}
```

This already fixes the conditional transition from the full state to the next pair of color and prediction. It remains to identify the stationary distribution of the prediction. It is important that a possible missing direction at the boundary of the triangle be taken into account.

## 4. The isolated point outside the circle

On projected states $`(i,z)`$ write $`T(i,z)=(i+1,Rz)`$. The support of the stationary law lies in the triangle

```math
                    -1\le x\le5,\qquad 3|y|\le20-4x .
```

At any support point with positive forward probability its forward image is in the support, and likewise for a positive backward probability. This follows by continuity and stationarity.

First take $`|z|<4`$. Both moving probabilities are strictly positive throughout this range. On it the stationary law $`\mu`$ of the pair is invariant under $`T`$. Indeed symmetry gives $`T_*(p_+\mu)=p_-\mu`$ here, and (2) allows cancellation. Thus at each color the restriction is invariant under $`R^3`$. Rotation invariance follows by density, or by Fourier expansion conditional on the radius. In particular no radius greater than one can occur in this part, by $`x\ge-1`$. The mean vector of this part is zero.

Now take $`|z|\ge4`$. Except at $`z=5`$ at least one permitted move has

```math
                           x'=(7x-24|y|)/25 .                    \qquad\text{(6)}
```

Use the backward move if $`y\ge0`$ and the forward move otherwise. The chosen numerator of the probability is $`20-4x+3|y|`$, which is positive except at the specified point. If $`-1\le x\le1`$, then $`|y|\ge\sqrt{15}`$, so (6) violates the triangle. If $`x>1`$, two such moves suffice to bring $`x`$ below one since $`5(7/25)^2<1`$. These moves preserve the radius and cannot reach the exceptional point. Consequently the only possible support in this range is $`z=5`$, where the chain holds forever. Its mass must be zero by the first moment in (5) and the zero mean of the inner part.

We have proved $`|Z_t|\le1`$. The second moment in (5) forces equality. Invariance under $`R^3`$ and $`T`$ now gives the uniform product measure including equal color masses. The factor and uniqueness statements follow. $`\square`$

## 5. Scope

This construction replaces the independent sign readings of [the higher-dimensional example](PROOF.md#2-the-four-letter-distribution) by the observed direction itself. All three outcomes are used to recover the two coordinates. The isolated absorbing prediction illustrates why the second moment and step identity alone would not be enough.

Random motion by the two directions of an irrational rotation with probabilities depending on position is a studied process. Compare [Czudek and Dolgopyat, Section 1](https://www.math.umd.edu/~dolgop/RateOfMixingQPEn.pdf#page=1) on processes viewed from a moving particle and rates for smooth tests. We use the elementary reversible case with holding and a color coordinate. The result here is a short rational observation law that forces this motion in every equilibrium explanation.

Without equilibrium the four-word law has a finite realization by keeping the last three letters and sampling the next one conditionally.
