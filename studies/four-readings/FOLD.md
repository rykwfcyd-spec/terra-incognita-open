# An explicit binary record that forces an infinite path with a loop

[Overview](README.md) · [Integer certificate](CERTIFICATE.md) · [Finite precision](FOLD-RATE.md)

## 1. A statistic of four consecutive bits

Let $`i`$ be the second bit and $`j`$ the third. Write $`l,b,r`$ for the three signs along the record, in order, with $`+1`$ on a change of color and $`-1`$ on a stay. Set $`\gamma_0=1,\gamma_1=1/2`$, $`\delta=2/25`$. Consider the score
```math
  \mathbb E\left[
     2\delta\,1_{\{i=0\}}(7l-lb)
       -\frac{2lb}{\gamma_i^2}-\frac{2lr}{\gamma_i\gamma_j}
           \right].                                               \qquad\text{(1)}
```
Maximize over all stationary reversible Markov chains on standard Borel spaces displaying one bit as a function of the state.

**Theorem (with a finite arithmetic certificate).** The maximum $`M`$ is in the interval of radius $`10^{-25}`$ around the integer called score in [fold.json](fold.json) divided by $`2^{208}`$. Numerically $`M`$ is about $`0.05483689618275608`$. There is a unique maximizing four-bit law. In every realization achieving the maximum, the state determines the position on the **same** semi-infinite nearest-neighbor path, with a loop at its first vertex. Conditional even on the full state, the next position has the transition probabilities of that path. The current bit is determined by position. The path itself realizes the maximum with finite stationary Shannon entropy.

Thus four-bit probabilities determine an infinite hidden factor and the **entire observed process** for this example, without an upper bound on the number of states. Every four-bit word is positive. For example
```math
 0.026598771170\ \le\Pr(0000)\le\ 0.026598771171 .
```
[The offline check](check.py) gives enclosures of width $`10^{-12}`$ for all sixteen probabilities. Use the defining path or the unique maximizer for exact data. The rounded numbers alone do not specify them.

At tolerance $`\epsilon`$, the minimum state count and the fastest possible worst-start mixing time both have order $`\log(1/\epsilon)`$, achieved together. This holds even if the tolerance is allowed only in the reversal relative entropy with the observed law held exact. See [the quantitative proof](FOLD-RATE.md). The fixed value $`2/25`$ here is established separately. It is not inferred from a theorem for all sufficiently small parameters.

[The horizon theorem](HORIZON.md) gives the sharp worst possible error for all longer word lengths at these same budgets. The lower bound uses an [observable test](DETECTION.md#3-interchanging-distant-edges) even when the hidden states cannot be seen.

## 2. Turning the score into an edge reward

At a vertex of color $`i`$ let $`u=(2x-1)/\gamma_i`$, where $`x`$ is the conditional probability of changing color at the next step. Write $`v`$ for the next prediction. Conditional independence and reversal give
```math
                  (1)=2\delta\,\mathbb E[1_{\{i=0\}}(7u-u^2)]
                                       -\mathbb E(u+v)^2 .
```
This is the score of [the qualitative proof](INFINITE.md#1-result-and-a-short-observable-criterion). We give a direct bound that works without any ordering assumption on the competitor.

Call the four directed roles, in cyclic order, $`(0,C),(1,S),(1,C),(0,S)`$, where $`C`$ means change and $`S`$ means stay on the outgoing edge. Index them by $`j=0,1,2,3`$ modulo four, now using $`j`$ as role index. The other role at the same color is $`\bar j=3-j`$. Put $`g=(1,1/2,1/2,1)`$ and use $`z=-u`$ for a change role and $`z=u`$ for a stay role. The probability of the indicated kind at the vertex is $`(1-g_j z)/2`$. Its ratio to the other kind is
```math
                   r_j(z)=\frac{1-g_j z}{1+g_j z}.
```
At the other end of this edge use the coordinate $`y`$ for the role $`k=j+1`$ that would continue by the other kind. Thus the actual reverse edge has role $`\bar k`$ and coordinate $`-y`$.

Use four functions in cyclic order
```math
     h(z)=\frac1{z^2+2}
       \left(2z(z-2)^2,\ -2z(z^2-4),
                   \ 2z(z+2)^2,\ -4z(z^2+5)\right).
```
The symmetric reward
```math
              R_j(z,y)=-(z-y)^2+\delta(h_j(y)-h_j(z))             \qquad\text{(2)}
```
has mean (1). This follows from [the cancellation identities](INFINITE.md#2-a-cancellation-that-changes-direction) or by averaging the endpoint terms over each vertex's two kinds. Reversal keeps the reward, since $`h_{\bar k}(-z)=-h_j(z)`$.

## 3. Choosing an outward role at each vertex

Use the thresholds and upper endpoints
```math
  a=(-0.22,-0.065,0.065,0.22),\qquad
  b=(0.7645,0.7422,0.7565,1).
```
All terminating decimals used as bounds define rationals. Assign each vertex the role $`j`$ for which $`z\ge a_j`$. Its opposite role has coordinate $`-z`$, and $`a_{\bar j}=-a_j`$. At equality choose either, consistently. Call the assigned role outward, the other inward. The inward probability is bounded below by a positive constant.

We need a function $`\Phi_j`$ on each $`[a_j,1/g_j]`$. Here is what the [certificate](CERTIFICATE.md) gives. On the core interval $`I_j=[a_j,b_j]`$ the functions solve, with $`k=j+1`$,
```math
 \begin{split}
 (1+g_j z)\Phi_j(z)
  &= p_j z^2+q_j z+(1-g_j z)
          \left(M+\min_{y\in I_k}\{\Phi_k(y)-2zy\}\right),
   \\ p&=(54,50,50,54)/25,\qquad q=(28,0,0,-28)/25.                \qquad\text{(3)}
 \end{split}
```
The unique minimizing point $`T_j(z)`$ is strictly inside $`I_k`$, at distance at least $`0.00009`$ from its ends. It solves $`\Phi_k'(T_j(z))=2z`$. Each function on the core has a Lipschitz derivative, with second derivative between $`1.39`$ and $`4.01`$ almost everywhere. Thus
```math
           0.49|z-z'|\le |T_j(z)-T_j(z')|\le1.44|z-z'|,
```
and each $`T_j`$ is strictly increasing. There are explicit weights $`0.17<\omega_j(z)<1.6`$ for which
```math
                   r_j(z)\omega_k(T_j(z))\le0.99\,\omega_j(z).   \qquad\text{(4)}
```
Beyond $`b_j`$ extend using the same value and derivative with constant second derivative $`1.4,1.6,1.8`$ for $`j=0,1,2`$ respectively. There is no extension for $`j=3`$. In (3) the minimum can then be taken over the full extended interval. For $`z>b_j`$ the left side is strictly **smaller** than the right side.

Put
```math
 W_j(z)=z^2-\delta h_{j-1}(z)-\Phi_j(z),\qquad
 \Psi_j(z)=W_j(z)/r_j(z)+z^2+\delta h_j(z)+M .
```
Use $`\Psi_j`$ only for positive outward probability. The coefficients $`p,q`$ in (3) result from expanding
```math
    2z^2+\delta[(1-g_jz)h_j(z)-(1+g_jz)h_{j-1}(z)] .
```
Thus (3) and the extension give
```math
           \Psi_j(z)\ \ge\ \sup_{y\ge a_k}(2zy-\Phi_k(y)),       \qquad\text{(5)}
```
with the upper end $`1/g_k`$ understood. Equality holds on the core for positive outward probability. At $`z=1/g_j`$ we have $`W_j(z)\ge0`$, with strict inequality if $`b_j<1/g_j`$.

## 4. Joining the two sides

At an assigned vertex $`(j,z)`$ give its **outward** half-edge charge $`W_j(z)/r_j(z)`$ and its **inward** half-edge charge $`-W_j(z)`$. If the outward probability is zero use any finite charge there. The conditional mean charge of a half-edge at this vertex is zero, except possibly at zero outward probability, where it is nonpositive. Charges are integrable in the stationary flow since the outward probability divided by $`r_j`$ equals the inward probability and $`W_j`$ is bounded.

For every used edge the sum of its two charges is at least its reward minus $`M`$. There are three cases.

- **Outward to inward.** With $`z,y`$ the respective assigned coordinates the difference of the two sides is $`\Psi_j(z)+\Phi_k(y)-2zy`$. It is nonnegative by (5), and equality requires $`z\in I_j`$, $`y=T_j(z)`$. This includes the reverse orientation of the same edge.
- **Two outward ends.** With the reverse coordinate $`t=-y\ge a_{\bar k}`$, the difference is $`\Psi_j(z)+\Psi_{\bar k}(t)+2zt-M`$. Replacing the two $`\Psi`$ by the lower bounds in (5) gives a function nondecreasing in both arguments. In fact its slopes in $`z`$ are at least $`2(a_k+t)\ge0`$, and similarly for $`t`$. At the two lower endpoints it is strictly positive by [the join calculation](CERTIFICATE.md#6-the-two-outward-ends-and-the-two-inward-ends).
- **Two inward ends.** Write $`t=-z\ge a_{\bar j}`$ and $`y\ge a_k`$ for the assigned coordinates. The difference is
```math
                    M+\Phi_{\bar j}(t)+\Phi_k(y)+2ty.             \qquad\text{(6)}
```
  The same certificate makes this nonnegative. Its only zero occurs for $`j=1`$ and $`t=y=u_*`$, where $`0.0747<u_*<0.0748`$ and $`\Phi_2'(u_*)+2u_*=0`$. The minimum is quadratic in the two variables there.

Averaging gives the desired upper bound $`M`$ on (1). Equality requires equality on almost every individual edge and in the conditional mean charge at almost every vertex.

## 5. Attainment and rigidity

Begin with $`(j_0,z_0)=(2,u_*)`$. Iterate
```math
  j_{n+1}=j_n+1\bmod4,\qquad z_{n+1}=T_{j_n}(z_n),\qquad
  w_n=w_{n-1}r_{j_n}(z_n),\qquad w_{-1}=1.                       \qquad\text{(7)}
```
Use a path with vertices $`n=0,1,\ldots`$. The stationary mass at $`n`$ is proportional to $`w_{n-1}+w_n`$. Move outward with probability $`w_n/(w_{n-1}+w_n)`$ and inward otherwise, staying put for an inward move at zero. This is a reversible transition since the common weight on the two directions of edge $`n,n+1`$ is $`w_n`$. The loop has weight $`w_{-1}`$. By (4),
```math
             w_{i+l}\le 10(0.99)^l w_i \qquad (i\ge-1,\ l\ge0).
```
Thus the weights are summable and the vertex distribution has finite entropy. Display color one on roles 1 and 2, color zero on 0 and 3. Consecutive roles give exactly the prescribed outward kinds. The inward kind at zero is a stay. Thus the scaled predictions give exactly the coordinates (7). Every used edge has equality in Section 4, including the loop by (6), so the score is $`M`$.

The four strides of this path are strictly increasing. Indeed $`T_1(a_1)>0.08>u_*`$ by the certificate, so $`z_4>z_0`$. Apply the strict monotonicity in turn. The assigned roles are interior to their threshold ranges throughout. Hence the projected colored predictions at distinct positions are distinct. In particular no truncation is an exact path.

Conversely consider any maximizer. Project the stationary mass of **inward** half-edges to $`(j,z)`$ to get a finite measure $`\lambda`$. It is equivalent to the vertex measure by the uniform positive inward probability. No mass is off the core. At a point beyond $`b_j`$ a positive outward probability would violate equality in (5), and a zero outward probability would have a strictly negative mean charge. Let $`T(j,z)=(j+1,T_j(z))`$ and $`r(j,z)=r_j(z)`$. The three cases in Section 4 and edge symmetry give
```math
             \lambda=c\,\delta_{(2,u_*)}+T_*(r\lambda) ,          \qquad\text{(8)}
```
where $`c`$ is the total stationary oriented mass of edges with two inward ends. Indeed every other inward end receives an outward transition under the prescribed map. The star means pushforward. By (4) the positive operator on the right applied to any finite positive measure reduces its integral of $`\omega`$ by a factor at most $`0.99`$. Iterating (8) leaves exactly the weighted orbit (7) with $`c>0`$, and normalization fixes $`c`$. This excludes unobserved components supported only at limiting values, even on a nonatomic state space.

On that orbit the only possible outward neighbor of each position is its successor, the inward neighbor is its predecessor, and only at zero can the inward neighbor be zero. This follows from distinctness and the edge equalities. The conditional probabilities given the full state are already specified by $`x`$. Thus the recovered position is a Markov factor in the stated sense. The observed process is unique, and no finite reversible model attains (1). $`\square`$

## 6. Reproduction and relation to earlier work

From the repository root run

    python -B studies/four-readings/check.py

The proof uses only the stated fixed-point inequalities and this check, described in [CERTIFICATE.md](CERTIFICATE.md). The optional [search program](fold_search.py) explains how the input was obtained. Its stopping condition, precision and choice of a stationary point are not assumptions in the certificate. The two central joins first compared numerically had scores differing by only about $`1.2\cdot10^{-12}`$. Merely optimizing two long paths would have left all other competitors unexamined.

The proof uses a potential on each of two incident edge kinds. Averaging its charge is a dual bound on stationary edge measures. Equations (3)–(5) are a one-dimensional dynamic programming construction of those potentials. The additional claim is the specific saturating binary law, the exact classification of all equality cases and the logarithmic mixing and state count in [the next proof](FOLD-RATE.md). Compare [Gilbert's length question](https://doi.org/10.1214/aoms/1177706199) for finite competing dimensions and [the countable explanation theorem](COUNTABLE.md) for the larger binary class.
