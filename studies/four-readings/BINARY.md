# Binary readings can require an arbitrarily large finite equilibrium machine

[Overview](README.md) · [A failed infinite candidate](EDGE.md)

## 1. A uniformly positive family

For each integer $`N\ge2`$ there is a stationary binary four-reading law $`p_N`$ with **all sixteen probabilities bounded below by one positive constant independent of $`N`$**, having these properties.

- Every reversible realization contains a particular $`(2N+1)`$-state Markov chain as a factor. That chain is itself a realization, giving the exact minimum state count.
- The fastest equilibrium mixing time for exact agreement has order $`N^2`$.
- The laws converge to one admitting a finite reversible realization of bounded size.

Thus a binary alphabet suffices for an unbounded state requirement already at length four. This differs from the question whether a **single** binary law requires infinitely many states. [The twelve-symbol construction](PROOF.md) does give a single such law on a larger alphabet.

Let
```math
       h=1/(2N),\qquad A=Nh=1/2,\qquad B=(N+1)h .
```
Use states $`(0,k)`$ for $`0\le k\le N`$ and $`(1,k)`$ for $`1\le k\le N`$, displaying the first coordinate. Put $`x=kh`$. With probability $`x`$ change color and keep $`k`$. Otherwise keep color and reflect $`k`$ to $`N-k`$ in color zero or $`N+1-k`$ in color one. Give the states masses proportional to $`1/(1-kh)`$. Then a reflection has constant stationary edge weight and the color changes balance, so the chain is reversible. Define $`p_N`$ by its four successive displays at stationarity.

To see uniform positivity specify the two middle colors. For $`k`$ near $`N/2`$ there are a positive fraction of all indices with $`k`$ and each required reflection index in $`[N/4,3N/4]`$ for all large $`N`$. The initial mass of this set for the first middle color is bounded below. At both middle states each choice of outer color has conditional probability bounded below, by reversal. The prescribed middle step also has probability bounded below. For the finitely many smaller $`N`$, take $`k=1`$, for which both reflections are positive indices and all required probabilities are positive. This proves the claim.

## 2. What the four positions certify

In any stationary reversible candidate write $`x`$ for the conditional probability that the next color differs from the present color, and $`y`$ for the corresponding value at the next state. Denote the two colors by $`i,j`$. Put $`A_0=A,A_1=B`$. Consider the nonnegative number
```math
        \mathbb E\left[
        1_{\{i=j\}}(x+y-A_i)^2+1_{\{i\ne j\}}(x-y)^2
        \right].                                                 \qquad\text{(1)}
```
It is a **linear statistic of the distribution at four positions**. More explicitly the terms $`x^2+y^2`$ have total expectation twice the chance of two successive color changes by conditional independence and reversal. For any multiplier depending on $`i,j`$, the integral of $`xy`$ equals the same weighted probability of changes on both outer edges of the four readings. Single powers use just the corresponding outer edge. All other terms are visible on the middle edge.

In the constructed law (1) is zero, so in every exact realization a change keeps $`x`$ and a stay reflects it about $`A_i/2`$. Thus $`(i,x)`$ is itself a Markov factor, with probabilities $`x,1-x`$. Work on a set of full stationary measure where these relations continue along all finite paths of positive conditional probability. This can be done by stationarity and countably many path lengths.

At $`x=1`$ there could at first be a separate alternating component. At $`x=0`$ in color one, reflection to $`B<1`$ followed by a color change would permit a reflection to $`A-B<0`$. Hence that state is impossible. Every $`0<x<1`$ can be visited in both colors. It must therefore satisfy $`x\le A`$, and in color one a reflection followed by a change and a reflection gives $`x-h`$. The intermediate value $`B-x`$ belongs to $`[h,B)`$ so each required step has positive probability. Iterating this subtraction forces $`x`$ to be a multiple of $`h`$. The case $`x=0`$ in color zero is allowed.

The resulting finite chain on $`x<1`$ is connected. Every positive index permits a path down by one, and each edge is reversible. It has a unique stationary law, the one in Section 1. The alternating component would have mean change probability one, strictly larger than the constructed mean, already fixed by two readings. Its mass must be zero. This proves the factor statement.

## 3. The fastest exact mixing

The undirected graph after deleting loops is a path. Color zero at index zero is an endpoint. All other states have one color-change edge and a reflection edge, except at the unique fixed point of a reflection, which has a loop at the other endpoint. The two reflection constants in index units are consecutive integers, so just one is even. Connectivity was proved above. The loop also proves aperiodicity.

Every hidden competitor mixes no faster than this path by projection. For a lower bound test $`x`$ through a function invariant under reflection about $`A/2`$, for instance $`f=(x-A/2)^2`$. Its variance stays bounded below by the explicit stationary weights, and across every edge it changes by $`O(1/N)`$. The second eigenvalue is at least $`1-C/N^2`$ by the Rayleigh quotient. Testing a mean-zero eigenfunction normalized to sup norm one from a point attaining that norm proves the lower bound on TV mixing time.

For the reverse estimate, order the path from index zero to the loop. Write $`\pi`$ for the normalized weights and $`c_j`$ for the stationary edge weight between path positions $`j`$ and $`j+1`$, starting at position zero. The successive color-change indices in path order are
```math
                           N,1,N-1,2,N-2,3,\ldots
```
stopping after $`N`$ such edges. Even near the start the small conductances occur on the low-index side of this list. We obtain
```math
  \sum_{j=0}^{2N-1}\frac{\pi([0,j])}{c_j}\le C N^2.              \qquad\text{(2)}
```
Indeed reflection edges have conductance comparable to $`1/N`$. A change edge at its $`l`$-th occurrence has $`k=l/2`$ for even $`l`$ and $`k=N-(l-1)/2`$ for odd $`l`$. Thus $`c_j\ge c(l/N^2)`$ and $`\pi([0,j])\le C l/N`$. Each summand is $`O(N)`$. The loop conductance is comparable to $`1/N`$.

Here is a direct estimate avoiding a minimum-mass logarithm. For an orthonormal eigenbasis $`f_a`$ of the transition on $`L^2(\pi)`$ with eigenvalues $`\lambda_a`$, (2) and summation of differences from the loop endpoint $`z`$ give
```math
         \sum_{\lambda_a\ne1}\frac1{1-\lambda_a}\le C N^2,\qquad
         \sum_a\frac1{1+\lambda_a}\le C N^2.                     \qquad\text{(3)}
```
For the first bound use the energy $`\sum c_j(f(j+1)-f(j))^2`$. On the mean-zero subspace evaluation at $`i`$ minus evaluation at $`z`$ has squared dual norm at most $`\sum_{j\ge i}1/c_j`$ by Cauchy–Schwarz. Expand that norm in the eigenbasis and average over $`i\sim\pi`$. The numerator for each nonconstant normalized eigenfunction averages to $`1+f_a(z)^2`$. For the second bound change the sign of the test at alternate vertices. The energy of $`I+P`$ becomes the difference energy plus $`2c_{\rm loop} f(z)^2`$. Evaluation at $`i`$ has squared dual norm at most $`\sum_{j\ge i}1/c_j+1/(2c_{\rm loop})`$. This time the numerator averages to one.

In particular the squared $`L^2(\pi)`$ error from the loop endpoint after $`n`$ steps is $`\sum_{\lambda_a\ne1}|\lambda_a|^{2n} f_a(z)^2\le C N^2/n`$. For positive eigenvalues use the strengthened first bound with its numerator above. For negative ones use the second dual norm at the loop endpoint, without averaging, and $`|\lambda|^{2n}\le C/(n(1-|\lambda|))`$. Thus the error in TV from the loop is small after $`C_1 N^2`$ steps. From any starting point the mean time to hit the loop endpoint is at most (2), by summing the first-step equations for the hitting times over each prefix with weights $`\pi`$. Each successive drop is exactly $`\pi([0,j])/c_j`$. Markov's inequality followed by the strong Markov property proves the uniform upper bound.

## 4. A finite limit

As $`N\to\infty`$, the four-reading law converges by Riemann sums. The limiting stationary measure has equal colors and density proportional to $`1/(1-x)`$ on $`[0,A]`$ in each color. The transition changes color at fixed $`x`$ with probability $`x`$ and otherwise reflects to $`A-x`$ at fixed color. Each finite word probability is an integral of a bounded continuous function of the initial coordinate and the two reflection constants, by listing the finitely many moves.

In this limit a trajectory stays on the at most four states given by the two colors and the two values $`x,A-x`$. Split the limiting stationary law into the corresponding reversible laws on these orbits with the same relative weights $`1/(1-x)`$ at each value. The family of four-word distributions on these orbits is a compact continuous image of $`[0,A/2]`$, including the endpoints by the same formula with repeated values combined. Carathéodory's theorem gives the limit as a mixture of at most sixteen such laws. At most 64 states suffice. The limit of the data therefore loses the arbitrarily large exact state requirement. $`\square`$

[Gilbert's finite-dimensional identifiability problem](https://doi.org/10.1214/aoms/1177706199) asks about extending agreement for two given size limits. Here we prescribe only four binary positions and bound the size of every reversible explanation from below. The mechanism uses [the same four-position square](PROOF.md#3-recovering-a-rotation-from-a-short-window) with a scalar prediction. It needs no vanishing word probabilities.
