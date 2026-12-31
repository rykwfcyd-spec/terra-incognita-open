# A stricter error bound when independent observations have a common continuation

[Clock experiment](JOINT.md) · [Loss of information](DISSIPATION.md) · [Persistence of a decision](RECIPROCITY.md)

## 1. The restriction on the transition law

Consider a reversible finite clock read in full at both times, with at most $`M`$ states. The upper lag is one, the lower lag is fixed in $`(0,1)`$ and $`K=\log M`$. Write $`P_s`$ for the transition probabilities. Suppose for each state $`x`$ and $`0\lt s\le 1/2`$ there exist random variables $`Y_1,Y_2,W`$ such that

- $`Y_1,Y_2`$ are independent with law $`P_s(x,\cdot)`$,
- the conditional law of $`W`$ given $`Y_i`$ is $`P_s(Y_i,\cdot)`$ for each $`i=1,2`$.

For example, the condition holds for random walks with independent increments on finite abelian groups. More generally suppose $`P_s`$ acts by a random permutation whose distribution on a group of permutations is invariant under conjugation. Use a right action and independent permutations $`U,V`$ of this law. Set
```math
Y_1=xU,\quad Y_2=xUVU^{-1},\quad W=xUV .
```
The permutation $`UVU^{-1}`$ is independent of $`U`$ with the original law, so $`W=Y_2U`$ has the second required conditional law as well. Products of clocks with the stated condition inherit it by independent coupling in each coordinate.

For worst mean squared error $`R`$, as $`M\to\infty`$,
```math
\liminf KR\ge
             \left(\frac{\sqrt{51/10}}2+\frac{\sqrt2}4+
                         \frac{\sqrt{3/2}}8+\frac18\right)^2
             =3.10043593\ldots .                                    \qquad\text{(1)}
```
The unrestricted reversible bound has constant 2. For an upper lag $`B`$ the left side of (1) is divided by $`B^2`$.

There is also a strict loss at **every** finite positive limit $`K/n\to c`$ when $`n`$ bounds the stationary jump rate. Put
```math
F(v)=2\sqrt v\,\mathrm{atanh}\sqrt v,\qquad
 D(v)=v-\frac{v}{2-v}.
```
Let $`y_c`$ be the largest $`v\in[0,1)`$ satisfying
```math
F(v)+\frac{2}{27}D(v)^2\le c .
```
Then
```math
\liminf nR\ge 1/y_c>1/F^{-1}(c).                         \qquad\text{(2)}
```
Here $`F^{-1}(c)`$ is the square of $`u(c)`$ in the joint clock bound.

## 2. Two predictions of the same sign

[Johnson and Barron, p. 392](https://www.stat.yale.edu/~arb4/publications_files/fisher%20information%20inequality%20and%20central%20limit%20theorem.pdf#page=2) express the score of a sum by conditional projection. Here the common unknown is a binary choice of starting state. Conditioning on that choice separates the two independent randomizations.

Fix two distinct starting states joined by a positive rate. Choose either as the start with equal probability, encoding the choice by $`L=1,-1`$. For an observation at time $`s`$ let $`Z_s`$ be the conditional mean of $`L`$ and write $`v_s=\mathbb E Z_s^2`$. Its conditional means given $`L`$ are $`Lv_s`$, since $`\mathbb E Z_s=0`$ and $`\mathbb E LZ_s=v_s`$.

Apply the coupling at the chosen start and let $`Z_s^{(i)}`$ be the prediction from $`Y_i`$. Given $`L`$ these two predictions are independent. Each has conditional mean $`Z_{2s}`$ given $`W`$, by the two conditional transition laws. Projection of their average gives
```math
v_{2s}\le (v_s+v_s^2)/2.
```
One can keep the component along $`L`$ to get more. Write $`v=v_s`$ and $`w=v_{2s}`$. The variable
```math
T=(Z_s^{(1)}+Z_s^{(2)})/2-vL
```
is orthogonal to $`L`$, has squared norm $`v(1-v)/2`$ and has inner product $`w(1-v)`$ with $`Z_{2s}-wL`$. The latter has squared norm $`w(1-w)`$. Cauchy–Schwarz, including the trivial cases $`w=0`$ and $`v=1`$, yields
```math
v_{2s}\le h(v_s),\qquad h(v)=\frac{v}{2-v}.       \qquad\text{(3)}
```
In particular the odds $`(1-v_s)/v_s`$ at least double. The calculation holds for each pair of starting states for which both couplings exist.

## 3. Averaging over jumps and times

Write $`n_*`$ for the actual stationary jump rate, bounded by $`n`$. Sample a directed edge $`e=(x,y)`$ with probability $`\pi_x k_{xy}/n`$ and use a dummy observation with zero prediction for the unused probability $`1-n_*/n`$. At a real edge, start from either end as above. Write $`v_e(s)`$ for the corresponding squared norm and $`Y(s)=\mathbb E_e v_e(s)`$.

Take an estimator $`g`$ clipped to the lag interval with mean $`m(t)`$. By [the three derivative identities](DISSIPATION.md#2-a-lower-bound-at-any-rate), for a fixed lag $`t`$ and $`0\lt s\lt t`$,
```math
-H'(s)=n\mathbb E F(Z_s^2),\qquad
           |m'(t)|^2\le nY(s)\, V'(s).                             \qquad\text{(4)}
```
Here $`H(s)`$ is the mutual information between the initial and current states, and $`V(s)`$ is the second moment of the prediction of $`g`$ from these two states, with the terminal time fixed at $`t`$. Indeed reversibility makes the conditional initial laws at $`x,y`$ the two rows of $`P_s`$. The ratio of their difference to their sum is $`Z_s`$. The log of the density ratio is $`2\mathrm{atanh} Z_s`$. These give the first equality in (4), with both directions contributing to the edge weight. Cauchy–Schwarz against the sum of the two rows gives the second inequality. Therefore
```math
K\ge n\int_0^t\mathbb E F(Z_s^2)\,ds,\qquad
      R\ge\frac{|m'(t)|^2}n\int_0^t\frac{ds}{Y(s)}.                 \qquad\text{(5)}
```
In the second bound use $`V(t)-V(0)=\mathbb E\mathrm{Var}(g\mid X_0)\le R`$. Along sequences of bounded $`KR`$ one can choose $`t\to1`$ with $`m'(t)\ge1-o(1)`$ by comparing the means at $`1-K^{-1/4}`$ and 1. It suffices to treat those sequences in both (1) and (2).

For (2) include a uniform time on $`(0,t)`$ in the expectation, and put $`y=\mathbb E v_e(s)`$. The series $`F(v)=2\sum_{i\ge0}v^{i+1}/(2i+1)`$ gives
```math
\frac{K}{nt}\ge F(y)+\frac23\mathbb E (v_e(s)-y)^2 .
```
On the first half of the interval, (3) and $`0\le h'\le2`$ give
```math
D(y)\le 2(v_e(s)-y)_++(y-v_e(2s))_+.
```
Average over this half and the edge. The first term contributes at most $`2\sqrt{2\mathbb E (v_e(s)-y)_+^2}`$ in terms of the full interval, the other at most $`\sqrt{\mathbb E (y-v_e(s))_+^2}`$. Thus $`D(y)^2\le9\mathbb E(v_e(s)-y)^2`$. Every limit of $`y`$ is at most $`y_c`$. The second inequality in (5) and Jensen give (2) since $`D(F^{-1}(c))>0`$.

## 4. Keeping the whole time dependence

On the successive intervals $`(t/2^{j+1},t/2^j]`$ use the respective weights
```math
w_0=51/10,\quad w_1=2,\quad w_2=3/2,\quad w_j=1\quad(j\ge3).
```
Write $`w(s)`$ for the resulting function. For each real edge or the dummy observation,
```math
\int_0^t F(v_e(s))\,ds\ge\int_0^t w(s)v_e(s)\,ds .        \qquad\text{(6)}
```
Given (6), average and use convexity in (5). Cauchy–Schwarz gives $`KR\ge |m'(t)|^2(\int_0^t\sqrt{w(s)}\,ds)^2`$, which proves (1).

To prove (6) fix $`t/2\lt s\le t`$, put $`v_j=v_e(2^{-j}s)`$ and first suppose $`0\lt v_0<1`$. Write $`a=1/v_0-1`$. Iterating (3) yields $`v_j\ge 2^j/(a+2^j)`$. For $`j\ge1`$ the function $`F(v)-w_jv`$ is nonnegative and increasing. Hence
```math
\sum_{j\ge0}2^{-j}(F(v_j)-w_jv_j)\ge0                       \qquad\text{(7)}
```
follows from the scalar inequality
```math
\sum_{j=0}^{12}\frac{a+1}{a+2^j}
             \left(\phi\left(\frac{2^j}{a+2^j}\right)-b_j\right)
                    \ge51/10,\qquad
       \phi(z)=2\sum_{i\ge0}\frac{z^i}{2i+1},                       \qquad\text{(8)}
```
where $`b_0=0`$ and $`b_j=w_j`$ otherwise. Indeed divide by $`v_0`$, keep the negative term $`-w_0`$ and use $`F(v)=v\phi(v)`$. The cases $`v_0=0,1`$ in (7) follow directly. Integrate (7) over the last half of the interval to obtain (6).

## 5. An integer certificate for (8)

For $`a\ge64`$ keep 2 from the term at zero and $`65/(64+2^j)`$ from each term with $`3\le j\le12`$. For $`a`$ in a bounded interval the prefactor in each term is nondecreasing, while its nonnegative bracket is nonincreasing. Bound the prefactor at the left endpoint, the bracket at the right. The calculation uses the first 256 powers of $`\phi`$, rounding down at each operation. The three grids cover $`[0,64]`$. It gives the lower bounds $`5.12289670`$ on that interval and $`2+3.66083163`$ above it.

Run [check.py](check.py) with Python 3.10 or later. It evaluates the truncated polynomial by Horner’s rule with scale $`10^8`$, then bounds each square root in (1) from below with integer arithmetic.

## 6. A necessary failure probability on general clocks

Drop the coupling hypothesis. Suppose the [reversible joint bound](RECIPROCITY.md) is attained with finite $`q>1`$, so $`K/n\to u\log q`$, $`u=(q-1)/(q+1)`$ and $`nR\to1/u^2`$. Fix $`s\in(0,1/2)`$ and sample an actual stationary jump $`(x,y)`$. Given this pair start two independent observations $`Y_1,Y_2`$ from $`x`$ at time $`s`$. Couple their continuations $`W_1,W_2`$ in any way that gives $`W_i`$ conditional law $`P_s(Y_i,\cdot)`$ given the jump and $`Y_i`$. Then
```math
\liminf \Pr(W_1\ne W_2)\ge\frac{1-u^2}{2}.           \qquad\text{(9)}
```
Indeed the [decision on this jump](RECIPROCITY.md#1-a-binary-decision-that-survives-further-observation-noise) has probability approaching $`p=1/(1+q)`$ in mean at the first observation. The probability that the two decisions differ is $`2p(1-p)+o(1)`$ by conditional independence. Each decision survives at its own continuation except with probability $`o(1)`$, and identical continuations give the same decision. This proves (9) without a rate cap at individual states.
