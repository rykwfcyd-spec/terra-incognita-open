# Two peaks, five choices and a negative quadratic form

[How to join lines](EXTENSION.md) · [Why positivity matters](HILBERT.md)

There is a stationary action for the simple walk on the **five-regular tree** with the following properties.

- Its generator densities are exactly $`3/2`$ and $`2/3`$. At every vertex two edges are high and three low.
- Relative entropy between translated laws is symmetric for all pairs of group elements.
- Those divergences do not give squared Hilbert distances. Yet the probability of every high event from every vertex avoids the **entire** open interval $`(2/5,3/5)`$.
- The action is not an observation given by the limiting direction of the walk.

The first two claims and the failure of Hilbert embedding extend to rational $`q>1`$ and degrees with integer $`k=d/(q+1)\ge2`$. The posterior gap below is asserted for degree five.

## 1. A distribution on the line

Put $`r=1/q`$, $`u=(1-r)/(1+r)`$, and
```math
     a_t=r^{\,||t|-1|},\qquad C=\sum_{t\in\mathbb Z}a_t=r+2/(1-r).
```
The two maxima are at $`-1,1`$. At site $`i`$ use the law $`\lambda_i(t)=a_{t+i}/C`$. All successive ratios are $`q^{s_{t+i}}`$ for the signs $`s_v=\log_q(a_{v+1}/a_v)`$. The edge sign configuration determines the shift $`t`$. The entire line with these laws is translation compatible. Reflection of the argument, using $`a_v=a_{-v}`$, exchanges any two of the laws and proves symmetry of their relative entropy.

Join the lines by [the incidence tree rule](EXTENSION.md#3-the-joint-rule-at-one-vertex) in
```math
                    \mathbb Z * \mathop{*}_{j=1}^{d-2} C_2 .
```
At each vertex the two active edges belong to its line. Given the count $`A`$ of positive active edges, choose $`k-A`$ of the other $`d-2`$ to be positive, uniformly. Here $`0\le k-A\le d-2`$. The proof of [global reciprocity](EXTENSION.md#4-reciprocity-survives-passage-between-blocks) applies unchanged.

## 2. The Fourier sign

For the line edges from $`i`$ to $`i+1`$, the response matrix is constant along diagonals, with entries $`R_{ij}=R_{j-i}`$ given by
```math
 \begin{split}
 R_{j-i}
 &=\frac{1}{2uC}\sum_t (a_{t+i+1}-a_{t+i})s_{t+j}
 \\ &=\frac{a_{j-i-1}+a_{j-i+1}-a_{j-i}}{2-r}.\qquad\text{(1)}
 \end{split}
```
Indeed summation by parts leaves the sign changes at $`-1,0,1`$, with a negative contribution at the middle point, and $`uC=2-r`$. Thus $`R_0=1`$. By the [pairing computation](SIX.md#2-linear-constraints) positivity of this matrix would be necessary for squared Hilbert distances.

Write $`z=\cos\theta`$. Summing a geometric series for $`r^{|t|}/r`$ and correcting the term at zero gives
```math
        \sum_t a_t e^{it\theta}
                 =\frac{(1-r^2)(2z-r)}{1-2rz+r^2}.
```
Consequently
```math
       \sum_t R_t e^{it\theta}=
                 \frac{(1-r^2)(2z-1)(2z-r)}
                      {(2-r)(1-2rz+r^2)} .
```
This is negative for $`r/2< z<1/2`$. The normalized quadratic form on $`(e^{ij\theta})_{1\le j\le N}`$ converges to this sum by absolute summability, since the weight at $`t`$ is $`(1-|t|/N)_+`$. For large $`N`$ one of the real and imaginary parts gives a negative real form.

For a finite rational witness at $`q=3/2`$, let
```math
 w=(6,8,-4,-18,-11,14,27,8,-26,-32,1,36,30,-12,-42,-23).
```
Follow $`w`$ by the negative of its reversal to obtain $`v`$ of length 32. Equation (1) gives
```math
     v^*Rv=-2994404163875/5083731656658.
```
The [six-step example](SIX.md) uses a different distribution.

## 3. The gap at every vertex in degree five

Use $`q=3/2`$, $`r=2/3`$, $`p=2/5`$, $`u=1/5`$, $`C=20/3`$. A high event of a directed edge means that it has positive sign. Work relative to a fixed line, with the edge of interest at position 0. At a vertex at position $`i`$ on this line write $`V=t+i`$, so $`V`$ under that vertex law has masses $`a_v/C`$. Define
```math
              J(v)=\mathbf1_{\{|v|=1\}}-\mathbf1_{\{v=0\}}.
```
The number of outgoing positive line edges is $`1-J(V)`$ there. Each of the three auxiliary edges at that vertex, oriented outward, has conditional positive probability $`(1+J(V))/3`$.

For any event $`E`$ of the original line or one of its outgoing auxiliary signs, consider a new root off the line. Its access from the line starts with an auxiliary edge at site $`i`$. Write $`B`$ for the positive event on that edge oriented away from the line. Changing the root from $`i`$ into this branch only reweights the two cases $`B,B^c`$, by conditional independence across the edge. Thus if the new probability of $`B`$ is $`z`$, the new probability of $`E`$ is
```math
                P_i(E)+\frac{\mathrm{Cov}_i(\mathbf1_E,\mathbf1_B)}
                                   {p(1-p)}(z-p),\qquad\text{(2)}
```
where the subscript $`i`$ uses the root at site $`i`$.

### Auxiliary edges

Let $`E`$ be the positive sign on one auxiliary edge from 0. On the side containing 0 after deleting that edge, we prove that its probability always lies in $`[1/4,2/5]`$. On the line itself,
```math
              P_i(E)=\frac{1+uR_i}{3}\in[1/3,2/5].
```
This follows from (1) by averaging $`J(V-i)`$. Indeed $`R_0=1`$, $`R_1=1/4`$ and $`R_i=(7/12)r^{|i|-2}`$ for $`|i|\ge2`$.

Induct on the number of auxiliary edges crossed to reach the new root. The first crossing is on a different edge from the one defining $`E`$. The reversed first crossing viewed from its other line is an auxiliary edge with the new root on its starting side and one fewer crossing. Thus $`3/5\le z\le3/4`$, so $`1/5\le z-p\le7/20`$.

For $`i=0`$ the two different auxiliary events have joint probability $`1/10`$. Both are positive exactly when $`|V|=1`$ and the specified pair is selected out of three. The coefficient of $`z-p`$ in (2) is $`-1/4`$, giving the required bounds. For $`i\ne0`$ conditional independence of distinct site choices on this line gives that coefficient as
```math
           \frac{\mathbb E[J(V-i)J(V)]-u^2 R_i}{9p(1-p)}.
```
For $`|i|=1`$ the first term in the numerator is $`-1/4`$, giving coefficient $`-13/108`$ at $`P_i(E)=7/20`$. For $`|i|=2`$ it is $`3/20`$, giving coefficient $`19/324`$ at $`P_i(E)=67/180`$. For $`|i|>2`$ it vanishes, giving coefficient between $`-1/54`$ and zero. Each case of (2) lies in $`[1/4,2/5]`$. This completes the induction. Reversing the edge gives $`[3/5,3/4]`$ on the opposite side.

### Line edges

The high event for the edge $`0\to1`$ is $`E=\{t\le-2\}\cup\{t=0\}`$. Consider the side of 0, so $`i\le0`$ for the site of attachment, or the root itself when it is on this line. Then
```math
             F_i=P_i(E)=\bigg(\sum_{v\le i-2}a_v+a_i\bigg)/C .
```
We have $`F_0=2/5`$, $`F_{-1}=7/20`$, and $`F_i\le7/30`$ when $`i\le-2`$ by geometric decay. The coefficient in (2) is
```math
                   \frac{\mathbb E[\mathbf1_E J(V)]-u F_i}{3p(1-p)} .
```
At $`i=0`$ it is $`-1/4`$, at $`i=-1`$ it is $`1/9`$, and at $`i\le-2`$ it is nonpositive. In every case (2) is at most $`2/5`$ since $`z-p\le7/20`$ and $`z\ge3/5`$ by the auxiliary result. Reflection and complementation give probability at least $`3/5`$ on the other side. This proves the full gap.

## 4. What fails at infinity

Fix the event $`t=0`$ on the original line. It has probability $`r/C>0`$. With a root on the line every atom of this line assignment has probability at most $`1/C`$. With the root in an attached branch we can condition at its first crossing on a single binary sign of probabilities $`p,1-p`$. Each atom therefore has probability at most $`1/(Cp)=3/8`$ at every root. If the event were read from the Poisson boundary, its conditional probabilities along the walk would have to converge to its indicator. This uniform bound precludes it.

The example thus satisfies translation consistency, stationarity, symmetry of all pair divergences and the posterior gap at the nonintegral ratio $`3/2`$. The [Hilbert equivalence](HILBERT.md) and [integer conclusion](CHARGES.md) for the full boundary both use properties at infinity missing here. In particular the sign of an edge need not be the side ultimately occupied by the walk, even though the posterior side at a finite vertex is exactly its ordinary side of that tree edge.

## 5. Moving the peaks can also remove the gap

To see separately that the same symmetry does not guarantee the gap, replace $`a_t`$ by $`r^{\,||t|-8|}`$, renormalizing $`C`$. The same reflection and extension work. The event of the positive line edge from 0 to 1 is now $`\{t\le-9\}\cup\{0\le t\le7\}`$. At site 12 it has probability
```math
     \frac{\sum_{v\le3}a_v+\sum_{v=12}^{19}a_v}{\sum_v a_v}
              =\frac{1022039}{1736910}\in(2/5,3/5).
```
The ordinary geometric tail on both sides permits this calculation without truncation. $`\square`$
