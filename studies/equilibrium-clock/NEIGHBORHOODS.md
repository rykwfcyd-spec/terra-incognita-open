# Local reciprocity and the symmetry of relative entropy

[Two moves](RECIPROCITY.md)

Use the reversible optimality assumptions there. Impose additionally the per-state rate cap $`n`$ in scaled time. This suffices for studying existence by [the capacity reduction](CAPACITY.md) at zero dissipation. Write
```math
                    K=I+L/n
```
for the stochastic matrix obtained from the generator $`L`$. A trial may hold, with probability $`o(1)`$ on average under stationarity since $`n_*/n\to1`$. Use the signs, positive sets $`A_e^s=\{R_e^s\ge1\}`$, and $`t`$ of [the two-move theorem](RECIPROCITY.md). Assign arbitrary signs on holds, ignoring them in limiting statements.

## 1. The same covariance from either point

Start at a stationary $`x`$, draw $`e=(x,y)`$ by $`K`$ and independently move $`j`$ trials to $`z`$ from $`x`$. There draw $`f=(z,w)`$ by $`K`$. For any fixed nonnegative integer $`j`$ and $`s`$ in a compact subinterval of $`(0,1)`$,
```math
 \mathrm{Cov}_{\nu_x^s}(\mathbf1_{A_e^s},\mathbf1_{A_f^s})-
 \mathrm{Cov}_{\nu_z^s}(\mathbf1_{A_e^s},\mathbf1_{A_f^s})
                              \longrightarrow0                       \qquad\text{(1)}
```
in mean absolute value, uniformly over such deterministic times. Both sets in each covariance are tested on the **same** observation.

The shift across $`f`$ of the probability of the event for $`e`$ is, up to $`o_{L^1}(1)`$, $`\delta=q-1/q`$ times the second covariance, by the two-value estimate at $`f`$. Thus one can exchange the roles of the moved edge and the tested event. In particular the two covariances stay the same to vanishing error when measured at any endpoint of the two edges, because tilting on a binary set from mass $`p`$ to $`1-p`$ preserves its variance and both conditional laws. Thus the covariance of its indicator with any other binary test is preserved too. Section 3 gives the version for all pairs of edges of a fixed path.

## 2. How to move an estimate to a different vertex

For $`v\sim\nu_x^s`$, the likelihood of the law $`K^j P_s(x,\cdot)`$ against $`\nu_x^s`$ is the conditional expectation of
```math
                  \frac{(N)_j}{(ns)^j},\qquad N\sim\mathrm{Pois}(ns),
```
given the endpoint, with $`(N)_j=N(N-1)\cdots(N-j+1)`$. This follows by shifting the Poisson mixture by $`j`$. The variable has uniformly bounded second moment at each fixed $`j`$ for $`s`$ bounded below. For example expand $`N^{2j}`$ in falling factorials. Thus errors vanishing in mean square against the original observation give vanishing mean absolute error against this shifted distribution. Also any decision comparison at two times on a common path transfers by shifting the distribution at the **earlier** time only.

Take $`a`$ uniform on $`[1/4,1/2]`$ and $`b=t-a`$. Equation (4) of [the response proof](RECIPROCITY.md#3-why-an-efficient-clock-imposes-symmetry) applies to the first edge at observations from $`\nu_x^b`$. It still holds with mean absolute error tending to zero at observations from $`\nu_z^b`$ or $`\nu_w^b`$, using respectively $`j`$ or $`j+1`$ trials in the shift. The trial edge weight only adds holds with identically zero gradient, whose total probability is negligible. Consequently
```math
 \nabla_f P_b W_e^a=
         -2\delta\mathrm{Cov}_{\nu_z^b}
                      (\mathbf1_{A_e^b},\mathbf1_{A_f^b})+o_{L^1}(1).
```
The same argument in reverse, with $`a,b`$ exchanged, approximates the identical mixed difference by the covariance at $`x`$ at time $`a`$. To change either time to $`s`$, couple observations by the same walk. The sign of its native edge persists by [equation (2)](RECIPROCITY.md#1-a-binary-decision-that-survives-further-observation-noise). The sign of the other edge persists by shifting $`j`$ trials as above. A union bound compares the products too. This proves (1). These arguments also work with $`j=O(\sqrt n)`$ in (1), since
```math
          \mathbb E\left[\frac{(N)_j^2}{(ns)^{2j}}\right]
              =\sum_{k=0}^j\binom jk^2 k! (ns)^{-k}
              \le \exp(j^2/(ns)).
```
Here count pairs of ordered selections with $`k`$ common entries to obtain the identity.

## 3. A finite path experiment

Sample a fixed number $`m`$ of successive stationary $`K`$ trials, with visited states $`x_0,\ldots,x_m`$ and edges $`e_i=(x_{i-1},x_i)`$. Choose a deterministic interior lag $`s`$, possibly varying in a compact subinterval. For each starting index $`i`$ form the probability vector $`\mu_i`$ on binary strings of length $`m`$ by sampling $`v\sim\nu_{x_i}^s`$ and writing
```math
                         B_j=\mathbf1_{A_{e_j}^s}(v)
                         \qquad(1\le j\le m).
```
The tuple of probability vectors is random through the path only. Every subsequential distributional limit satisfies almost surely
```math
\begin{aligned}
 \mu_j(B)&=q^{2 B_j-1}\mu_{j-1}(B),
 \\ D(\mu_i\Vert\mu_k)&=D(\mu_k\Vert\mu_i)
                                    \qquad (0\le i,k\le m).        \qquad\text{(2)}
\end{aligned}
```
In particular (1) in such a limit is an exact reciprocity condition, with covariance computed at the start of either edge or at its end. This statement of entropy symmetry concerns the finite decision experiment. It need not give convergence of untruncated likelihood logarithms under laws transported many steps.

For the first identity use (1) of [the decision theorem](RECIPROCITY.md#1-a-binary-decision-that-survives-further-observation-noise) at the edge $`e_j`$ and sum the absolute errors over the partition given by the string. No independence of the partition from that edge is needed. The same estimate shows that changing from a sign set to the complement of the reverse sign set costs $`o(1)`$ on its native law, since ties are negligible. It costs $`o(1)`$ at any other listed vertex by successively using the bounded ratios with $`o(1)`$ error. Moreover decisions at any two interior lags on one continued path from $`x_i`$ agree in mean with error $`o(1)`$ for every listed edge. To transfer the native comparison along the trial path, use the bounded likelihood ratios with $`o(1)`$ error at the earlier time, then continue the walk. These arguments handle all fixed finitely many indices.

For the second identity, let $`D`$ in a matrix product denote the scaled estimator from the response proof and $`H=P_a D P_b^\top`$ with the same random $`a,b`$ as above. Thus $`H(x,y)=\sum_{v,w} P_a(x,v)D(v,w)P_b(y,w)`$. Reversibility need not make the transition matrices symmetric under ordinary transposition. Then
```math
 \begin{aligned}
 H(x_i,x_j)-H(x_i,x_{j-1})&=1-2\mu_i\{B_j=1\}+o_{L^1}(1),
 \\ H(x_j,x_i)-H(x_{j-1},x_i)&=1-2\mu_i\{B_j=1\}+o_{L^1}(1).
 \end{aligned}                                                     \qquad\text{(3)}
```
Indeed if $`i\le j-1`$, the earlier part of the stationary trial path is conditionally a reversed chain independent of $`e_j`$ given $`x_{j-1}`$. Thus the shift estimate in Section 2 transfers the gradient of the scaled estimator at $`e_j`$ to the observation from $`x_i`$. If $`i\ge j`$, start with the reversed edge and argue from $`x_j`$ instead. Use the sign comparison to change from the random lag to $`s`$. The two identities apply the same response proof with exchanged times, using symmetry of the estimator.

The difference between consecutive diagonal values of $`H`$ tends to zero in mean absolute value. Take the first difference at $`i=j-1`$ and the second at $`i=j`$. They approach $`u`$ and $`-u`$ respectively, by the first part of (2). Now telescope from $`H(x_i,x_i)`$ to $`H(x_i,x_k)`$ and from $`H(x_k,x_k)`$ to the same entry. After multiplication by $`\log q`$, the two sums on the right of (3) become the two relative entropies in the limit by the first identity of (2). This proves (2). Finally taking one difference in each index in (3) directly gives (1) for any pair of path edges in the limit, since the change of either event probability across the other edge equals $`\delta`$ times its covariance. $`\square`$
