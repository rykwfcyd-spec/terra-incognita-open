# How far do four nearly correct bits predict the future law?

[The fixed law](FOLD.md) · [Lower bounds](DETECTION.md) · [Arithmetic](CERTIFICATE.md)

## 1. The extrapolation scale

Let $`p_n^*`$ be the distribution of $`n`$ consecutive bits in the [certified folded path](FOLD.md#5-attainment-and-rigidity). Exact agreement at four positions in equilibrium forces $`p_n^*`$ at all lengths. Ask how far that determination survives errors. Use stationary Markov candidates with any number of hidden states. Allow TV distance at most $`e`$ from $`p_4^*`$ and one-step reversal relative entropy at most $`s`$. Put $`\epsilon=e+s`$. Write
```math
    D_n(e,s)=\sup\{\|p_n-p_n^*\|_{\rm TV}
                    \colon\text{candidates satisfying these two bounds}\}.
```

**Theorem.** For all sufficiently small positive $`\epsilon`$, uniformly in the split of the budgets and all integers $`n\ge5`$,
```math
       D_n(e,s)\asymp
              \min\{1,\sqrt{n\epsilon}+n\epsilon^\alpha\},\qquad
           \alpha=\frac{\log(1/\lambda)}
                         {\log(1/\lambda)+2\log(1/\tau)}
                       \simeq 0.96510.                           \qquad\text{(1)}
```
The two numbers are properties of the unique equilibrium path. At depth $`4k`$, the stationary edge weight divided by that four steps earlier tends to $`\lambda`$. The spacing of the predictions at equal roles shrinks by a factor tending to $`\tau`$ per four steps. Here
```math
       0.0003541941<\lambda<0.0003541943,\qquad
                      0.8661876<\tau<0.8661879 .
```
In particular the worst discrepancy tends to zero exactly for $`n\epsilon^\alpha\to0`$. For $`n\epsilon^\alpha\to\infty`$ it tends to **one**. The same conclusions hold when the competitors are restricted to finite chains.

The definition compares the entire word distributions at successive lengths. It does not condition on an arbitrarily unlikely observed past. For this law the usual square-root accumulation is sharp initially, starting at the fifth reading. A rarer change in the ordering of hidden edges takes over at longer lengths. The transition between the two terms occurs at $`n`$ of order $`\epsilon^{1-2\alpha}`$, before the discrepancy becomes large.

## 2. The two geometric ratios

Use the notation $`I_j,T_j,r_j,z_n,w_n`$ of [the path proof](FOLD.md). From role 2 the four-step map is
```math
                   F=T_1\circ T_0\circ T_3\circ T_2 .
```
The integer calculations below give Lipschitz constant at most $`0.98`$ on $`I_2`$. There is therefore a unique fixed point $`z_*`$, and the stride starting at $`u_*`$ approaches it geometrically. The other three strides have the corresponding limits, giving a four-cycle $`z_j^*`$ indexed by role. Define
```math
       \tau=F'(z_*),\qquad \lambda=\prod_{j=0}^3 r_j(z_j^*).
```

### Regularity needed for comparable spacings

The following small improvement on the regularity in [the certificate](CERTIFICATE.md#3-from-the-polynomials-to-actual-functions) ensures an ordinary derivative and geometric estimates up to constants, without a loss in the exponent. The second derivatives of the iterates of the core update are uniformly Hölder with exponent $`\beta=1/100`$.

Indeed the only term of the updated second derivative involving the previous second derivative is
```math
                 -4r_j(z)/Q_k''(v(z)),\qquad Q_k'(v(z))=2z .
```
All other terms are uniformly Lipschitz by (4) of the certificate, smooth coefficients and the Lipschitz bound $`1.44`$ on $`v`$. For each iterate take the maximum over roles and distinct inputs $`x,y`$ of
```math
 \frac{|Q_j''(x)-Q_j''(y)|}{\omega_{2j}(x)|x-y|^\beta}.
```
At distances at most $`10^{-5}`$ the coefficient multiplying this maximum in the next estimate is at most $`0.995`$. To check, the factor is bounded by
```math
 \frac{4r_j(x)}{Q_k''(v(x))Q_k''(v(y))}
      \frac{\omega_{2k}(v(x))}{\omega_{2j}(x)}\,1.44^\beta .
```
Apply (1) of the certificate at order two. The relative correction in the denominator is bounded by $`1.001`$ since $`|P_k'''|\le8`$, $`|v(x)-v(y)|\le1.44\cdot10^{-5}`$ and both second derivatives differ from their trial polynomials by at most $`1.6\cdot10^{-11}`$. We have $`0.99\cdot1.001\cdot1.44^{1/100}<0.995`$. Larger distances cost a fixed bound by the uniform derivative estimates. This gives the asserted uniform seminorm by iteration. Compactness gives $`C^{2,\beta}`$ regularity of the limit and $`C^{1,\beta}`$ regularity of each $`T_j`$.

### Integer checks and asymptotic sizes

The routine for the tail in [check.py](check.py) partitions $`I_2`$ into 10,000 equal bins. Propagate the midpoint under $`Y_j`$ and an interval radius by $`h\mapsto1.44h+10^{-16}`$ as in [the probability check](CERTIFICATE.md#7-actual-probabilities). At the next point the trial value $`P_k''`$ evaluated at the propagated center has error at most $`8h_{\rm new}+10^{-10}`$ against $`\Phi_k''`$ throughout that bin's image. Multiply the four bounds for $`2/\Phi_k''`$ to check the asserted contraction. Starting at $`y=0.734655519`$, the fixed point is within $`50|F(y)-y|`$ of $`y`$. Propagating this last enclosure gives the stated bounds on $`\lambda,\tau`$ by the same derivative rule and monotonicity of the $`r_j`$. All cycle coordinates lie in $`(0.70,0.99)`$.

By the chain rule all four cyclic return maps have derivative $`\tau`$ at their corresponding limits. Along the orbit a return derivative differs from $`\tau`$ by $`O(0.98^{\beta l})`$ in cycle $`l`$, by the regularity above. This bound is summable. Apply the mean value theorem to consecutive points of one stride and multiply the ratios, using the strict initial separation. The factors for the edge weights likewise differ from $`\lambda`$ by a summable amount, since the limiting probabilities are strictly interior. Uniformly over $`i=0,1,2,3`$ and $`l\ge0`$ we obtain
```math
        z_{4l+i+4}-z_{4l+i}\asymp\tau^l,\qquad
          w_{4l+i}\asymp\lambda^l .                             \qquad\text{(2)}
```
All finite compositions of successive $`T_j`$ have a common Lipschitz bound, by extracting four-step maps on role 2 with at most three extra moves on each side.

## 3. In every near maximizer most predictions are close to the path

It suffices to prove the upper bound for reversible chains of score gap at most $`C\epsilon`$. For a general candidate use its arithmetic symmetrization. The four-bit law changes relative to the symmetric target to error at most $`e+3s/2`$, and the original and symmetrized paths are within $`O(\sqrt{ns})`$ in TV by the [stationary path bounds](PROOF.md#small-entropy-production). The score is a bounded linear statistic.

Use the assigned coordinates and edge charges in [the path proof](FOLD.md#4-joining-the-two-sides). Let $`\mu`$ be the stationary law of a vertex projected to these coordinates and $`\nu`$ its inward flow, that is, weighted by the inward probability. The two measures have bounded density ratios. For each role let $`D`$ be the distance to the closure of the exact orbit positions of that role. We claim
```math
                             \int D^2\,d\mu\le C\epsilon.         \qquad\text{(3)}
```

The mean nonnegative edge gap is at most $`C\epsilon`$, as in [the logarithmic mixing proof](FOLD-RATE.md#3-local-errors-and-interior-states). Thus edges with two outward ends have total mass $`O(\epsilon)`$. On edges with two inward ends, squared distance to the starting position $`(2,u_*)`$ has integral $`O(\epsilon)`$, charging a unit for a wrong role. This is the quadratic minimum of (6) in the path proof. On an edge with outward coordinate $`z`$ and inward coordinate $`y`$ the squared deviation $`|y-T_j([z]_{I_j})|^2`$ has integral $`O(\epsilon)`$. Indeed the extension has a quadratic gap and the minimization is uniformly strongly convex. The map to its minimizer on the extended interval is Lipschitz by strong convexity. In particular the squared distance of **inward** vertices from their core intervals has integral $`O(\epsilon)`$.

Clip the coordinates to the cores and denote the clipped inward measure by $`\bar\nu`$. Write $`T`$ for the forward map including change of role. For any fixed nonnegative bounded Lipschitz function $`f`$ on the disjoint cores that vanishes on the closed orbit we have
```math
   \|f\|_{L^2(\bar\nu)}
        \le \|\sqrt{r+\kappa}\,(f\circ T)\|_{L^2(\bar\nu)}
                    +C_f\sqrt\epsilon                            \qquad\text{(4)}
```
for any small positive constant $`\kappa`$. Indeed the two-inward edges contribute at most $`O_f(\sqrt\epsilon)`$ to the norm. On ordinary edges replace the inward prediction by $`T`$ of the clipped outward prediction at that same norm cost by the preceding estimates and symmetry of the flow. At each outward source its outgoing mass is at most $`r`$ of its clipped value times its inward mass, since $`r`$ decreases. This proves (4). The addition of $`\kappa`$ keeps the next test Lipschitz even at a zero of $`r`$.

Take $`\kappa`$ small enough that the weight contraction (4) of the path proof still holds with factor $`0.995`$ for $`r+\kappa`$. Begin with $`f=D`$ on the cores. After $`m`$ applications to the test, the new function is bounded by $`C(0.995)^{m/2} D`$ pointwise. This follows by telescoping the weights and using the common bound on Lipschitz constants of the compositions along with orbit invariance. Choose $`m`$ fixed and large enough to make the factor less than $`1/2`$, and absorb it on the left of (4) after the $`m`$ iterations. This proves (3) for the clipped inward measure. Removing the clipping and replacing inward mass by vertex mass gives (3).

## 4. Rounding, including the probability of reaching great depth

Round at each role to a nearest orbit point including its limit, choosing ties measurably. Call the resulting index $`J`$ and use $`\infty`$ for any of the four limits. For an integer $`K\ge1`$ put $`L=4K`$. Call $`J\ge L`$ deep. Let
```math
                              E_K=\epsilon\tau^{-2K}.
```
The stationary mass of edges touching a shallow index that do not have the correct adjacency and direction is $`O(E_K)`$. An ordinary edge is correct if the outward source has rounded index $`i`$ and the inward end has index $`i+1`$. Two inward ends should both be at zero.

To verify, discard the two-outward edges and those whose endpoint distances or one-step errors in Section 3 exceed $`c\tau^K`$. The discarded mass is $`O(E_K)`$ by (3) and the squared error bounds. Use a sufficiently small fixed $`c`$. For an ordinary retained edge the successor of the rounded source is within $`C c\tau^K`$ of the rounded destination, using the Lipschitz map on the cores. Use the limit point as successor of the corresponding limit at the preceding role. If either source or destination is shallow, at least one of the two compared points is at index at most $`L`$. By (2) its separation from any other point in the same role is at least $`c'\tau^K`$. This proves adjacency. The two-inward case follows by the separation at zero.

Write $`A_i=\nu(J=i)`$ for $`i<L`$ and $`r_i^*=r(z_i)`$ at the exact index, with the role understood. Inward flow to index $`i+1`$ must come from outward flow at $`i`$ up to the erroneous edges. Thus
```math
  |A_{i+1}-r_i^* A_i|\le C\sqrt{A_i h_i}+\xi_i,\qquad
      \sum_{i\lt L}h_i\le C\epsilon,\qquad\sum_{i\lt L}\xi_i\le C E_K   \qquad\text{(5)}
```
for $`0\le i<L-1`$, where $`h_i=\int_{\{J=i\}}D^2\,d\nu`$ and the $`\xi_i`$ allocate the erroneous masses. This uses Lipschitz continuity of $`r`$ on the full assigned intervals. The same upper estimate holds for the inflow to the deep part from $`L-1`$.

A plain sum of absolute errors in (5) would cost $`O(\sqrt\epsilon)`$ for a tail that can be much smaller. Instead take square roots. Since the $`r_i^*`$ have a common positive lower bound,
```math
              \sqrt{A_{i+1}}\le\sqrt{r_i^*}\sqrt{A_i}
                                  +C\sqrt{h_i}+\sqrt{\xi_i}.
```
All consecutive products of the $`r_i^*`$ decay at least geometrically with the number of factors by (4) of the path proof. Iterating and using Cauchy–Schwarz bounds the accumulated errors by $`C\sqrt{E_K}`$. The product from the start is given by (2). Hence $`A_{L-1}\le C(\lambda^K+E_K)`$ and the same bound holds for the inflow across the cut. On deep vertices $`r`$ is bounded by a constant strictly below one except for mass $`O(\epsilon)`$ once $`K`$ is large. Indeed the limiting coordinates exceed $`0.70`$, and (3) controls deviations by a fixed amount. Deep inward mass is bounded by deep outward mass plus the inflow and erroneous edges, so absorbing the first term proves
```math
                         \mu(J\ge L)\le C(\lambda^K+E_K).         \qquad\text{(6)}
```

We also need the initial distribution to match. Now sum (5) in absolute value and propagate by the same geometrically bounded products. This gives
```math
    \sum_{i\lt L}|A_i-A_0 w_{i-1}|\le C(\sqrt\epsilon+E_K).
```
To convert to vertex mass multiply by $`1+r_i^*`$, with total extra error $`O(\sqrt\epsilon)`$ by (3). The exact stationary masses are proportional to $`(1+r_i^*)w_{i-1}`$. Use (6), the exact tail estimate and total mass one to fix the normalizing factor up to $`O(\sqrt\epsilon+\lambda^K+E_K)`$. Therefore the rounded initial law, even if deep labels are sent to zero, has this same TV error.

## 5. Comparing an entire observed record

Run the candidate from stationarity and initialize a path index at its rounded index, sending deep labels to zero. While the candidate stays shallow and has had correct edges, use its outward or inward choice to advance the path index, applying the loop rule at zero. On the very first erroneous edge still use its choice at departure. After this step or on reaching depth $`L`$, continue independently using the exact path kernel. Start the independent continuation immediately on a deep initial label.

The resulting display differs from the candidate's with probability at most $`Cn(\lambda^K+E_K)`$ by (6) and the error mass. While following the candidate, the outward probability differs from the reference at the current rounded index by at most $`C D`$. The reference probabilities are bounded away from zero and one. Thus the conditional relative entropy cost is at most $`C D^2`$ by comparison with the chi-squared divergence of two Bernoulli laws. Given only the constructed path's history, use convexity in the first argument to average over the additional hidden information. The chain rule and stationarity of the candidate give total cost $`O(n\epsilon)`$ against the exact transition law started from the constructed initial distribution. Pinsker and the initial TV comparison yield
```math
            \|p_n-p_n^*\|_{\rm TV}
                  \le C\big(\sqrt{n\epsilon}+n(\lambda^K+E_K)\big).
```
Choose $`K`$ so that $`(\lambda\tau^2)^K\asymp\epsilon`$. Then $`\lambda^K\asymp E_K\asymp\epsilon^\alpha`$. This proves the upper bound. [The two lower mechanisms](DETECTION.md) prove sharpness and the limit one. $`\square`$
