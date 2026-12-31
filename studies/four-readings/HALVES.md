# A single shared reading changes which information is exactly common

[Three colors](THREE-COLORS.md)

Use the **whole stationary observed law** fixed by [the three-color theorem](THREE-COLORS.md), and write $`Y_t`$ for the colors. In its canonical realization the state is $`S_t=(Y_t,z_t)`$. Each of the two one-sided observations
```math
                        Y_{-\infty:0},\qquad Y_{0:\infty}
```
determines the entire $`S_0`$ almost surely, with inclusive endpoints. In contrast the two **disjoint** observations $`Y_{-\infty:0}`$ and $`Y_{1:\infty}`$ have no nonconstant exactly common random variable. They nevertheless satisfy
```math
           I(Y_{-n+1:0}\,;\,Y_{1:n})=\tfrac12\log n+O(1)          \qquad\text{(1)}
```
in nats. At every fixed positive gap the joint law of the two infinite observed halves is singular with respect to the product of their marginals. The process is mixing for each fixed pair of tests.

In any stationary hidden Markov realization of this entire observed law, **without any reversal hypothesis**, the hidden state determines $`S_t`$ at that time. In particular a countable hidden space is impossible. This statement leaves open extra dependence of the next color on the full hidden state in a nonreversible realization.

## 1. An observable estimator

Use the differences $`A_t`$, rotation $`R`$ and bounded test $`g`$ from [the recovery identity](THREE-COLORS.md#3-recovering-the-rotation-without-extra-signs). Set $`D_0=0`$ and $`D_t=\sum_{j=0}^{t-1} A_j`$. Compute from $`Y_{0:n}`$
```math
                 \widehat z=\frac1n\sum_{t=0}^{n-1}R^{-D_t}g(A_t).
```
In the canonical realization $`z_t=R^{D_t}z_0`$. Given the initial phase and the colors through $`t`$, the conditional expectation of summand $`t`$ is $`z_0`$. Thus after subtracting $`z_0`$ we have bounded martingale differences. Orthogonality gives
```math
                      \mathbb E|\widehat z-z_0|^2\le C/n .         \qquad\text{(2)}
```
This holds uniformly in the initial state. Along $`n=2^k`$ the estimates tend to $`z_0`$ almost surely by summability. The same estimator on the reversed word works from the past by detailed balance. The shared color already gives the other coordinate.

In the canonical realization the two overlapping halves are independent given $`S_0`$. Any real random variable measurable on both sides is therefore determined by $`S_0`$ up to null sets. For example each event about it has conditional probability equal to its own square. Thus the two halves have exactly the information in $`S_0`$ in common. In any other hidden realization, the equality of the two reconstructed angles is an event about observations alone. It still has probability one. By the same conditional independence given the current hidden state, that state must determine the angle, which has a nonatomic uniform distribution. This argument only uses the full observed law and the convention of a displayed letter on each state.

## 2. What disappears when the halves no longer touch

If a real variable can be read both from $`Y_{-\infty:0}`$ and from $`Y_{1:\infty}`$, in the canonical realization it is a function $`f(S_0)`$ and also a function $`h(S_1)`$. Apply conditional independence at each of the two cuts. With positive holding probability almost everywhere, $`f=h`$ almost everywhere. Forward moves have positive probability, so $`f`$ is invariant under one step of $`(i,z)\mapsto(i+1,Rz)`$. Irrational rotation at each color and cycling among colors imply constancy. This proves triviality of the common events, hence also of common variables with values in standard Borel spaces.

For the singularity assertion, from a past through zero and a future beginning at $`l\ge1`$ recover $`z_0,z_l`$ separately. Under the joint law the ratio belongs to $`\{R^d: -l\le d\le l\}`$. Under the product of the two marginal laws this finite set has probability zero. Thus even for the disjoint halves there is a perfect test of joint sampling against independent sampling. In particular the same singularity holds for the hidden endpoints of **every** full realization. This is compatible with mixing of fixed tests as proved for the source in [Section 2](THREE-COLORS.md#2-three-directions).

## 3. The lower information bound

For the moment include the present on both sides, with $`n`$ differences on each. Let $`B`$ index the equal arc of the initial angle among $`m=\lceil\sqrt n\rceil`$ arcs, so $`H(B)=\log m`$. On each side normalize the estimate (2) to the circle, using any unit vector for a zero estimate. This increases chord error by at most a factor two. The arc distance in turns is at most a fixed multiple of chord distance. The signed shortest integer difference between the estimated index and $`B`$ then has second moment $`O(1)`$ by (2), including an additive one for rounding. Its entropy is bounded, for instance by comparison with the mass function proportional to $`(1+j^2)^{-1}`$ on integers. Thus either block leaves only $`O(1)`$ conditional entropy in $`B`$.

For any two finite observations $`U,V`$,
```math
               I(U;V)\ge H(B)-H(B\mid U)-H(B\mid V)
```
by the chain rule. This proves the lower estimate for overlapping blocks. Deleting one end symbol on each side to obtain (1) costs at most $`2\log 3`$.

## 4. The upper information bound

By conditional independence the mutual information of the overlapping blocks is at most $`I(S_0;Y_{0:n})`$. Revealing the initial color and arc costs at most $`\log(3m)`$. We bound the remainder by comparing conditional word laws at every starting angle in an arc with a **single** word law assigned to that arc and color.

Start the comparison at the center of the arc. Update this reference phase along the differences of the generated word exactly as for the true phase. Use conditional probabilities
```math
                   q_a(w)=(1-\eta)p_a(w)+\eta/3,\qquad
                           \eta=1/(n+1).
```
For every common history, the true and reference phases $`z,w`$ have angular distance at most $`C/\sqrt n`$ because their updates are the same isometries. All three square roots $`\sqrt{p_a}`$ are Lipschitz on the circle. For holding this uses $`\sqrt{p_0(z)}=|1+z|/\sqrt{12}`$. Consequently
```math
               |p_a(z)-q_a(w)|\le
                   C\left(\sqrt{p_a(w)/n}+1/n\right),
                  \qquad q_a(w)\ge c(p_a(w)+1/n).
```
The one-step KL divergence is at most the chi-squared divergence, hence $`O(1/n)`$. The chain rule bounds the divergence over the entire block by $`O(1)`$ uniformly. Averaging over initial phases in the arc gives an upper bound on the conditional mutual information, since the actual mixture law minimizes the average divergence to a common reference. This proves (1). $`\square`$

## 5. Relation to earlier results

- The coefficient one half per learned real parameter has a long history. See [Bialek, Nemenman and Tishby, equation (41)](https://arxiv.org/pdf/physics/0007070#page=18). Here the initial angle is carried by a mixing process whose phase can be followed relative to the observed increments.
- [Travers and Crutchfield](https://www.mdpi.com/1099-4300/16/3/1396) and [Dębowski](https://arxiv.org/pdf/1211.0834) analyze infinite excess entropy in countable-state hidden processes. Divergent information by itself would not exclude a countable generator.
- In [the related binary continuous-time study](../hidden-mixing/README.md) the exact observation can have fast forgetting while equilibrium hidden endpoints remain singular. Here singularity is visible on the two infinite halves, and the obstruction for the full process no longer requires equilibrium.

The contribution proposed here is the combination with a minimal four-reading constraint, the change caused by sharing one reading, and the quantitative bound for this motion.
