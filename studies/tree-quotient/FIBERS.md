# The lost information has positive dimension at every denominator prime

[The extra variable](DENOMINATOR.md#2-an-affine-calculation-along-the-realized-direction) · [Interval rearrangements](EXCHANGES.md)

## 1. Result

Use the symmetric finite walk and the interval model in [the rearrangement theorem](EXCHANGES.md), now assuming only a $`\mu`$-boundary. Thus the observed point $`Z`$ with Lebesgue law is read from the limiting walk. Suppose $`q`$ is not an integer. For each prime $`l`$ dividing its denominator, let $`Q=|q|_l>1`$, take any of the functionals $`L`$ with $`L(1)=1`$ in [the construction](DENOMINATOR.md), and let $`V\in\mathbb Q_l`$ be the resulting coordinate. Write $`p=1/(1+q)`$, $`u=1-2p`$, and let $`\kappa_z`$ denote the law of $`V`$ given $`Z=z`$. With $`S`$ the first step, put
```math
                        a=I(S;V\mid Z).
```
Use natural logarithms. Then
```math
         0< a\le u\log Q,\qquad h\ge u\log q+a,\qquad\text{(1)}
```
where $`h`$ is the group walk entropy rate. For almost every $`z`$ and $`\kappa_z`$-almost every $`v`$,
```math
             \lim_{r\downarrow0}\frac{\log\kappa_z(B(v,r))}{\log r}
                         =\frac{a}{u\log Q}.\qquad\text{(2)}
```
In particular the extra observation has no conditional atoms. The statements apply separately at every denominator prime. We do not sum the bounds over primes.

## 2. Why the entropy increase is strict

The pair $`(Z,V)`$ comes from the invariant observations of the path of positions. It transforms by
```math
                 g(z,v)=(gz,C(g,z)v)
```
by the affine composition formula. Thus its law $`\eta`$ is stationary. Equivalently, for the left shift $`\theta`$ of the independent steps, $`(Z,V)=S\,(Z,V)\circ\theta`$, with the action applied to the shifted pair. All supported step densities relative to $`\eta`$ lie between $`\mu(s^{-1})`$ and $`1/\mu(s)`$ by stationarity and inversion.

If $`a=0`$, conditioning on $`S`$ in addition to $`Z`$ does not change the conditional law. Equivalence of translated base laws then gives
```math
                        \kappa_{sz}=C(s,z)_*\kappa_z\qquad\text{(3)}
```
for almost every $`z`$ and every supported $`s`$. For any probability on $`\mathbb Q_l`$ consider the probability that two independent samples are at distance greater than 1. Under a similarity of scale $`Q^n`$ this becomes the probability that their original distance exceeds $`Q^{-n}`$.

Use the stationary chain on base points that always takes expanding steps, as in [the uniform bound](DENOMINATOR.md#3-upward-choices-give-a-uniform-bound). Its $`n`$-step composition has $`l`$-adic scale $`Q^n`$. By (3) the average over $`z`$ of the probability of distance greater than 1 equals that of distance greater than $`Q^{-n}`$ for every $`n`$, and also equals that of distance greater than $`Q^n`$ by starting with the latter threshold. Letting $`n\to\infty`$ gives zero probability of distinct samples. This makes almost every $`\kappa_z`$ a point mass, contradicting [the impossibility of a measurable coordinate](EXCHANGES.md). Hence $`a>0`$.

We have $`I(S;Z)=u\log q`$ by direct calculation of the two densities. Mutual information of the first $`n`$ steps with the pair $`(Z,V)`$ equals $`n I(S;Z,V)`$ by the chain rule and undoing the preceding product. Given the endpoint the pair is independent of the preceding steps by the action on an independent shifted pair. Thus this information is at most $`H(X_n)`$, proving the entropy lower bound.

## 3. Information in successive digits

For integer $`j`$, write $`[V]_j`$ for the cell of $`V`$ in the partition into closed balls of radius $`Q^{-j}`$. Put
```math
            A_j=H([V]_j\mid Z),\qquad
            a_j=I(S;[V]_j\mid Z),\qquad d_j=A_j-A_{j-1}.
```
These entropies are finite. In the [limit formula](DENOMINATOR.md#2-an-affine-calculation-along-the-realized-direction), $`|V|_l\le M Q^{-\inf_{n\ge0} H_n}`$. Since $`H_n`$ is a biased simple walk with upward probability $`1-p`$, the probability of reaching $`-k`$ is at most $`q^{-k}`$ by the nonnegative martingale $`q^{-H_n}`$. Thus the shell index $`\max(0,\lceil\log_Q(|V|_l/M)\rceil)`$, taken zero at $`V=0`$, has finite mean and entropy. Inside a shell of index $`m`$ there are at most $`Q^{m+\max(j,0)+O(1)}`$ possible cells at scale $`j`$.

Each refinement has $`Q`$ children, so $`0\le d_j\le\log Q`$. Given $`S=s`$ and $`Z=z`$, a cell at level $`j`$ pulls back to a cell at level $`j-\sigma`$, where $`\sigma=\log_q K_s(z)`$. In the shifted coordinates $`w=s^{-1}z`$ the law of $`(s,w)`$ is $`\mu\times\lambda`$. At each fixed $`w`$ the conditional probability of $`\sigma=+1`$ under this product law is $`1-p`$, because it means $`|s'(w)|=1/q`$. Therefore
```math
       a_j=A_j-(1-p)A_{j-1}-pA_{j+1}
                    =(1-p)d_j-pd_{j+1}.
```
Since $`a_j\uparrow a`$ by martingale convergence of the conditional step probabilities, iteration of this identity gives
```math
              d_j=\frac1{1-p}\sum_{m\ge0}q^{-m}a_{j+m}
                     \ \uparrow\ \frac a u.
```
This proves the upper bound in (1) and $`A_j/j\to a/u`$. In particular some fixed finite precision already reveals a strictly positive amount of first-step information beyond $`Z`$.

## 4. Almost sure dimension

Write $`\omega`$ for the independent steps, and
```math
 L_j(\omega)=-\log\kappa_Z([V]_j),\qquad
 R_j(\omega)=\log\frac{\Pr(S=s\mid Z,[V]_j)}{\Pr(S=s\mid Z)}
                              \bigg|_{s=S}.
```
The conditional probabilities are uniformly bounded away from zero on the finite support by the density bounds in Section 2, including after conditioning on a coarser observation. Thus $`R_j`$ are uniformly bounded and converge almost surely to $`R_\infty`$ with expectation $`a`$. Bayes' rule on a cell gives the pointwise identity
```math
                L_j=R_j + L_{j-\sigma}\circ\theta,
                     \qquad \sigma=H_1 .
```
Along the shifted paths $`\sigma\circ\theta^i=H_{i+1}-H_i`$ by the cocycle identity.

Let $`\tau_n`$ be the first time $`H_i=n`$. The strong law gives $`\tau_n/n\to1/u`$. Telescoping,
```math
           L_n=\sum_{i<\tau_n} R_{n-H_i}(\theta^i\omega)
                        + L_0(\theta^{\tau_n}\omega).\qquad\text{(4)}
```
Since $`L_0`$ has finite expectation, summing its tail bounds and applying Borel–Cantelli gives $`L_0(\theta^i\omega)/i\to0`$. In the sum we may replace each $`R_{n-H_i}`$ by $`R_\infty`$ at total cost $`o(n)`$. Indeed for a fixed integer $`J`$ the indices with $`n-H_i< J`$ occur after $`\tau_{n-J}`$, leaving $`o(n)`$ indices. For the rest, the error per index is bounded by the corresponding shift of $`\sup_{j\ge J}|R_j-R_\infty|`$. Apply the ergodic theorem on independent steps and then let $`J\to\infty`$ using bounded convergence. A final application to $`R_\infty`$ proves $`L_n/n\to a/u`$ almost surely.

Between consecutive radii $`Q^{-n}`$ use monotonicity of masses. Disintegrating the almost sure statement gives (2). $`\square`$

The entropy divided by contraction rate mechanism has broad precedents, for example [Mihailescu and Urbański](https://arxiv.org/abs/1405.2942) on random conformal systems and [Brown and Rodriguez Hertz](https://arxiv.org/abs/2611.41798) on entropy and dimension for stationary measures. We used a direct calculation for a conditional ultrametric law with both expansion and contraction. The source of strict positivity here is the obstruction from the interval endpoints. The formula gives no uniform lower bound independent of the piecewise affine action.
