# The entropy inequality behind the tree potential

[Boundary equation](TREE-POTENTIAL.md) · [Stationary limits](TREE-LIMIT.md)

Let $`\nu`$ have finite relative entropy on the ends of a $`(b+1)`$-regular tree. For independent rays $`\xi,\eta`$ from $`\nu`$ put $`J_v(\nu)=\mathbb E(\xi|\eta)_v`$, their mean common length measured from $`v`$. Write $`l=\log b`$. Then
```math
 \mathcal F(\nu)=D(\nu\Vert\omega_v)-l\big[J_v(\nu)-J_v(\omega_v)\big]
```
is independent of $`v`$. Indeed the changes in the first two terms cancel by [the adjacent-root formula](TREE-POTENTIAL.md#2-a-potential-for-one-law), and $`J_v(\omega_v)=b/(b^2-1)`$. The first variation at a positive bounded density bounded away from zero, for bounded density changes of integral zero, is integration against $`G_v^\nu`$ from that calculation.

**Inequality.** For a constant $`\kappa_b>0`$ and any median vertex $`z`$,
```math
                    \mathcal F(\nu)\ \ge\ \kappa_b D(\nu\Vert\omega_z).       \qquad\text{(1)}
```
In particular the coefficient $`l`$ in the original entropy versus common-length inequality is sharp. Equality in $`\mathcal F\ge0`$ holds precisely for the vertex views. Every vertex view other than $`\omega_v`$ shows sharpness, and the midpoint stationary solutions have strictly positive energy.

## A finite inequality

Write $`d`$ for the number of alternatives, $`e_d`$ for the uniform law, and
```math
 \beta_d=\frac{d-1}{d-2}\log(d-1)\quad(d\ge3),\qquad \beta_2=1 .
```
The inequality
```math
                  D(a\Vert e_d)\ge \beta_d \|a-e_d\|_2^2               \qquad\text{(2)}
```
for probability vectors is exactly the minimizing property of the disordered phase at the critical mean-field Potts temperature. For $`d\ge3`$ the other equality cases have a coordinate $`(d-1)/d`$. See [Cuff et al., Section 2.2](https://arxiv.org/pdf/1204.4503#page=10) for the phase description and the critical constant. Here is a direct proof.

For $`d=2`$ differentiate twice, using $`1/t+1/(1-t)\ge4`$. For $`d=b+1\ge3`$ a minimum of the difference in (2) is interior since bringing a zero coordinate up to $`h`$ changes entropy by $`h\log h+O(h)`$. At an interior stationary point $`\log a_i-2\beta_d a_i`$ is constant. The calculation at the median in [the classification](TREE-POTENTIAL.md#3-the-equation-forced-by-a-stationary-walk) shows that for two values with ratio $`r>1`$ there can only be one large coordinate. The remaining equation is
```math
                 (r+b)\frac{\log r}{r-1}=2\beta_d .
```
The derivative has the sign of $`H(r)=(r+b)(r-1)/r-(b+1)\log r`$, strictly decreasing from zero up to $`b`$ and strictly increasing thereafter to infinity. The equation has at most two roots, and both $`b,b^2`$ work. At $`r=b`$ the coordinates have the form $`(t,(1-t)/b,\ldots)`$ with $`t=1/2`$. The second derivative along this line is $`4-2\beta_d(1+1/b)<0`$ since $`(b+1)\log b>2(b-1)`$, by differentiation. This point cannot minimize. At $`r=b^2`$ direct substitution gives zero difference, as at uniformity. This proves (2).

When $`d=b+1`$ and $`\max a_i\le1/2`$, the difference in (2) is bounded below by a positive multiple of the entropy. Away from uniformity use compactness and the equality cases. At uniformity the entropy divided by the squared norm tends to $`(b+1)/2>\beta_{b+1}`$, by $`b-1/b>2\log b`$.

## Splitting the energy by levels

Root at $`z`$. For each finite ray prefix $`w`$ including the empty prefix let $`m_w`$ be its mass, $`a_w`$ the vector of conditional child masses and $`d_w`$ the number of its children. Ignore terms with zero mass. Then
```math
 D(\nu\Vert\omega_z)
       =\sum_w m_w D(a_w\Vert e_{d_w}),\qquad
 J_z(\nu)-J_z(\omega_z)
       =\frac{b}{b-1}\sum_w m_w^2\|a_w-e_{d_w}\|_2^2 .           \qquad\text{(3)}
```
The first identity is the cylinder chain rule followed by convergence of relative entropy on increasing finite partitions. For the second, the sum of squared masses at depth $`j+1`$ is the sum at depth $`j`$ divided by the number of children there, plus the sum of squared deviations $`m_w^2\|a_w-e_{d_w}\|_2^2`$ at that depth. Add these identities over all positive depths after subtracting the uniform values. Each deviation enters with weight $`1+1/b+\cdots`$. Nonnegativity justifies the exchange.

Thus the root uses exactly $`\beta_{b+1}`$ and has the positive margin proved above. At every other prefix $`m_w\le1/2`$ and $`\beta_{b+1}m_w\le \beta_{b+1}/2<\beta_b`$. For $`b=2`$ this is $`\log2<1`$. For $`b\ge3`$ use $`b/(2(b-1))\le3/4`$ and check $`b=3,4`$ directly, then $`(b-1)^4>b^3`$ for $`b\ge5`$. Applying (2) below the root leaves at least the fraction $`1-\beta_{b+1}/(2\beta_b)`$ of that entropy. This proves (1). $`\square`$

This supplies a coordinate-free sufficient condition for the tightness in [the approximation theorem](TREE-POTENTIAL.md#1-the-result). One can bound just the excess of relative entropy over the shared-path term, using any frame, then recenter each type at a median. In particular, a proposed sequence with a different limiting ratio must fail tightness of this excess if the remaining hypotheses hold. The inequality is a tree version of a logarithmic entropy versus interaction inequality. The finite-dimensional input is classical.
