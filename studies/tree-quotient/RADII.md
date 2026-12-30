# The probability estimates for splitting a tree

[Address construction](SPLIT.md) · [Necessary condition](BOX.md)

## 1. Lattice convention

For center $`c_N`$ and covariance $`N\Sigma`$ with fixed positive definite $`\Sigma`$ in dimension $`k`$, use the Gaussian density at integer sites restricted to the indicated lattice coset, multiplied by its covolume, then normalized. We use only the full lattice and the cosets with prescribed parity of the sum of coordinates. The latter have covolume two. The normalizing divisor tends to one uniformly in the center, by Riemann sums on the scale $`\sqrt N`$ and Gaussian tails. For the parity cosets one may pair nearest sites of opposite parity along the first coordinate. Centers changed by $`o(\sqrt N)`$ or matrices $`\Sigma`$ changed by $`o(1)`$ give total variation error $`o(1)`$ on the same coset. Compare the masses on a fixed multiple of $`\sqrt N`$ about the center and then let the multiple grow. Dimension zero means a point mass. Negative completed depths when the means are positive linear in $`N`$ have negligible mass and can be reassigned arbitrarily.

We give the local estimates to specify exactly which periodicity is used. The Fourier inversion method is standard, as in [Lawler and Limic, *Random Walk: A Modern Introduction*, Chapter 2](https://www.math.uchicago.edu/~lawler/srwbook.pdf#page=25).

## 2. Walk depths

For probabilities $`a=(a_i)_{i=1}^k`$ and the walk on $`k`$ trees, let $`D_n`$ denote its depth vector from the starting point after $`n`$ steps. Then in total variation,

```math
 D_n\ \sim\ \text{lattice Gaussian on }\sum_i x_i\equiv n\pmod 2,
 \qquad c_n=n u a,\quad \Sigma_a=\mathrm{diag}(a)-u^2 a a^{\mathsf T}.\qquad\text{(1)}
```

Here and below $`\sim`$ for laws means their total variation distance tends to zero. Since $`0< u<1`$, the covariance is positive definite by weighted Cauchy–Schwarz.

First take independent free increments equal to $`e_i`$ or $`-e_i`$ with probabilities $`a_i b/d`$ and $`a_i/d`$. Their one-step characteristic function $`\chi`$ has modulus one only at $`0`$ and $`(\pi,\ldots,\pi)`$ modulo $`2\pi`$, by equality in the triangle inequality on all the phases $`\exp(\pm i\theta_j)`$. At zero,

```math
       \log\chi(\theta)=i u a^{\mathsf T}\theta
                     -\tfrac12\theta^{\mathsf T}\Sigma_a\theta
                     +O(|\theta|^3).
```

In a small fixed neighborhood, $`|\chi(\theta)|^n\le e^{-c n|\theta|^2}`$. After scaling by $`\sqrt n`$ and centering, dominated convergence in the Fourier integral gives the Gaussian density with uniform absolute error $`o(n^{-k/2})`$ in the lattice mass. Uniformity follows because the remaining phase depending on the site has modulus one. The other neighborhood gives the identical term multiplied by $`(-1)^{n-\sum x_i}`$, and the rest is exponentially small. Thus the correct lattice factor is two. Summing over a central box and using the second moment outside proves (1) for the free sum.

Couple the walk to this sum by reflection of negative proposals at zero. At time $`j`$ the event of any zero coordinate has probability $`O(e^{-c j})`$, since the free position there must be nonpositive. After the first $`\lfloor n^{1/4}\rfloor`$ steps all further reflections can therefore be ignored at vanishing error. Condition on those initial steps. The remaining free sum has the just proved local limit and the bounded initial displacement changes the predicted center by $`O(n^{1/4})`$ while putting the parity in exactly the right class. Section 1 gives (1).

## 3. The distribution inside one group

Consider the first $`s-1`$ components of a random coordinate unit vector with probabilities $`\gamma_1,\ldots,\gamma_s>0`$. The last choice gives zero in these components, so its characteristic function has modulus one only at zero on the torus. The covariance $`V`$ of [the address construction](SPLIT.md#1-statement-and-plan) is positive definite. Take independent copies with coefficients one and $`J`$ for fixed $`J`$, with total coefficient sum $`T`$, a positive lower bound on the fraction of singleton positions, and sum of squared coefficients $`T/u+o(T)`$. The resulting lattice law is within $`o(1)`$ in total variation of the full-lattice Gaussian with center $`T\gamma_{< s}`$ and covariance $`(T/u)V`$.

Indeed the singletons alone give exponential decay on the complement of a neighborhood of zero and the bound $`e^{-c T|\theta|^2}`$ within it. The logarithmic Taylor expansion of the product at zero has linear term from the coefficient sum, quadratic term from the sum of squares and error $`O_J(T|\theta|^3)`$. The same argument as in Section 2 proves the claim with only one contributing neighborhood.

## 4. Conditioning on the group totals

Apply (1) to the target vector $`\beta`$. In each group use the total $`t_i`$ and all but the last depth as coordinates. This change is unimodular. The parity constraint becomes just $`\sum_i t_i\equiv n\pmod 2`$. In the corresponding continuous normal law, the totals have center $`n u\alpha`$ and covariance $`n\Sigma_\alpha`$. Subtract $`\gamma_{< s}t_i`$ from the retained depths in each group. The resulting deviations are independent across groups, independent of the totals, centered and have covariance

```math
                            n\alpha_i V_i .
```

To check this, the linear subtraction annihilates the rank-one part $`-u^2\beta\beta^{\mathsf T}`$ of the covariance in every row for a deviation. The diagonal part then gives zero covariance with the group sum and the stated within-group matrix. Gaussianity gives independence.

This factorization transfers to the lattice approximation. In the integer coordinates consisting of totals and retained depths, the continuous joint density factors into the density of the totals and the within-group densities shifted by $`\gamma_{< s}t_i`$. Each inner full-lattice normalizer tends to one uniformly in its shift by Section 1. The only factor two belongs to the outer totals. Finally, on $`|t_i-nu\alpha_i|\le A\sqrt n`$ for fixed $`A`$, replacing $`n\alpha_i`$ by $`t_i/u`$ in each inner covariance costs vanishing total variation uniformly. The complement has probability tending to zero as $`A`$ increases. This proves the precise joint approximation used in [the construction](SPLIT.md#4-returning-to-a-random-observation-time).
