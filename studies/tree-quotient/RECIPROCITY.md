# Reversing relative entropy on the Poisson boundary

[Two-value theorem](CONVERSE.md) · [A related argument with a clock](../equilibrium-clock/NEIGHBORHOODS.md)

## 1. A global consequence of equality

Use a symmetric generating probability $`\mu`$ on a countable group. On the full Poisson boundary with hitting measure $`\nu`$ let $`\nu_x=x_*\nu`$, $`K_x=d\nu_x/d\nu`$. Suppose each step $`s`$ of positive mass satisfies
```math
                       K_s\in\{q,1/q\}\quad\text{almost surely}
```
with $`q>1`$ independent of $`s`$. This is the criterion for equality in the sharp spectral entropy bound when $`\mu`$ has finite entropy.

**Theorem.** For all $`x,y\in G`$,
```math
                    D(\nu_x\Vert\nu_y)=D(\nu_y\Vert\nu_x).\qquad\text{(1)}
```
There is no length assumption. The statement for neighboring points follows immediately from normalization. The issue is the comparison across an arbitrary word.

For each directed step $`e=(x,xs)`$ put $`A_e=\{d\nu_{xs}/d\nu_x=q\}`$. Then for any two directed steps $`e=(x,xs), b=(y,yt)`$,
```math
       \mathrm{Cov}_{\nu_x}(\mathbf1_{A_e},\mathbf1_{A_b})
          =\mathrm{Cov}_{\nu_y}(\mathbf1_{A_e},\mathbf1_{A_b}).\qquad\text{(2)}
```
In particular, the response of the probability of one event to the other move is reciprocal.

## 2. Two martingales

Write
```math
 L=\log q,\quad p=1/(1+q),\quad m=(1-2p)L,\quad
 D(x)=D(\nu\Vert\nu_x)=-\int\log K_x\,d\nu .
```
All these divergences are finite since ratios multiply along a finite word. Each high set has native probability $`p`$, and the random step at each fixed typical boundary point has probability $`p`$ of giving the high ratio by stationarity. The cocycle rule gives
```math
                 D(xs)-D(x)=-\int\log K_s\,d\nu_{x^{-1}} .\qquad\text{(3)}
```
Consequently $`D`$ has mean increment $`m`$ under right multiplication by a random step and the increments have absolute value at most $`L`$. It also has mean increment $`m`$ under **left** multiplication, by (3) with the two factors interchanged and stationarity of $`\nu`$ for the inverted law.

For the right walk $`X_n`$ it follows that $`D(X_n)-nm`$ and $`D(X_n^{-1})-nm`$ are martingales. Their second moments agree since $`X_n`$ and $`X_n^{-1}`$ have the same law. The bound on increments of $`D`$ gives
```math
              \mathbb E (D(X_n^{-1})-nm)^2\le n(L^2-m^2).
```
For the second martingale the uncentered increment at step $`s`$ is $`f_s(X_i^{-1})`$ with
```math
                     f_s(x)=D(s^{-1}x)-D(x).
```
Each $`f_s`$ is harmonic under right multiplication by the mean increment identity. Orthogonality of martingale differences and inversion of $`X_i`$ in law give
```math
              \sum_{i=0}^{n-1}\sum_s\mu(s)\mathbb E f_s(X_i)^2\le n L^2 .
```
The inner sum is nondecreasing since $`f_s(X_i)`$ is a martingale. Thus it is bounded by $`L^2`$ at every time, and every $`f_s(X_i)`$ for a supported step converges in $`L^2`$.

## 3. A forced equality in Cauchy–Schwarz

The limit of $`f_s(X_i)`$ is invariant under deleting any initial segment of the path of **positions**. It is therefore a function $`F_s`$ of the full Poisson boundary. In particular
```math
             \sum_s\mu(s)\int F_s^2\,d\nu\le L^2,\qquad
                         f_s(x)=\int F_s\,d\nu_x .\qquad\text{(4)}
```
For the second identity, condition the martingale limit on reaching $`x`$ at a fixed time of positive probability. Deleting that initial portion leaves the same invariant variable with boundary law $`\nu_x`$. Every $`x`$ is accessible. This is where fullness of the boundary matters. It would be unwarranted to identify the limit with a function on an arbitrary stationary space.

Now $`f_s(1)=m`$ and $`f_s(s)=-m`$. Thus the two integrals of $`F_s`$ under $`\nu,\nu_s`$ are **exactly** those of $`-\log K_s`$. But $`-\log K_s`$ is a linear combination of $`1,K_s`$ since the latter takes two values. Hence $`F_s+\log K_s`$ is orthogonal to $`-\log K_s`$ in $`L^2(\nu)`$, and
```math
                  \int F_s^2\,d\nu=L^2+\int(F_s+\log K_s)^2\,d\nu .
```
Equation (4) forces equality for each $`s`$. Consequently $`f_s(x)=-\int\log K_s\,d\nu_x`$. By (3) this says the functions $`D(x)`$ and $`D(x^{-1})`$ have identical increments under each right multiplication. Both vanish at identity. Translation of the resulting identity gives (1).

For (2), let $`d_e=\nu_{xs}-\nu_x`$ and $`l_e=\log(d\nu_{xs}/d\nu_x)`$, similarly for $`b`$. Taking an alternating difference of (1) in the two arguments gives $`\int l_e\,d_b=\int l_b\,d_e`$. Use $`l_e=L(2\mathbf1_{A_e}-1)`$ and $`d_e=(q-1/q)(\mathbf1_{A_e}-p)\nu_x`$ and cancel the common factor. $`\square`$

## 4. Scope

The proof only uses the elementary characterization of the Poisson boundary by invariant events of the path of positions, as in [Kaimanovich](https://arxiv.org/pdf/math/9802132#page=3). For the relation to entropy equality see [Gouëzel, Mathéus and Maucourant](https://ems.press/content/serial-article-files/29744#page=7). The argument gives symmetry of a bilinear pairing. Positive semidefiniteness of that pairing does not follow formally from symmetry and is not assumed in (1) or (2).
