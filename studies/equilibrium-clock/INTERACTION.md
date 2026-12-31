# The interaction kernel of an efficient clock

[Local experiments](EXPERIMENT.md) · [The question of the ratio](CAPACITY.md)

## 1. A kernel common to a range of centers and lags

Suppose reversible clocks achieve worst squared risk asymptotic to $`1/(nu^2)`$ on $`[b,1]`$ under the hypotheses of [the local experiment theorem](EXPERIMENT.md). Use its three-copy procedure and **rename** the resulting cap $`n`$. Thus $`n`$ now includes all three clocks. Let $`J`$ be a compact interval of positive length in $`(b/2,1/2)`$. Put
```math
 \delta=q-1/q,\quad p=1/(q+1),\quad c=\delta^2 p(1-p)=\delta u.
```
For a stationary trial $`e=(x,y)`$ and $`a\in J`$ use column measures
```math
 \mu=P_a(x,\cdot),\quad \nu=P_a(y,\cdot),\quad d_e=\nu-\mu,
 \quad B=\mathbf1_{\{\nu\ge\mu\}}.
```
Take $`C_\lambda=\mathrm{diag}\lambda-\lambda\lambda^*`$ for a probability vector $`\lambda`$. For a symmetric matrix $`T`$ write $`A_\lambda`$ for the integral operator on $`L^2(\lambda)`$ with kernel
```math
          T_\lambda(v,w)=T(v,w)-(T\lambda)(v)-(T\lambda)(w)+\lambda^* T\lambda .
```
The nonzero eigenvalues are the same with multiplicities as those of $`C_\lambda^{1/2}TC_\lambda^{1/2}`$, by taking the product in either order using the map $`g\mapsto \lambda(g-\lambda^*g)`$ with pointwise multiplication. Its product with its adjoint on Euclidean space is $`C_\lambda`$.

**Claim.** There is one symmetric $`T`$, independent of $`a`$ and the center, such that uniformly for $`a\in J`$,
```math
 \begin{aligned}
  \mathbb E\mathrm{Tr} A_\mu^2&=o(n),
  \\ \mathbb E\sum_v(\mu_v+\nu_v)
     | (T d_e)(v)-\delta(B(v)-1/2)|^2&=o(1),
  \\ d_e^* T d_e&=c+o_{L^2}(1),\qquad
  \mathbb E\|C_\mu T d_e-d_e\|_1=o(1).
 \end{aligned}                                                     \qquad\text{(1)}
```
In particular the same potential difference that measures the sign from one side works on the other. Despite the first line, the trace itself has an extensive variation. For $`a_1<a_2`$ in $`J`$,
```math
 \mathbb E\mathrm{Tr} A_{P_{a_2}(x,\cdot)}
 -\mathbb E\mathrm{Tr} A_{P_{a_1}(x,\cdot)}
            =n(a_2-a_1)(c+o(1)).                                    \qquad\text{(2)}
```
Consequently the combined contributions of eigenvalues bounded away from zero to the traces in (2) are negligible on the $`n`$ scale.

## 2. Avoiding a diagonal restriction of an averaged error

Write $`D_0`$ for the common estimator times $`nu`$ on a slightly enlarged compact interval containing $`2J`$ in its interior. Then
```math
  \mathbb E_t(D_0-nut)^2=nt+o(n),\qquad
  \partial_t\mathbb E_tD_0=nu+o(n).
```
Repeat (3)–(5) of [the score argument](EXPERIMENT.md#2-equality-in-the-response-bound) with $`D_0`$ as test. Indeed the integrated squared norm of the gradients is at most $`t+o(1)`$, the inner product with $`z`$ is $`tu+o(1)`$, and $`z`$ differs from $`uS`$ by a vanishing integrated mean square. With $`S_e^r=1-2\mathbf1_{\{P_r(y,\cdot)\ge P_r(x,\cdot)\}}`$ this gives
```math
 \int_0^t \mathbb E_{e,v\sim P_r(x,\cdot)}
     |(D_0 d_e^{t-r})(v)-S_e^r(v)|^2\,dr=o(1),                    \qquad\text{(3)}
```
where the superscript on $`d`$ indicates its lag. It also gives $`\mathrm{Var}_t(D_0)=nt+o(n)`$, variance of its conditional mean given the initial point $`o(n)`$, and variance $`nr+o(n)`$ of the martingale at any intermediate time $`r`$. All follow by integrating the squared gradients, uniformly.

Given a stationary middle point $`x`$ let the readings be independently sampled from $`P_l(x,\cdot),P_r(x,\cdot)`$ with $`l+r=t`$. The expected variance of $`D_0`$ conditional on $`x`$ and the first reading is $`nr+o(n)`$ by the last part of the martingale. The corresponding expression with the second reading fixed is $`nl+o(n)`$ by symmetry. For independent variables, the sum of those two conditional variances averaged over the readings is the variance given $`x`$ plus the mean square of the kernel centered in both variables. This follows by subtracting the mean and the two one-variable projections. Thus that last mean square averaged over $`x`$ is $`o(n)`$.

The estimate (3) by itself says little about $`r=t/2`$. Choose $`d>0`$ so small that $`2J+[0,2d]`$ is inside the enlarged interval. With $`\alpha,\beta`$ independent uniforms on $`[0,d]`$ take
```math
       T=-\frac\delta2\,\mathbb E_{\alpha,\beta}
                                P_\alpha D_0 P_\beta^* .             \qquad\text{(4)}
```
This is an ordinary matrix computed in advance. It needs no additional observation. For the first line of (1), centering in the two variables under $`\mu`$ passes through the extra transitions if centering on the far side is under $`P_{a+\alpha}(x,\cdot)`$ and $`P_{a+\beta}(x,\cdot)`$ respectively. Apply Jensen to the last variance conclusion.

For the second line under $`\mu`$, evaluate the gradient at time $`a+\beta`$ and the reading after time $`a+\alpha`$. The joint density of these two times is bounded by $`1/d^2`$. Integrating (3) in $`t`$ controls the full rectangle. The later sign can be replaced in mean square by $`S_e^a`$ on the same walk by [interior persistence](RECIPROCITY.md#1-a-binary-decision-that-survives-further-observation-noise). Trials that hold have negligible mass. Jensen now gives the claim under $`\mu`$, and reversing the edge gives it under $`\nu`$ since ties have vanishing probability. Finally the uniform interior two-value estimate gives
```math
     \mathbb E\|d_e-\delta\mu(B-p)\|_1=o(1),\quad
           \mu(B)=p+o_{L^1}(1),\quad \nu(B)=1-p+o_{L^1}(1).
```
This proves the last line of (1), using boundedness for the sign terms.

Since $`\mathbb E \mu=\pi`$, only $`-\mathbb E\mu^*T\mu`$ varies in the trace. Its derivative is $`n\mathbb E d_e^*T d_e`$, by the backward equation at the center and reversibility. This proves (2). In particular $`\sum_{|\lambda|\ge\epsilon}|\lambda|\le\epsilon^{-1}\mathrm{Tr} A_\mu^2`$ for fixed $`\epsilon>0`$ proves the final observation.

## 3. An eigenvalue along a mixture of the two laws

Let $`\lambda=(1-\theta)\mu+\theta\nu`$ with $`0<\theta<1`$, $`m=p+u\theta`$ and $`g=d_e/\lambda`$ pointwise within the class. For each such fixed $`\theta`$,
```math
 \mathbb E\|A_\lambda g-[1+c\theta(1-\theta)]g\|_{L^2(\lambda)}^2\to0,
 \qquad
 \|g\|_{L^2(\lambda)}^2=\frac{u^2}{m(1-m)}+o_{L^1}(1).             \qquad\text{(5)}
```
Indeed the two values imply that $`g`$ is within vanishing mean $`L^1(\lambda)`$ error of $`u(B-m)/(m(1-m))`$. This follows by multiplying through by $`\lambda`$ and using the formula for $`d_e`$. Both are bounded for fixed $`\theta`$, so this is true in mean square as well. The mean of $`g`$ is zero. The operator applied to $`g`$ is $`T d_e`$ centered under $`\lambda`$, within vanishing mean square of $`\delta(B-m)`$ by (1). Now $`\delta m(1-m)/u=1+c\theta(1-\theta)`$ proves (5). Thus the distance from that number to the spectrum goes to zero in probability by diagonalization.

This argument also works for a sufficiently slowly vanishing $`\theta_n`$ by diagonal selection. At $`\theta=0`$ we have the last estimate in (1) in total variation. If $`(\nu/\mu)^2`$ is uniformly integrable under the joint law of the trial and the $`\mu`$ observation, (5) holds there as well, with eigenvalue one. That extra assumption is not part of the clock problem. In general the first moment of a likelihood ratio can be well controlled even when its second moment is large.

## 4. A balance over one trial

There is also a signed constraint. Write $`\Delta C=C_\nu-C_\mu`$. For $`a_1<a_2`$ fixed in $`J`$,
```math
  \int_{a_1}^{a_2} \mathbb E \mathrm{Tr}(T\Delta C T\Delta C)\,da
                         =2c(a_2-a_1)+o(1).                         \qquad\text{(6)}
```
Indeed, at a fixed center the covariance derivative satisfies
```math
 \partial_a C_\mu
       = n\mathbb E_{y\mid x}(\Delta C+d_e d_e^*) .
```
Differentiate $`\mathbb E\mathrm{Tr}(T C_\mu T C_\mu)`$ and reverse edges to obtain
```math
 n\mathbb E\big[2d_e^*T C_\mu T d_e-\mathrm{Tr}(T\Delta C T\Delta C)\big].
```
The first quadratic form tends in mean to $`\delta^2p(1-p)=c`$ by (1). The endpoint values of the differentiated function are $`o(n)`$, proving (6). $`\square`$

The integrand in (6) can have either sign for indefinite symmetric matrices. In particular (6) does not give control of every term of a spectral expansion by its sum. Also the eigenvalue in (5) is strictly **above** one at any fixed interior mixture. A proposed bound of one at actual centers would have to distinguish those from mixtures. The calculations give no such bound yet.
