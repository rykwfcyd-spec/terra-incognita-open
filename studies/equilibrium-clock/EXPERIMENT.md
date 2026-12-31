# From a single efficient lag to a Gaussian experiment at every shorter lag

[Joint budgets](CAPACITY.md) · [Two-edge response](RECIPROCITY.md)

## 1. Conclusions

Take any sequence of stationary reversible finite chains with generator $`n(K-I)`$ for a stochastic matrix $`K`$. The exit rate in each state is at most $`n`$. The number $`M`$ of states satisfies
```math
 n\to\infty,\quad (\log M)/n\to u\log q,\qquad
 1\lt q<\infty,\quad u=(q-1)/(q+1).
```
Let $`P_s=\exp(ns(K-I))`$, $`p_s(v,x)=\pi_v P_s(v,x)`$, and let $`F(s)`$ be the Fisher information for $`s`$ in this observation of two states. Restrict to stationary support and pairs within one communicating class. Write
```math
 Z_s=\frac{s}{u\sqrt n}\partial_s\log p_s,\qquad
 C_s=\frac{N_s-ns}{\sqrt n},
```
where $`N_s`$ counts all trials of $`K`$ on the interval, including self-transitions, in a Poisson realization at rate $`n`$. A subscript on $`Z`$ specifies the function of a pair, even if the pair is drawn at a different lag.

**Theorem.** Suppose there is a sequence $`t=t_n\to1`$ with $`F(t)\sim nu^2`$. This follows in particular from a worst squared risk asymptotic to $`1/(nu^2)`$ on any fixed interval $`[b,1]`$, $`0<b<1`$. Then throughout any compact subinterval of $`(0,1)`$ we have the following conclusions, uniformly in $`s`$.

- $`F(s)\sim nu^2/s`$. Under $`p_s`$, $`Z_s`$ approaches $`N(0,s)`$.
- For each fixed $`H<\infty`$,
```math
 \mathbb E_s\sup_{|h|\le H}
 \left|\frac{p_{s+h/\sqrt n}}{p_s}
       -\exp\left(\frac{hu}{s}Z_s-\frac{h^2u^2}{2s}\right)\right|\to0.
                                                               \qquad\text{(1)}
```
The two-state experiment with unknown $`|h|\le H`$ and the observation of a single $`N(uh,s)`$ variable can be converted into each other by randomizations with vanishing worst total variation error.
- Given both readings, the centered count $`C_s-uZ_s`$ has conditional law approaching $`N(0,s(1-u^2))`$ weakly in probability. Its conditional moment generating function converges in mean at every fixed real argument. The conditional centering is exact.

Under the worst-risk premise there is also a **single symmetric estimator** from three independent copies of the clock with
```math
    \mathbb E_s(\widehat s-s)^2\sim s/(3nu^2),\qquad
    \partial_s\mathbb E_s\widehat s=1+o(1)                       \qquad\text{(2)}
```
uniformly on any prescribed compact subinterval of $`(b,1)`$. The resulting product has rate cap $`3n`$ and at most $`M^3`$ states. The procedure uses all three copies in the final estimate. None is reserved solely for estimating the scale.

## 2. Equality in the response bound

At time $`r>0`$ the triple $`(x,y,v)`$ has law $`\pi_x K(x,y) P_r(x,v)`$. Think of $`v`$ as the initial state, $`x`$ the current state and $`y`$ a possible update. Use $`\langle\cdot\rangle_r`$ for this expectation. Define
```math
 R=P_r(y,v)/P_r(x,v),\quad z=(1-R)/(1+R),\qquad
 S=1-2\mathbf1_{\{R\ge1\}}.
```
For a fixed test $`D(v,w)`$ at horizon $`a`$, write $`m_D(a)=\mathbb E_a D`$ and use the gradient
```math
 W_r(v,x,y)=P_{a-r}D(v,\cdot)(y)-P_{a-r}D(v,\cdot)(x).
```
Reversing $`x,y`$ in the integral and using the generator derivative, then using the variance identity for the martingale $`P_{a-r}D(v,\cdot)(X_r)`$, gives
```math
 \begin{aligned}
 \langle z W_r\rangle_r&=\langle W_r\rangle_r=m_D'(a)/n,
 \\ n\int_0^a\langle W_r^2\rangle_r\,dr&=\mathbb E_a\mathrm{Var}(D\mid v).
 \end{aligned}                                                   \qquad\text{(3)}
```
For the first line the weight ratio on reversal is $`R`$ and $`W_r`$ changes sign. For the second, the integral counts the squares of all jumps. At fixed $`a`$ apply (3) to the score at $`a`$, keeping the test fixed in the derivative. Cauchy–Schwarz and the [entropy loss calculation](ACTIVITY.md#2-traffic-and-information) yield
```math
 F(a)\le\frac{n}{a^2}\int_0^a \langle z^2\rangle_r\,dr,\qquad
 \int_0^a\langle\psi(z^2)\rangle_r\,dr\le(\log M)/n,\quad
 \psi(w)=2\sqrt w\mathrm{atanh}\sqrt w.                     \qquad\text{(4)}
```
Self-transitions contribute zero to both integrals. At $`a\to1`$ the upper bound for $`F(a)`$ is $`(1+o(1))nu^2`$ by convexity. A worst-risk bound as in the theorem gives bias $`O(n^{-1/2})`$. The mean value theorem on $`[1-n^{-1/4},1]`$ and Cauchy–Schwarz against the score therefore give the stated Fisher premise.

Take $`a=t`$ and $`D=(t/u)\partial_t\log p_t`$. Then $`\mathbb E_t[D\mid v]=0`$, $`\mathbb E_t D^2\sim n`$ and $`m'_D(t)\sim nu`$. In (4) both inequalities and Jensen must be asymptotic equalities. Since $`\psi(u^2)=u\log q`$ and the quadratic term of the power series is strictly positive, the integrated mean square of $`z^2-u^2`$ tends to zero. Thus
```math
 \int_0^t\langle |z-uS|^2+|W_r-S|^2\rangle_r\,dr=o(1).             \qquad\text{(5)}
```
The second assertion follows on expanding the square using (3).

For $`s<t`$ put $`D_s(v,x)=P_{t-s}D(v,\cdot)(x)`$. In (3) applied to $`D_s`$ at $`s`$, the gradients up to $`s`$ are exactly the same and the initial mean given $`v`$ is zero. Consequently
```math
 \mathbb E_s D_s^2=n(s+o(1)),\qquad m'_{D_s}(s)=m'_D(t).
```
Cauchy–Schwarz gives the lower bound for $`F(s)`$, and (4),(5) the matching upper bound. Equality to leading order gives
```math
           \mathbb E_s|Z_s-D_s/\sqrt n|^2=o(1) .                  \qquad\text{(6)}
```
All errors here and below are uniform on the stated compact intervals.

## 3. The score and the trial count

Differentiating the Poisson series gives
```math
       u Z_s=\mathbb E_s[C_s\mid X_0,X_s].                       \qquad\text{(7)}
```
In particular $`Z_s,C_s`$ have bounded absolute exponential moments of each fixed order by Jensen and the Poisson formula. For the covariance calculation we need
```math
 \int_0^t \mathbb E_{v,x}\left|
            \sum_y K(x,y) S(v,x,y)-u\right|\,dr=o(1).             \qquad\text{(8)}
```
Indeed (5) implies $`R=q^{-1}+(q-q^{-1})\mathbf1_{\{R\ge1\}}+o_{L^1}(1)`$ in the integrated triple law. To see uniform integrability, weight that law by $`(1+R)/2`$. In the new law the same absolute-value concentration of $`z`$ holds by reversal. Multiply the desired error by $`2/(1+R)`$ and use the continuous expressions $`1-z`$ and $`1+z`$ on either sign region. Next,
```math
 \sum_y K(x,y)R-1=\frac{\partial_r\log P_r(x,v)}{n}
```
has expected absolute value at most $`(nr)^{-1/2}`$ by the Poisson score identity. It follows that the conditional probability of $`R\ge1`$ given $`x,v`$ tends in integrated mean to $`1/(1+q)`$, proving (8).

Under the stationary construction, $`D_s/\sqrt n`$ is the compensated sum of $`W_r/\sqrt n`$ over trial marks up to time $`s`$. Its initial value vanishes by construction. Replacing $`W_r`$ by $`S`$ costs $`o(1)`$ in $`L^2`$ by the compensated integral isometry and (5). With $`C_s`$ the compensated sum of $`1/\sqrt n`$, we get
```math
              (Z_s,C_s)\ \Longrightarrow
      \ N\left(0,s\begin{pmatrix}1&u\\u&1\end{pmatrix}\right).       \qquad\text{(9)}
```
For detail, take a real linear combination with mark $`J=\alpha S+\beta`$ before scaling. For its compensated sum $`U`$ divided by $`\sqrt n`$, the expectation of $`e^{iU_r}`$ has derivative
```math
 n\mathbb E\left[e^{iU_{r-}}
        \sum_y K(X_{r-},y)(e^{iJ/\sqrt n}-1-iJ/\sqrt n)\right].
```
Taylor expansion and (8) replace this derivative by $`-(\alpha^2+2u\alpha\beta+\beta^2)\mathbb E e^{iU_r}/2`$ with integrated absolute error $`o(1)`$. This proves the characteristic function claim. Uniform convergence with variable $`s`$ can throughout be read along arbitrary sequences $`s\to s_0`$ inside the compact interval.

## 4. From scores to likelihoods

The count alone supplies the change of law in the full experiment of the count and the successive states. For $`s'=s+h/\sqrt n`$ the weight and its logarithmic derivative in $`h`$ are
```math
 A_h=e^{-h\sqrt n}\left(1+\frac h{s\sqrt n}\right)^{N_s},
 \qquad B_h=(C_s-h)/s'.
```
For bounded $`h`$ the weight differs from $`\exp(h C_s/s-h^2/(2s))`$ by $`o(1)`$ in every fixed finite $`L^p`$, also for the supremum of the difference. Expand its logarithm, with remainder $`O((1+|C_s|)/\sqrt n)`$, and use the moment bounds. Given the pair, the conditional mean of $`A_h`$ is $`L_h=p_{s'}/p_s`$.

Under the new law the first two moments of the **old** score $`Z_s`$ are those of $`N(uh,s)`$ up to $`o(1)`$ by Gaussian tilting in (9). Moreover
```math
 \frac u{s'}\mathbb E_{s'} Z_s Z_{s'}
   =\mathbb E_s A_h B_h Z_s=u+o(1).
```
This follows by conditioning the logarithmic derivative on the pair, then using (9) with the same tilt. At $`s'`$ the variance of $`Z_{s'}`$ is $`s'+o(1)`$ by (4)–(6), with mean zero. Hence
```math
               \mathbb E_{s'}|Z_{s'}-Z_s+uh|^2=o(1) .             \qquad\text{(10)}
```
This step uses efficiency at all the neighboring lags. Joint weak convergence (9) alone would not identify the conditional experiment.

Write $`G_h`$ for the exponential in (1). Since $`\partial_h L_h=L_h u Z_{s'}/s'`$, (10) gives
```math
  \sup_{|h|\le H}
  \mathbb E_s |\partial_h L_h-L_h\partial_h\log G_h|=o(1).
```
On $`|Z_s|\le R`$ both $`G_h`$ and its reciprocal are bounded in terms of $`R,H`$ and the compact interval. Integrate the derivative of $`L_h/G_h`$ from zero. On the complement use bounded moments of $`\sup_{|h|\le H} G_h`$ and of $`\sup_{|h|\le H} L_h`$, the latter by conditioning the supremum of $`A_h`$. Sending $`R`$ to infinity proves (1), even in each fixed finite $`L^p`$ by the same bounds.

For the randomizations, couple $`Z_s`$ under $`p_s`$ monotonically with $`Y\sim N(0,s)`$, breaking ties by an independent uniform random variable. By (9) their difference tends to zero in probability. The Gaussian likelihoods $`G_h(Y)`$ therefore differ from $`L_h`$ in mean by $`o(1)`$ uniformly, by the exponential bounds. Use the two conditional laws of the coupled pair of observations under the base parameter as kernels. The total variation errors in either direction are bounded by half the mean absolute likelihood difference.

Finally take $`h=s\sqrt n(\exp(r/\sqrt n)-1)`$ at fixed real $`r`$. Then
```math
 \mathbb E_s[e^{r(C_s-uZ_s)}\mid X_0,X_s]
 =e^{-ruZ_s+ns(e^{r/\sqrt n}-1-r/\sqrt n)} L_h
 =e^{r^2s(1-u^2)/2}+o_{L^1}(1).
```
Here we used (1) in $`L^2`$ and the exponential moments. This proves the conditional assertion. For weak convergence take a further subsequence with almost sure convergence at every rational argument and $`s`$ converging. Bounds at positive and negative integers give tightness and allow passing all rational exponential moments to weak limits, identifying the Gaussian.

## 5. One estimator over an interval

Suppose now a pilot estimator with worst risk $`O(1/n)`$ on $`[b,1]`$ is available, as under the worst-risk premise. It can be symmetrized by reversibility. Take the median of the three independent pilots and clip to the prescribed interval $`I\subset(b,1)`$. For its error $`E`$ multiplied by $`\sqrt n`$ we have
```math
               \Pr_s(|E|>z)\le\min(1,C/z^4)
```
since two of the three errors must be large. Round the clipped median to the nearest point $`c`$ of a fixed grid with spacing $`K_0/\sqrt n`$, first with $`K_0`$ large and fixed. The relevant points are inside a slightly larger compact interval for large $`n`$. Use the estimator
```math
            c+\frac{1}{3u\sqrt n}\sum_{j=1}^3 Z_c^{(j)}
```
projected onto $`[c-2K_0/\sqrt n,c+2K_0/\sqrt n]`$.

Compare to the expression with $`s`$ in place of $`c`$ and no projection. On $`|E|\le K_0/2`$ only a bounded number of grid points with $`|c-s|\le K_0/\sqrt n`$ can be selected. Before projection the squared difference multiplied by $`n`$ has expectation $`o(1)`$ on this event, by summing (10) for the candidates with the true law at $`s`$. Projection is contractive, and projecting the comparison expression has a cost bounded on the same scale by the second-moment tail of $`|\sum_j Z_s^{(j)}/(3u)|`$ beyond $`K_0`$, uniformly small by (7). On the remaining event the projected estimator has scaled absolute error at most $`|E|+5K_0/2`$. The tail bound gives expected scaled squared error $`O(K_0^{-2})`$ there, and the comparison expression also has vanishing tail cost by Cauchy–Schwarz. Let $`K_0\to\infty`$ sufficiently slowly. This yields uniform $`o(n^{-1/2})`$ root mean squared difference from the comparison expression. Its exact covariance with the product score is $`s F(s)/(nu^2)\to1`$. The product score has norm $`O(\sqrt n)`$, so both conclusions of (2) follow. $`\square`$

## 6. Relation to earlier work

[Prech et al.](https://arxiv.org/abs/2406.19450) study asymptotically accurate time estimation with a record of visited states. [Catana, Bouten and Guță](https://arxiv.org/abs/1407.5131) obtain Gaussian limits for continuous-time quantum Markov output in a long-time regime. Conditional scores, local asymptotic normality and coupling of experiments are established methods. [Pollard's discussion of the Kagan–Shepp example](https://arxiv.org/abs/1107.3797) illustrates why preserving Fisher information in itself is a weak criterion for sufficiency.

The claim here concerns varying finite machines, with only two readings. The sharp entropy and activity constraint at a single lag controls every interior lag, including the full conditional count law on its central limit scale. There is no assumed mixing rate or regularity uniform in machine size. Two questions remain open here. Is efficiency attainable for every $`q`$? Is the local Gaussian approximation uniform up to lag one?
