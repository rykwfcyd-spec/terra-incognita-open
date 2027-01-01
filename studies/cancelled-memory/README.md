# Population memory invisible to every product at distinct times

<!-- summary:start -->
**In short.** Two kinds of individuals can cancel every product of centered counts taken at distinct times. Squared counts still reveal memory. With dependence first appearing at three times, cancellation raises the observation scale from the population size to its fourth power.

`self-checked` · `proof` · `partly known` · [Laws, hidden states and energy](../../README.md#laws-hidden-states-and-energy) · [what the labels mean](../../README.md#labels)
<!-- summary:end -->

## A population that hides every multilinear signal

For each of $N$ independent people draw a fresh latent state at each time from a finite distribution $\pi_i$ of full support. A sign $X_{it}$ has conditional mean $g_i(S_{i,t-1},S_{it})$ with $|g_i|\le\rho<1$. Given the states, draw signs independently. Only the number $K_t$ of positive signs is observed. Blocks separated by a skipped time are independent.

Let $C_i$ act by averaging against kernel $g_i$ in $L^2(\pi_i)$. The moment of $j$ consecutive signs is $\mu_{ij}=\langle1,C_i^j1\rangle$. Fix $k\ge3$ and assume all moments of lengths one through $k-1$ vanish. Every set of fewer than $k$ signs of one person is independent and fair, since each nonempty subproduct splits into consecutive runs with zero expectation.

On $k$ uniform states take an orthonormal basis starting with the constant. Let $C_i$ cycle that basis with factor $a>0$ at each step and sign $\sigma_i$ on the return step. Take $ka<1$ so the kernel bound follows by Cauchy–Schwarz. The joint state and sign chain has positive transitions. Moments vanish except at multiples of $k$, where $\mu_{i,rk}=x_i^r$ with $x_i=\sigma_i a^k$.

Give half the people each sign of the cycle. Expand any nonempty product of $Y_t=(2K_t-N)/\sqrt N$ at distinct times. A contributing assignment to people must split each consecutive stretch into blocks of $k$ identical labels. Each block chooses a label freely, even next to another with the same label. Its summed factor is $\sum_i x_i=0$. Yet for $P_2=(Y^2-1)/\sqrt{2-2/N}$,

$$
E\prod_{t=1}^k P_2(K_t)
=\frac{\sum_{i<j}x_ix_j}{\binom N2^{k/2}}
=\frac{-Na^{2k}}{2\binom N2^{k/2}}.
$$

Indeed the same unordered pair must occur at every time. This population has memory even though every pair of times is independent.

## How long must the record be?

Allow different kernels for every person and population size. Write $M_j=N^{-1}\sum_i\mu_{ij}$ and $B=N^{-1}\sum_i\mu_{ik}^2$, with $B$ bounded below by a positive constant. Define

$$
s^2=\sum_{j=k}^{2k-1} N^{2-j}M_j^2
 +N^{2-2k}\big[(M_{2k}-B)^2+(5\cdot2^{k-2}-2)B^2\big].
$$

For $T\ge2k$ observations the least total variation distance from the true law $P$ to a first-order count chain with the same initial distribution is of order $\min(1,\sqrt T s)$ uniformly as $N$ grows. The transition rule may vary with time. If $\sqrt T s\to b$ the distance tends to $2\Phi(b/2)-1$, with $\Phi$ the standard normal distribution function and limit one at infinity.

For identical positive cycles the transition scale is $N^{k-2}$. For balanced cycles $M_{2k}=B=a^{2k}$ and all earlier averages vanish, so the scale is $N^{2k-2}$. At $k=3$ these are $N$ and $N^4$.

## Proof

[The path calculation](PROOF.md) derives the coefficient from overlapping runs, bounds the contribution from all longer windows, and compares the resulting likelihood with every first-order chain. The argument uses the run factorization of [one-dependent processes](https://arxiv.org/abs/0904.3740) and the [orthogonal count polynomials](https://arxiv.org/abs/1802.07122).
