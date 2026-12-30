# A noisy finite window forces long-lived information

[The lamp](../hidden-mixing/PROOF.md#2-the-circle-machine) · [Qualitative limit and construction](PROOF.md)

## 1. Result

Keep **the same binary record**, including $`\gamma=(3+4\mathrm i)/5`$. Fix once and for all the spacing $`h>0`$ at which its 315 consecutive readings are prescribed. Define a candidate as follows.

- It is a stationary finite or countable Markov chain with a deterministic color. Its 315-reading distribution at spacing $`h`$ differs from the target by at most $`\xi`$ in total variation.
- In continuous time set $`\delta=0`$. Use nonexplosive jump chains of finite stationary mean activity and entropy production at most $`s`$. The lower bound in fact needs just $`D(\pi P_v\,\|\,(\pi P_v)^\top)\le vs`$ for each $`v>0`$, writing $`\pi P_v`$ here for the joint endpoint law. This holds by [the path comparison](PROOF.md#2-taking-an-equilibrium-limit-despite-changes-of-state-space).
- Alternatively take a discrete chain, one step of duration $`\delta=h/m`$ for a positive integer $`m`$, with relative entropy of its stationary one-step law against its transpose at most $`\delta s`$. All lags for this class are multiples of $`\delta`$.

Put $`\varepsilon=s+\xi+\delta`$ in the fixed time units. Use total variation with maximum one and natural logarithms. All constants below may depend on the target and $`h`$. They are independent of the rates, mean activity, masses, number of states and any choice of $`m`$.

**Theorem.** There are positive $`b,c,C`$ such that for every sufficiently small $`0<\varepsilon<1`$ and every candidate, at all available lags $`0\le t\le\varepsilon^{-b}`$, the hidden endpoints satisfy

```math
 \alpha(t)\ge\tfrac14-C\varepsilon^b,\qquad
 \beta(t)\ge1-C\varepsilon^b,\qquad
 H(\pi)\ \ge\ I(t)\ \ge\ c\log(1/\varepsilon). \qquad\text{(1)}
```

In fact one can partition the initial states into at least $`\varepsilon^{-b}`$ parts of nearly uniform probability so that the initial part is recoverable from the later state with probability at least $`1-C\varepsilon^b`$. A single initial partition works throughout the interval. The decoder may depend on the lag. For the same budgets there is a candidate with

```math
 H(\pi)\le C\log(1/\varepsilon),\qquad
 t_{\rm mix}\le C\varepsilon^{-C}. \qquad\text{(2)}
```

Here $`t_{\rm mix}`$ uses the worst-start distance threshold $`1/4`$ as [before](PROOF.md#1-results). Thus the minimum necessary stationary entropy and the minimum endpoint information up to the indicated lags both have order $`\log(1/\varepsilon)`$. Mixing time is between two powers of $`1/\varepsilon`$. Its sharp exponent is not determined.

The following proof obtains power estimates without optimizing exponents. Throughout, an error **bounded by a power** means at most $`C_0\varepsilon^{c_0}`$ for some fixed $`C_0,c_0>0`$. These constants can change finitely many times. Finite sums, any fixed positive powers, and multiplication by bounded factors preserve this property. We display choices where the number of operations grows. All reference functions used below live in a fixed finite-dimensional space with equivalent norms.

## 2. A reversible comparison on arbitrarily fine grids

In the continuous case set $`d=h/\lceil h/\varepsilon\rceil`$ and sample at spacing $`d`$. In the discrete case use $`d=\delta`$. In either case $`0 < d\le\varepsilon`$ and $`m=h/d`$ is integral. Let $`P`$ be the candidate transition at spacing $`d`$ and let $`R=(P+P^\dagger)/2`$ with stationary adjoint $`P^\dagger`$. This is a stochastic reversible matrix with the same stationary masses. Convexity in the second argument gives $`D(\pi P\|\pi R)\le ds/2`$. For stationary paths of $`l`$ steps the entropy is at most $`lds/2`$ by the chain rule, so their total variation distance is at most $`\sqrt{lds}/2`$ by Pinsker. In particular the observed window for $`R^m`$ has error $`O(\sqrt\varepsilon)`$.

Write $`Q`$ for the reference generator on the 158-dimensional prediction space $`V`$, $`B=\exp(hQ)`$ and $`e=1`$. Select a basis of grid words with at most 156 steps, including both single letters. It exists by growth from two dimensions until the full span, as in [the finite-window proof](../forced-factors/PROOF.md#2-transporting-the-linear-predictions). Send them to their conditional predictions under $`R^m`$, extending linearly to a map $`J`$. Then $`Je=1`$, $`J`$ commutes with color masks, and $`\|J\|_{V\to L^\infty(\pi)}`$ is bounded by a fixed constant. The Gram matrices, including zero, one or two intermediate grid steps, use at most $`2\cdot156+2+1=315`$ readings. Hence

```math
 J^*R^{jm}J=B^j+O(\sqrt{\varepsilon})\quad(j=0,1,2),\qquad
 \|R^mJ-JB\|_2=O(\varepsilon^{1/4}).
```

The last estimate follows by expanding the squared norm. This argument for grid predictions is related to [Lemma 1 of the resource study](../resource-tradeoffs/PROOF.md#2-what-a-finite-grid-supplies).

For **even** $`l>0`$ and $`u=ld\le 2`$,

```math
 \|R^l J-J e^{uQ}\|_2\le C\varepsilon^{1/4}. \qquad\text{(3)}
```

For a reference eigenvalue $`\lambda`$ put $`z=e^{h\lambda}>0`$. On $`x\in[-1,1]`$, $`|x^l-z^{l/m}|\le C|x^m-z|`$. For $`x^m\ge0`$ apply the power function with exponent $`l/m\le2/h`$ away from zero near $`z`$, using boundedness elsewhere. For $`x^m<0`$ the right factor $`|x^m-z|`$ is at least $`z`$. Apply spectral calculus to the finitely many reference eigenvectors. Thus no information at additional observation times is being assumed. This also handles odd sampling counts $`m`$ and arbitrary negative eigenvalues in the discrete candidate.

## 3. Recovering the 18 layers with errors bounded by powers

Take $`u=2d\lceil\varepsilon^{1/8}/(2d)\rceil`$ and $`T=R^{u/d}`$. Thus $`u`$ is comparable to $`\varepsilon^{1/8}`$. Let $`S`$ be $`T`$ with cross-color entries deleted, and $`F_u=(T-S)/u`$. In the reference let $`D`$ be the diagonal holding part, equal to $`-2\lambda_v`$ on each main layer and $`-1`$ on the copies, and $`F=Q-D`$. All reference jumps flip color. From (3) and the masks we get

```math
 SJ=J e^{uD}+O_2(u^2),\qquad F_u J=JF+O_2(u).
```

All operator errors with subscript 2 are on the fixed reference space into $`L^2(\pi)`$.

### Keeping the powers stable

For a nonnegative symmetric kernel $`A`$ in the stationary inner product with $`AJ=JB_0+O_2(\eta)`$, take a fixed threshold $`L>\|JB_0e\|_\infty+1`$ uniformly over the candidates. Set $`w=\min(1,L/(A1))`$, taking 1 for a zero row sum. Replace $`A`$ by $`A'=wAw`$ with diagonal multipliers. This kernel has row sums at most $`L`$ and stationary $`L^2`$ norm at most $`L`$ by symmetry. It still satisfies $`A'J=JB_0+O_2(\eta)`$ when $`B_0`$ is fixed. Indeed $`\|(A1-L)_+\|_2=O(\eta)`$, which controls the left change on every bounded input. Also $`\|1-w\|_2=O(\eta)`$, and

```math
 wA(1-w)=wAw\,(1/w-1),\qquad 1/w-1=(A1-L)_+/L .
```

This controls the right change too. The formula applies to the bounded kernels here, without a uniform bound on the original $`A`$. Use it on $`F_u`$ and call the result $`\widehat F`$.

Let $`P_0`$ project onto all waiting copies in the reference. With $`L_0=\tfrac14\log(1/u)`$ and $`n=\lfloor L_0/u\rfloor`$, $`e^{nu}S^n`$ on $`J`$ approximates $`J P_0`$ with error $`O_2(u^{1/4}+u^{3/4}\log(1/u))`$. This follows by telescoping the one-step error using contractions before multiplying by $`e^{nu}`$. All main rates are at least two. Apply the same clipping to get a bounded positive operator $`\widehat P_0`$ with this error. For fixed $`\tau>0`$, $`S^{\lfloor\tau/u\rfloor}`$ gives $`J e^{\tau D}`$ on $`J`$ up to $`O_2(u)`$.

### Recovering a layer, then its indicator

For layer $`v`$ use $`\tau=1/(2\lambda_v)`$. The reference

```math
 P_0 F e^{\tau D}F P_0
```

is zero off the waiting layers and acts by $`\lambda_j e^{-2\tau\lambda_j}`$ on waiting layer $`j`$. Divide by the unique maximum at $`j=v`$, and take powers. The normalized reference operator has norm one and its powers approach the projection onto waiting layer $`v`$ with error $`O(r^k)`$ for a fixed $`0 < r < 1`$. The candidate product built with $`\widehat P_0,\widehat F,S^{\lfloor\tau/u\rfloor}`$, normalized by the same scalar, has norm bounded by a fixed $`C_1\ge2`$ and one-product error on $`J`$ at most $`C_2 u^{1/4}`$. For

```math
 k=\left\lfloor \frac{\log(1/u)}{8\log C_1}\right\rfloor
```

the telescoping error is at most $`C_2 k C_1^k u^{1/4}`$, bounded by a power. Multiplication on both sides by $`\widehat F`$ and division by $`\lambda_v`$ give the main-layer projection too. In particular for each reference layer $`i`$ there is a positive operator $`L_i`$ satisfying $`\|L_iJ-J E_i^{\rm layer}\|_2`$ bounded by a power.

Write $`a_i=J1_i`$ for the resulting reference indicator images. Their negative parts are small in $`L^2`$ since $`L_i1\ge0`$. They sum to one, are uniformly bounded, and have pairwise inner products bounded by powers for distinct layers by the Gram calculation. Thus $`\int |a_i a_j|\,d\pi`$ is bounded by a power for $`i\ne j`$ by bounding the negative products first. Partition the hidden states according to the largest $`a_i`$, breaking ties by index, and call the parts $`S_i`$. On $`S_i`$ one has $`a_i\ge1/18`$, so the $`L^1`$ integrals there of all the other absolute values are small. It follows that $`\|a_i-1_{S_i}\|_2`$ is bounded by a power using boundedness. Their masses tend at this rate to the strictly positive reference masses.

For every fixed $`f`$ supported on layer $`i`$, $`Jf`$ is small in $`L^2`$ off $`S_i`$. Indeed $`|L_iJf|\le \|Jf\|_\infty L_i1`$ and both approximations hold. Below we always restrict the images of such functions to their designated parts, with this power error understood.

## 4. The square and the angle

On a square part let $`Z_j`$ denote $`J z^j`$ restricted there for $`1\le j\le7`$, using the corresponding reference layer. Write $`Z=Z_1`$. They are bounded, and each conditional squared norm differs from one by at most a power. Use the same notation with the local coordinate and the available degrees on other parts.

### Positive edge measures

For an ordered pair of layers put

```math
 \Gamma_{ij}(dx,dy)=1_{S_i}(x)\pi(dx)\widehat F(x,dy)1_{S_j}(y).
```

The first marginal has density $`1_{S_i}\widehat F1_{S_j}`$ against $`\pi`$. Up to an $`L^2`$ error bounded by a power this is $`J(1_i F1_j)`$ restricted to $`S_i`$, by the bounded norm and the recovered indicators. The transpose gives the second marginal. More generally the same assertion holds with a bounded coordinate function from layer $`j`$ in place of its indicator. All densities here are uniformly bounded. In particular, on a square edge whose reference rotation is $`\rho`$, after dividing by the positive reference edge flow, the marginals differ from the conditional stationary laws by at most a power in total variation, and

```math
 \int |Z_k(y)-\rho^k Z_k(x)|^2\,d\Gamma_{ij}(x,y)
```

is bounded by a power for $`1\le k\le7`$. Expand the square. The two norm terms are the respective constant rates times the restricted squared norms with the correct layer masses. For the cross term apply the estimate on $`\widehat F`$ to the destination character. Its reference image on the origin layer is the rate times $`\rho^k z^k`$. The leading terms cancel. The same argument works for a main layer and its copy with their available degrees.

On part 0 let $`\nu`$ be the conditional law of the bounded vector $`\mathbf Z=(Z_1,\ldots,Z_7)`$. Let $`D_w`$ multiply its $`j`$th entry by $`w^j`$. For every test of supremum and Lipschitz norms at most one, going around the four square edges and using Cauchy–Schwarz gives

```math
 \left|\int (f(D_\gamma \mathbf Z)-f(\mathbf Z))\,d\nu\right|
       \le C\varepsilon^{p} \qquad\text{(4)}
```

for some $`p>0`$. The notation $`D_w`$ is separate from the holding operator in Section 3.

### A quantitative rotation average

There exist $`c_0,B>0`$ with $`|1-\gamma^k|\ge c_0 |k|^{-B}`$ for nonzero integers $`k`$. In [Beukers, Theorem 5.2.3, the Baker–Wüstholz bound](https://webspace.science.uu.nl/~beuke106/diophantine/LinearForms.pdf#page=2), use the fixed algebraic numbers $`\gamma,-1`$ with the linear form $`k\log\gamma-2j\log(-1)`$ for the nearest multiple of $`2\pi\mathrm i`$. The coefficients are $`O(|k|)`$ and the form is nonzero because $`\gamma`$ is not a root of unity. On the principal arc the chord length is comparable to the angular distance. This is the only arithmetic lower bound needed.

For a bounded Lipschitz test set $`g(\theta)=\int f(D_{\exp(\mathrm i\theta)}\mathbf Z)\,d\nu`$. The Lipschitz norm is uniformly bounded for the indicated unit tests. From (4), $`|g(\theta+\arg\gamma)-g(\theta)|\le C\varepsilon^p`$ uniformly. Thus its nonconstant Fourier coefficients obey $`|\widehat g(k)|\le C |k|^B\varepsilon^p`$. Convolution with the Fejér kernel of order $`L`$ changes a Lipschitz function by at most $`C L^{-1/2}`$ in supremum norm. For example split at distance $`L^{-1/2}`$ and bound the kernel away from zero by $`C/(L\theta^2)`$ for $`|\theta|\le\pi`$. The nonconstant part of this convolution is at most $`C L^{B+1}\varepsilon^p`$. Taking $`L=\lceil\varepsilon^{-p/(2B+4)}\rceil`$ shows that the integral of each unit test differs from its full rotation average by a power, uniformly.

In particular, if a fixed nonnegative Lipschitz test has mean bounded by a power under $`\nu`$, the **mean of its maximum over all rotations** is bounded by a power too. Its rotation-averaged mean is small by the preceding estimate. On each orbit the square of the maximum is bounded by a fixed constant times the integral over the orbit, by boundedness and the Lipschitz bound. Use Cauchy–Schwarz to finish.

### Recovering powers instead of just coordinates

From $`\widehat F`$ applied to the appropriate probe indicators, the negative parts of

```math
 1-\mathrm{Re}\,Z,\qquad
 3/2-2\,\mathrm{Re}\,Z+\tfrac12\,\mathrm{Re}\,Z_2
```

have means bounded by powers. These are positive reference rate factors times the corresponding profiles, with the factors divided out. The rotation estimate applies to the negative parts. Consequently $`\mathbb E(|Z|-1)_+`$ is small. The second moment then gives $`\mathbb E||Z|^2-1|`$ bounded by a power. Put $`z=Z/|Z|`$ with arbitrary unit value at zero, here and below using lower-case letters also for the recovered unit coordinates. We have $`\mathbb E|Z-z|^2`$ small. Evaluate the rotated second inequality with $`w=\bar z`$ to get

```math
 \mathbb E\,\mathrm{Re}(\bar z^2 Z_2)\ge1-C\varepsilon^{p_1}
```

for some $`p_1>0`$. The squared norm gives $`\mathbb E|Z_2-z^2|^2`$ bounded by a power.

For $`k=3,5,6`$ use the matching probe with profile $`1-\mathrm{Re}\,z`$ and $`L=3,5,3`$ respectively. Its $`s^{k/L}`$ image is uniformly bounded. Positivity of $`\widehat F`$ and the edge estimates imply that the positive part of

```math
 \left|Z_k-\tfrac12(Z_{k+1}+Z_{k-1})\right|
       - C(1-\mathrm{Re}\,Z)
```

has mean bounded by a power. Indeed multiplying by the appropriate rate constant gives the edge action on the probe character bounded by $`C`$ times the action on the indicator. This test is Lipschitz on the bounded set. Hence simultaneously in $`\theta`$,

```math
 |H_k(\theta)|\le C(1-\mathrm{Re}(e^{-\mathrm i\theta}Z))+r,\qquad
 H_k(\theta)= Z_k-\tfrac12(e^{-\mathrm i\theta} Z_{k+1}
                               +e^{\mathrm i\theta} Z_{k-1}),
```

where the bounded nonnegative random error $`r`$ has expectation bounded by a power. At $`\theta_0=\arg z`$ the right side is at most $`R=r+C||Z|-1|`$. At $`\theta_0+v`$ it is at most $`R+C'v^2`$. The second derivative of $`H_k`$ is uniformly bounded. A difference quotient at $`v=\sqrt R`$ for $`0 < R\le1`$ gives $`|H'_k(\theta_0)|\le C''\sqrt R`$. At zero take a limit, and at $`R>1`$ use boundedness. Thus both the value and the derivative vanish up to errors bounded by powers in $`L^2`$. Solving the two linear equations gives $`Z_{k+1}\simeq z Z_k`$ and $`Z_{k-1}\simeq\bar z Z_k`$, where $`\simeq`$ means an $`L^2`$ error bounded by a power. In order $`3,5,6`$ this proves $`Z_j\simeq z^j`$ for every $`j`$.

By the rotation average the recovered $`z`$ is close to Haar against every unit bounded Lipschitz test, uniformly with a power error. To see this apply the estimate first to Lipschitz extensions from the unit circle to the bounded disk, then use $`Z\simeq z`$. The edge estimates transfer the power identities and approximate uniform distribution to every other square layer. One may take the normalized first coordinate there as well. If a complex number is close to a unit point, its nearest unit point is at most twice as far away.

### Probes and copies

For a probe with root count $`L`$, let $`Y`$ be the transported first character of $`s`$. Under the edge measure from this probe to layer 0,

```math
 \int |Y(x)-z(y)^L|^2\,d\Gamma_{\mathrm{probe},0}(x,y)
```

is bounded by a power. The first marginal is the constant return rate times the restricted stationary law up to a power error. The second squared term uses the exact unit modulus of $`z`$. For the cross term, the action of the reference return on $`z^L`$ is the constant return rate times $`s`$. Replace $`z^L`$ by $`Z_L`$ at a power cost and apply the edge estimate. Thus the normalized first character on the probe approximates $`Y`$ in $`L^2`$. Its law is close to Haar in bounded Lipschitz tests. Indeed its comparison law is the pushforward of the profile-weighted square law by $`z\mapsto z^L`$. The density on the square side is the rate times its profile up to a power error by the recovered first two powers. Each profile has degree strictly below $`L`$, so its normalized Haar pushforward is Haar by averaging over the roots. The copy edges transfer these conclusions to the waiting parts. For copies of square layers the higher powers transfer as well.

We have assigned **a unit coordinate on every part**. In particular define the folded unit variable $`A`$ as $`z^{15}`$ on each square part, $`s^{15/L}`$ on each probe part and the corresponding power on copies. Its marginal distribution differs from uniform against unit bounded Lipschitz tests by at most a power.

## 5. One hidden variable that changes slowly

We can now forget the proof-only kernels in Sections 3–4. Use the actual reversible comparison $`R`$. There is a fixed $`0 < q < 1/4`$ such that for every $`0 < v\le 1`$ with $`v/d`$ an even integer, and every integer $`k\ge1`$,

```math
 \mathbb E_R |A(X_{v})^k-A(X_0)^k|^2
 \le C\{k^2(v^2+\varepsilon^q)+v|\gamma^{15k}-1|^2\}. \qquad\text{(5)}
```

Physical-time indices here stand for the requisite integer number of steps. Decrease $`q`$ if necessary so the distributional estimate at the end of Section 4 is also $`O(\varepsilon^q)`$.

To verify (5), examine each ordered pair of recovered parts. For an identical part use its first coordinate at both ends. For a matching edge use the two first coordinates, including the prescribed rotation $`\rho`$ on the twist. For a probe edge use the square coordinate raised to $`L`$ and the first probe coordinate. In each case the two reference functions, say $`f_i`$ and $`f_j`$, have unit modulus on their respective layers, vanish elsewhere and belong to $`V`$. Their values are related by the known phase multiplier on the relevant reference transition. The recovered versions differ from $`Jf_i,Jf_j`$ in $`L^2`$ by a power. The integral of the squared discrepancy on this pair of parts is twice its mass minus twice the real part of the rotated cross moment. Both are inner products of indicators or of these functions with $`R^{v/d}`$ in between. By (3) and the Gram estimate the result differs from the corresponding reference integral by $`O(\varepsilon^q)`$ uniformly in $`v`$.

In the reference the discrepancy vanishes with zero jumps on a single part or one jump on an edge. The chance of at least two jumps is $`O(v^2)`$ by rate-20 uniformization. For non-neighbors the whole mass is $`O(v^2+\varepsilon^q)`$. The mass of a twisted edge is $`O(v+\varepsilon^q)`$. Raise the matched unit coordinates to the appropriate power, at most $`15k`$, using $`|x^l-y^l|\le l|x-y|`$ on the unit circle. Only the twist introduces the additional factor $`\gamma^{\pm15k}`$, giving (5).

Put $`w=q/10`$, $`v=2d\lceil\varepsilon^{q/2}/(2d)\rceil`$ and $`N=\lfloor\varepsilon^{-w}\rfloor`$. By the pigeonhole principle there is $`1\le k\le N`$ with $`|\gamma^{15k}-1|\le 2\pi/N`$. In contrast to Section 4 this step only requires an upper approximation by a rotation close to the identity. Set $`Y=A^k`$, and take $`j=\lceil\varepsilon^{-w}/v\rceil`$, $`T_*=jv`$. Reversibility gives

```math
 \mathbb E_R|Y(X_{T_*})-Y(X_0)|^2
 \le j\,\mathbb E_R|Y(X_v)-Y(X_0)|^2
 \le C\varepsilon^w . \qquad\text{(6)}
```

Indeed $`1-x^j\le j(1-x)`$ for $`x\in[0,1]`$ and $`R^{v/d}`$ is a positive semidefinite contraction. The first term from (5) contributes $`O(\varepsilon^{q/2-3w})`$, the other $`O(\varepsilon^w)`$. The actual endpoint law differs in TV by at most $`\sqrt{T_*s}/2=O(\varepsilon^{(1-w)/2})`$ from Section 2. Thus (6) also holds in the original candidate. The law of $`Y`$ is within $`C\varepsilon^{q-w}`$ of uniform in bounded Lipschitz tests since the power map has Lipschitz constant $`k`$ and preserves Haar.

### Reading a growing number of alternatives

Partition the circle into $`M=2\lceil\varepsilon^{-w/8}\rceil`$ equal arcs with a common offset. Uniformly over the offset, the distribution of the arc of $`Y`$ is within $`O(\varepsilon^{3w/8})`$ in TV of the uniform distribution on the $`M`$ arcs. In fact any union of arcs has boundary neighborhoods of Haar measure at most $`C M\eta`$ at width $`\eta`$. Upper and lower Lipschitz ramps with slope at most $`C/\eta`$ therefore give error at most $`C(M\eta+\varepsilon^{q-w}/\eta)`$, and one can take $`\eta=\varepsilon^{w/2}`$.

For a uniformly random offset the chance of different arcs at the two times in (6) is at most $`C M`$ times the expected chord distance, hence $`O(\varepsilon^{3w/8})`$. Choose a deterministic offset at least this good. Call the arc index $`B`$. For independent endpoints the chance of agreement is at most $`1/M+O(\varepsilon^{3w/8})`$. This gives the lower bound on $`\beta(T_*)`$. The first half of the arcs at both ends gives the bound on $`\alpha(T_*)`$. Also the initial arc probabilities are at most $`C/M`$, so their Shannon entropy is at least $`\log M-O(1)`$. Given the final arc, the initial arc's conditional entropy is at most $`\log 2+\Pr(\text{different arcs})\log M`$ by first recording whether an error occurred. Data processing proves the information lower bound.

The three endpoint dependence quantities cannot increase with time under a stationary Markov kernel. This follows from data processing for TV and entropy. For the covariance supremum condition on the intermediate state and integrate level sets of the resulting test in $`[0,1]`$. Thus (1) holds throughout the required interval, for instance with $`b=w/16`$ after enlarging constants. The initial index $`B`$ can also be decoded at any earlier time. Simulating the remaining time then taking the final index gives the same average error. A deterministic most probable initial index given the intermediate state has no larger error. We do not assume that the very same index function is slow across odd steps of a discrete chain. This is why the comparison used even powers. Since $`\beta`$ is at most the worst-start TV distance, the asserted power lower bound on mixing time follows.

## 6. Attaining both information orders for every choice of budgets

At least one of $`s,\xi,\delta`$ is at least $`\varepsilon/3`$. We use the corresponding construction and leave any other budget unused.

**Dissipation largest.** Use [the reciprocal construction](PROOF.md#1-results) with parameter $`\sqrt{s/40}`$. Its continuous-time law is exact. For a discrete clock sample it at $`\delta`$. The one-step relative entropy is at most $`\delta s`$ by data processing. Stationary entropy is unchanged and rounding up to a multiple of $`\delta`$ costs at most one step in mixing time.

**Step size largest.** Use the [finite sampler](../finite-sampling/PROOF.md#3-exact-finite-compression-with-a-small-correction) at spacing $`\delta`$. It is reversible. The fixed-duration synthesis has coefficients growing at most as a power of $`1/\delta`$. It therefore gives a reserve $`\eta\ge c\delta^C`$ and the compression needs only cells of diameter a sufficiently small constant times that reserve. There are at most polynomially many cells since the feature space is fixed and bounded. Use the corrected transition directly, without the optional positive-definiteness adjustment, so every row dominates $`(\eta/2)\pi`$. It contracts TV in each step by at most $`1-\eta/2`$. Every $`m`$th reading gives exactly the prescribed record. Logarithmic entropy and polynomial physical mixing time follow.

**Window error largest.** Use the same type of finite sampler at an auxiliary spacing $`u=c_1\xi`$, and call its transition $`K`$. The continuous generator $`(K-I)/u`$ is reversible. On predictions it acts by $`(e^{uQ}-I)/u=Q+O(u)`$. Hence at the fixed spacing $`h`$ its action differs by $`O(u)`$ from $`e^{hQ}`$. Telescoping the fixed finite mask products and summing the errors of the finitely many words gives TV at most $`C_1u`$. Choose a fixed $`c_1>0`$ small enough. The same reserve gives a TV contraction bound $`\exp(-\eta t/(2u))`$ by averaging the number of steps over a rate-$`1/u`$ Poisson count. Sample at $`\delta`$ if a discrete chain is required. Again (2) follows.

For every candidate $`I(t)\le H(\pi)`$, so (2) is an upper bound on both information costs with a single choice of machine. In particular the case $`\xi=\delta=0`$ resolves the order of the least stationary entropy for *exact* reproduction, even though no finite continuous-time model is possible. The case $`s=\delta=0`$ resolves the order of the least stationary entropy for an equilibrium approximation to the prescribed fixed window.

## 7. What the lower bound uses

[Resource tradeoffs, Sections 2 and 6–7](../resource-tradeoffs/PROOF.md#6-recovering-positive-operators-without-a-rate-cutoff) treat a reversible comparison and rotation estimates without a rate cutoff. The [rotation entropy argument](https://github.com/rykwfcyd-spec/terra-incognita-open/blob/a29d04cfe005baa087645faa6c6bc1917dba3268/studies/rotation-states/proofs/rotation-entropy.md) uses a positive one-circuit operation to spread the stationary mass. Its rotation model redraws the phase. A lower bound on the memory occupied at one instant does not by itself force that information to persist. Here the projection and double-zero estimates give a common folded coordinate across *every* layer. This permits the comparison of pairs at increasing lags in (5)–(6). The conclusion detects a growing amount of persistent information by the same finite-window requirement despite exponential ratio mixing of the visible colors.

The arithmetic input [Baker–Wüstholz](https://webspace.science.uu.nl/~beuke106/diophantine/LinearForms.pdf#page=2) yields a small exponent $`b`$, and neither an explicit practical time scale nor the sharp mixing-time exponent is determined here. The upper bounds can involve large constants as well. The proof uses the **distribution** of a finite observed window. The decoder is a function of a candidate's hidden state, with no estimator for an individual observed trajectory implied.
