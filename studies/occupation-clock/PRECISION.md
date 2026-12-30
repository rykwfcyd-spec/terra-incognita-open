# How accurately can two equilibrium readings time an interval?

[The exact clock](PROOF.md) · [Overview](README.md)

## 1. The two measurement problems

For a fixed nondegenerate compact interval $`[a,B]\subset(0,\infty)`$ define the elapsed-time risk as

```math
 \inf_{\widehat t}\ \sup_{a\le t\le B}\mathbb E_t(\widehat t-t)^2 .
```

For fixed known $`t>0`$ define the occupation risk as

```math
 \inf_{\widehat R}\ \mathbb E_t\left(\widehat R-\int_0^t 1_{\rm red}(X_s)\,ds\right)^2 .
```

Each estimate may use the two specified readings, at times $`0,t`$. The first problem does not supply $`t`$ to the instrument or the estimator. Arbitrary bias is allowed. Start in stationarity. Use natural logarithms for information.

A **rounded reading** gives the layer and the first $`b`$ binary digits of the local phase in turns, by rounding down. A **coded reading** can be any predetermined function of the exact prediction with at most $`2^b`$ values. In the upper bound for coded readings the two instruments use the very same deterministic function.

**Results.** The following orders hold separately for both risks as $`b\to\infty`$, with constants allowed to depend on the time interval or known time.

- For the [original circle clock](PROOF.md#4-a-decoder-with-no-time-input), rounded readings give order $`b^{-1/2}`$. Optimal coded readings give order $`b^{-1}`$.
- A second reversible clock with the **identical prediction function, stationary distribution and binary record** has order $`b^{-1}`$ already with rounded readings.
- The [heat replacement](PROOF.md#heat-removes-the-decoder) has order one even with exact readings.

The lower bound of order $`1/(b+1)`$ for elapsed time holds for **every stationary reversible Markov semigroup** in the setting of the main proof, of any prediction rank. Only the first reading needs to be limited to $`b`$ bits. Even the complete final hidden state is allowed. For red occupation, the same lower bound holds over **all equilibrium realizations of this particular record**, with arbitrary first readings of the full hidden state of at most $`b`$ bits. Rounding adds at most five bits for the layer. Reversibility also allows interchanging the two endpoints.

## 2. An information bound for a time measurement

Let $`P_s`$ be any strongly continuous self-adjoint Markov semigroup on a probability space and let $`f`$ be a bounded probability density. Write $`p_s=P_s f`$ and $`H(s)=\int p_s\log p_s\,d\pi`$. For a partition $`0=s_0<\cdots<s_n=t`$ put

```math
 \mathcal R=\sum_{i=1}^n\frac{(s_i-s_{i-1})^2}{H(s_{i-1})-H(s_i)} .
```

Use $`+\infty`$ for a summand with zero denominator. For every bounded real $`g`$,

```math
 2\mathcal R\left|\frac{d}{dt}\int p_t g\,d\pi\right|^2
 \ \le\ \int p_t g^2\,d\pi-\int f(P_t g)^2\,d\pi .              \qquad\text{(1)}
```

A zero denominator forces the derivative to be zero. The right side is the expectation of the conditional variance given the initial state. In particular the Fisher information for the elapsed time satisfies

```math
 \mathcal I_t=\int\frac{(\partial_t p_t)^2}{p_t}\,d\pi
 \le\frac1{2\mathcal R}\le\frac{H(0)-H(t)}{2t^2}.                \qquad\text{(2)}
```

Here $`0/0`$ is zero. The last inequality, with entropy production in the numerator, has important precedents for finite jump and Langevin dynamics in [Nishiyama and Hasegawa, equations (27) and (36)](https://arxiv.org/pdf/2504.04790#page=5). For a reversible finite chain started at $`f\,d\pi`$ that production is exactly the entropy decrease. The proof below gives the partition refinement, the conditional variance and arbitrary self-adjoint Markov semigroups. It needs neither a jump-rate bound nor a smooth transition density.

**Proof.** First bound $`f`$ below by a positive constant. At an interior time $`0<s<t`$ put $`p=p_s`$ and $`u=P_{t-s}g`$. Write $`G`$ for the generator. The scalar $`c=\langle Gp,u\rangle`$ is independent of $`s`$ and is the derivative in (1). Define $`V(s)=\int p_s(P_{t-s}g)^2\,d\pi`$. Then

```math
 -H'(s)=-\langle Gp,\log p\rangle,\qquad
 V'(s)=\langle Gp,u^2\rangle-2\langle pu,Gu\rangle .
```

These differentiations use $`L^2`$ differentiability at positive times by self-adjoint spectral calculus, uniform boundedness and the lower bound for $`p`$. In particular the squared-increment remainders in the integrals are $`O((\Delta s)^2)`$ on interior compact intervals.

For the stationary reversible pair $`(x,y)`$ at gap $`h`$, let $`\Delta p=p(y)-p(x)`$ and similarly for other functions. By Cauchy–Schwarz and the logarithmic mean bound $`(v-w)/(\log v-\log w)\le(v+w)/2`$,

```math
 \left|\frac{\mathbb E(\Delta p\,\Delta u)}{2h}\right|^2
 \le\frac{\mathbb E(\Delta p\,\Delta\log p)}{2h}
        \frac{\mathbb E[p(x)(\Delta u)^2]}{2h}.
```

The left side tends to $`|c|^2`$. The two factors tend to $`-H'(s)`$ and $`V'(s)/2`$. For the second limit transfer the operator to $`p`$ in the term involving $`u(y)^2`$ by reversibility. This avoids any generator domain assumption on $`u^2`$ or $`\log p`$.

Thus $`2|c|^2\le -H'(s)V'(s)`$. Both factors on the right are nonnegative by the preceding limits. On each partition interval integrate the square root and apply Cauchy–Schwarz. Extend to the endpoints by continuity of $`H,V`$. Sum the resulting lower bounds on the increments of $`V`$ to get (1). For a general bounded density use $`(f+\epsilon)/(1+\epsilon)`$ and pass to the limit interval by interval before dividing. Taking bounded truncations of the score in (1), or duality in $`L^2(p_t\,d\pi)`$, gives (2). The derivative vanishes on $`\{p_t=0\}`$ by testing its subsets. The final inequality uses Cauchy–Schwarz on the partition. $`\square`$

Refining the partition can only increase $`\mathcal R`$. For positive smooth rates of entropy decrease its limit is $`\int_0^t[-H'(s)]^{-1}\,ds`$. For example take two equiprobable states with rate one in each direction and density $`1\pm c`$ with $`0<c<1`$. The time-$`s`$ contrast is $`z=c e^{-2s}`$ and $`-H'(s)=z\log((1+z)/(1-z))`$ strictly decreases. Even cutting the interval in half makes the last bound in (2) strictly smaller when replaced by the refined bound.

### What matters is how much the first reading can lose

Let $`S`$ be a finite first reading, with distribution $`\rho`$, possibly obtained through an independent randomization of $`X_0`$. On the product of the reading and the hidden space, keep $`S`$ fixed and apply $`P_s`$ on the hidden coordinate. This semigroup is self-adjoint for $`\rho\otimes\pi`$. The initial joint density there is $`\Pr(S=i\mid X_0=x)/\rho_i`$ after dropping null readings. It is bounded. The entropy $`H(s)`$ becomes exactly the mutual information $`I(S;X_s)`$. The whole unconditioned process may be at equilibrium throughout. The bound uses the loss of information **about the first reading**.

Let $`P^S_t`$ denote the joint law of $`S,X_t`$, and let $`H(S)`$ be the Shannon entropy. From (2) or directly (1) applied to indicators,

```math
 \|P^S_t-P^S_u\|_{\rm TV}
 \le \sqrt{H(S)/8}\,|\log(t/u)|,\qquad t,u>0 .                 \qquad\text{(3)}
```

Indeed conditional variance is at most total variance, at most $`1/4`$ for an indicator. Integrate its derivative and take the supremum. The same estimate holds for an initial joint density of $`S,X_0`$ with marginals $`\rho,\pi`$ bounded relative to their product, using its mutual information in place of $`H(S)`$.

If the first reading takes at most $`2^b`$ values, $`H(S)\le b\log 2`$. Take two possible times in $`[a,B]`$ at separation $`c_0/\sqrt{b+1}`$ with $`c_0>0`$ small and fixed. Their joint laws have total variation distance at most $`1/2`$. Any estimator induces the test choosing the nearer time. An incorrect decision incurs squared loss at least one quarter of the squared separation. The sum of the two error probabilities is at least one minus total variation. This proves the universal elapsed-time lower bound.

## 3. Lower bound for red occupation throughout the equilibrium class

Use the actual 18 layer indicators identified [in the main proof](PROOF.md#3-identifying-the-prediction-space-and-the-layer-masks). They lie in the generator domain and transitions to other layers have bounded rates specified on predictions. In any matching equilibrium realization the generator splits as a block-diagonal generator with killing and bounded positive off-layer operators. Here are the details to allow for hidden variables beyond the predictions.

Writing $`M_i`$ for the layer projections, the off-layer operators $`M_i P_h M_j/h`$ have uniformly bounded row and column sums for small $`h`$ by the expansion on the layer indicators. Take common weak operator limits along a subsequence on $`L^2`$ and let $`J`$ be their off-diagonal sum. On the domain of $`G`$ the commutator of $`(P_h-I)/h`$ with $`M_i`$ converges weakly along this subsequence to $`[J,M_i]`$. Testing against the domain and using self-adjointness puts $`M_i f`$ in the domain for every domain vector $`f`$ and gives $`[G,M_i]=[J,M_i]`$. Thus $`G-J`$ is block diagonal. Its semigroup preserves positivity because each diagonal block of $`P_h`$ differs from the corresponding block of $`e^{h(G-J)}`$ by $`O(h^2)`$ in operator norm, by the expansion in the bounded perturbation $`J`$. Take powers at $`h=t/n`$ and telescope. Each diagonal block has constant killing equal to the layer exit rate, by its action on the indicator. Removing the killing gives a reversible Markov semigroup on that layer with its conditional stationary law.

Consider starting in red main layer 0, moving just once, to its private blue copy 9 at time $`u`$, and staying there to time $`t`$. This component has strictly positive density

```math
 w(u)=\pi_0\lambda_0\exp(-d_0 u-(t-u)),\qquad 0\lt u\lt t,            \qquad\text{(4)}
```

where $`\pi_0`$ is the stationary layer weight. Conditional on $`u`$ in this component, the endpoint kernel is

```math
 K^{0}_u\, B_{0,9}\,K^{9}_{t-u} .
```

Here $`K^i`$ denotes the reversible semigroup after removing the killing. $`B_{0,9}`$ is the corresponding jump block divided by $`\lambda_0`$. It is Markov and sends the conditional stationary law on 0 to that on 9 by detailed balance and the constant return rate. The red occupation is $`u`$.

This decomposition can be used directly at the level of laws. Expand the semigroup in ordered off-layer insertions. Cutting a term at additional deterministic times and imposing layer indicators leaves precisely its assigned interspersed layers. Therefore the expansion gives the joint laws with the layers on every finite time grid. The grid sums for red occupation converge in mean square by strong continuity, and on the expansion side they converge to the sum of red sojourns since the number of insertions is finite almost surely. This justifies retaining the positive component (4) even without imposing extra path regularity on a competing realization.

On $`[t/4,3t/4]`$ the total variation distance between the conditional data laws for $`u`$ and $`u'`$ is at most $`C_t\sqrt{b+1}|u-u'|`$. Change the first duration, use (3) and apply the remaining kernels, which cannot increase total variation. Then change the last duration and use (3) from the start of that last segment. Its initial joint law with the reading has the required marginals and mutual information at most $`b\log2`$.

For completeness, if conditional risks at $`u,u+\delta`$ are $`r(u),r(u+\delta)`$ and the corresponding total variation distance is at most $`1/2`$, the same nearest-value test gives

```math
 r(u)+r(u+\delta)\ge\delta^2/8 .                             \qquad\text{(5)}
```

Set $`\delta=c_t/\sqrt{b+1}`$ small enough and integrate on $`[t/4,t/2]`$, using the positive lower bound for (4). This proves the occupation lower bound $`c_t'/(b+1)`$ for every equilibrium model of this binary law. No conditional unbiasedness is required.

## 4. Why the first clock loses a square root under rounding

Keep the notation $`A,n_j,I_w,N_j,T_w`$ of the [exact decoder](PROOF.md#4-a-decoder-with-no-time-input). Constants below can depend on a fixed horizon $`B`$. All upper bounds will estimate the entire vector $`(T_w(t))_w`$, so either scalar target is obtained by adding at most 18 estimates.

### An identical one-bit test at the two endpoints

Put $`s_j(A)=\mathrm{sign}\mathrm{Re} A^{n_j}`$, using either fixed sign at a tie. For $`j\in I_w`$ consider the product $`s_j(A_0)s_j(A_t)`$. Its target is the parity $`Y_j(T_w(t))`$ where $`Y_j(u)=(-1)^{N_j(u)}`$. The expansion of the exact decoder gives

```math
 \mathbb E\, |(A_t/A_0)^{n_j}-Y_j(T_w(t))|
 \le C_B\sum_{k>j} n_j/n_k \le C_B'2^{-2j}.
```

Indeed the later counts are bounded by $`N_k(B)`$, and the absolute twist count is at most the number of layer opportunities, of expectation $`18B`$. These estimates do not freeze the layer path. Except with probability $`O_B(2^{-j})`$, the displayed discrepancy is at most $`2^{-j}`$ and $`|\mathrm{Re} A_0^{n_j}|>2^{-j}`$. This uses Markov's inequality and the uniform initial folded phase. The product is then exactly correct.

If only $`b`$ places of the local angle in turns are supplied, compute the signs at the rounded values. Each sign disagrees with the true sign with probability at most $`C n_j 2^{-b}`$ because the endpoint has uniform phase on its layer and there are at most $`30n_j`$ sign boundaries. For $`j^2\le b`$ the sum of these bounds is bounded by an absolute constant, by geometric growth. Thus the sum of **expected numbers of errors** among the selected indices at either fixed lag is bounded independently of how many tests we use, with the restriction $`j^2\le b`$ needed only for rounding.

For $`M`$ indices of one residue the parity average on a common clock has the uniform bound

```math
 \mathbb E\sup_{0\le u\le B}
 \left|\frac1M\sum_j Y_j(u)-e^{-2u}\right|^2
 \le 4(e^{4B}-1)/M .
```

Indeed $`e^{2u}Y_j(u)`$ are independent martingales of mean one in their own common clock parameter. Apply the $`L^2`$ maximal inequality to the centered average, then undo the integrating factor. The supremum permits insertion of the random time $`T_w(t)`$ despite selection of later layers according to the angles.

Replacing these parities by the sign products adds mean squared error at most four times the expected **fraction** of errors, of order $`1/M`$. Project the result onto $`[e^{-2B},1]`$ and apply $`-\tfrac12\log`$, Lipschitz on that interval. For rounded readings take all $`j\le\lfloor\sqrt b\rfloor`$. For coded readings of the exact prediction take $`j=1,\ldots,b`$, one bit each. No knowledge of the layer at the receiving end is needed in the latter case because folding is done before transmission. Each residue receives order $`\sqrt b`$ or $`b`$ tests respectively. This proves the two upper bounds. Section 2 and section 3 give the sharp order for the coded readings.

### Lower bound even with one exact endpoint

For elapsed time retain only the component that starts on main layer 0 and stays there. Its weight $`\pi_0 e^{-d_0 t}`$ has a uniform positive lower bound. For occupation retain just (4). The layer rates for these events do not depend on phase. Thus in either component the initial phase is uniform, the microscopic counts on the prescribed intervals have their ordinary independent laws, and the single private switch, if present, leaves the phase unchanged.

Give the observer even the exact first phase, with a fixed partition into at most $`2^b`$ arcs on the last layer. Discard all angular contributions of index $`j>J=\lceil\sqrt{2b}\rceil`$. The expected absolute displacement discarded is at most $`C_B 2^{-2b}`$. Conditional on all noise the truncated angle is still uniform since it is a translate of the independent initial angle. The probability of crossing a partition boundary is at most $`C_B2^{-b}`$ after averaging. This bounds the total variation cost of truncating the joint data, by coupling. The arc partition must be fixed independently of the actual initial phase.

In the truncated experiment the observations are functions of one uniform phase and at most $`J`$ independent pairs of Poisson counts. Each sign has mean $`t/2`$ for an active index in the first problem and $`u/2`$ or $`(t-u)/2`$ in the second. Inactive counts can be dropped. When the time parameter varies by $`\delta`$ in a fixed compact interior subinterval, the relative entropy between the two input laws is at most $`C J\delta^2`$. This follows by adding the Poisson entropies $`x\log(x/y)-x+y\le(x-y)^2/y`$. Pinsker's inequality and the two truncation costs give a total variation bound at most $`1/2`$ for $`\delta=c/\sqrt J`$ with small fixed $`c`$ and large $`b`$.

Apply (5) at two elapsed times, retaining the smaller component weight. For occupation integrate (5) as in section 3. This proves both lower bounds of order $`b^{-1/2}`$. It permits every further processing of the rounded endpoints. The slowdown is a property of where the digits carrying the information are located.

## 5. A clock with the optimal order from leading digits alone

Here the jumps are not sparse enough for the approximate parity argument. We use several correlated Fourier averages, and invert a fixed real matrix.

### Preserving the prediction functions

Fix $`d=4`$ and $`m_j=2^{dj}`$. Begin with the bounded-rate replacement in [the exact argument, equation (6)](PROOF.md#5-two-other-motions-with-exactly-the-same-predictions). Add independent symmetric jumps of rate $`\rho`$ per index $`j\in I_w`$ while in layer $`w`$, displacing the local angle by $`\pm L_w\phi_j`$ for $`\phi_j=\pi/(15m_j)`$. Their absolute sizes are summable. In each layer subtract from the seven old rates the entries of

```math
 \rho [v(\theta_{j_1})\ \cdots\ v(\theta_{j_7})]^{-1}
              \sum_{j\in I_w}v(\phi_j).
```

The columns here are the old sparse angles in that layer. All matrices are invertible and all sums converge. The old rates exceed $`1/2`$. For instance, divide $`1/4`$ by one plus the maximum absolute entry of these 18 correction vectors at $`\rho=1`$ to choose one common positive $`\rho`$. Then all rates stay positive. This holds the angular decay rates on the prediction space exactly fixed. Keep all layer edges, including the same twist. The resulting equilibrium process has the same conditional word functions and prediction distribution. This is an existence argument with potentially very poor finite constants.

### Estimating the occupations

Use indices satisfying $`126^2<dj\le b`$ so that every retained old jump disappears exactly in the $`m_j`$th power of the folded phase ratio. The largest old index is 126. The new jumps of lower index also disappear. For clarity let $`\chi_j(t)`$ be the $`m_j`$th power of $`A_t/A_0`$ **with the twist contribution divided out**. This is an auxiliary variable, not yet the statistic. Every new jump with index $`j+k`$, $`k\ge0`$, multiplies $`\chi_j`$ by $`\exp(\pm\mathrm i\pi 2^{-dk})`$ while its layer is active.

Form the nonnegative matrix

```math
 C_{wv}=\rho\sum_{\substack{k\ge0\\w+k\equiv v\ (\mathrm{mod}\ 18)}}
             (1-\cos(\pi 2^{-dk})).
```

Each diagonal entry is at least $`2\rho`$ and the total from $`k\ge1`$ in each row is at most $`\rho\pi^2/[2(2^{2d}-1)]<\rho`$. Thus $`C`$ is invertible by strict diagonal dominance. For $`j\in I_w`$ the processes

```math
 Z_j(t)=\chi_j(t)\exp((C T(t))_w)
```

are bounded martingales on $`[0,B]`$ with initial value one. To see this, run independent rate-$`\rho`$ signed drivers in physical time, accepting each point only when its layer is active just before it arrives. This has the same transition laws by independent Poisson increments between layer opportunities. The conditional infinitesimal drift of $`\chi_j`$ at active layer $`v`$ is $`-C_{wv}\chi_j`$. Only the accepted angular jumps change $`\chi_j`$. The compensator calculation is justified by absolute summability of jump amplitudes for fixed $`j`$. The integrating factor is continuous and of finite variation, canceling the drift.

For $`j'\ge j`$ only common drivers of index $`r\ge j'`$ contribute to the expected product of centered martingales. The jump of either martingale has magnitude at most a horizon-dependent constant times $`2^{-d(r-j)}`$ or $`2^{-d(r-j')}`$ respectively. The martingale product identity therefore gives

```math
 \left|\mathbb E (Z_j(t)-1)\overline{(Z_{j'}(t)-1)}\right|
 \le C_B\rho\sum_{r\ge j'}2^{-d(r-j)}2^{-d(r-j')}
 \le C_B'2^{-d(j'-j)}.
```

Equivalently, apply the compensated Poisson isometry to the two stochastic integrals, whose integrands are predictable and square summable. The estimate uses no independence after conditioning on the switching history. On averaging over $`M`$ indices in one residue, the squared error about one is $`O_B(1/M)`$. The common inverse integrating factor in that residue is at most one. Hence the average of $`\mathrm{Re}\chi_j(t)`$ estimates $`\exp(-(CT(t))_w)`$ to the same mean squared order.

### Removing the unobserved correction

For $`N=\lfloor b/d\rfloor`$ the twist satisfies

```math
 \sum_{j=1}^N |(\gamma^{15})^{m_j}-1|
 \le 2\pi\sum_{j=1}^N\sum_{k^2>dj} 2^{dj-k^2}=O(\sqrt N).
```

For $`k^2\le dN`$ sum first in $`j`$, obtaining a bounded geometric series per square. For $`k^2>dN`$ the remaining total is bounded by a constant times $`\sum_{k^2>dN}2^{dN-k^2}`$, also bounded. The net twist count has second moment bounded on $`[0,B]`$ by the layer opportunities. Restoring the twists therefore changes a residue average by at most $`O_B(\sqrt N/M)`$ in root mean square. Since $`M`$ is asymptotically $`N/18`$, this adds only $`O_B(1/M)`$ in squared error.

Finally computing the powers at rounded endpoints instead of true endpoints adds at most $`C\sum_{j\le N}m_j2^{-b}/M=O(1/M)`$ in absolute error. Use these observable averages, clip to $`[\exp(-B\max_w\sum_v C_{wv}),1]`$, take negative logarithms and multiply by $`C^{-1}`$. All maps have fixed Lipschitz constants on the indicated ranges. This proves mean squared error $`O_B(1/b)`$ for the whole vector. The lower bounds of sections 2 and 3 match for both scalar targets.

## 6. Consequences and limitations

With the heat replacement, two fixed elapsed times have a common positive part of their endpoint laws by [the density bounds](PROOF.md#heat-removes-the-decoder). A nearest-time test gives a positive constant lower bound. For occupation, the no-opportunity component on a red main layer and the component visiting its private copy and returning with a sojourn of at least $`t/4`$ there have overlapping endpoint measures of strictly positive mass. These components are separated in red occupation by at least $`t/4`$, so the same testing argument gives a constant lower bound even with exact readings. Constant upper bounds follow from bounded targets.

One can also put **both** a limit of $`b`$ leading digits and a limit of $`c`$ output bits per endpoint on the instruments. As both budgets grow the first clock has risk of order $`1/\min(\sqrt b,c)`$ and the second of order $`1/\min(b,c)`$ for each of the two problems. For the first take signs only up to $`\min(\lfloor\sqrt b\rfloor,c)`$, evaluating them on the rounded inputs. For the second send the layer and up to $`\min(b,c-5)`$ leading digits. The previous lower bounds apply to each budget separately. In particular, having a short code does not make a measurement at extremely fine scales free.

The upper bounds use the known clock design. They give no universal decoder when the mechanism itself is unknown.
