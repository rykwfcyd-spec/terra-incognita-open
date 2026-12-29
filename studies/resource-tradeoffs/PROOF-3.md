# Appendices A–D

[Sections 1–8](PROOF.md) · [Sections 9–13](PROOF-2.md) · **Appendices A–D** · [Appendices E–G](PROOF-4.md) · [Appendix H](PROOF-5.md) · [Appendix I](PROOF-6.md) · [Appendices J–K](PROOF-7.md) · [Appendices L–O](PROOF-8.md)

## Appendix A. Independent starts and the allocation of time

How much is gained by watching several independent runs of the *same* unknown machine? This question changes one assumption of Section 9. At most $K\ge1$ independent stationary starts are available, including the first. A start costs no observation time. It draws the hidden state from stationarity and uses fresh randomness. The observer cannot choose that state. Each run is observed from the beginning and discarded when the next one starts. The total elapsed time of the runs is at most $T$ on **every** outcome. There is no free skipping of unobserved time.

In a preset allocation, choose the caps on the individual durations before observing data. They may be unequal and randomized independently of the data. Their sum must be at most $T$. In a sequential allocation, the observer can use the record so far to decide whether to continue or to start again. Fix either full observation of switch times or readings at a fixed spacing $\tau>0$ in each run. The competing class and the specified target are those of Section 9.

**Theorem A (independent starts).** Let $0<\varepsilon\le1/4$, $U=\log(1/\varepsilon)$, and write $M$ for the largest state cap for which some test makes both worst errors at most $\varepsilon$. Put

```math
 \begin{aligned}
 d_{\rm seq}&=\max\{\sqrt{U/T},\,s e^{U/K}\},\\  d_{\rm pre}&=\min_{a\in\{1,\ldots,K\}}
    \max\left\{\sqrt{\frac{U}{T}\frac{K}{K-a+1}},\,s e^{U/a}\right\}.
 \end{aligned} \qquad\text{(A1)}
```

For each allocation, as its own $d$ tends to zero,

$$
 M\asymp\mathcal A_\alpha(\sqrt d).
 \qquad\text{(A2)}
$$

Constants may depend on the fixed reading rule, the target and $\tau$, uniformly over $K,T,s,\varepsilon$. The lower bound on $M$ uses fixed-spacing observations. The upper bound allows full paths and randomized tests. Both hold with irreducibility imposed on the competitors, provided there is no uniform mixing requirement. The sequential procedure below does not need $s$ or $m$.

For $\alpha=\sqrt2-1$, (A2) reads $M\asymp d^{-1/6}$. In the sequential experiment, excluding all machines of size at most $m$ thus requires both $T\gtrsim m^{12}\log(1/\varepsilon)$ and $s\lesssim m^{-6}\varepsilon^{1/K}$. With adjusted constant factors these conditions suffice. At $K=1$ or $s=0$ the two scales coincide. At fixed $\varepsilon$ they are comparable, as is seen by setting $a=1$. The possible divergence for decreasing $\varepsilon$ is quantified below.

### A.1. Controlling a run

Use the score in (28a). Let $Z(L)$ be its mean in $L+1$ readings and $n(L)=L-2\ell-1$. Suppose every equilibrium competitor with at most $m$ states has mean score at least $D$, where $0< D\le1$. For $0< u\le D/2$ and sufficiently large $L$, (28c) and (24) give

```math
 \Pr_*\{Z(L)>u\}\le e^{-n(L)u^2/(2b_0 M_f^2)},\qquad
 \Pr_{\rm comp}\{Z(L)\le u\}\le C s/D+C e^{-c L D^2}.
 \qquad\text{(A3)}
```

Indeed if the second event has probability $p>0$, reversal symmetry of the score gives
$D\le u+C(\sqrt{(1+\log(1/p))/L}+s/p)$ by applying (24) to that event. One of the two error terms must account for at least $D/4$. This proves (A3) even if the unknown chain is reducible.

Fix a sufficiently large constant $B$. For either choice of $d$, take $D=Bd$. For small enough $d$ the hypothesized equilibrium gap holds whenever $m\le c_B\mathcal A_\alpha(\sqrt d)$. Otherwise Section 9.5 would give $m\ge c\mathcal A_\alpha(\sqrt{Bd})$, contradicting sufficiently small $c_B$ by the scaling inequality after (13). This use of the score gap works for every irrational angle.

### A.2. Spending the time after seeing data

Take $`k=\min\{K,\lfloor U\rfloor\}`$, $L=\lfloor T/(2k\tau)\rfloor$, and allow $2k$ blocks of $L$ reading steps in total. Within a run, after $j$ blocks, pass the run as soon as

$$
 Z(jL)\le u=M_f\sqrt{\frac{16b_0U}{k n(L)}}.
$$

The statistic uses the whole prefix of that run. On a pass start the next run. Otherwise continue the present one. Accept the target if $k$ runs pass within the block budget. Since $k\le U$ and $U/T\to0$, $L$ grows uniformly. For $d=d_{\rm seq}$ one has

$$
 u\le C\sqrt{U/T}\le D/2,\qquad
 LD^2\ge c B^2 U/k,\qquad
 s/D\le e^{-U/K}/B\le e^2 e^{-U/k}/B .
$$

The last inequality uses $k=K$ or $U/k\le2$.

Imagine independent infinite runs drawn in advance, and let $J_i$ be the first passing block on run $i$, possibly infinite. On the target, $n(jL)\ge jn(L)$ and (A3) give $\Pr_*(J_i>j)\le e^{-8jU/k}$ for $j\ge1$. The bound holds at zero as well. If $\sum_i J_i>2k$, there are nonnegative integers $q_i< J_i$ with sum $k$, since $\sum_i(J_i-1)>k$. There are $\binom{2k-1}{k-1}\le4^k$ such possible vectors. Independence and the union bound give target rejection probability at most $4^k e^{-8U}\le\varepsilon$.

On a competitor, (A3) bounds $\Pr(J_i=j)$ by $\Pr(Z(jL)\le u)\le e^{-U/k}/8$ uniformly in $j\ge1$ after choosing $B$ large enough. This uses $U/k\ge1$. The number of vectors of $k$ positive integers with sum at most $2k$ is $\binom{2k}{k}\le4^k$. Multiplying probabilities along each vector and adding gives an acceptance probability at most $4^k(e^{-U/k}/8)^k\le\varepsilon$. No independence of windows inside a run was used.

### A.3. Spending the time according to a preset plan

Use $d=d_{\rm pre}$ and take a minimizing $a$ in (A1). Put
$`r=\min\{a,\lceil U\rceil\}`$, $`l=\min\{K,2r-1\}`$ and $v=l-r+1$. Use $l$ independent runs of $L=\lfloor T/(l\tau)\rfloor$ steps each. Accept when at least $r$ runs pass at the threshold

$$
 u=M_f\sqrt{\frac{16b_0U}{v n(L)}} .
$$

Here $l\le2r$, $l\le4U$ and $1\le v\le r$. We have
$l/v\le2K/(K-a+1)$ since either $v=r$ or $l=K$ and $v\ge K-a+1$. Also $`e^{-U/a}\le e\,e^{-U/r}`$ since $r=a$ or $r\ge U$. Hence $L$ grows uniformly, $LD^2\ge cB^2 U/v$, $`s/D\le e\,e^{-U/r}/B`$ and $u\le D/2$ for large fixed $B$. The choice of $a$ uses the budget $s$.

To reject on the target at least $v$ runs must fail, at probability at most $2^l e^{-8U}\le\varepsilon$ by (A3). For a competitor the single-run probability of passing is at most $e^{-U/r}/8$. Indeed $v\le r$ and $U/r\ge1/2$ suffice to absorb the constants in (A3). Selecting $r$ passing runs gives probability at most $2^l(e^{-U/r}/8)^r\le\varepsilon$. This proves the attainable side of (A2).

### A.4. A divergence bound with no charge per start

For any small $d>0$ and any small fixed $c_0>0$, Section 8 gives two machines $Q_d,R$ with combined size at most $C_{c_0}\mathcal A_\alpha(\sqrt d)$. Here the subscript on $Q_d$ denotes the driven machine. It agrees exactly with the target and costs at most $c_0 d$. The equilibrium companion $R$ satisfies, for the law of **all observations and decisions** under any sequential strategy,

```math
 D(\mathsf{Law}_R\|\mathsf{Law}_*)\le c_0 T d^2 .
 \qquad\text{(A4)}
```

This reverses the arguments of the divergence in (28) and removes the additive cost per run. Applying (28) separately to $K$ runs would leave an unwanted term of order $Kd^2$.

To prove (A4), first use the original sites, before adding waits. As in Section 9.3, given the initial site, draw the ordinary jump sequence until the first leaf reached after at least one ordinary jump. For $j$ jumps the hidden orientation mixture has density $Z$ against the equilibrium path with
$|Z-1|\le C j^2\delta^2 e^{Cj\delta}$.
The arithmetic-geometric mean inequality gives

$$
 Z\ge\prod_e\sqrt{1-b_e^2}\ge e^{-Cj\delta^2}.
$$

The geometric tail under $R$ implies $\mathbb E^R[(Z-1)^2/Z]\le C\delta^4$ for small $\delta$. This is the chi-squared divergence of the equilibrium measure from the mixture. Both orientations project to the target's conditional sequence law. Data processing therefore bounds the divergence from the equilibrium site sequence to the target sequence by $C\delta^4$. The bound is uniform in the starting site. At a leaf the unique hidden state renews the construction.

Generate each run's initial site with the common law. Until its first ordinary jump, holding times and any excursions to a waiting copy have a common distribution independent of the impending destination, conditional on the site. This follows from the site-dependent exits and the return to the same internal state. If initially in a waiting copy, return to the original site before the first ordinary move. **Only when an ordinary jump occurs during paid observation time**, generate the whole ordinary site sequence up to its terminal leaf, starting with this jump. Reveal its letters only as their times arrive, with holding times and waiting excursions generated by the same rule as before. After a terminal leaf the next sequence is drawn when the next ordinary jump occurs. If a run is cut short, discard any unrevealed suffix. Coarsen the letters for the observer as required. The extra information used by the generator is only for bounding divergence.

The decision to draw each new sequence precedes using its destination. One may include in the generated information the observer's independent random seed and the common holding-time randomness. The relative entropy chain rule charges at most $C\delta^4$ for each newly generated sequence, in expectation under $R$. There are at most as many sequences as ordinary jumps actually observed on the underlying clock, including a jump at which observation stops. The total jump intensity is bounded by 53, so this expectation is at most $53T$. For example one may use a rate-53 Poisson clock on the accumulated time, thinning it according to the exits and starting with independent future increments when a run ends. Generating destinations early has the same revealed law as generating at each jump. The count bound concerns that revealed process. One may truncate after a fixed number of sequences and then pass to the increasing limit of relative entropies. Projecting onto the actual data and decisions now gives $CT\delta^4$. By taking the polygon size a sufficiently large fixed integer multiple of $\mathcal A_\alpha(\sqrt d)$, (13) makes $\delta$ at most any prescribed constant times $\sqrt d$. This proves both (A4) and the driven cost bound.

### A.5. Limits on every allocation

Fix $0< c_0<1/12$ in A.4. Assume the target rejection probability is at most $\varepsilon$. Under any law of divergence at most $c_0 U$ from the target, the rejection probability $q$ satisfies

$$
 qU-\log2\le c_0U
$$

by projecting to the decision and bounding the binary entropy. Since $U\ge\log4$, the acceptance probability is at least $1/3$. We will use a single stationary machine with two closed components, choosing $Q_d$ with probability $\gamma$ and $R$ otherwise at each start. Its mean dissipation is at most $\gamma c_0 d$. Both the machine and $\gamma$ are fixed across the experiment.

For $d=d_{\rm seq}$, if $\sqrt{U/T}$ attains the maximum, take $R$ alone. Equation (A4) gives the required divergence bound. Otherwise take $\gamma=(4\varepsilon)^{1/K}$. Then $\gamma c_0d\le4c_0s\le s$. Pre-generate all $K$ component choices, including unused runs. With probability $4\varepsilon$ they all select $Q_d$. Conditional on this, every observation and decision has the target law. The competitor thus passes with probability at least $4\varepsilon(1-\varepsilon)>\varepsilon$.

For $d=d_{\rm pre}$ take $\gamma=\min(1,s/(c_0d))$. If $\gamma=1$ the output agrees exactly. Otherwise choose the largest $`j\in\{0,\ldots,K\}`$ with $\gamma^j\ge4\varepsilon$, taking $\gamma^0=1$ also at zero. If $j=K$ the preceding argument applies. Order the preset durations from longest to shortest with fixed tie breaking, padding unused runs with zero. Condition on all of the longest $j$ choosing $Q_d$. The event has probability $\gamma^j$ given **every** randomization of the allocation, so its conditioning leaves that randomization unchanged. The remaining component choices retain their original law. We may expose the full preset data to bound the information in any decision using their prefixes.

The remaining $K-j$ runs have total length at most $T(K-j)/K$. By maximality of $j$,

$$
 s e^{U/(j+1)}<4c_0 d< d.
$$

Use $a=j+1$ in (A1). Its first term must therefore be at least $d$, giving $d^2 T(K-j)/K\le U$. The long runs match exactly. On the others apply (A4) for the specified durations and use convexity of divergence in its first argument for the mixture. Thus the conditional divergence from the target is at most $c_0U$. The unconditional probability of passing is at least $\gamma^j/3\ge4\varepsilon/3$. This proves the impossibility side even for randomized, unequal preset allocations.

For irreducible alternatives remove zero-mass states and add a clock of rate $\lambda$ that redraws the hidden state from stationarity. This adds equal flow $\lambda\pi_x\pi_y$ on each pair of opposite edges, preserving stationarity and decreasing or preserving each paired entropy cost. Coupling up to the first redraw changes decision probabilities by at most $\lambda T$ for either allocation. Taking $\lambda T<\varepsilon/20$ leaves the strict margins just proved. This choice is specific to the budgets and imposes no uniform lower bound on mixing speed. $\square$

### A.6. The largest gain from sequential allocation

The choice $a=K$ and the separate minima of the two terms give $`d_{\rm seq}\le d_{\rm pre}\le\sqrt K\,d_{\rm seq}`$. For badly approximable angles this bounds the gain $M_{\rm seq}/M_{\rm pre}$ by $C K^{1/12}$ in the small-$`d`$ regime. Take

$$
 U=K^3,\qquad T=K^7,\qquad s=K^{-2}e^{-K^2}.
 \qquad\text{(A5)}
$$

Then $d_{\rm seq}=K^{-2}$. At $a=K$ the first preset term is $K^{-3/2}$. At any $a< K$ the second is at least $K^{-2}\exp(K^2/(K-1))$ for $K>1$. Thus $d_{\rm pre}=K^{-3/2}$ and the two caps have orders $K^{1/3}$ and $K^{1/4}$ respectively. This attains the upper order while both $d$ tend to zero.

For any other fixed irrational angle the largest order attainable by choosing the budgets is $K^{1/4}$. Indeed for $c\ge1$, $\mathcal A_\alpha(x)\le\lceil c\rceil\mathcal A_\alpha(cx)$ by multiplication of the denominator. This gives the upper bound with $c=K^{1/4}$. Conversely let $k=\lfloor K^{1/4}\rfloor$ and take coprime $p,q$ with $q\ge3$, $e_0=|q\alpha-p|$ and $kqe_0<1/4$. Such $q$ can be arbitrarily large by failure of bad approximability, reducing fractions if necessary. With $x=e_0/(kq^2)$,

$$
 \mathcal A_\alpha(x)=kq,\qquad \mathcal A_\alpha(kx)=q .
$$

For $n\le kq$ not divisible by $q$, the distance to an integer is at least $1/q-ke_0>ke_0\ge n^2x$. For $n=jq$ with $1\le j\le k$, the distance is $je_0$ and the inequality defining (13) first holds at $j=k$. The same argument up to $q$ gives the second identity. Now set $U=K^3$, $T=U/x^4$, $s=x^2e^{-K^2}$. As in (A5), $d_{\rm seq}=x^2$ and $d_{\rm pre}=\sqrt K x^2$. The preset denominator is at most $q$ by monotonicity. This proves the asserted gain for appropriately chosen budgets, without asserting it for all choices of accuracy or time.

## Appendix B. Controlling every switch time

The interpolation estimate of Section 2 is for a fixed number of readings. We give two ways to pass to all switches. The first restricts the candidate's rates and gives sharp orders of error. The second checks the probability that the colour stays constant over one specified interval and gives a convergence criterion without rate assumptions.

### B.1. The two rate bounds

**Theorem B (path TV under rate bounds).** Use the finite or countable setting of Proposition 1a, the same $n$-reading law and a fixed path horizon $U>0$. Let $\epsilon=\xi+s\le1$. If at every state the rates of jumps changing the letter sum to at most $\Gamma$, in both the forward and reversed machines, and total exits are at most $M\ge1$, then the output path TV error satisfies

$$
 D_{\rm path}\le C\min(M\epsilon,\sqrt\epsilon).
 \qquad\text{(B1)}
$$

The constant depends on $\Gamma$, the target, $\tau$ and $U$, independently of $M$. The $\sqrt\epsilon$ bound alone needs only the **forward** letter-change bound, with no assumption of a uniform total exit bound. A fixed bound on every exit implies a linear estimate by taking $\Gamma=M$ fixed. Both orders in (B1), including their dependence on $M$ for large $M$, occur for equilibrium machines with four states. A bound on mean activity alone fails by (11).

Write $K$ here for the candidate generator, $`K^\dagger=K^*`$ on $`L^2(\pi)`$, $`L=\sum_i\mathcal E_i K\mathcal E_i`$, $`F_{ij}=\mathcal E_iK\mathcal E_j`$ for $`i\ne j`$ and $`F=K-L`$. Let $`L_0=\sum_i E_iQE_i`$ and use $`F^0_{ij}`$ as in (3). The diagonal of $`L`$ retains killing at a change of letter. With both rate bounds, $`K,L`$ have norm at most $`2M`$ on $`L^2`$. Each of $`F`$ and its blocks has norm at most $`\Gamma`$. Indeed their forward and adjoint absolute row sums have the respective bounds, which give the $`L^2`$ estimates by Cauchy–Schwarz and summation against $`\pi`$. The semigroups of $`L,L^*`$ are contractions on $L^2$ and $L^\infty$ by killing. Conditioning on the successive changes gives the candidate version of (3), using $1,\mathcal E_i,L,F_{ij}$. The finite-exit bound also justifies the exponential expansion directly on $L^2$.

### B.2. The strong and projected generator errors

Put $\eta=\sqrt\epsilon$, $K_+=K$, $K_-=K^*$. With the maps in (5a) let

```math
 X_\pm=\int_1^2 e^{uK_\pm}J_\pm B(-u)\,du,\qquad
 H_\pm=K_\pm J_\pm-J_\pm Q .
```

Equation (5a) gives $X_\pm-J_\pm=O_2(\eta)$. Differentiating the integrand and taking its values at the two endpoints gives $K_\pm X_\pm-X_\pm Q=O_2(\eta)$, since at both endpoints the integrand is $J_\pm+O_2(\eta)$. Thus
$H_\pm=K_\pm(J_\pm-X_\pm)+O_2(\eta)=O_2(M\eta)$.

We also have $`J_-^*H_+=O(M\epsilon)`$. Indeed, expand $`J_-^*(e^{\tau K}J_+-J_+B(\tau))`$ by Duhamel's formula. The left side is $O(\xi)$ by the grid identities. In the integral replace $`J_-^*e^{(\tau-u)K}`$ by $`B(\tau-u)J_-^*`$ using (5a). The replacement costs $O(\eta)\cdot O(M\eta)$, so

```math
 \int_0^\tau B(\tau-u) [J_-^*H_+] B(u)\,du=O(M\epsilon).
```

Each entry in a $Q$ eigenbasis has a fixed strictly positive multiplier, the integral of two real exponentials. Division proves the estimate. The reverse estimate follows by the same argument.

For $G=L$ or $F_{ij}$ let $G_0$ be its target counterpart and $H_G=GJ_+-J_+G_0$. Then

```math
 H_G=O_2(M\eta),\qquad J_-^*H_G=O(M\epsilon),\qquad
 H_G=L V_G+W_G,\quad \|V_G\|_2+\|W_G\|_2\le C\eta .
 \qquad\text{(B2)}
```

For the first two bounds take the corresponding blocks of $H_+$ using exact intertwining of letters. For the last decomposition take those blocks of $K(J_+-X_+)+O_2(\eta)$. The part with $F$ is uniformly bounded by $C\eta$ and $L$ commutes with letter projections. The reverse version uses $L^*$.

### B.3. Integrating an error containing the fast generator

For bounded $f$ and $g\in L^2(\pi)$,

```math
 \int_0^U |\langle f,e^{tL}L g\rangle_\pi|\,dt
 \le C_U (\|f\|_2+\sqrt s\|f\|_\infty)\|g\|_2.
 \qquad\text{(B3)}
```

This estimate puts absolute values *inside* the integral. Write $`R=(K+K^*)/2`$, $`A'=(K-K^*)/2`$ and use subscripts $L$ for keeping their same-letter blocks. Let $\mathcal D(v)=\langle v,-R_L v\rangle_\pi$. This equals half the sum of $\pi_xR_{xy}(v_y-v_x)^2$ over ordered same-letter edges plus the sum of $\pi_xR_{xy}v_x^2$ over different-letter edges. For $f_t=e^{tL^*/2}f$ and $g_t=e^{tL/2}g$, differentiating squared norms gives
$`\int_0^U\mathcal D(f_t)\,dt\le\|f\|_2^2`$ and the corresponding bound for $g_t$. The integrand is $|\langle f_t,Lg_t\rangle|$. The symmetric part is controlled by Cauchy–Schwarz for the form and then in time.

On positive edges the paired flow inequality $(a-b)\log(a/b)\ge2(a-b)^2/(a+b)$ gives
$`\sum_{x\ne y:R_{xy}>0}\pi_x(A'_{xy})^2/R_{xy}\le s/2`$.
For a countable chain with bounded exits the entropy formula used here follows by integrating the jump log ratios. The negative part of the flow sum is finite since $a(\log(b/a))_+\le b$ and the total flow is finite. Since $A'1=0$,

```math
 (A'_L v)_x=\sum_{y:\,i(y)=i(x)} A'_{xy}(v_y-v_x)
           -v_x\sum_{y:\,i(y)\ne i(x)} A'_{xy},
```

where $i(x)$ is the observed letter. Cauchy–Schwarz on these two sums gives
$`|\langle f_t,A'_L g_t\rangle|\le C\sqrt s\|f\|_\infty\mathcal D(g_t)^{1/2}`$,
including the killing contribution for the second sum. Integration proves (B3).

Put $Y(t)=e^{tL}J_+-J_+e^{tL_0}$. Duhamel with (B2) gives

$$
 Y(t)=O_2(\eta),\qquad J_-^*Y(t)=O(M\epsilon)\quad(0\le t\le U).
 \qquad\text{(B4)}
$$

For the first bound the $W_L$ integral is immediate. Integrate by parts in $\int_0^t e^{(t-u)L} L V_L e^{uL_0}du$, leaving two endpoints and an integral with $L_0$ on the right. All are $O_2(\eta)$. This also proves the reverse strong bound. In the unsplit Duhamel integral for the second bound move the left semigroup across $J_-^*$ using that reverse bound. The loss is $O(\eta)\cdot O(M\eta)$ and the main term uses the projected estimate in (B2).

### B.4. From densities to TV

Pair each holding interval with the following switch. Its matrix factor $P(t)=e^{tL}F_{ij}$ has target version $P_0(t)$. Write

$$
 \Delta(t)=P(t)J_+-J_+P_0(t)=e^{tL}H_{F_{ij}}+Y(t)F^0_{ij}.
$$

Uniformly up to $U$, (B2)–(B4) give

```math
 \begin{aligned}
 \|\Delta(t)\|_2&\le CM\eta,\qquad
 \|J_-^*\Delta(t)\|\le CM\epsilon,\\  \int_0^U|\langle f,\Delta(t)v\rangle_\pi|\,dt
   &\le C\eta(\|f\|_2+\sqrt s\|f\|_\infty)\|v\|.
 \end{aligned}
 \qquad\text{(B5)}
```

For the second bound move $e^{tL^*}$ across $J_-$ by the reverse of (B4). For the integral use (B3) on $L V_{F_{ij}}$. The adjoint factor $`F_{ij}^*e^{tL^*}`$ also has strong error at most $CM\eta$ against $J_-$ by (B4) and the reverse of (B2).

In the version of (3) with $j$ switches, move factors through $J_+$ successively from the right. The last holding time without a switch uses (B4). The fully transferred term has Gram error $O(\epsilon)$. Each other term pairs a candidate prefix applied in adjoint order to $1$ with a single residual acting on a target suffix. Denote the prefix vector by $f$ and the suffix vector by $v$. They satisfy $`\|f\|_\infty+\|v\|\le C^{j+1}`$ by the fixed letter-change bound and target dimension.

First integrate the absolute value over the duration $t$ of the factor containing $\Delta$. The prefix is independent of $t$. The suffix depends on $t$ through the final holding time, but expanding it in a fixed basis and taking suprema of the coefficients permits (B5), at cost at most $C^{j+1}\eta$. For the smaller bound, move the prefix through $J_-$ using the adjoint strong estimates. This writes $f=J_-w+f'$ with
$`\|w\|+\|f'\|_\infty\le C^{j+1}`$ and $`\|f'\|_2\le(j+1)C^{j+1}M\eta`$. Use the projected bound of (B5) on $`J_-w`$ and the integral bound on $f'$, obtaining at most $(j+1)C_U^{j+1}M\epsilon$ since $\sqrt{s}\le\eta$. If the residual is on the final hold itself, the two bounds follow pointwise from (B4) and the same prefix estimate.

After the one integration, the other variables range over a simplex of volume at most $U^{j-1}/(j-1)!$. The pointwise bounds use $U^j/j!$ instead. At $j=0$ use (B4). Both series are summable even with $d^{j+1}$ letter choices and the polynomial factors in $j$ from the telescoping. This proves (B1) under both rate bounds.

### B.5. Bounding only the forward letter-change rate

Use Section 2.1 to pass to the nonexplosive reversible companion $R$, paying $O(\sqrt s)$ in full path TV by Pinsker and $O(s)$ in extra grid error by (5). Denote the original and companion letter-change rates at $x$ by $q_x^{\rm ch}$ and $r_x^{\rm ch}$. Remove, in both directions, every different-letter edge incident on a state with $r_x^{\rm ch}>2\Gamma$. For such a state,

```math
 \sum_{y:\,i(y)\ne i(x)}(\sqrt{q_{xy}}-\sqrt{R_{xy}})^2
 \ge(\sqrt{q_x^{\rm ch}}-\sqrt{r_x^{\rm ch}})^2
 \ge (1-1/\sqrt2)^2 r_x^{\rm ch}.
```

The $\pi$-average of the left side over all states is at most $2\sum_x\pi_x a_x\le s$, using the marked rates of Section 2.1 and the fact that $\sqrt{R_{xy}}$ lies between the two oriented square roots. By symmetry the total removed stationary flow is $O(s)$. In finite state spaces one may restore the row sums by changing the diagonal and couple up to the first removed jump. The path discrepancy on any bounded interval is at most its length times the removed flow. For countably many states further restrict to increasing finite sets, deleting edges to the outside and starting from the conditional stationary law. Coupling to $R$ costs in addition at most the probability of starting outside or leaving that set on the interval. This tends to zero by nonexplosion. Choose the interval to include both the grid and the desired horizon.

All the resulting finite equilibrium machines have letter-change rates at most $2\Gamma$, with some finite total exit bound possibly tending to infinity. Apply the square-root side of (B1), whose constant is independent of that total exit bound, to their grid errors $O(\epsilon)+o(1)$. Passing to the limit and adding the coupling costs proves the one-sided assertion. $\square$

### B.6. A four-state family attaining both orders

Use the rate-one flip of Section 4.1 as target. On the four states $`(y,z)\in\{-1,1\}^2`$ with uniform law, let $z$ flip at rate $R/2$ and $y$ at rate $1+a+bz$. Observe $y$. Take $R$ large, $0< b\le1/2$, and

$$
 \rho(c)=(\sqrt{R^2+4c^2}-R)/2,\qquad a=\rho(2b)/2.
$$

Each edge is symmetric. On $1,z$ the generator has eigenvalues $0,-R$. On the ordered basis $y,yz$ it is

```math
 -2(1+a)I+\begin{pmatrix}0&-2b\\-2b&-R\end{pmatrix}.
```

Its slow eigenvalue is exactly $-2$, with a unit eigenvector whose second coordinate is $O(b/R)$. The compression of the semigroup to the span of $1,y$ differs from the target by $O(b^2/R^2)$ at all times. The blocks to and from the orthogonal complement are $O(b/R)$. Letter projections preserve both spaces. Expanding a product for a fixed number of readings, any term leaving the first space must return before pairing with $1$. The total TV error of the grid is therefore at most $C b^2/R^2$.

For a comparison using the complete path, kill the $z$ chain at rate $1+a+bz$. On $1,z$ its generator is the displayed matrix with scalar part $-(1+a)I$ and off-diagonal entries $-b$. Its largest eigenvalue is $-(1+a)+\rho(b)$. The probability of no switch is at most $\exp[-(1+a-\rho(b))U]$, whereas the target gives $e^{-U}$. Since
$a-\rho(b)=b^2/R+O(b^4/R^3)$, path TV is at least $c_U b^2/R$. Given a sufficiently large $M$ and small positive error allowance $\epsilon$, take $R=\min(M,\epsilon^{-1/2})$ and $b^2=c_1\epsilon R^2$ with sufficiently small fixed $c_1>0$. The grid fits to error $\epsilon$, the letter-change rate is at most two, total exits are at most $M$, and the path lower bound has order $\min(M\epsilon,\sqrt\epsilon)$.

For direct evaluation let $w(c)=\rho(c)/(R+2\rho(c))$. The stationary two-point correlation and no-switch probability are respectively

```math
 \begin{aligned}
 C(t)&=e^{-2t}\{1-w(2b)+w(2b)e^{-(R+2\rho(2b))t}\},\\  h(t)&=e^{-(1+a-\rho(b))t}\{1-w(b)+w(b)e^{-(R+2\rho(b))t}\}.
 \end{aligned} \qquad\text{(B6)}
```

These are the two spectral decompositions in the first coordinate of each block. Flipping every $y$ sign preserves the law, so odd products of observations have zero mean. For readings $`i,j,k\in\{-1,1\}`$ at $0,t,2t$, the word probability is $(1+(ij+jk)C(t)+ik C(2t))/8$ by expanding the three indicators. This gives a finite check separate from the small-error limit.

### B.7. One probability without rate bounds

**Theorem C (constant-colour intervals).** Consider a sequence of candidates as in Proposition 1a with $\xi+s\to0$. Write $h(t)$ for the probability of no letter change in $[0,t]$ on a candidate and $h_0(t)$ for the target. Fix any one $t_0>0$. The following are equivalent.

1. $\liminf h(t_0)\ge h_0(t_0)$.
2. $h(t_0)\to h_0(t_0)$.
3. For every fixed $U>0$, the full output path TV on $[0,U]$ tends to zero.

There is no bound on state count, rates or mean activity. Agreement of the letters at the endpoints allows intervening switches. The event here excludes every intervening switch. The probability is supplied at the level of laws. For finite candidates [Theorem O](PROOF-7.md#appendix-k-finite-path-bounds-from-one-extra-observation) gives a quantitative form.

*Proof.* It suffices to prove that the first condition implies the third. Reduce to finite equilibrium machines by the companion comparison and finite restriction in B.5, this time without deleting any different-letter edges. We may take intervals increasing to infinity with the sequence and errors of finite restriction tending to zero. The companion comparison itself is required only on each fixed interval. Keep the notation $K,L,F$ of Appendix B and let $c_i=\mathcal E_i1$, $c_i^0=E_i e$.

First, $\limsup h(a)\le h_0(a)$ for each $a>0$. The event is bounded above by constancy on any finite mesh including both endpoints. Pass to the candidate limit by Proposition 1a and then to nested dense meshes of the target path. To prove the reverse bound for $0< a< t_0$, extract from any subsequence a further one on which
$J^*e^{aL}c_i\to v_i$ for each $i$. These vectors are bounded in the fixed finite space. By reversibility $e^{aL}c_i$ is the conditional probability that the preceding interval of length $a$ was entirely $i$, given the hidden state at its end. For any fixed future word with target vector $w$, (4) and the letter identities give a conditional word function $Jw+o_2(1)$ on the candidate. Thus the limiting joint probability for this past event and future word is $\langle v_i,w\rangle$.

The target counterpart is $\langle e^{aL_0}c_i^0,w\rangle$. Its excess over the limit is nonnegative for every future cylinder event. Indeed relax the past event to a finite mesh on the candidate, take the limit and then refine the mesh on the target. This argument applies to unions and differences of cylinders by specifying all their times. The excess therefore decreases on passing to smaller events.

Use future meshes requiring constant letter $i$ up to $u$ and take their mesh size to zero. The corresponding target vectors converge to $e^{uL_0}c_i^0$ by the product limit in (3). Hence

$$
 H(u)=\sum_i\langle e^{aL_0}c_i^0-v_i,\ e^{uL_0}c_i^0\rangle
$$

is nonnegative and nonincreasing, taking nested future meshes when comparing two lengths. At $u=t_0-a$, the candidate events with the exact past and the meshed future, summed over $i$, include the event of no switch up to $t_0$. Thus $H(t_0-a)\le h_0(t_0)-\liminf h(t_0)\le0$. It vanishes on a ray, so it vanishes everywhere by analyticity in the fixed target space. In particular $H(0)=0$ gives $h(a)\to h_0(a)$ along the extracted subsequence. Since every subsequence has this property, the convergence holds for the whole sequence at every such $a$.

### B.8. Detecting two switches by returns

In one finite equilibrium chain write $N(t)$ for the number of switches and $p(t)$ for the probability of equal endpoint letters. For every $\lambda>0$,

```math
 \int_0^\infty \lambda e^{-\lambda t}\Pr\{N(t)\ge2\}\,dt
 \le d\int_0^\infty \lambda e^{-\lambda t}(p(t)-h(t))\,dt .
 \qquad\text{(B7)}
```

To see this, split at the first and last switches on the event of at least two. Let the initial and final holding times be $a,b$ and the intervening duration be $v$. For starting letter $i$ and ending letter $j$, the integral on the left restricted to those letters is

```math
 \lambda\int_{a,b,v\ge0}e^{-\lambda(a+b+v)}
  \langle c_i,e^{aL}F e^{vK}F e^{bL}c_j\rangle_\pi\,da\,db\,dv
 =\lambda\langle z_i,(\lambda I-K)^{-1}z_j\rangle_\pi,\quad
 z_i=F(\lambda I-L)^{-1}c_i .
```

Here the middle evolves freely, including zero further switches. Since $K$ is self-adjoint nonpositive, this matrix in $i,j$ is positive semidefinite. Its entry sum is at most $d$ times its trace, and equal endpoints with a switch require at least two. This proves (B7) even for more than two letters where a pair of switches can end at a different letter.

Take $\lambda=1/t$. By monotonicity the left side of (B7) is at least $`e^{-1}\Pr\{N(t)\ge2\}`$. On the right, for $0< u< t_0$ the difference $p(u)-h(u)$ tends to its target value by Proposition 1a and B.7. That value is $O(u^2)$ by integrating (3) for at least two switches. The tail integral beyond $t_0$ is at most $e^{-t_0/t}$ before multiplication by $d$. Bounded convergence for each fixed $t$, and $1-h_0(t)=O(t)$, give for all sufficiently small such $t$

```math
 \limsup \Pr\{N(t)\ge2\}\le Ct^2,\qquad
 \limsup \Pr\{N(t)\ge1\}\le Ct .
 \qquad\text{(B8)}
```

In (B8) the limit is over candidates, taken before sending $t$ to zero.

### B.9. Recovering the law of switch times

Fix $U$. Discard paths with a switch closer than $\rho$ to either endpoint or two switches within $\rho$ of each other. By (B8) and stationarity the upper limit of this discarded probability is at most $C_U\rho$. Use endpoint intervals of length $\rho$ and $O(1+U/\rho)$ intervals of length $2\rho$ spaced $\rho$ apart for close pairs. The target has the same bound.

For the remaining paths the number of switches is at most $U/\rho$. We need uniform smoothness of the candidate densities away from colliding switches. Write $L_i$ for the restriction to letter $i$. Symmetry of flows and Cauchy–Schwarz give

```math
 |\langle f,F_{ij}g\rangle_\pi|
 \le\langle f,-L_i f\rangle_\pi^{1/2}
    \langle g,-L_j g\rangle_\pi^{1/2},
 \qquad
 \|e^{aL_i} F_{ij}e^{bL_j}\|_2\le C/\sqrt{ab}\quad(a,b>0).
```

The first bound uses the killing parts of the two forms on functions in the indicated blocks. The second uses $`\|(-L_i)^{1/2}e^{aL_i}\|\le C/\sqrt a`$. Split each holding semigroup in thirds. Allocate one part to each adjacent switch and keep the remaining part for the derivative estimate $`\|L_i e^{aL_i}\|\le C/a`$. Formula (3) for the candidate now gives density and first derivative bounds depending only on $U,\rho,d$ on paths with all gaps at least $\rho/2$. Passing from holding times to switch times uses at most two derivatives per switch time. The target bounds follow in fixed dimension.

Divide $[0,U]$ into equal cells of length $\Delta<\rho/4$. From the readings on this mesh insert one independent uniform switch time in each cell whose endpoint letters differ. For fixed mesh the two resulting laws approach one another in TV by Proposition 1a and data processing. To bound the reconstruction error on either law, consider every rectangle specifying one switch per designated cell and the succession of letters, whenever it contains at least one path with all gaps at least $\rho$. Include the paths without switches separately. These rectangles are disjoint up to null boundaries and every point in them has gaps at least $\rho/2$. Within each, resampling replaces the density by its average. The derivative bound gives integrated error at most $C_{U,\rho}\Delta$ summed over the rectangles, since dimension and word length are bounded and total simplex volumes are bounded. The complement has limiting upper mass at most $C_U\rho$. It may yield some of the same grid words, but resampling its restriction cannot increase that mass. Thus the limiting upper TV of the original paths is at most $C_U\rho+C_{U,\rho}\Delta$. Send $\Delta$ and then $\rho$ to zero. This proves Theorem C. $\square$

### B.10. A sharp bound from the mean number of colour switches

Activity counts all hidden jumps. Here we count only **observed switches**. Write $v_0$ for their mean per unit time on the target and $v$ for the corresponding mean on a candidate. Formula (3) gives finite $v_0$ and $`\Pr_*\{i(0)\ne i(t)\}=v_0t+O(t^2)`$ as $t\downarrow0$, since the expected count on paths with two or more switches is $O(t^2)$ and the stationary mean count is additive in time.

**Theorem D (mean excess).** Consider finite stationary candidates with $\xi+s\to0$ as in Section 2. Always $\liminf v\ge v_0$. Suppose $\limsup v\le v_0+\Delta$ for some $\Delta\ge0$. For every fixed $U>0$,

```math
 \limsup D_{\rm path}\le 1-e^{-U\beta},\qquad
 \beta=\min\left\{\frac{d-1}{d}\Delta,\frac{v_0+\Delta}{2}\right\}.
 \qquad\text{(B9)}
```

For two colours $\beta=\Delta/2$. Every binary target with a finite equilibrium realization attains this limit with a sequence of equilibrium machines of bounded size when grid error may tend to zero. Equating all sampled word probabilities *exactly* is a stronger condition.

*Proof.* Pass to reversible companions, which keep $v$ since they average the two opposite flows. Their path TV discrepancy from the original goes to zero by Section 2.1. Their finite-dimensional probabilities approach the target's. At every $t>0$ the chance of different endpoint colours is at most $tv$. Sending $t$ to zero after taking the candidate limit gives the lower bound on $v$.

Let $G_\rho$ be the paths with all switches separated by at least $\rho$ from one another and the two endpoints. Include paths with no switch. We claim

$$
 \limsup D_{\rm path}\le 1-\liminf \Pr(G_\rho).
 \qquad\text{(B10)}
$$

Indeed any subsequence has a further subsequence on which the restricted candidate measures on $G_\rho$ converge in TV. The compact switch-time regions have uniformly bounded and equicontinuous densities by B.9, there are finitely many words, and we can also take limits of the no-switch masses. By finite-dimensional convergence the limiting subprobability is dominated by the target on every cylinder. Approximation by the cylinder algebra extends the domination to all events. Thus the common mass of candidate and target is at least the candidate's mass on $G_\rho$ up to an error tending to zero along that subsequence. Applying this to subsequences attaining the upper limit proves (B10).

Take an independent exponential duration of mean $h$, with $\lambda=1/h$. Write $N$ for the switch count over that duration and $p_{\ne}$ for the probability of unequal endpoint colours. For each equilibrium candidate,

```math
 \Pr(N\ge2)\le
 \min\left\{\frac{d-1}{d}(vh-p_{\ne}),\frac{vh}{2}\right\}.
 \qquad\text{(B11)}
```

The second bound is the mean-count inequality. For exactly two switches through a specified middle colour $j$, the probabilities of words $i,j,k$ form a positive semidefinite matrix in $i,k\ne j$. Indeed with $R_i=(\lambda-L_i)^{-1}$ the three holding-time integrals give
$\lambda\langle F_{ji}R_i c_i,R_j F_{jk}R_k c_k\rangle_\pi$.
The trace is at least the entry sum divided by $d-1$. Thus conditional on exactly two switches the probability of equal endpoints is at least $1/(d-1)$ whenever that conditioning has positive probability. On this event $N-\mathbf1_{\ne}$ has conditional mean at least $1+1/(d-1)$. On three or more switches it is at least two, and on fewer than two it vanishes. Taking expectations proves (B11).

Let $K_h$ be the transition over that exponential duration restricted to at most one switch. It is a self-adjoint substochastic matrix by reversal. Concatenate $m$ independent exponential lengths for even $m$. The probability of at most one switch in **every** piece is

$$
 \langle1,K_h^m1\rangle_\pi\ge\langle1,K_h1\rangle_\pi^m
    =(1-\Pr(N\ge2))^m .
$$

This is Jensen's inequality for the spectral measure, using convexity of the even power. It does not require independence of the successive switch counts. Fix $V>U$ and take $h=V/m$. Their total duration falls short of $U$ with probability at most $V^2/(m(V-U)^2)$. When the pieces cover the interval and each contains at most one switch, violating $G_\rho$ requires a switch within $\rho$ of an endpoint or a piece boundary. The unconditional probability of such proximity is at most $2(m+2)\rho v$, by stationarity and the independence of the lengths from the path.

First take the limit over candidates with $m,V,\rho$ fixed. By bounded convergence $p_{\ne}$ tends to its target value, which is $v_0h+O(h^2)$ by the short-time expansion and the exponential second moment. Thus the limiting upper bound in (B11) is at most $\beta h+O(h^2)$. In (B10) let $\rho\downarrow0$, then let the even integer $m$ tend to infinity. The limiting common mass is at least $e^{-V\beta}$. Let $V\downarrow U$ to get (B9).

For the binary equality example use any finite equilibrium realization of the target. Independently add the indicator in Section 4.1, now with rates $\lambda=\Delta/2$ and $\lambda(1-p)/p$ on its two edges, and invert the displayed colour while the indicator is one. Assume $\Delta>0$, since at zero one can use the target itself. Every indicator flip is visible. It adds $2\lambda(1-p)$ to both the mean activity and the mean switch rate. The additional stationary entropy tends to zero, the state count at most doubles and the error on $n$ readings is at most $np$. Coupling until the first inversion gives

$$
 D_{\rm path}\le 1-(1-p)e^{-\lambda U}.
$$

For a matching lower bound use the event of two switches within $\sqrt p$ of one another. With probability at least
$(1-p)(1-e^{-\lambda(U-\sqrt p)})(1-e^{-\lambda(1-p)/\sqrt p})$
the indicator starts off, turns on by $U-\sqrt p$ and switches back within $\sqrt p$. Both switches are recorded even if other changes intervene. The target probability of a close pair goes to zero by (3) or B.9. This yields the limit $1-e^{-U\Delta/2}$. $\square$

Mean switch convergence therefore suffices for path TV convergence under the small-error hypotheses. The converse can fail. For the rate-one flip mix in a stationary weight $p$ of a symmetric flip with rate $1+1/p$. The path discrepancy on every interval is at most $p$, but the mean switch rate stays at two. This mixture is in equilibrium.

### B.11. A finite bound for the opening example

For the rate-one target and the indicator of Section 4.1, take $U=\lambda=1$. For any $0< w<1$ the target's switch times form a unit Poisson process. Its expected number of chronological pairs within $w$ of one another is $`\int_0^1\min(w,1-t)\,dt=w-w^2/2`$. This follows by integrating the constant joint intensity for distinct ordered times with the earlier time first. The chance of such a pair is at most this expectation. Using the first indicator excursion as above gives

$$
 (1-p)(1-e^{-(1-w)})(1-e^{-(1-p)w/p})-w+w^2/2
 \ \le D_{\rm path}\le\ 1-(1-p)e^{-1}. \qquad\text{(B12)}
$$

The no-switch gap (11) is a separate lower bound. It does not give the full limiting TV. For $p\downarrow0$ the latter tends to $1-e^{-1}$, since $\Delta=2$ and Theorem D applies. The script evaluates (B12) at $p=1/1000$ and $w=10p$, ten times the relaxation time of the indicator. For the printed interval it encloses each $e^{-x}$ by taking the alternating sums through degrees 17 and 18 at $x/16\in[0,1]$, raising both rational endpoints to the sixteenth power, and rounding outwards after substitution. The result is $0.617816\le D_{\rm path}\le0.632489$.

## Appendix C. Exact samples and hidden switches

Fix the sampling interval at one by choosing the unit of time. A different fixed spacing rescales the constants below. Let the target satisfy (1). Compare a stationary continuous-time machine with $m$ occupied states, generator $K$, and entropy production rate at most $s$. No uniform rate bound is assumed. Denote by $v,v_0$ the two mean rates of **observed** switches, and by $D_{\rm path}$ the TV error over $[0,U]$.

**Theorem E (exact grid).** If the joint law of $m+r-1$ consecutive readings agrees exactly with the target law, then all sampled word probabilities agree, and

$$
 |v-v_0|+D_{\rm path}\le C s\exp(C\sqrt m).
 \qquad\text{(C1)}
$$

Here $C$ depends on the target and $U$. For a finite reversible target on the letters themselves, the **bound** (C1) also holds given just the two-time laws at lags $0,1,\ldots,m+d-1$. In particular a discrepancy bounded below by a fixed positive number as $s\downarrow0$ requires at least order $(\log(1/s))^2$ states. For a general target the theorem does not assume that a finite exact sampled realization exists at every $s$.

The proof uses all-word agreement to constrain fast decay rates that are invisible to approximate samples. We give a continuous-time resolvent argument, and include the response estimate used both there and for paths.

### C.1. What the samples fix

On the direct sum of hidden and target spaces take the matrices
$\mathcal E_i e^K\oplus E_i e^Q$ acting on $1\oplus e$. The span generated by products of lengths at most $j$ starts in dimension one. Once it stops growing it is invariant, so it reaches the full generated space by $j=m+r-1$. The linear functional given by the difference of the two stationary expectations vanishes on these products by the hypothesis and marginalization, hence on all lengths.

Put $K_+=K$, $`K_-=K^*`$, $`S=(K+K^*)/2`$, $A'=(K-K^*)/2$. Here $S$ names the reversible generator. Let $J_\pm,J_s$ be the basis-word maps of Section 2.1 with $J_s$ built from $S$. They commute with letter projections, send $e$ to $1$ and are uniformly bounded into $L^\infty$. The grid identities give

```math
 J_-^*e^{kK}J_+=e^{kQ}\quad(k=0,1,\ldots),\qquad
 \|e^S J_s-J_s e^Q\|_2+\|J_\pm-J_s\|_2\le C\sqrt s .
 \qquad\text{(C2)}
```

For the fully observed Markov target use the same isometry for all three maps, lifting letter functions. The two-time identities through lag $m+d-1$ imply those at every integer by the linear recurrence given by the product of the two step characteristic polynomials. The norm estimate follows by the gluing calculation of (4) using the two-time laws at lags one and two. In either case, transposition gives the reverse of (C2).

Choose $`R_0>1+2\|Q\|`$. For $z\ge R_0$ outside the decay rates $-\mathrm{Re}\lambda$ of $K,S$, denote by $\Pi_K,\Pi_S$ the spectral projections onto the generalized eigenspaces with decay rate **greater** than $z$. In general $\Pi_K$ is oblique. It is a real polynomial in $e^K$ that can also be chosen to vanish at $e^Q$. Indeed the eigenvalues of $e^K$ inside the circle of radius $e^{-z}$ are precisely those coming from the selected spaces. Even if several logarithms give the same sampled eigenvalue, their real parts agree. Interpolate constants one inside and zero outside, with zero derivatives to the required Jordan orders and conjugate-symmetric data. Thus

```math
 J_-^*\Pi_K J_+=0,\qquad
 \langle \Pi_{K^*} J_-u,\Pi_K J_+u\rangle_\pi=0
 \quad(u\in V),
 \qquad\text{(C3)}
```

using $`\Pi_{K^*}=\Pi_K^*`$ and $\Pi_K^2=\Pi_K$.

### C.2. A finite-dimensional response estimate

If $h(t)$ is a real scalar impulse response of a stable $l$-dimensional system with no instantaneous term, so that $h(t)=v^*e^{tG}w$ for $t\ge0$ with $\mathrm{Re}\mathrm{spec} G<0$, then

```math
 \int_0^\infty |h(t)|\,dt\le 2l\,\sup_\omega|\widehat h(\omega)|.
 \qquad\text{(C4)}
```

Extend $h$ by zero to negative times. On the positive half-line the integral operator with kernel $h(x+y)$ is reflection followed by convolution and restriction. Its norm on $L^2$ is at most the displayed frequency supremum by Plancherel. Its rank is at most $l$ by factoring the matrix exponential. Multiply the output by $\mathrm{sgn}h(2x)$ and take the trace. Each factor in the finite-rank decomposition consists of square-integrable functions, so the trace is the diagonal integral $\int_0^\infty |h(2x)|dx$. It is bounded by the rank times the operator norm. This proves (C4).

For $G_0=K_\pm$ or its same-letter part $L_\pm=\sum_i\mathcal E_i K_\pm\mathcal E_i$, put $D_0=I-(G_0+G_0^*)/2$. Write $`\|f\|_H=\|H^{1/2}f\|_2`$ for a positive definite $H$. We use the estimate

```math
 \int_0^U |\langle v,e^{tG_0}w\rangle_\pi|\,dt
 \le C_U m\,\|v\|_{D_0^{-1}}\|w\|_{D_0^{-1}} .
 \qquad\text{(C5)}
```

Apply (C4) with generator $G_0-I$. The resolvent $(I+\mathrm i\omega-G_0)^{-1}$ has norm at most one from the $D_0^{-1}$ norm to the $D_0$ norm, by taking the real part of the inner product with the solution. This bounds the transform. Undoing the discount on $[0,U]$ costs at most $e^U$.

### C.3. Comparing projections without a smallest stationary mass

For $H=K,S$ set

$$
 L_H(z)=\prod_{\lambda\in\mathrm{spec}H}
   \frac{z-\mathrm{Re}\lambda}{|z+\mathrm{Re}\lambda|},
$$

counting algebraic multiplicities. We show

```math
 \|\Pi_{K_\pm}-\Pi_S\|_{\infty\to2}
    \le C m^2 L_K(z)L_S(z)\sqrt{s/z}.
 \qquad\text{(C6)}
```

Work over the complexified spaces and write $R_H(w)=(wI-H)^{-1}$, $w=-z+\mathrm i\omega$, $w'=z+\mathrm i\omega$. The matrix $(wI-K)(w'I-K)^{-1}$ is a contraction since $\mathrm{Re}\langle f,Kf\rangle_\pi\le0$. Its determinant has modulus at least $1/L_K(z)$ by comparing the distance ratios at each eigenvalue. Every singular value is at most one, hence its least singular value is at least $1/L_K(z)$. The two resolvents commute. Thus for $`\|f\|_2=1`$ and $g=R_K(w)^* f$,

```math
 \int_{\mathbb R}\|g\|_2^2\,\frac{d\omega}{2\pi}
 \le L_K(z)^2 \int_{\mathbb R}\|R_K(w')^* f\|_2^2\,\frac{d\omega}{2\pi}
 \le L_K(z)^2/(2z).
```

The last inequality is Plancherel for $e^{-zt}e^{tK^*}f$ on the positive half-line.

For the symmetric matrix a different norm is needed. We claim

```math
 \|R_S(w)\|_{\infty\to\infty}
 \le C m^2 L_S(z)/(z+|\omega|).
 \qquad\text{(C7)}
```

Set $T=-S$ and $a=z-\mathrm i\omega$, so $R_S(w)=-(aI-T)^{-1}$. We bound $(aI-T)^{-1}$ in norm. For each positive eigenvalue $r'$ of $T$ use $b_{r'}(x)=(x-r')/(x+r')$ and multiply the factors to obtain $`B_*(x)`$. Let $`P_0`$ be the projection onto the zero eigenspace. It is a sup-norm contraction by the limit of $`e^{-tT}`$. Then $`B_*(T)(I-P_0)=0`$ and $|B_*(a)|\ge1/L_S(z)$. For any partial product $F$ with $j$ factors we have $`\|F(T)\|_{\infty\to\infty}\le1+4j`$. Indeed $F(x)-1$ is the Laplace transform of a real impulse response of dimension at most $j$ by partial fractions, with negative poles. Its frequency supremum is at most two. Use (C4) and the sup-norm contraction of $e^{-tT}$ in the Laplace integral.

Telescope $`B_*(a)-B_*(T)`$ after dividing by $aI-T$. In each term retain the scalar factors on one side, with modulus at most one, and use the partial product bound on the other. The divided difference of the single remaining factor equals $2r'/[(a+r')(T+r'I)]$, of sup-norm at most $2/|a+r'|$ by the Laplace resolvent. There are at most $m$ terms. Restrict on the right by $I-P_0$, use $|a+r'|\ge(z+|\omega|)/\sqrt2$, and then add the zero-space term $P_0/a$. This proves (C7), including reducible $S$.

Row sums of $A'$ vanish. The flow calculation of B.3 and Cauchy–Schwarz yield
$`\|A'g\|_1\le C\sqrt{s}\,\|(-S)^{1/2}g\|_2`$.
Since $(\overline w I-K^*)g=f$, the latter norm is at most $`\sqrt z\|g\|_2+\|g\|_2^{1/2}`$. The resolvent identity gives $R_K(w)-R_S(w)=R_K(w)A'R_S(w)$. Integrating along the line $\mathrm{Re}w=-z$ gives the difference of the fast projections by closing to the left, since the resolvent difference is $O(|w|^{-2})$ on the large semicircle for each fixed machine. Pair with $f$ on the left and a sup-norm unit vector on the right, using skew-adjointness to put $A'$ on $g$. By (C7) the remaining integral is bounded by

```math
 C m^2 L_S(z)\sqrt s
 \int_{\mathbb R}\frac{\sqrt z\|g\|_2+\|g\|_2^{1/2}}{z+|\omega|}\,d\omega .
```

The first term uses Cauchy–Schwarz and $`\|(z+|\omega|)^{-1}\|_{L^2}=O(z^{-1/2})`$. The second uses Hölder with exponents $`4,4/3`$ and $`\|(z+|\omega|)^{-1}\|_{L^{4/3}}=O(z^{-1/4})`$. The preceding Plancherel bound and $L_K(z)\ge1$ give (C6). The same proof applies to $K^*$.

### C.4. From the fast tail to generator bounds

Use
$D=I-S$, $E=I-(L_++L_-)/2$, $F_\pm=K_\pm-L_\pm$,
$\gamma_\pm=F_\pm1$, $\gamma=(\gamma_++\gamma_-)/2$.
Write $W$ for multiplication by $1+\gamma$. As quadratic forms $W\le E$ and $D\le2E$, by bounding every across-letter squared difference by twice the sum of the two squares. The letter projections commute with $E$. Below $\zeta=s\exp(C\sqrt m)$, where increasing the constant $C$ a fixed number of times absorbs fixed powers of $m$ and fixed factors. We never replace $\zeta$ by a smaller power of $s$.

**Indicators.** Let $P_R$ denote the orthogonal spectral projection of $-S$ on $[R,\infty)$. We first prove for each letter indicator $c_i=\mathcal E_i1$ that

```math
 \|P_R c_i\|_2^2\le \zeta/R\qquad(R\ge R_0).
 \qquad\text{(C8)}
```

If $R\ge R_0 e^{2\sqrt m}$, choose $z$ between $R e^{-2\sqrt m}$ and $R e^{-\sqrt m}$ with $L_K(z)L_S(z)\le e^{C\sqrt m}$. Indeed the integral of the logarithm of this product over the whole positive axis under $dz/z$ is at most $Cm$. Each nonzero decay rate contributes the finite integral of $\log((1+x)/|1-x|)$ under $dx/x$, and a zero rate contributes zero. The interval has logarithmic length $\sqrt m$, so we can choose a point off the finitely many rates with the stated bound. Apply (C3) with $u=E_i e$, for which both lifts are $c_i$. The orthogonal pair of vectors in (C3) is within the right side of (C6) of the same vector $\Pi_S c_i$. If two orthogonal vectors lie within distance $b$ of a third, the latter has norm at most $3b$ by the triangle inequality and Pythagoras. This gives (C8) by $P_R\le\Pi_S$ and the lower bound on $z$. In the remaining range the estimate $`\|P_{R_0}J_s\|_2\le C\sqrt s`$ follows from (C2) on each target eigenvector since $e^{-R_0}$ lies strictly below the target step spectrum. Increase the exponential constant to obtain (C8) there too.

There are at most $m$ spectral atoms. Applying (C8) at each high atom bounds $`\|P_{R_0} S c_i\|_{D^{-1}}`$ by $C\sqrt{m\zeta}$. The corresponding part of $J_s Q E_i e$ has norm $O(\sqrt s)$ by the preceding step-spectrum separation. On bounded speeds $\lambda\in[0,R_0]$ and target speeds $r'$ we have $|\lambda-r'|\le C|e^{-\lambda}-e^{-r'}|$. Apply (C2) to each target eigenvector and sum. Absorbing $m$ yields

```math
 \|S c_i-J_s Q E_i e\|_{D^{-1}}\le C\sqrt\zeta .
 \qquad\text{(C9)}
```

On letter $i$, $\gamma=-S c_i$. Since $D\le2E$, we may take (C9) in the $E^{-1}$ norm and then restrict to the letter. Thus $\gamma$ is the sum of a uniformly bounded function and a function of $E^{-1}$ norm at most $C\sqrt\zeta$. For each real $w$ bounded by a fixed constant this implies

```math
 \|w\|_W^2\le C(\|w\|_D^2+\zeta),\qquad
 \|\mathcal E_i w\|_D^2\le C(\|w\|_D^2+\zeta).
 \qquad\text{(C10)}
```

In fact $`\|w^2\|_E\le C(\|w\|_D+\|w\|_W)`$ by the same-letter differences and the killing term. Pair the decomposition of $\gamma$ with $w^2$, absorb the term in $`\sqrt\zeta\|w\|_W`$ by the squared-norm inequality, and obtain the first bound. In the second, the only extra cost at letter boundaries is controlled by $`\int\gamma w^2\,d\pi`$.

**Word vectors.** By skew-adjointness and the edge estimate in C.3,
$`\|A'f\|_{D^{-1}}\le C\sqrt s\|f\|_\infty`$. Duhamel gives
$`\|(e^{K_\pm}-e^S)f\|_D\le C\sqrt{s}\|f\|_\infty\int_0^1\|D e^{tS}\|\,dt\le Cm\sqrt s\|f\|_\infty`$.
The last step bounds the maximum over speeds by the sum of $(1+\lambda)e^{-t\lambda}$, each of integral at most two. For a basis word first omit the initial letter restriction. The remaining function is one step applied to a shorter word function. The discrepancy of the shorter functions in $L^2$ is $O(\sqrt s)$ by the conditional path comparison of Section 2.1, whether or not the shorter word belongs to the basis. Since $D^{1/2}e^S$ is uniformly bounded, the pre-restriction difference is $O(m\sqrt s)$ in the $D$ norm. Restore the letter restriction with (C10). For single-letter words there is no discrepancy. We get

```math
 \|J_\pm-J_s\|_{V\to D}\le C\sqrt\zeta .
 \qquad\text{(C11)}
```

Repeat the proof of (C8) for a unit vector $u$ of $V$ using (C3). Each $\Pi_{K_\pm}J_\pm u$ differs from $\Pi_S J_s u$ by the projection error from (C6) times the bounded sup norm, plus $`\|\Pi_S(J_\pm-J_s)u\|_2\le C\sqrt{\zeta/z}`$ by (C11). The same logarithmic choice gives $`\|P_R J_s\|_2^2\le\zeta/R`$ after adjusting $`C`$. The spectral-atom argument of (C9) now applies to every target vector. Together with (C11), $`\|Sw\|_{D^{-1}}\le\|w\|_D`$ and the bound on $A'$, this yields

```math
 T_\pm=K_\pm J_\pm-J_\pm Q,\qquad
 \|T_\pm\|_{V\to D^{-1}}\le C\sqrt\zeta,\qquad
 \|J_\mp^*T_\pm\|\le Cm\zeta .
 \qquad\text{(C12)}
```

For the last inequality use (C2) at zero and one and expand twice,

```math
 \begin{aligned}
 0&=\int_0^1 e^{(1-t)Q} J_-^* T_+e^{tQ}\,dt\\  &\quad+\int_{u,v\ge0,\ u+v\le1}
     e^{uQ} T_-^*e^{(1-u-v)K}T_+e^{vQ}\,du\,dv .
 \end{aligned}
```

Use (C5) for $K$ on the second term, expanding the target factors in a fixed basis, to bound it by $Cm\zeta$. The first term has fixed positive entry multipliers in a target eigenbasis. Interchanging the orientations proves both inequalities. Projecting to letter blocks preserves the last bound and preserves the first norm bound with $E^{-1}$ in place of $D^{-1}$, by $D\le2E$. In particular take matrix entries at $E_i e,E_j e$ for $i\ne j$ to compare the mean oriented letter flows. Summing bounds $|v-v_0|$ as claimed.

### C.5. Summing over all paths without an exit cap

The generator residuals in (C12) are small in a weighted norm. We must use the weights before taking absolute values over arbitrarily many switches.

For a specified letter path of length $t\le U$ let $M_\pm,M_0$ denote the matrix densities of (3) before pairing the endpoints, using $K_\pm,Q$ respectively. Include the initial and final letter projections. Use counting measure on successive letters and Lebesgue measure on the ordered switch times, with one atom for each path without a switch. Write $\int_{\rm paths}$ for this integration and summation. The target matrices satisfy $`\int_{\rm paths}\|M_0\|\le C_U`$ by the factorial bound after (3). A signed law here is measured by the integral of the absolute density. Define

$$
 d_\pm(x)=\sup_{0\le t\le U}
 \int_{\rm paths} |(M_\pm 1)(x)-(J_\pm M_0 e)(x)|.
$$

These functions are bounded by $C_U$ since the first term is a probability density and the second has bounded total absolute mass. For each orientation take the finite family $\mathcal G_\pm$ of vectors $g=\mathcal E_i T_\pm E_j b$, over all letter pairs including $i=j$ and a fixed orthonormal basis $b$ of $V$. Set $`p_\pm=\sum_{g\in\mathcal G_\pm}\int_0^U|e^{tL_\pm}g|\,dt`$ with pointwise absolute value.

Apply (C5) to $L_\pm$ with $w=g$ and with $`v=\sqrt{(1+\gamma(x))/\pi_x}\,\mathbf1_{\{x\}}`$. Its $W^{-1}$ norm is one, so its $E^{-1}$ norm is at most one by $E\ge W$. Pairing against $v$ therefore controls the pointwise integral multiplied by $\sqrt{\pi_x(1+\gamma(x))}$. Squaring and summing over $m$ states and using (C12) gives

```math
 \|p_\pm\|_W^2+\|F_\pm p_\pm\|_{W^{-1}}^2\le C_U m^3\zeta .
 \qquad\text{(C13)}
```

For the second term use $(F_\pm p)^2\le\gamma_\pm F_\pm(p^2)$ and $\gamma_\pm\le2\gamma$, then take the adjoint against the constant.

For any nonnegative $h$, $u=(I-K_\pm)^{-1}h$ is nonnegative. Set $w=\min(1,u)$. Where $u-w>0$, one has $w=1$ and $K_\mp w\le0$. Hence
$`\|w\|_D^2\le\langle w,(I-K_\pm)u\rangle=\langle w,h\rangle\le\|w\|_W\|h\|_{W^{-1}}`$.
Applying (C10) and absorbing the product gives

```math
 \|\min(1,(I-K_\pm)^{-1}h)\|_W^2
 \le C(\zeta+\|h\|_{W^{-1}}^2).
 \qquad\text{(C14)}
```

**Conditional starts.** Telescope the matrix products in $M_\pm1-J_\pm M_0e$ from the right. At a switch $i\to j$ the residual is $\mathcal E_i T_\pm E_j$. During a hold use Duhamel with $L_\pm J_\pm-J_\pm L_0=\sum_i\mathcal E_i T_\pm E_i$. Thus each difference term consists of a candidate prefix, one residual block, and a target suffix. On summing over all paths, a switch insertion is integrated over its time as one of the switch coordinates. A hold insertion uses the additional integration variable from Duhamel. For either insertion, restricting the adjoining letters only decreases the estimates obtained by taking absolute values and summing all prefixes and suffixes. The suffix integral after expansion in the fixed basis costs at most $C_U$.

At insertion time $u$, with no previous switch the absolute prefix contribution at $x$ is bounded by $|e^{uL_\pm}g|(x)$. If there has been a switch, split at its last time $l$ before $u$. The prefix up to $l$ has nonnegative matrix density. Summing it and using the last switch and final hold bounds the contribution by

```math
 \int_0^u (e^{lK_\pm}F_\pm |e^{(u-l)L_\pm}g|)(x)\,dl .
```

Integrate up to $U$, sum the finite residual family, and use $`\int_0^U e^{lK_\pm}\,dl\le e^U(I-K_\pm)^{-1}`$ entrywise. Together with the unconditional pointwise bound on $d_\pm$ this yields

```math
 d_\pm\le C_U\min\{1,p_\pm+(I-K_\pm)^{-1}F_\pm p_\pm\},
 \qquad \|d_\pm\|_W^2\le C_U m^3\zeta ,
 \qquad\text{(C15)}
```

using $\min(1,x+y)\le x+\min(1,y)$ for nonnegative numbers, (C13) and (C14). No residual estimate depending on the number of switches was summed. All density expansions are absolutely integrable for each fixed finite generator before the uniform bounds are taken.

**Stationary start.** The same expansion applies after averaging. The fully transferred target term is exact since $J_-e=1$ and $J_-^*J_+=I$. For a fixed $g\in\mathcal G_+$ the measure of a forward prefix weighted at its end by $g$ becomes, under path reversal, the measure with signed starting weights $g\pi$ and evolution by $K_-$. We bound its total absolute mass for each length $u\le U$.

For a prefix without a switch use
$Z(t)=J_-^*e^{tL_+}g$. It has $Z(0)=O(m\zeta)$ by (C12), and

$$
 Z'(t)=L_0 Z(t)+(L_-J_--J_-L_0)^* e^{tL_+}g .
$$

By (C5) and (C12) the forcing term has integrated norm $O_U(m\zeta)$. Thus $`\sup_{t\le U}\|Z(t)\|\le C_Um\zeta`$. The no-switch mass at any initial letter is obtained by pairing with $E_i e$. After the first switch in the reversed prefix, momentarily replace the remainder of that path by $J_-M_0 e$. The vector of first-switch contributions before the remainder is

```math
 J_-^*F_+e^{tL_+}g
 = F_0 Z(t)+(F_-J_--J_-F_0)^* e^{tL_+}g .
```

Destination letter projections can be taken separately since $J_-$ intertwines them and $g$ is supported on one initial letter. Again the time integral of the norm is $O_U(m\zeta)$. Pairing with the target continuation and integrating costs only another factor $C_U$. Restoring the actual remainder costs at most

```math
 \int_0^u\langle F_+|e^{tL_+}g|,d_-\rangle_\pi\,dt
 \le\langle F_+p_+,d_-\rangle_\pi
 \le C_Um^3\zeta
```

by (C13) and (C15). This proves the desired bound for every signed prefix. Integrate over the insertion time, include the original target suffix with its bounded integral and sum over the fixed basis and letters. We obtain $D_{\rm path}\le C_Um^3\zeta$, which gives (C1) with the switch-rate estimate in C.4. $\square$

## Appendix D. The cost of hiding fast returns

Take a stationary two-colour chain with rate $\beta/2>0$ in each direction. Use the same time unit as in Appendix C. An excursion that returns quickly contributes two switches to a continuous record. Even a very small chance of catching it on a sample grid would spoil **exact** agreement. We construct auxiliary states that cancel its contribution to every grid probability while preserving positivity of the continuous-time rates.

**Theorem F (a binary target).** For each fixed $a>0$ there are irreducible continuous-time chains indexed by $R\to\infty$, matching all joint laws on the integer grid exactly, with

$$
 \begin{aligned}
 m&=O((\log R)^2),&
 \sigma+H(\text{state}\mid\text{colour})&=O((\log R)/R),\\
 A&=\beta/2+a+o(1),& v&=\beta/2+a+o(1),\\
 \mathbb P(\text{no switch on }[0,U])&\longrightarrow e^{-(\beta+a)U/2},&
 D_{\rm path}&\longrightarrow 1-e^{-aU/2}.
 \end{aligned}
 \qquad\text{(D1)}
$$

Here $U>0$ is arbitrary and fixed. Constants may depend on $\beta,a$ and in path estimates on $U$. In particular, the least state count at $\sigma\le s$ allowing a fixed path TV gap $b\in(0,1)$ is of order $(\log(1/s))^2$ as $s\downarrow0$. The order also holds for a fixed positive lower bound on $v-v_0$ or for both requirements together. The lower bound is Theorem E, even with just its two-time conditions. For the upper bound take $a$ large enough for strict inequalities in the limits, then $R=s^{-2}$. Thus the mean activity can stay bounded and the conditional entropy can vanish. The extra switches in (D1) attain the limiting bound in Theorem D even with exact grid probabilities, with $\Delta=a$.

### D.1. A positive matrix exponential with two sampled decay rates

Fix $\delta=1/1024$, $d_*=32\delta$ and $R'=(1-\delta)R$. For every sufficiently large $R$ we construct a real matrix $H_R$ of odd size $n=2l+1=O(\log R)$ with nonnegative off-diagonal entries. The diagonal lies between $-R$ and $-(1-\delta)R$, and the off-diagonal row and column sums are at most $R/10$. In particular the row and column sums of $-H_R$ lie between $4R/5$ and $11R/10$. Writing $b_n$ for the column of ones, at every integer $k\ge0$ we will have

$$
 b_n^* e^{kH_R} b_n=L e^{-kR'}-(L-n)e^{-kR},\qquad
 R^6\le L-n\le R^C .
 \qquad\text{(D2)}
$$

Choose $n$ by rounding a sufficiently large fixed multiple of $\log R$ up to the next odd integer. Put $c=1/(8n)$ and $\gamma_j=2\pi j/(\delta R)$ for $1\le j\le l$. For all large $R$, $\gamma_l\le c$. Expand

$$
 F(z)=\prod_{j=1}^l ((z+c)^2+\gamma_j^2)
     =\sum_{i=0}^{n-1} a_i z^{n-1-i}.
$$

The coefficients are positive with $a_0=1$ and $a_i\le 2cl a_{i-1}\le a_{i-1}/4$ for $i\ge1$. Within each quadratic the coefficients in descending degree have consecutive ratios at most $2c$. For any product term contributing to $a_i$, decrease the first positive coefficient index by one. Each term of $a_{i-1}$ has at most $l$ preimages. This proves the bound.

In $(z-(1-c))F(z)$ every coefficient except the leading one is negative. Take its companion matrix $C$ with ones on the superdiagonal and the negated lower coefficients in ascending degree on the last row. Its eigenvector at $1-c$ has entries $v_i=(1-c)^{i-1}$ for $1\le i\le n$. Consequently

$$
 T=cI+\mathrm{diag}(v)^{-1} C\mathrm{diag}(v)
$$

is irreducible and stochastic, with simple eigenvalues $1$ and $\pm i\gamma_j$. In every row before the last it holds with probability $c$ and moves one place right with probability $1-c$. For its stationary vector $\nu$ the flow out of the first $i< n$ sites is $(1-c)\nu_i\le \nu_n$, hence $\nu_n\ge (1-c)/n$.

Set $D_{ii}=d_*^{n-i}$ and $H_R=-R I+\delta R D^{-1}TD$. The forward off-diagonal is at most $R/32$ and the total backward contribution of the last row is at most $\delta R$. This gives the stated row and column bounds. Since $H_R+RI$ is entrywise nonnegative, $e^{uH_R}$ is entrywise nonnegative at every $u\ge0$. At integer times all eigenvalues $-R\pm 2\pi i j$ have the same exponential. Thus for $\Pi=D^{-1}b_n\nu D$,

```math
 e^{kH_R}= e^{-kR'}\Pi+e^{-kR}(I-\Pi),\qquad
 d_*^{-(n-1)}(1-c)/n\le L=b_n^*\Pi b_n\le n d_*^{-(n-1)} .
```

The choice of the multiple in $n$ gives (D2). The cancellation uses integer times only.

### D.2. Linking the speeds

Choose a constant $S_0$ large enough for D.1 and greater than $1000(1+\beta+a)$. Let $R_j=R(1-\delta)^j$, stopping at $S=R_J\in[S_0,S_0/(1-\delta))$. Use the matrices $H_j$ of D.1 at $R_j$ for $j< J$, with sizes $n_j$, columns $b_j$ and coefficients $L_j$. Put

$$
 w_0=1,\qquad
 w_{j+1}=\frac{w_j L_j}{L_j-n_j},\qquad
 t_j^2=\frac{w_j}{L_j-n_j},\qquad t_j>0 .
$$

Multiplying (D2) by $t_j^2$ gives two consecutive terms with opposite signs upon summation. In particular

$$
 e^{-kR}+\sum_{j< J}t_j^2 b_j^* e^{kH_j} b_j-w_J e^{-kS}=0
 \quad(k=0,1,\ldots).
 \qquad\text{(D3)}
$$

Since $\log w_J\le\sum_{j< J} n_j R_j^{-6}$, summing along the geometric sequence back from $S$ gives

$$
 1\le w_J\le C,\quad
 \sum_{j< J}n_j=O((\log R)^2),\quad
 \sum_{j< J} n_j t_j^2 R_j^p(1+\log R_j)\le C_p
 \quad(0\le p\le4).
 \qquad\text{(D4)}
$$

Also $t_j\ge R_j^{-C}$ by the upper bound in (D2).

### D.3. Making all sampled words agree

We use real functions with the stationary inner product. Give each colour $\sigma=\pm1$ mass $P=1/2$. The subspace $V$ of functions of the colour has orthonormal basis $1,f$, where $f(\sigma)=\sigma$, and target generator $B=-\beta f f^*$. Here $\sigma$ as a sign is local to the construction. In the mean-zero space within each colour use the following matrices and column vectors in orthonormal coordinates, to be specified in D.4,

```math
 H=(-R)\oplus\bigoplus_{j< J} H_j\oplus(-S),\qquad
 y=\sqrt{a/R}\begin{pmatrix}1\\ (t_j b_j)_{j< J}\\ \sqrt{w_J}\end{pmatrix},
 \qquad
 x=\sqrt{a/R}\begin{pmatrix}1\\ (t_j b_j)_{j< J}\\ -\sqrt{w_J}\end{pmatrix}.
```

By (D3), $x^*e^{kH}y=0$ at all nonnegative integers, including zero. Let $\mathcal H$ be the direct sum on the two colours and let $\mathcal x,\mathcal y$ have coordinates $-\sigma x,-\sigma y$ in colour $\sigma$. Define

```math
 X=-f\mathcal x^*,\qquad Y=\mathcal y f^*,\qquad
 D_1=\begin{pmatrix}I&0\\Y&I\end{pmatrix}
     \begin{pmatrix}I&X\\0&I\end{pmatrix},\qquad
 K=D_1(B\oplus\mathcal H)D_1^{-1}.
 \qquad\text{(D5)}
```

Both shears and their adjoints fix $1$, so $K1=K^*1=0$. For every product $w$ of $e^{\mathcal H}$ and colour projections restricted to the mean-zero spaces, $XwY=0$. Each block of $w$ is zero or an integer power of $e^H$. Include the empty product, so $XY=0$.

Let $N$ be the span of the images of all $wY$. It is invariant under the two kinds of factors and $XN=0$. The shears and their inverses preserve $V\oplus N$ and induce the identity modulo $N$. Hence $e^K$ induces $e^B$ there and each colour projection induces the corresponding target projection. A product of the sampled transitions and projections applied to $1$ has exactly the target expectation, since $1\perp N$. This proves equality for arbitrary sampled words once we show that $K$ is a Markov generator.

### D.4. Choosing positive stationary weights

In each colour take a main site $b$, a return site $0$, one site per coordinate of every $H_j$ and a terminal site. Call the last two kinds auxiliary. For constants $\kappa=1/100$, $\epsilon=\min(\kappa,\beta/100)$ and $\tau_*=2-C_0/R$, with $C_0$ fixed later, assign the following stationary masses in **each** colour,

$$
 \begin{aligned}
 \mu_0&=a/(R\tau_*^2),\\
 \mu_i&=a t_j^2/(R\kappa^2) &&\text{in block }j,\\
 \mu_i&=a w_J S^2/(R\epsilon^2) &&\text{at the terminal site},\\
 \mu_b&=P-\mu_0-\sum_{\rm aux}\mu_i .
 \end{aligned}
$$

Write $R_i=R_j$ in a block, $R_i=S$ at the terminal site and $R_b=0$. By (D4) and the lower bounds on $t_j$,

$$
 \sum_{\rm aux}\mu_i(1+R_i)\le C/R,\qquad
 \min_i\mu_i\ge R^{-C},\qquad \mu_b=P-O(1/R)
 \qquad\text{(D6)}
$$

for all sufficiently large $R$. This proves the state and conditional entropy bounds in (D1). Indeed the main site in each colour costs $O(1/R)$ in conditional entropy and the remaining mass costs at most $O((\log R)/R)$.

Here are orthonormal coordinates realizing the mean-zero block in each colour. Let $P'=P-\mu_0$, $u=\sqrt{\mu_b/P'}$. Take

$$
 g_0(0)=\sqrt{P'/(P\mu_0)},\qquad
 g_0(i)=-\sqrt{\mu_0/(PP')}\quad(i\ne0).
$$

For auxiliary $i$ let $g_i(0)=0$ and

$$
 g_i(l)=\frac{\mathbf 1_{i=l}}{\sqrt{\mu_i}}-d_l\sqrt{\mu_i}\quad(l\ne0),
 \qquad d_b=\frac1{P'u},\quad d_l=\frac1{P'(1+u)}\ \ (l\text{ auxiliary}).
$$

Indeed $\sum_{l\ne0}\mu_l d_l=1$ and $\sum_{l\ne0}\mu_l d_l^2=2/(P'(1+u))$. These identities give zero means, orthogonality to $g_0$ and $\langle g_i,g_j\rangle=\mathbf 1_{i=j}$ for auxiliary indices. Also $d_b=2+O(1/R)$ and the other $d_l=1+O(1/R)$.

### D.5. Positivity in the original site coordinates

Use the same letter for a column and its function in this basis, distinguishing a site evaluation by parentheses. Write

```math
 d=\beta-2x^*Hy=\beta+2a+O(1/R),\quad
 L=(-H^*-\beta I)x,\quad Z=(-H-dI)y .
```

The estimate for $d$ follows by separating the coordinate at $0$ and applying (D4) to the other coordinates. The matrix kernel $H(i,j)=\sum_{kl}g_k(i)H_{kl}g_l(j)$ is a density relative to the destination mass. The density of $K$ from $(\sigma,i)$ to $(\rho,j)$ is

$$
 \mathbf1_{\sigma=\rho}H(i,j)-\sigma\rho W(i,j),\qquad
 W(i,j)=d+Z(i)+(1-y(i))L(j).
 \qquad\text{(D7)}
$$

For example, the two upper blocks in (D5) are $`B-X\mathcal H Y=-dff^*`$ and $`X\mathcal H-BX`$. The lower blocks are $`Y(-dff^*)-\mathcal H Y`$ and $\mathcal H+Y(X\mathcal H-BX)$. This gives (D7). We show $W>0$ for all pairs and $H-W>0$ on distinct sites of a single colour.

**Sites other than $0$.** For auxiliary $i$ let $u_i,A_i,B_i$ be the coordinates of $y,Z,L$ divided by $\sqrt{\mu_i}$ respectively. Set these three numbers to zero at $b$. In a block, $u_i=\kappa$ and the row and column estimates of D.1 give

$$
 (7/10)\kappa R_i\le A_i,B_i\le (6/5)\kappa R_i .
$$

Here $S_0$ is large compared with $d$ and $\beta$. At the terminal site $u_i=\epsilon/S$, $A_i=\epsilon(1-d/S)$ and $B_i=-\epsilon(1-\beta/S)$. By (D6), all contributions from the common terms $-d_l\sqrt{\mu_i}$ of the auxiliary basis are $O(1/R)$. Thus uniformly at $i\ne0$,

$$
 y(i)=u_i+O(1/R),\qquad
 Z(i)=-a+A_i+O(1/R),\qquad L(i)=-a+B_i+O(1/R).
$$

For example $g_0(i)(R-d)\sqrt{a/R}=-(1-d/R)a/(\tau_*\sqrt{PP'})$. For fixed $C_0$ this tends to $-a$. The common error in $y(i)$ has $\limsup R|y(i)-u_i|$ bounded independently of $C_0$. Expanding (D7) for $i,j\ne0$ gives

$$
 W(i,j)=\beta+A_i+a u_i+(1-u_i)B_j+
             O\big((1+|B_j|)/R\big).
 \qquad\text{(D8)}
$$

The term $+a u_i$ comes from multiplying $-a$ by $-u_i$. If $B_j\ge0$, its coefficient after absorbing the error remains bounded below by a positive constant. Otherwise $B_j\ge-\epsilon$. This gives $W(i,j)\ge\beta/2$ for large $R$. Also

$$
 W(i,j)\le \beta+1+(R_i+R_j)/50 .
$$

Indeed $A_i,B_i\le (6/5)\kappa R_i$, and for $i$ auxiliary the term $a u_i\le a\kappa$ is absorbed since $R_i\ge S_0$.

For distinct $i,j\ne0$ the $g_0$ term of $H(i,j)$ is $-R\mu_0/(PP')=-a+o(1)$. The auxiliary contribution using both indicators is nonnegative. With only the first indicator and $i$ auxiliary the term is

$$
 -d_j\sum_{l\ {\rm aux}} H_{il}\sqrt{\mu_l/\mu_i}\ \ge\ (4/5)d_j R_i ,
$$

because masses are equal within each block. The second indicator gives the column estimate. The term with neither indicator is $O(1/R)$ by (D6) and the absolute row sums. Hence $H(i,j)\ge (7/10)(R_i+R_j)-a-o(1)> W(i,j)$, as at least one site is auxiliary.

**Pairs involving $0$.** At $i\ne0$, $H(i,0)=H(0,i)=R/P=2R$. Exactly,

```math
 y(0)=\tau_*\sqrt{P'/P}=\sqrt{\tau_*^2-2a/R},\quad
 L(0)=(R-\beta)y(0),\quad Z(0)=(R-d)y(0).
```

Thus $R(2-y(0))\to C_0+a/2$ and

$$
 \begin{aligned}
 W(0,0)&=2C_0+\beta-a+o(1),\\
 W(0,i)&=2R-C_0+O(1)+(1-y(0))B_i,\\
 W(i,0)&=2R-C_0+O(1)+A_i-u_i L(0).
 \end{aligned}
 \qquad\text{(D9)}
$$

The limiting upper bounds on the absolute $O(1)$ terms can be taken independent of the fixed $C_0$. In the last line this uses the bound on $R|y(i)-u_i|$. Now $-\epsilon\le B_i\le(6/5)\kappa R$, $0\le A_i\le(6/5)u_i R$ and $L(0)\ge(9/5)R$ for large $R$. Also $0\le u_i\le\kappa$. Choose $C_0$ sufficiently large and then $R$ sufficiently large. The first line is positive and the other two lie between $R$ and $2R-1$. This proves uniform positive lower bounds on every off-diagonal density in (D7). Together with (D5) these give a stationary irreducible Markov chain.

### D.6. Costs and the two path limits

The exit rate of an auxiliary site $i$ is at most $C(1+R_i)$. To see this, multiply the negative diagonal of (D7) by $\mu_i$. The double-indicator contribution is $-(H_j)_{ii}$ or $S$, the other terms of $H(i,i)$ are bounded by $C(1+R_i)$ before multiplication, and so is $W(i,i)$. By (D6) and stationarity all directed flow touching the auxiliary sites is $O(1/R)$. Each edge flow ratio equals the ratio of the two densities. Their logarithms in absolute value are $O(\log R)$ by the positive lower bounds and the polynomial upper bounds in (D6)–(D9). Thus these edges cost $O((\log R)/R)$ in entropy production.

Between $b$ and $0$ in opposite colours the densities are $2R+O(1)$ in both directions. Within a colour they are bounded above and away from zero. The flow differences on these pairs are $O(1/R)$ after multiplication by $\mu_b\mu_0$. The two $b$ sites communicate symmetrically, as do the two $0$ sites. Pairing each edge with its reverse proves the dissipation bound in (D1). From either $b$ the rate to the opposite $b$ is $\beta/2+o(1)$ and the rate to the opposite $0$ is $a/2+o(1)$. The latter transitions have total stationary flow $a/2+o(1)$, and the returns contribute the same amount up to $o(1)$. All other flow except transitions between the two main sites is negligible. This gives both mean rates in (D1).

Start at a main site, as happens with probability $1-O(1/R)$. Over a fixed duration the probability of any auxiliary visit or any jump preserving the colour is $o(1)$ by stationarity. Up to the first visit to $0$, couple the ordinary switches to a Poisson clock of rate $\beta/2$ and the visit to an independent clock of rate $a/2$. A discrepancy of rates $o(1)$ costs $o(1)$ in probability by coupling the common parts of the clocks. This gives the no-switch limit in (D1) and a TV upper bound of $1-e^{-aU/2}+o(1)$.

From $0$ the return to the previous main site has rate $R+O(1)$ and other destinations in total have rate $O(1)$. For auxiliary destinations use $\sum_{\rm aux}\mu_i=O(1/R)$ and the $O(R)$ densities at $0$. With probability $1-o(1)$ conditional on such a visit the return takes at most $R^{-1/2}$ time. The chance of a first visit in the last $R^{-1/2}$ units is $o(1)$. Hence the event of two consecutive switches at most $R^{-1/2}$ apart has probability at least $1-e^{-aU/2}-o(1)$. For the target the probability is $o(1)$ by integrating the pair intensity $(\beta/2)^2$ over this strip. This proves the matching lower bound. $\square$

One can even obtain a single sequence with $D_{\rm path}\to1$ on every fixed interval while both entropy production and conditional entropy vanish. For $a=j$ first take $U=j^{-1/2}$ and choose $R$ so the TV exceeds $1-e^{-\sqrt j/2}-1/j$ and the two entropy quantities sum to less than $1/j$. TV is nondecreasing under extension of the record. This diagonal choice loses the fixed bound on mean activity.

### D.7. An exact finite sign and cancellation check

Here is one finite instance with no matrix exponentials to evaluate numerically. Change the sampling interval to $\pi$, take $R=2^{24}$, $\beta=2$, $a=R^{-3}$, $C_0=64$, and take exactly two consecutive blocks with $n=33$ each. Stop at $S=R(1-\delta)^2$. This is a finite parameter choice, separate from the prescription for $J$ in the limit. Use $\gamma_j=2j/(\delta R_i)$ at block speed $R_i$. The generator frequencies are now $\pm 2j$ and their phases agree exactly at every $k\pi$. Equivalently, multiplying both generators by $\pi$ makes the grid spacing one. The initial power of two and the odd size give $\gamma_{16}\le c$ and $L-n\ge R_i^6$ in each block. The small $a$ keeps the terminal mass small even with this early stop.

The routine **exact_returns** forms both polynomials over the rationals, the stochastic companion rows, invariant vectors, coefficients $L$, and the row and column sums of $-H_j$. It checks all three coefficients in (D3), collecting terms by their rates $R,R_1,S$. This avoids treating two exponentials rounded to zero as equal.

For clarity, the only square roots remaining in the sign calculation are common factors. With $z=\sqrt{P'/P}$ and $h=a/(R\tau_*P)$, for $i\ne0$ the exact triple of site values is

$$
 (y(i),Z(i),L(i))=(u_i,A_i,B_i)
 -\frac{h}{z}(1,R-d,R-\beta)
 -d_i \sum_{l\ {\rm aux}}\mu_l(u_l,A_l,B_l) .
$$

At zero it is $\tau_*z(1,R-d,R-\beta)$. Use $P'/P\le z\le1$. The checked bounds $P'>49/100$ and $\sum_{\rm aux}\mu_i< P'/4$ imply $1\le d_i\le3$. Each component is enclosed by using these bounds and the sum of the absolute contributions of the last term. Round outwards to multiples of $2^{-80}$. Evaluate the two endpoints of each factor in $(1-y(i))L(j)$ in all four combinations. For $i,j\ne0$, $i\ne j$, the explicit same-colour lower bound used for $H(i,j)$ is

$$
 (4/5)(R_i+R_j)-R\mu_0/(PP')-9\sum_{l\ {\rm aux}}\mu_l R_l .
$$

Here the absolute value of each signed row sum of the auxiliary block is at most its speed, as checked directly. For pairs with $0$ use $2R$. Colour symmetry reduces the calculation to one source colour and both destination colours. The resulting strict inequalities cover $138\cdot137=18906$ directed rates. The example verifies signs and grid cancellation. It does not estimate a large-$`R`$ limit from finitely many values.

[Continue to Appendices E–G](PROOF-4.md)
