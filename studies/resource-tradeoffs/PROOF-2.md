# Sections 9–13

[Sections 1–8](PROOF.md) · **Sections 9–13** · [Appendices A–D](PROOF-3.md) · [Appendices E–G](PROOF-4.md) · [Appendix H](PROOF-5.md) · [Appendix I](PROOF-6.md) · [Appendices J–K](PROOF-7.md) · [Appendices L–O](PROOF-8.md)

## 9. How long must one watch?

Here the target of Section 5 is specified to the statistician. The competing class consists of **all** stationary time-homogeneous continuous-time chains with at most $m$ occupied states, deterministic outputs, and hidden dissipation rate at most $s$. They may be reducible and need satisfy no uniform mixing or exit bound. From a single stationary record of duration $T$, define $R(m,T,s)$ as the infimum over tests of the larger of the target rejection probability and the worst competitor acceptance probability. A test may use either fixed-spacing observations with any fixed $\tau>0$ or all switch times.

**Theorem 5 (single record).** For the badly approximable angles of Section 5.3, both experiments satisfy, for sufficiently large $m,T$,

```math
 c\min\{1,sm^6+e^{-CT/m^{12}}\}
 \le R(m,T,s)\le C\min\{1,sm^6+e^{-cT/m^{12}}\}.
 \qquad\text{(22)}
```

The positive constants may change between inequalities. In particular, when $s=0$ the time needed to make both errors at most $1/4$ is of order $m^{12}$. For any irrational $\alpha$, as $T\to\infty$ and $s\downarrow0$, the largest state cap one can exclude with both errors at most $1/4$ has order

$$
 \mathcal A_\alpha\left(\sqrt{s+T^{-1/2}}\right).
 \qquad\text{(23)}
$$

These are minimax testing statements. They do not estimate the number of states of the machine that actually emitted the record.

### 9.1. An event of substantial probability gives a small equilibrium fit

Take $N+1$ readings at spacing $\tau$ and fix a window of $k+1$ letters with $k\ge1$ and $N\ge 2k$. Average the word frequencies over all $N-k+1$ consecutive windows, and average this distribution with its reversal. Call the resulting random law $\widehat p$. For a competitor, let $E$ be an event of probability $p>0$. Then there is a stationary equilibrium continuous-time machine on at most the same states with the same labels and window law within

$$
 C_{k,\tau} a,\qquad a=\sqrt{(1+\log(1/p))/N}+s/p \qquad\text{(24)}
$$

of $\mathbb E[\widehat p\mid E]$ in TV. The stationary weights may change. We prove the estimate for small $a$, since for larger $a$ the unit TV bound suffices.

Let $K$ be the hidden transition for one reading step and $K^\dagger$ its stationary reversal. Condition the hidden grid law on $E$. Its relative entropy from the original law is at most $\log(1/p)$ by data processing. Reversing both laws preserves this. Write $\rho_i$ for the conditional marginal at time $i$, $\rho,\rho'$ for the averages over the first and last $N$ positions respectively, and $L$ for the average law of an adjacent pair. Set $g=\sqrt{\rho/\pi}$, so $`\|g\|_2=1`$ and $g^2\le1/p$. The chain rule and convexity yield

```math
 D(L\|\rho_x K_{xy})\le\log(1/p)/N,\quad
 D(L\|\rho'_y K^\dagger_{yx})\le\log(1/p)/N.
```

The squared Euclidean distance between square roots of probabilities is bounded by relative entropy, by Jensen and $-\log x\ge1-x$. Using the triangle inequality, $`\|\rho'-\rho\|_1\le2/N`$ and $`\pi_y K^\dagger_{yx}=\pi_x K_{xy}`$ gives

$$
 \sum_{x,y}\pi_x K_{xy}(g(x)-g(y))^2\le C(1+\log(1/p))/N. \qquad\text{(25)}
$$

The conditional windows before reversal averaging differ in TV by $O_k(a)$ from a window begun at $\rho$ and evolved by $K$. Indeed the entropy of each conditional window against the original transitions started at its own marginal is bounded by the sum of the full-history conditional entropy increments on those steps, by convexity. Each increment occurs in at most $k$ windows. Apply Pinsker and average by Cauchy–Schwarz, paying $O(k/N)$ for endpoint weights.

On an unconditioned stationary path of length $k\tau$, (25), Cauchy–Schwarz and telescoping give $\mathbb E|g(X_0)^2-g(X_{k\tau})^2|\le C_k a$, also for the reverse. The conditional symmetrized law is thus within $O_k(a)$ after projection of the measure
$(g(X_0)^2\mathsf P+g(X_{k\tau})^2\mathsf P^-)/2$ in the notation of (5). Replace the second weight by $g(X_0)^2$. Equation (5) and $g^2\le1/p$ now give an error $O_{k,\tau}(s/p)$ in replacing the orientation mixture by its reversible companion $\mathsf R$. The conditional window law is within $O(a)$ of the projection of $g(X_0)^2\mathsf R$. The same bounds on the endpoint difference imply

$$
 \mathbb E^{\mathsf R}|g(X_0)^2-g(X_u)^2|\le C a \quad(0\le u\le k\tau).
 \qquad\text{(26)}
$$

For the endpoint $k\tau$ compare the two path laws using (5) and the bound $1/p$ on the integrand. For shorter times write the absolute difference as the integral over levels of squared differences of threshold indicators. For every such indicator $b$ the expected squared difference is $2\langle b,(I-e^{uR})b\rangle_\pi$, nondecreasing in $u$ by the spectral theorem, where $R$ is the companion generator.

We make the weighted start stationary without increasing state count. Put
$`f_0=\tau^{-1}\int_0^\tau e^{uR}g\,du`$ and $`f=(f_0+a)/\|f_0+a\|_2`$.
For $z,w\ge0$ both $(z-w)^2$ and $z|z-w|$ are bounded by $|z^2-w^2|$. Jensen, (26) and $Rf_0=(e^{\tau R}g-g)/\tau$ imply

```math
 \|f_0-g\|_2^2+\langle g,|f_0-g|\rangle_\pi+
 \|Rf_0\|_2^2+\langle g,|Rf_0|\rangle_\pi\le C a .
```

In particular $`\|f_0^2-g^2\|_1\le Ca`$ and the normalizing factor is $1+O(a)$. We have $`\|f^2-g^2\|_1=O(a)`$, $`\|f-g\|_2=O(\sqrt a)`$ and $`\langle f,|Rf|\rangle_\pi=O(a)`$ by Cauchy–Schwarz. These estimates avoid a factor $1/p$ on the statistical error in (24).

Apply the conservative Doob transform with function $f$. Change each off-diagonal rate to $R_{xy}f(y)/f(x)$ and restore zero row sums. This chain is reversible for $f^2\pi$ and $f>0$. Its stationary path measure $\mathsf P^f$ has density with respect to $\mathsf R$

```math
 f(X_0)f(X_{k\tau})
 \exp\!\left[-\int_0^{k\tau}(Rf/f)(X_u)\,du\right],
```

by telescoping the jump rate ratios and subtracting the exits. The measure $\mathsf M=f(X_0)f(X_{k\tau})\mathsf R$ differs from $g(X_0)^2\mathsf R$ in integrated absolute mass by $O(a)$ using (26) transferred to $f^2$. On the side where $\mathsf P^f$ exceeds $\mathsf M$, use $(1-e^z)_+\le |z|$ to get

```math
 \int(d\mathsf P^f-d\mathsf M)_+
 \le\mathbb E^f\int_0^{k\tau}|Rf/f|(X_u)\,du
 = k\tau\langle f,|Rf|\rangle_\pi\le C a.
```

Their total masses differ by $O(a)$, so this also bounds the opposite discrepancy up to a constant. Observing just the letters proves (24).

### 9.2. A test using only the grid

Use the fixed window from Section 1 and denote its target distribution by $p_*$. On the target, for constants depending only on the target and spacing,

```math
 \Pr\{\mathrm{TV}(\widehat p,p_*)>b\}\le C\exp(-cN b^2).
 \qquad\text{(27)}
```

For completeness, fix one of the finite irreducible exact generators in Section 8. Its transition after time $\tau$ has strictly positive entries because every finite connecting path can be followed within that time. Every row dominates the same positive measure of mass $\beta>0$, obtained from column minima. Given two initial states, couple succeeding steps using the common part with probability $\beta$, keeping equal states together thereafter. The expected number of unequal positions is bounded by $1/\beta$ including the initial position. In the Doob martingale exposing the states one by one, two choices at the exposed position change the conditional expected count of a fixed word by at most $(k+1)/\beta$, by this coupling. The bounded-difference martingale inequality gives an exponential tail on the scale $\sqrt N$ for counts. Stationarity gives their means. Union over the fixed finite alphabet of windows, normalize and use that reversal averaging contracts TV to obtain (27). This mixing estimate applies only to the known target.

For badly approximable angles, Section 5 gives a gap $D_m=c_0m^{-6}$ in equilibrium window TV, uniformly over all competitors at equilibrium for large $m$. Accept the target when $\mathrm{TV}(\widehat p,p_*)\le D_m/2$. Equation (27) bounds the target error. If a competitor passes with probability $p>0$, the conditional mean in (24) also lies in this TV ball by convexity. Hence $D_m\le 2C a$, so either $p\le C s m^6$ or $p\le\exp(1-cN/m^{12})$. Since $N=\lfloor T/\tau\rfloor$, this proves the upper side of (22). No mixing property of the competitor was used. For (23) use the threshold $C_0/\sqrt N$ in (27) making target error at most $1/4$. A passage probability at least $1/4$ gives an equilibrium fit to error $O(s+1/\sqrt N)$ by (24). Equation (14) excludes this for $m$ below a sufficiently small constant times (23).

### 9.3. An equilibrium competitor that hides even from continuous observation

We bound the output relative entropy from the target to a finite reversible competitor by

$$
 C(1+T)\delta^4 . \qquad\text{(28)}
$$

The fourth power is essential. Relative entropy of the **hidden** oriented dynamics against the companion alone would give the second power.

Use Section 8 before waiting copies. Denote the driven generator by $Q_d$, its reversal by $Q_d^\dagger$, their average by $R$. They have the same stationary law, exits and leaf rates. All leaf edges balance. On every edge with positive companion rate,
$q_{xy}/R_{xy}=1+b_{xy}$ and $q^\dagger_{xy}/R_{xy}=1-b_{xy}$ with $|b_{xy}|\le C\delta$ by the uniform flow-ratio comparison of Section 8. Small individual rotation probabilities cause no change in this bound because these edges balance exactly.

Given a starting site, start internally at its conditional stationary law and run until a positive number of jumps ends at a leaf for the first time. The two driven orientations give identical **observed** stopped sequences including times. Indeed their full stationary outputs equal the reversible target before conditioning on the initial site and applying this stopping rule. On a stopped hidden path with $l$ jumps the likelihood ratio of their mixture against $R$ is

$$
 Z=\tfrac12\left(\prod_e(1+b_e)+\prod_e(1-b_e)\right),\qquad
 |Z-1|\le C l^2\delta^2 e^{Cl\delta}.
$$

The products run over successive jumps. All odd terms cancel. Under $R$ each jump from a centre goes to a leaf with probability $1/3$. Thus $l$ has a uniform geometric tail after at most one initial step from a leaf. For small $\delta$, $\mathbb E^R(Z-1)^2\le C\delta^4$. Projecting replaces $Z$ by its conditional mean, so its squared deviation can only decrease. Relative entropy is bounded by this chi-squared divergence by $\log x\le x-1$. This proves a uniform $O(\delta^4)$ cost per stopped segment.

Each terminal leaf has just one hidden state. The next segment therefore starts with the same specified conditional law regardless of earlier observations. Waiting copies are added by a common random operation on these site sequences. Discard the ordinary holding times. At site $v$ wait a fresh exponential time of rate $d_v$, then toss a fair coin. On heads take the next ordinary jump in the sequence. On tails visit the waiting copy for an independent exponential time of rate one and repeat at $v$, leaving that ordinary jump unused. The original hidden state is restored on return. Since the original exits are constant within a site, the extra times and coins can be drawn independently of the ordinary destinations given the sites. The ordinary rates are multiplied by $d_v/(2R_v)$ as in Section 5.2. The initial site distribution, including starting in a copy, is common to both machines and the internal conditional distributions at original sites are unchanged. The resulting reversible machine remains reversible. Further coarsening to 72 or two letters is deterministic.

Generate complete segments until they cover $[0,T]$. Whether a new segment is needed is determined by previous segments, and the expected number used is at most $1+53T$ by the exit bound. The relative entropy chain rule, first for truncated segment counts padded by a stop symbol and then by taking the increasing limit, bounds that of the full stopped sequence by $C(1+T)\delta^4$. Discarding extra information proves (28).

### 9.4. The two lower bounds on risk

For badly approximable $\alpha$ choose $n$ by pigeonholing up to a small fixed multiple of $m$, so $n\asymp m$ and $`\|n\alpha\|_{\mathbb Z}\le C/m`$. The Section 8 machines use at most $m-1$ states and have $\delta=O(m^{-3})$. By (28) the equilibrium competitor has divergence $D\le C(1+T)m^{-12}$ from the target in the indicated direction. The sum of the two errors is at least $1-\mathrm{TV}\ge1-\sqrt{1-e^{-D}}\ge e^{-D}/2$, by the affinity bound used in (5) and Cauchy–Schwarz. This gives the exponential term in (22).

The exact driven machine costs at most $C_1m^{-6}$. Select this closed component at the stationary start with probability $\gamma=\min(1,s m^6/C_1)$ and otherwise remain in an extra static state. This competitor has stationary mean dissipation at most $s$. If the target rejection probability is $q$, the competitor passes with probability at least $\gamma(1-q)$. The larger error is at least $\gamma/2$ even with an arbitrarily long single record. Combining both lower bounds proves (22). This argument uses the stationary average budget and a single initial draw.

For arbitrary $\alpha$, if $s\ge T^{-1/2}$ use the exact machine with $O(\mathcal A_\alpha(\sqrt s))$ states. Otherwise take $n$ a sufficiently large fixed integer multiple of $\mathcal A_\alpha(T^{-1/4})$. The quantity in (28) can be made a small constant by that multiple. Pinsker gives TV below $1/2$, so both errors cannot be at most $1/4$. Constant-factor stability of (13) completes (23). $\square$

### 9.5. A single score in place of a histogram

A grid of 271 binary readings allows an enormous number of words. The test need only maintain one running average. We give its construction since estimating the probability of every possible word could obscure the meaning of the time bound.

Use Section 1 with $\ker Q=\mathbb R e$. This holds for the rotation because zero energy in the reversible realization makes a function equal across almost every edge, each centre communicates with the neighbouring type three, and all leaves and waiting copies communicate with their parent. Start the word basis with $E_i e$, extend by applying $E_iB(\tau)$ to retained basis vectors in order of increasing length, and retain only vectors increasing the span. A discarded vector is a linear combination of retained ones, and taking its image cannot supply an extra direction beyond their images. The selections use exact linear independence over the reals. Write $w_a$ for the resulting word of $v_a$ and fix $C$ by $B(\tau)v_a=\sum_b C_{ba}v_b$.

In the window of $2\ell+3$ readings centre the indices at zero. Let $I_a(j,\pm)$ indicate that $w_a$ starts at index $j$ and is read in the indicated direction. Define

$$
 L_a=I_a(-1,-)-\sum_b C_{ba}I_b(0,-),\qquad
 R_a=I_a(1,+)-\sum_b C_{ba}I_b(0,+),\qquad
 f=\sum_a L_a R_a .
 \qquad\text{(28a)}
$$

The score is invariant under reversal. Computing it uses at most $4r$ word indicators and $O(r^2)$ arithmetic operations after fixing the coefficients. The binary example uses at most 544 indicators per window. This count concerns pattern matches, without a guarantee on the precision required to determine the basis coefficients.

For an equilibrium candidate let $P$ be its step and $J$ its basis-word map. Conditional on the central hidden state, the past and future are independent, and each of $L_a,R_a$ has conditional mean $PJv_a-JB(\tau)v_a$. Consequently

```math
 D=\mathbb E f=\sum_a\|PJv_a-JB(\tau)v_a\|_2^2\ge0 .
 \qquad\text{(28b)}
```

Individual scores may be negative. The mean vanishes on the target. Conversely $D$ small gives $`\|PJ-JB(\tau)\|\le C_1\sqrt D`$. Since $P1=1$, self-adjointness implies $`\|(I-B(\tau))J^*1\|\le C_1\sqrt D`$. Also $\langle J^*1,e\rangle=1$, so simplicity of the unit eigenvalue gives $J^*1=e+O(\sqrt D)$. Write $v_a=W_a e$ and $Jv_a=W'_a1$ for the respective word operators. Then
$\langle Jv_a,Jv_b\rangle=\langle 1,(W'_a)^*Jv_b\rangle=\langle J^*1,W_a^*v_b\rangle+O(\sqrt D)$
by moving each factor through $J$ and using the exact projection identities. Thus $J^*J=I+O(\sqrt D)$. Section 2's spectral estimate now transfers the evolution at every bounded time to error $O_2(\sqrt D)$. In particular $D=0$ forces the full target law in equilibrium. The simple-eigenvalue assumption is essential to this inference. With two static letters and a mixture at the start, (28a) vanishes for every choice of mixture weights.

For the rotation the smoothing argument of Section 6 applies directly to a finite equilibrium generator $S$ because $e^{uS}J=JB(u)+O_2(\sqrt D)$. The inverse $Y$ there is nonnegative by writing $S=c(P'-I)$ for a finite constant $c$ at least the largest exit of this candidate and a stochastic $P'$. No uniform bound on $c$ enters. Section 7 only uses the Gram error at order $O(\eta)$, so take $\eta=\sqrt D$ when $D>0$. At $D=0$ use the exact conclusion above and Theorem 4. This gives $m\ge c_1\mathcal A_\alpha(\sqrt D)$ for small positive $D$. For the specified badly approximable angle the least equilibrium mean at state cap $m$ is therefore of order $m^{-6}$. The upper estimate follows from boundedness of $f$ and the window construction in Theorem 4.

On the target the conditional expectation of each $R_a$ given the entire observed past through index zero is zero. Testing against a specified past word gives the vector $B(\tau)v_a-\sum_b C_{ba}v_b=0$, and past cylinders generate the sigma-field. Thus $f$ has conditional mean zero given that same past, since $L_a$ has already been observed. Put $b_0=\ell+1$ and $M_f=\sum_a(1+\sum_b|C_{ba}|)^2$, so $|f|\le M_f$. Group window centres by their residue modulo $b_0$. In each group the preceding window ends by the next centre, giving martingale differences. The conditional exponential moment bound for each bounded centred score is $\exp(\lambda^2 M_f^2/2)$. Apply this to each group and then Hölder with exponent $b_0$ to their product. For $n=N-2\ell-1$ windows in $N+1$ readings,

```math
 \Pr_{*}\{\overline f>u\}\le
 \exp[-nu^2/(2b_0 M_f^2)]\quad(u>0).
 \qquad\text{(28c)}
```

An acceptance threshold $M_f\sqrt{2b_0\log 4/n}$ thus controls target rejection at $1/4$. If a competitor passes with probability at least $1/4$, (24) and the reversal symmetry of $f$ give an equilibrium machine of at most the same size with $D\le C(N^{-1/2}+s)$. Hence the single-score test achieves (23). Using instead half the equilibrium mean gap in the argument of Section 9.2 gives the upper side of (22). For a direct arithmetic illustration, on the unit-rate flip take $\tau=(\log2)/2$. A symmetric flip of rate $q$ then has correlation $2^{-q}$ at one step, and (28b) gives $D=(2^{-q}-1/2)^2/2$. For $q=1,2$ this is zero and $1/32$ respectively.

## 10. A different experiment at the same observation times

In this section the candidate is a discrete stationary chain required to match the sampled output **exactly at every word length**. It takes one step of duration $t$ per reading and pays $`D(\pi_x P_{xy}\|\pi_yP_{yx})/t\le s`$. This leaves the dynamics between observations unspecified. The underlying continuous target is still that of Section 5.

**Theorem 6 (choice of labels).** For each fixed irrational $\alpha$, the state count, entropy and tail estimates (14) hold with

$$
 N=\mathcal A_\alpha(t^p+\sqrt{s})\qquad (t^p+\sqrt{s}\longrightarrow0)
 \qquad\text{(29)}
$$

and the following values of $p$.

- $p=2$ for 52 and 104 letters, and for 72 letters with no fixed centre of $\omega$.
- $p=1$ for the two colours, and for 72 letters when $\omega$ has a fixed centre.

In this statement the matching constructions leave outside a bounded set mass $B_c/12+o(1)$. At every fixed $t>0$ at least one finite reversible discrete chain works. For $\alpha=\sqrt2-1$ the two 72-letter regimes at equilibrium have orders $t^{-2/3}$ and $t^{-1/3}$ despite having the same number of pairs and singletons and the same rank at a cut. Equating $t^p$ and $\sqrt{s}$ gives crossover scales $s\asymp t^4$ and $s\asymp t^2$.

For either $p=1$ reading one can impose a finer clock. Let the same matrix run $k\ge1$ steps per reading with step duration $h=t/k$, charge entropy production for **each** step, and require exact output only at readings. Uniformly for $0< t\le T_0$ with $T_0$ fixed, the same conclusions hold with $N=\mathcal A_\alpha(h+\sqrt s)$ as $h+\sqrt s\to0$. Appendix F analyzes the $p=2$ readings under a finer clock.

### 10.1. Lower bounds for one or many hidden steps

For a $p=1$ reading first retain only the binary colouring. Take grid spacing $\tau=2\lceil1/(2t)\rceil t$ in Section 6, so $1\le\tau\le1+2T_0$ and $\tau/(2h)$ is an integer. Exact agreement at every length gives (15) with $\xi=0$ using the actual internal step for $P$. The words in Section 1 may be chosen uniformly from finitely many bases. At each spacing the selected basis stays independent on a neighbourhood by continuity, and a finite subcover gives bounded inverse norms and bounded word length. All constants in Section 6 are uniform on this compact interval. Section 7 now gives (14) with $N=\mathcal A_\alpha(h+\sqrt s)$, including the one-step case.

For $p=2$ we need to retain the first-order correction to the rate of a rare step. Use the full observed alphabet. Put $G_{xy}=\sqrt{P_{xy}P^\dagger_{xy}}$ for the discrete candidate. Let $F$ be its different-letter blocks divided by $t$ and $F_t^0$ the corresponding blocks of $B(t)$ divided by $t$. The latter operator is uniformly bounded on $V$. Form a basis at a fixed positive spacing and round the gaps to multiples of $t$, using the **rounded target basis** to define $J$ by substituting $G$ for each step. The change of basis is uniformly conditioned for small $t$. The unit and projection identities hold and $J^*J=I+O(s)$ with $`\|J\|_{V\to L^\infty}\le C`$, by the path comparison of Section 6.

We claim

```math
 \|FJ-JF_t^0\|_2\le C\sqrt s . \qquad\text{(30)}
```

For every event on $k$ steps the geometric-mean mass is at most the exact target mass, since both orientations have the same target output. Their total deficit is at most $kts/2$. Take two basis words of lengths $j,l$ on either side of a designated change step. In the bilinear form $\langle Ju,FJv\rangle_\pi$ the deficit from $\langle u,F_t^0 v\rangle$ is nonnegative for these words. Dropping their letter conditions can only enlarge it, by additivity over complementary events. With $`x=\|F1-JF_t^0 e\|_2`$, this bounds the deficit by

```math
 \langle e,F_t^0 e\rangle-\langle G^j1,F G^l1\rangle_\pi
 \le s/2+\langle 2-G^j1-G^l1,F1\rangle_\pi
 \le C(s+\sqrt{s}\,x).
```

Indeed $jt,lt$ are bounded, each $1-G^j1$ is in $[0,1]$ with mean $O(s)$ and norm $O(\sqrt s)$, and $JF_t^0 e$ is uniformly bounded. The first $s/2$ comes from the single change step after division by $t$. Expand signed vectors in the well-conditioned basis to obtain the same bound on absolute errors of arbitrary bounded bilinear forms. For a basis word $v$, or for $v=e$, positivity of the deficit for **two successive changes** gives $`\|FJv\|_2^2\le\|F_t^0 v\|^2`$ by gluing. Expanding the square for $v=e$ gives $`x^2\le C(s+\sqrt{s}\,x)`$, hence $x=O(\sqrt s)$. Repeating the expansion for each basis word proves (30).

Choose a fixed cutoff $`M>2\|JF_t^0e\|_\infty+1`$ uniformly and delete rows with $F1>M$ and their corresponding columns. On the removed rows $F1\le 2|F1-JF_t^0 e|$, so the removed stationary flow is $O(s)$ by (30) and self-adjointness. The remaining operator has bounded $L^1,L^\infty$ norms and gives $F_t^0$ on $JV$ to error $O_1(\sqrt s)$. These operations, including the square expansion, hold for countably many states since for each $t>0$ the original $F$ has row bound $1/t$.

Adjacent sites in the full graph have no two-jump path between them by bipartiteness. For the total exits $d_i,d_j$ of their sites,

$$
 E_i B(t)E_j/t=
 \left(1-(d_i+d_j)t/2\right) E_i F_0 E_j+O(t^2).
 \qquad\text{(31)}
$$

This follows by expanding $(F_0-D_0)^2$ in the exponential. Divide the corresponding candidate blocks by the positive prefactor, the same in either direction. This gives the needed rates to error $O_1(t^2+\sqrt s)$. For the 72-letter case with no fixed centre, the two leaves in each pair have different parents opposite on the square. From one parent the other leaf is at distance at least three. Acting on the pair indicator in (31) therefore recovers the desired local $b_{g,a}$ to the same order using the exit of the accessible leaf. All centres and their copies are individually named. For the copy coordinates apply the corrected direct centre-copy blocks to the local $b$ functions. Thus the support, rounding, coupling and atom arguments of Sections 7.2–7.4 apply with $\eta=t^2+\sqrt s$, proving the sharper lower bound.

### 10.2. Lifting the exact small subspace to a polygon

If $\sqrt s\ge t^p$, sample the exact finite driven machine of Section 8. Data processing at the two endpoints bounds entropy per step by $ts$, and all mass and entropy upper bounds follow. For the finer-clock version use the same argument with $h$ replacing $t$ throughout the construction and read only every $`k`$th step. In the remaining regime we construct a reversible discrete chain.

Temporarily give the type-one phase circle radius $a=2-\sqrt t$ and conditional weight $\gamma=1/a^2$ within that type. Give the rest of type one one point with $z=0$. Preserve this split on type-one to type-one moves and use its proportions on fresh entries to type one. On the circle use the true rotations. The first and second moments match, all leaf rates are nonnegative and the same linear action on $p,z$ gives the exact target law. The reversible model's larger invariant space now includes separate constants on the circle and on the zero point. Use this **larger space** $V'$ below. For small $t$ both $\gamma$ and $1-\gamma$ stay bounded away from zero.

Use reference measure $\rho$ of mass one on each type at each centre, split as above on type one and uniform on its circle. Each leaf has reference mass one. Use identical reference masses on the waiting copies when present. Let $v$ be the square root of stationary density relative to $\rho$. Multiplication by $v$ converts the generator to a symmetric operator $H$ in $L^2(\rho)$ with $Hv=0$. Use $V'$ also for its image under this multiplication. Put $a_i=1$ without copies and $a_i=d_i/(2R_i)$ otherwise. The elementary symmetric blocks are as follows.

- On each neighbouring pair of centres the block from one type to another has factor $\sqrt{a_i a_j}/3$ times averaging, except that type one to itself preserves the split and rotates on the circle. On the split components this last kernel is interpreted as a conditional transition, with the appropriate reference weights in its density.
- A centre and leaf $u$ have density $`\sqrt{a_i a_u}\, b_u/8`$, by taking the geometric mean of the two rate densities. The two measures within the centre type already incorporate the split.
- Each original site and its copy preserve the internal coordinate with multiplier $H_i=\sqrt{d_i/2}$. The diagonal of $H$ is minus the exit rate.

Replace the circle by $n\ge3$ equally weighted phases, keep its mass, and interpolate each rotation linearly between the bracketing grid shifts, reversing by transposition. Call the resulting symmetric generator in these coordinates $H_n$. The evaluation $J:V'\to L^2(\rho_n)$ is an isometry since averages through frequency two agree. The restrictions to constants are exact for each rotation. The error in the first harmonic is at most

```math
 \Delta_n=2\pi^2\|n\alpha\|_{\mathbb Z}/n^2
```

by the linear interpolation remainder on an interval of length $2\pi/n$. Both operators preserve the enlarged subspaces. Set

```math
 B_n=e^{tH_n}+J\left(e^{tH}|_{V'}-J^*e^{tH_n}J\right)J^* .
 \qquad\text{(32)}
```

This symmetric operator satisfies $B_nJ=Je^{tH}|_{V'}$ and fixes $Jv$. The issue is nonnegativity on individual states.

Expand both exponentials as $e^{-53t}\sum_j t^j(H+53I)^j/j!$ with $H_n$ in the finite version. Resolve every product by the sequence of circles, individual points and waits. A term touching a point has, at each circle endpoint, just constant and first harmonics. On the enlarged subspace (32) restores exactly its original nonnegative kernel evaluated at the grid, by the isometry. For paths entirely on circles the interpolated nonnegative product remains, together with a signed correction only on the first harmonic. A product of $j$ shifts differs in that harmonic by at most $j\Delta_n$ by telescoping. Its density correction relative to circle reference mass is bounded by $2j\Delta_n/\gamma$ times the scalar path weight. The total weights at length $j$ are bounded by $C^j$ uniformly. Thus if the earliest potentially corrected path has length $q$, the correction is $O(\Delta_n t^q)$ in density. A path avoiding the rotated edge has no such correction. All density estimates below are relative to $\rho_n$, so a uniform lower bound refers to the density before multiplication by an individual grid weight.

For the untransformed construction let $r$ count how many endpoints are copies and let $l$ be the square distance between the parents. A correction between distinct centres needs at least $r+l$ steps. Between copies or states of the same centre it needs at least $r+2$. For $l=1$, a three-step detour goes to the neighbouring centre in type two, back in type two and on to the desired type one. With the copy edges this supplies a strictly positive density of order $t^{r+3}$ uniformly over all phases. For $l=2$ and for the same centre, going through an intermediate type two supplies order $t^{r+2}$. Hence $\Delta_n\le c_1 t^2$ suffices for nonnegativity for a small fixed $c_1$. This proves the construction for the full site names. Coarsening also covers the 72-letter case with no fixed centre.

### 10.3. Rotating coordinates inside an observed letter

For two colours one may change coordinates within a colour. For 72 letters with a fixed centre, at least one of centres 0 and 3 is fixed because the permitted swaps are of opposite pairs. Choose **one** such endpoint of the rotated edge, also in the binary case. Transform only this centre, its leaves and their waiting copies. The permitted pairs there are internal to single letters.

Define a skew-adjoint operator $A$ as follows. On the three type constants, orthonormal in the reference measure, use the matrix

```math
 \begin{pmatrix}0&1&0\\-1&0&-L\\0&L&0\end{pmatrix},\qquad L=200.
```

Use zero on their orthogonal complement within the centre, including the contrast between the circle and the zero point. For each paired set of leaves $u=(j,0,k)$ and $v_1=(j,k,0)$ of the same sign put $A_{u v_1}=L,\ A_{v_1 u}=-L$. The numbering gives $d_{v_1}-d_u=2$. Copy the operator to waits. Leave all other coordinates unchanged by the exponential $U=\exp(\lambda t A)$ for a sufficiently small fixed $\lambda>0$. It commutes with the observation projections. Use $B'=U B_n U^*$ and $v'=U Jv$ for the matrix and density vector, respectively.

The density vector stays uniformly positive for sufficiently small $t$ because it is constant on finitely many groups before rotation and the reference density is bounded away from zero. We verify nonnegativity when $\Delta_n\le c_2 t$ for a small fixed $c_2$. A circle-only interpolation kernel may grow with $n$, but $U$ acts only on constants inside circles. Its action leaves the mean-zero part, including every signed harmonic correction, unchanged. In estimating the effect of conjugation, keep the original nonnegative interpolated kernels and add the changes of their constant parts as bounded densities. Terms through single points have uniformly bounded densities at each order, with bounds at most exponential in path length before the factorial. Consequently for a block whose shortest paths have length $q$, the change in its leading coefficient is the action of $\lambda t A$ at the two endpoints, with remainder $O(t^{q+2})$ in density for the full change. At the right endpoint the sign is the same when its index is viewed as a row, since the right factor is $U^*$. Paths staying within a centre-copy pair or within the leaf-copy groups are treated separately below.

**Adjacent centres.** Put $q=1+r$ with $r$ counting copy endpoints as above. The shortest path restricted to type constants has a positive factor times the all-ones matrix, with the wait multipliers constant across types. This is because each input type gives the same mass to each output type. Thus on the type-one to type-one block the transformed endpoint contributes its first-row sum, one, as a positive density on the entire type, including its zero point. More explicitly, acting from type one on the left uses the old row of type two, which is a constant density to type one. If the transformed centre is on the right, use the transpose. This gives a positive addition of order $\lambda t^{q+1}$ for an edge touching the transformed centre. All other type combinations already have uniformly positive leading densities. The correction $O(\Delta_n t^q)$ is absorbed by choosing $c_2$ small after fixing $\lambda$. For adjacent centres neither of which is transformed, a corrected path must cross the rotated edge and needs at least three centre moves. The type-two detour then absorbs the correction.

**The transformed centre and its own leaves.** The shortest coefficient for a given leaf $u$, after averaging over each type, is $w_u g_u$ with a common positive factor suppressed. Here $w_u$ is proportional to $\sqrt{d_u}$ for an original leaf or $d_u$ for a waiting leaf. The type averages of the phase terms vanish. An originally allowed entry is bounded below by a positive constant times $\sqrt t$ in this coefficient, since $1-a/2=\sqrt t/2$. This dominates changes of order $t$. At a forbidden entry with $g_1=0$, the new contribution from the centre's first row is $g_2>0$. For a pair $u=(j,0,k),v_1=(j,k,0)$, the first variations on the forbidden types, divided by their own $w$ and by $\lambda t$, are

$$
 -j+L k(w_{v_1}/w_u-1)\quad\text{on type two of }u,\qquad
 L k(1-w_u/w_{v_1})\quad\text{on type three of }v_1 .
 \qquad\text{(33)}
$$

For instance the type-two centre row gives $-j-Lk$ for $u$ and the leaf rotation adds $Lk w_{v_1}/w_u$. Both parentheses in (33) are at least $1/53$ by the exit gap of two and $d_{v_1}\le53$, for the square root and the linear weights. Since $j\le3,k\ge1$, both coefficients are strictly positive. This is why the leaves must be transformed too. Untransformed centres with their own leaves undergo no such change and need no correction between these endpoints.

**Remaining blocks.** We list the short paths to check the signs that a norm estimate alone would miss.

- For opposite centres a shortest route through type two has uniformly positive density. For a centre and a different centre's leaf use type two or three at that leaf's parent, one of which is always allowed. Between leaves at different centres the same choice can be made at both ends. Copy steps preserve these bounds. Changes of relative order $O(t)$ cannot eliminate the positive leading coefficients.
- Within the same centre and its waits, paths that stay within that site and its waiting copy act as scalar multiples of identity in the internal coordinate. They commute with $U$. Paths leaving the site pair need at least $2+r$ steps and a route through a neighbour of type two has strictly positive density at that order.
- Between leaves of the same centre or their copies, paths through the parent start at order $2+r$ with uniformly positive coefficients. Each leaf forbids one type, so two leaves share at least one allowed type. If the shared type is one, its zero point has mass bounded below, which suffices even when a phase yields a very small rate.
- Paths between leaves that avoid the parent are the exponentials for the individual blocks with diagonals $-d_u,-1$ and off-diagonal $H_u=\sqrt{d_u/2}$. Diagonal blocks after the rotation are positive mixtures of these kernels. Off-diagonal contributions occur only in a rotated pair. They equal the second kernel minus the first, times $\sin(\lambda Lt)\cos(\lambda Lt)$. For two original leaves this gives $-\lambda L(d_{v_1}-d_u)t^2+O(t^3)$. Choose $\lambda$ small enough that the leading loss is less than half the positive coefficient through the parent for every pair. For an original and a wait it gives $\lambda L(H_{v_1}-H_u)t^2+O(t^3)$, and for two waits $\lambda L(H_{v_1}^2-H_u^2)t^3/2+O(t^4)$. Both leading terms are positive.

These estimates use finitely many site groups with uniform bounds on $\gamma$ and $1-\gamma$. Choose $\lambda$ first and then $c_2$ and the maximum small $t$. This proves the required entrywise signs.

### 10.4. Returning to a Markov chain

Take $U=I$ for the full site names or the no-fixed-centre case. In both constructions $B'v'=v'$ and $`\|v'\|_2=1`$. Thus $`Kf=(v')^{-1}B'(v'f)`$ is a stochastic matrix reversible for $`(v')^2\rho_n`$. The map $`UJ`$ respects the observation projections, so (32) gives every sampled word probability exactly after this transform. Choose $`n`$ a sufficiently large fixed integer multiple of $`\mathcal A_\alpha(t^p)`$ to achieve the required $\Delta_n$. Only a bounded number of points lie outside the phase grids. On each such grid the stationary law is uniform, and their combined mass is
$B_c\gamma/3+O(t)=B_c/12+O(\sqrt t)$. Hence the entropy is $(B_c/12)\log n+O(1)$ since $\mathcal A_\alpha(t^p)\le C/t$ for $p=1,2$ and $\sqrt t\log(1/t)$ is bounded. The same proof at step $h$ yields the finer-clock upper bound for $p=1$. Finally, for any fixed large sampling gap subdivide it into sufficiently many equal small steps, construct a finite reversible matrix, and take its corresponding power. This proves Theorem 6. $\square$

### 10.5. Evaluating a complete example

There is a convenient way to evaluate (32) without separately exponentiating a restriction. Retain $H_n$ on the orthogonal complement of the enlarged subspace and use $JHJ^*$ on the subspace itself. Since both summands act on orthogonal invariant spaces, the exponential of this signed generator is exactly (32). In ordinary rate coordinates the only change from the interpolated generator is in the two opposite circle transitions along the twisted edge. If the interpolated shift weights are $p_j$, write $\zeta_j=e^{2\pi\mathrm i j/n}$, $z=e^{\mathrm i\theta}-\sum_jp_j\zeta_j$. Replace the weights by

$$
 \widetilde p_j=p_j+\frac2n\mathrm{Re}(z\overline{\zeta_j}).
$$

Use the transpose on the reverse edge. The roots of unity sum to zero, as do their squares for $n\ge3$. The correction fixes the first harmonic and its conjugate while leaving all other modes unchanged. Some corrected rates can be negative. The exponential and, when required, the within-letter rotation have to be taken before interpreting the result as transition probabilities.

The offline calculation uses $n=29$, the smallest denominator from the continuous examples, and $t=1/8$ as a fixed dyadic interval. The split type adds one zero point and two other types to each $n$-point circle. With twelve leaves at each centre this gives $4(n+15)=176$ states and 352 with waits. Evaluate the matrices for the full names and then for each possible transformed endpoint $0,3$ in the doubled model using $\lambda=1/100000$. This is one positive setting of the rotation strength for a finite example.

**Enclosing the entries.** In ordinary rate coordinates let $G$ be the signed generator above, $c=\max_x(-G_{xx})$ and $v$ the vector of square roots of individual stationary probabilities. Work in Euclidean coordinates. With $D=\mathrm{diag}v$ put

$$
 A_0=tD(G+cI)D^{-1},\qquad A_1=\lambda t A,\qquad
 R=e^{A_0},\qquad R'=e^{A_1}R e^{A_1^\top},\qquad v'=e^{A_1}v .
$$

Use $R,v$ directly when no rotation is wanted. The transition probability at $i,j$ after rotation is $e^{-ct}R'_{ij}v'_j/v'_i$. The weights at the $n$ points and at the zero point in the type-one unit vector are $\sqrt{\gamma/n}$ and $\sqrt{1-\gamma}$ respectively. Thus the coordinate form of $A$ in Section 10.3 uses only square roots and arithmetic in addition to the parameters of $G$.

In **signed_operator** and **skew_generator** enclose inputs by integers in units of $1/Q$ with $Q=2^{112}$. Round both ends outwards in products and reciprocals. For the square root of a nonnegative interval with integer ends $l,u$ use $\lfloor\sqrt{Ql}\rfloor,1+\lfloor\sqrt{Qu}\rfloor$ in the same units. To enclose $\pi$ use

$$
 \pi=16\arctan(1/5)-4\arctan(1/239).
$$

Indeed the double and quadruple angles for $\arctan(1/5)$ have tangents $5/12$ and $120/119$. Subtracting $\arctan(1/239)$ from the quadruple angle gives tangent one in $(0,\pi/2)$. Use the alternating partial sums with 26 and 27 terms for each arctangent. Write the arguments of the roots of unity with phase indices between $-14$ and $14$. For them and the desired rotation through $\alpha$ turns, the radian arguments lie in $[-4,4]$. For sine and cosine use the Taylor polynomials through degree 64. The remainder has magnitude at most $4^{65}/65!<1/Q$. The two possible interval endpoints of $n\alpha$ give the same floor. The interval for at least one $\widetilde p_j$ lies strictly below zero.

**Matrix error.** The routine **exponential_action** applies $e^A$ to columns $X$ using a Taylor polynomial of degree $d$ in Horner form. Here $A$ stands for either matrix argument. Let $b$ bound the maximum absolute row sum of the true $A$ and let $w$ bound the maximum row sum of the widths of the entry intervals, both in real units. Let $\widehat A$ use the lower ends of these intervals. Use a common maximum absolute **entry** error $e_X$ for the approximation $\widehat X$. Start at $\widehat Y=\widehat X$, $e_Y=e_X$. In the recursion $Y_{\rm new}=X+AY/k$ for $k=d,\ldots,1$ use

$$
 \widehat Y_{\rm new}=\widehat X+\frac{\lfloor Q\widehat A\widehat Y/k\rfloor}{Q},
 \qquad
 e_{\rm new}=\frac1Q\left\lceil Q\left[e_X+\frac1Q+
       \frac{b e_Y+w\max_{ij}|\widehat Y_{ij}|}{k}\right]\right\rceil .
$$

The matrix product inside the floor is computed by integer dot products with one final division for each entry. The two error terms in the numerator bound $A(Y-\widehat Y)$ and $(A-\widehat A)\widehat Y$. At the end add the following tail bound, again rounded up,

$$
 (\max_{ij}|\widehat X_{ij}|+e_X)
 \frac{b^{d+1}}{(d+1)!}\frac{1}{1-b/(d+2)} .
$$

The degree is the smallest with $b< d+2$ for which the factor after the parentheses is at most $2^{-88}$. This is the geometric majorant starting with the first omitted term. Apply the recursion to the identity, then as needed to the result, its rotated transpose and the stationary vector. Transposition preserves the entry error. For $e^{-ct}$ use the two alternating sums of degrees 17 and 18 at $ct/16\le1$, each raised to the sixteenth power. The rotation on the right is implemented by transposition and application on the left.

For every entry, check that the lower endpoints for both the matrix element and the stationary vector are positive. Bound the quotient using opposite endpoints in numerator and denominator. Taking minima separately over all lower and all upper bounds encloses the true minimum. In units of $10^{-15}$ the four resulting intervals are

- $[1293196435,1293196436]$ without waits,
- $[3491496,3491497]$ with waits and no rotation,
- $[3493069,3493070]$ after rotating endpoint zero,
- $[3491496,3491497]$ after rotating endpoint three.

This covers $176^2+3\cdot352^2=402688$ entries. These bounds concern the four specified matrices. The uniform small-time argument uses the estimates of Sections 10.2–10.4.

**Separate numerical comparisons.** For row sums, detailed balance and the projected coordinates the script also compares floating-point values. On type constants the skew matrix satisfies $A^3=-(1+L^2)A$, so the exponential uses just $I,A,A^2$ and sine and cosine. On the leaf pairs it is a planar rotation. For each transformed endpoint the script applies this closed form to the five sets of letter projections (two colours and the four 72-letter rules). For each letter $i$ it compares $U E_i v$ with $E_i Uv$. With the two colours and each of the two rules fixing this endpoint it also checks $B'E_i Uv=U B_n E_i v$. These commutations follow algebraically because the transformed groups in each plane belong to a single letter. Each of the other two rules places the mixed leaves in distinct letters. In that case the projected stationary vector has a nonzero component transferred to the other letter by the sine term. This witnesses failure of this particular commutation argument. The lower bound for arbitrary realizations comes from Section 10.1.

## 11. Two budgets without a cap on state count

The following results use a different competitor class. Fix finite bounds $A,S\ge0$ on stationary mean jump count per time and stationary hidden relative entropy rate. Write $\mathcal C(A,S)$ for the output laws of stationary pure-jump processes as in Section 1, allowing all standard Borel state spaces, with
$`F(\text{all edges})\le A,\ D(F\|F^\top)\le S`$.
There is **no** fixed $m$. States may have arbitrarily large finite exits. The number of letters $d$ is fixed. We include stationary mixtures.

### 11.1. Compactness for finite observations

**Proposition 7.** Suppose the two bounds $A_j,S_j$ converge to $A,S$. From any sequence of laws in $\mathcal C(A_j,S_j)$ one can extract a subsequence converging to a law in $\mathcal C(A,S)$ in finite-dimensional distributions. Convergence is uniform in TV for at most $k$ readings in $[0,U]$, for every fixed $k,U$. A minimum of path TV to a given output law on a fixed compact interval is attained in $\mathcal C(A,S)$.

*Proof.* A finite stationary flow has equal marginals by equality of expected entries and exits for each measurable set. Consequently the reversed kernel obtained by disintegrating $F^\top$ over the stationary law has the same exits. The stationary reversed trajectory has that jump kernel by reversing each finite-jump path. The holding factors cancel. The log likelihood ratio increments are the log densities of $F$ against $F^\top$ at the jumps. Their negative part is integrable since $x\log x$ is bounded below on $[0,1]$ and the reference flow is finite. Thus the stationary hidden path divergence on $[0,u]$ is $`uD(F\|F^\top)`$, using the expected jump measure. This extends the formula in Section 1.

**A common state space.** Starting from the constant one and the letter indicators, form a countable family of formal expressions closed under multiplication and action of the hidden semigroup at each positive rational time. Their values belong to $[0,1]$. Send a state to the sequence of all values in the compact metric space $K_0=[0,1]^{\mathcal I}$ indexed by these expressions. Map the two-sided stationary paths at all rational times into $K_0^\mathbb Q$. Pass to a weak limit there and denote its coordinate process by $Y$, with one-time law $\mu$. The letter coordinates form a unit vector and the product identities hold almost surely by closedness.

For every coordinate monomial $f$ and rational $u>0$ there is a coordinate $f_u$ representing its conditional expectation after time $u$. For a continuous function $g$ of finitely many values at rational times up to $r$,

$$
 \mathbb E[g f(Y_{r+u})]=\mathbb E[g f_u(Y_r)] .
$$

This passes to the limit as an equality for bounded continuous functions. Approximation by polynomials and a monotone-class argument for the past and the future give the time-homogeneous Markov property at rational times. Regular conditional kernels exist on the common standard Borel space. Keeping just the current letter would generally lose these identities.

**Jump paths in the limit.** On any rational partition of $[a,b]$ count unequal successive states. The expectation in the limit is at most $A(b-a)$ since inequality is an open condition and the count in each original process is bounded by its jump count. Refine through all rationals in this interval. The counts increase and the supremum is finite almost surely by monotone convergence. Between two adjacent points of a partition attaining the maximum there can be at most one change on the rationals, or a refinement would increase the count. Right limits define a piecewise constant path. At every fixed rational time it agrees almost surely with the old value because the probability of disagreement over a gap $u$ is at most $Au$. This holds simultaneously on the rationals. Stationarity extends to real times by right limits. There are no jumps at fixed times by the same bound. All visited states belong to the image constraints almost surely because each value persists on an interval containing rational times.

**Recovering a rate kernel.** Let $T$ be the next change after zero. Its conditional survival $h_x(t)$ given $Y_0=x$ satisfies $h_x(t+u)=h_x(t)h_x(u)$ simultaneously for rational $t,u\ge0$ almost everywhere by the rational Markov property. Here no change is an event specified by the rational trajectory. Since $T>0$ almost surely, the survival is right-continuous at zero and thus exponential, with finite rate $\lambda(x)=-\log h_x(1)$, possibly zero. For $\lambda(x)>0$ let $\kappa(x,\cdot)$ be the law of the destination $Y_T$ given $Y_0=x$. The same Markov property on $`\{T>t\}`$ gives
$\Pr_x(T>t,Y_T\in D)=e^{-\lambda(x)t}\kappa(x,D)$
for rational $t$ and a countable determining class of $D$, hence for all $t,D$. The zero-rate points have zero jump kernel.

After each finite jump time $\rho$ this rule starts again. Round $\rho$ upwards to a dyadic grid. For $l\ge1$ put $\rho_l=2^{-l}\lceil 2^l\rho\rceil$. At each grid point $r$, the event $`\{\rho_l\le r\}`$ is measurable in the rational past through $r$, since the number of jumps by $r$ is the supremum of the counts on rational partitions up to $r$. Any event $D$ in the stopped past at $\rho$ is known by $\rho_l$. For a bounded function $f$ of a finite list of future rational lags, denote its conditional mean from the current state by $g_f$. Sum the rational Markov identities over possible rounded times. With a positive integer cutoff $R$ the result is

$$
 \mathbb E[\mathbf1_D\mathbf1_{\rho\le R} f((Y_{\rho_l+u})_u)]
 =\mathbb E[\mathbf1_D\mathbf1_{\rho\le R} g_f(Y_{\rho_l})].
$$

Here the integrands are set to zero for $\rho>R$. On bounded intervals there are finitely many jumps, so the rounded state and each fixed finite list of states at rational lags eventually equal the right-continuous values at the true times. The conditional function of the starting state itself is then eventually unchanged. Bounded convergence, localizing to finite $\rho$, proves restarting. Null exceptional sets for $\mu$ cannot be visited since a visited state occurs at a rational time. This yields a stationary nonexplosive jump realization with kernel $q(x,dy)=\lambda(x)\kappa(x,dy)$.

**Preserving both budgets.** We have
$`\int(1-e^{-u\lambda})\,d\mu\le Au`$,
so $`\int\lambda\,d\mu\le A`$ by monotone convergence. Denote the resulting flow by $F$. For rational $u>0$, let $M_u$ be the law of $(Y_0,Y_u)$. By data processing and lower semicontinuity of relative entropy under weak convergence on a compact metric space, $`D(M_u\|M_u^\top)\le uS`$. Lower semicontinuity follows, for instance, from the variational supremum over continuous functions. Restrict to unequal endpoints and divide the measure by $u$. Its divergence from its transpose is then at most $S$, as the diagonal agrees. These rescaled measures converge in TV to $F$ as $u\downarrow0$. The corresponding first-jump measure is $\mu(dx)(1-e^{-u\lambda(x)})\kappa(x,dy)/u$ and converges by integrability. The probability of at least two jumps divided by $u$ is bounded by
$\int F(dx,dy)(1-e^{-u\lambda(y)})\to0$,
by conditioning on the first jump and equality of flow marginals. The divergence bound passes to $F$ by lower semicontinuity, using the finite-measure formula with the linear mass correction, which vanishes for equal masses.

The letter coordinates are continuous in $K_0$ and products give the rational-time probabilities. Coupling a reading to a nearby rational time changes it with probability at most the time difference times the activity. The bounds $A_j$ are uniformly bounded, so a finite rational grid proves the claimed uniform convergence for bounded $k,U$. Finally path TV is the supremum of discrepancies for finite cylinder events on the right-continuous path space. Indeed their algebra generates the path sigma-field and approximates events in measure for the sum of the two probabilities. This supremum is lower semicontinuous for finite-dimensional convergence. Compactness therefore gives the path minimum. $\square$

### 11.2. A finite list for discrete competitors

The next construction approximates distributions, without observing the hidden states of any particular competitor. For a stationary discrete kernel $K$ write $M(dx,dy)=\pi(dx)K(x,dy)$. Impose bounds
$`M\{x\ne y\}\le a,\ D(M\|M^\top)\le b`$.
Assume $a,b$ are nonnegative rationals. For any integer $n\ge1$ and rational $\epsilon>0$ we can enumerate a finite list of rational finite-state chains satisfying both bounds exactly, whose $(n+1)$-reading distributions cover the class to TV $\epsilon$. Here “satisfying” permits spending less than the bound.

**Quantizing future words.** For each state record the current letter and the conditional probabilities of the next $j$ letters, $1\le j\le n$, omitting the current one. Bin the probabilities into $B$ equal intervals, with the endpoint one in the last interval. The number of positive-mass cells is at most

$$
 N_0=d B^{d+d^2+\cdots+d^n}.
$$

Conditional expectation $H$ onto the cells preserves the current letter. Aggregate the two-time law between cells to get a stationary transition $\bar K$ with masses $p$ and off-diagonal flow $F$. Mismatch cannot increase and the log-sum inequality bounds the new divergence by the old. If $v_j$ is the conditional vector just binned, then each fibre has $`\|v_j-Hv_j\|_1\le d^j/B`$ pointwise. To form $`v_{j+1}`$ prepend the next state's letter to its $v_j$ and apply $K$. Replacing $v_j$ by $Hv_j$ incurs this error, and prepending a letter, $K$ and $H$ all contract the stationary average of the sum of absolute component errors. On cell functions $HKH$ is the aggregate transition. Iteration and the factor $1/2$ for TV bound the observation error by $n d^n/(2B)$.

**Making space for rounding.** For $m\le N_0$ cells, replace $p$ by $p'=(1-\lambda)p+\lambda\mathbf1/m$ and $F$ by $F'=(1-\lambda)F$, with rational $0<\lambda<1$. Fill the diagonal to the prescribed row sums. Each diagonal mass is at least $\lambda/N_0$. Both off-diagonal budgets are reduced by the factor $1-\lambda$. Each row is the old row used with probability $(1-\lambda)p_i/p'_i$ and a hold otherwise. The average hold substitution probability under $p'$ is $\lambda$, so telescoping transitions and changing the initial law costs at most $(n+1)\lambda$ in TV.

**A rational entropy test.** For an unordered pair of opposite flows $x,y$, put $w=x+y$ and $z=(x-y)/w$ when $w>0$. Its divergence contribution is

$$
 \Psi(x,y)=2w\sum_{j\ge1}\frac{z^{2j}}{2j-1}.
$$

Use value zero at $w=0$ and infinity at $|z|=1$ when $w>0$. The partial sum $\Psi_H$ through $H$ terms is rational on rational inputs and $10H$-Lipschitz in the sum norm. For either partial derivative of each term use the bound $2(1+4j)/(2j-1)\le10$, then continuity at the origin. Fix rational $0<\rho<1$ and choose $H$ with

$$
 \rho^{2H+2}\le(2H+1)(1-\rho^2)^2.
 \qquad\text{(34)}
$$

Keep $w$ fixed and replace $z$ by $\rho z$. The new true divergence is at most the old truncated sum. The first term decreases by $2w(1-\rho^2)z^2$, whereas the new tail is at most $2wz^2\rho^{2H+2}/((2H+1)(1-\rho^2))$. This works even if a rounded edge has zero flow in one direction.

**Enumeration.** Take an integer $M\ge2N_0/\lambda$, with $10H N_0^3/M\le\lambda b$ when $b>0$. Enumerate every assignment of letters on $m\le N_0$ states, probability vectors $p''$ in multiples of $1/M$ with entries at least $\lambda/(2N_0)$, and nonnegative off-diagonal circulations $G$ in the same multiples. Require total flow at most $a$, each row sum at most $p''_i$ and the sum of $\Psi_H$ over unordered pairs at most $b$. Replace $G$ by
$F''=((1+\rho)G+(1-\rho)G^\top)/2$,
fill the diagonal and divide rows by $p''_i$. The row sums of the off-diagonal flow are unchanged because $G$ is a circulation. Every listed chain meets the budgets by (34).

To prove coverage, round each entry of $p'$ down and distribute the missing units to distinct entries. Each error is at most $1/M$. Decompose $F'$ into at most $m(m-1)$ simple directed cycles by following positive edges and removing the smallest weight of the resulting cycle, thereby extinguishing an edge. Round each cycle weight down to a multiple of $1/M$. The resulting circulation $G$ has $G\le F'$ entrywise and total absolute error at most $N_0^3/M$. The diagonal slack allows the new row masses. For $b>0$ the Lipschitz estimate and the choice of $M$ ensure the entropy test. For $b=0$ start with the symmetric $F'$ and decompose into two-edge cycles, so rounding preserves symmetry. The distance between two probability rows is bounded by the sum of absolute off-diagonal differences. Under $p''$ the average row error is at most
$\sum|F''-F'|+a\max_i |p''_i-p'_i|/p'_i$.
Telescoping with the new chain on the prefix side thus bounds the complete error by

$$
 \frac{n d^n}{2B}+(n+1)\lambda+\frac{N_0}{2M}
 +n\left(\frac{N_0^3}{M}+(1-\rho)a+\frac{N_0 a}{\lambda M}\right). \qquad\text{(35)}
$$

Choose $B$ large, $\lambda$ small, $\rho$ close to one, then $H$ and finally $M$ large enough to meet (34) and the requested error. These are finite arithmetic choices, even at zero budget.

### 11.3. A finite list at specified physical times

We will also use finite approximation **within continuous time** for any bounded number of readings, without moving to a different experiment at fixed spacing. For rational budgets $A,S$, horizon $U$ and tolerance, a finite rational list covers $\mathcal C(A,S)$ uniformly for up to $k$ observation times in $[0,U]$. Here are the changes required to the preceding construction.

Let $P_t$ denote the hidden transition. Use the Markov kernel $R_\alpha$ obtained by waiting an independent exponential time of mean $\alpha>0$, with $R_0=I$. It contracts stationary $L^1$. If $v=R_\alpha f$ for bounded $f$, then $v-\alpha Qv=f$ pointwise almost everywhere, where $Qv(x)=\int(v(y)-v(x))q(x,dy)$. Competing the exponential clock against the next jump gives this identity even without a uniform exit bound. Replace each gap $u$ by $n$ such steps of mean $u/n$. The total gap has mean $u$ and standard deviation $u/\sqrt n$. Coupling both endpoints on the same stationary path gives an average disagreement probability at most $Au/\sqrt n$ by integrating the expected number of jumps between the two times. Substituting one gap at a time uses the stationary marginal at its start, so the joint TV cost is at most $AU/\sqrt n$.

Round times down onto $L$ equal subdivisions of $[0,U]$ at cost at most $kAU/L$. For every resulting sequence of at most $k$ times, compute its conditional suffix distributions backwards by prepending the present letter and applying the resolvents one at a time. Bin all intermediate resolvent outputs to mesh $1/B$ together with the current letter. The number of cells is at most

$$
 N_0=d B^D,\qquad D=n\sum_{j=1}^k(j-1)(L+1)^j d^j.
$$

Aggregate off-diagonal flow between different cells and divide by the cell masses $p$ to get a stationary finite generator $\bar Q$. The flow is balanced by stationarity. Aggregation and dropping within-cell edges cannot increase either budget by the log-sum inequality, since the diagonal of the aggregated flow agrees with its transpose. For conditional expectation $H$ on the partition and $v=R_\alpha f$ we have
$\bar Q H v=H Q H v$ and

$$
 Hv-\bar R_\alpha H f=\alpha\bar R_\alpha H Q(v-Hv).
$$

Each component of $v-Hv$ is bounded by $1/B$. The stationary average of the sum of absolute right-hand components is at most $2\alpha A d^k/B$, by the jump formula and contraction. Prepending the current letter commutes with $H$ and does not increase this norm. Summing the mean waiting times gives at most $U$. Thus aggregate TV error on the randomized words is at most $AU d^k/B$.

Use the change $p',F'$ of Section 11.2. Here it multiplies row $i$ of $\bar Q$ by $`b_i=(1-\lambda)p_i/p'_i`$. For $`v=\bar R_\alpha f`$ the new resolvent satisfies
$`R'_\alpha f-v=R'_\alpha[(1-b)(f-v)]`$.
The average sum norm is at most $2\lambda$ for probability vectors $f,v$. The TV change for the randomized words, including the start, is at most $(1+(k-1)n)\lambda$. Reverse the randomization and time rounding for the resulting candidate. Finally apply the same rational circulation rounding and entropy test with $a=A,b=S$ and no row cap on the off-diagonal flow. Use $F''_{ij}/p''_i$ as rates. Couple the two finite processes at equal states with the minimum of their two rates on each edge. The chance to split before $U$ is bounded by the initial TV plus $U$ times the stationary average absolute off-diagonal rate discrepancy, since the still-coupled mass at $i$ is at most $p''_i$. This is the same algebra as for (35). The full error bound is

$$
 \frac{2kAU}{L}+\frac{2AU}{\sqrt n}+\frac{AU d^k}{B}
 +(1+(k-1)n)\lambda+\frac{N_0}{2M}
 +U\left(\frac{N_0^3}{M}+(1-\rho)A+\frac{N_0 A}{\lambda M}\right).
 \qquad\text{(36)}
$$

Choose $L,n,B$ large in that order, taking $n$ square, and then the remaining parameters as in Section 11.2. Formula (36) uses a finite list of actual continuous-time chains satisfying both budgets. For real bounds, the same finite approximation conclusion without an algorithm follows by choosing the mesh and the slack with those bounds. The pointwise argument is independent of the magnitude of individual exits.

### 11.4. Bracketing optimal full-path error and test risk

Let the target $P$ have a stationary hidden Markov realization with a finite-dimensional invariant space of bounded functions containing the unit, preserved by the output projections and the transition semigroup. On this space let $M_0$ bound the norm of its generator in the essential sup norm. Use $a_0$ for an upper bound on the mean rate of observed switches. Assume the output paths are right-continuous with finitely many switches on bounded intervals. These hypotheses hold in Section 5, where $M_0=106$ and $a_0=53$ suffice by the exit bound. They do not require that the target's hidden process itself be pure jump. For this subsection $P$ and $Q'$ denote laws of observations.

At fixed $U>0$ let $D_U$ be the minimum path TV from $P$ to $\mathcal C(A,S)$. A randomized test $f$ gives the probability of choosing the target from one observed path. Define

$$
 R_U=\inf_{0\le f\le1}\max(1-P f,\ \sup_{Q'\in\mathcal C(A,S)} Q'f),
 \qquad
 B_U=\inf_{0\le f\le1}\left(1-P f+\sup_{Q'\in\mathcal C(A,S)} Q'f\right).
$$

Let $h=U/n$. Compare the $n+1$ readings of the target at this spacing with **all** stationary discrete competitors from Section 11.2 with $a=hA,\ b=hS$. Write $d_n,r_n,b_n$ for the corresponding infimum TV and the two risks. The matrix of a discrete competitor need not be embeddable as a continuous-time step. Write
$p_n=e^{-n}n^n/n!$, $\gamma_0=a_0 U p_n+U^2 M_0^2/(2n)$, $\gamma_1=A U p_n$.

**Theorem 8.** In this experiment

$$
 \begin{aligned}
 d_n&\le D_U\le d_n+\gamma_0+\gamma_1,\\
 r_n-\max(\gamma_0,\gamma_1)&\le R_U\le r_n,\\
 b_n-\gamma_0-\gamma_1&\le B_U\le b_n,\qquad B_U=1-D_U.
 \end{aligned} \qquad\text{(37)}
$$

The three optimal values are unchanged if competitors are restricted to finite chains. For $A>0$ even finite irreducible chains suffice for the same infima and risks. With rational budgets and horizon, computable target probabilities and known computable finite bounds $a_0,M_0$, all three values can be enclosed in rational intervals of any positive prescribed width. Finite tests on a grid can achieve the stated upper enclosures.

*Proof.* Sampling a continuous competitor yields a feasible discrete one, by its mean jump count and data processing of path divergence. This gives $d_n\le D_U$ and the two upper bounds on risks. In the other direction run a discrete transition $K$ at independent Poisson rings of rate $1/h$. Its generator $(K-I)/h$ pays exactly the off-diagonal two-time mass divided by $h$ and the two-time divergence divided by $h$. This constructs a feasible continuous competitor with no logarithm of $K$.

Given just the $n+1$ colours, output them successively at those rings and hold the last colour for any surplus rings. This is a common randomized kernel on observations. With $N$ Poisson of mean $n$, the cost of the surplus in TV under a discrete candidate is at most $`h A\mathbb E(N-n)_+=A U p_n`$. Indeed each step can change the output with probability at most $`h A`$, independently of how many rings were drawn. Shifting the Poisson sum by one gives $`\mathbb E(N-n)_+=np_n`$. It is also half the mean absolute deviation, hence $p_n\le1/(2\sqrt n)$. The target has the corresponding surplus bound $a_0 U p_n$.

For the target, write $Q$ for the generator on its invariant space. The unstopped Poisson construction uses $\widetilde Q=(\exp(hQ)-I)/h$. Both semigroups are sup-norm contractions there. Integrating the second derivative gives $`\|\widetilde Q-Q\|\le h M_0^2/2`$, and the semigroup difference at time $u$ is at most $u h M_0^2/2$ by the integral perturbation formula. For an arbitrary cylinder event telescope across its gaps. Conditional on each already specified prefix, the remaining event is represented by a function in the invariant space with values in $[0,1]$, by adjoining the successive letter projections and summing disjoint suffix probabilities. Thus the cost sums over the gaps to at most $Uh M_0^2/2$, independently of the number of words. The event-algebra argument in Proposition 7 passes this bound to path TV. Consequently the common kernel differs from the target by at most $\gamma_0$, and from each corresponding continuous competitor by at most $\gamma_1$.

Apply TV contraction and the triangle inequality to obtain the upper bound for $D_U$. Pull any continuous test back by averaging it over this kernel to obtain the lower risk bounds. In the discrete problem the output laws form a convex set by stationary disjoint mixtures. In the finite word simplex its closure is compact, and taking closure changes neither the infimum distance nor the supremum of a linear test. Finite-dimensional minimax interchanges the test and competitor, giving $b_n=1-d_n$ by the characterization of TV. Taking $n\to\infty$ proves (37).

By Section 11.2 the discrete infima and risks can be approached by finite chains. The converse constructions using these finite chains and the sampling bounds thus prove equality for finite continuous competitors too. For $A>0$ scale down the rates of any finite candidate slightly to create activity slack, then add strictly positive small symmetric stationary flows on every unordered pair of occupied states. The stationary masses stay fixed. The paired differences of opposite flows are unchanged by the addition, and the absolute log ratios decrease. Dissipation cannot increase. This gives irreducibility within both budgets and changes any fixed bounded path interval by arbitrarily little under the minimum-rate coupling of Section 11.3.

For the computational assertion use a finite list to TV $\epsilon$ in the discrete experiment and approximate the target by a rational probability vector $p$ to TV $\epsilon$. The distance to this finite list is within $2\epsilon$ of $d_n$. For each word $z$ use a variable $f_z\in[0,1]$. For the maximum risk minimize $r$ subject to $1-\sum_z p_z f_z\le r$ and $\sum_z q_z f_z\le r$ for each listed distribution $q$. For the sum impose $1-\sum_z p_z f_z+\sum_z q_z f_z\le r$ instead. These rational linear programs have rational optima. The error for any fixed test is bounded by $\epsilon$ for the maximum and $2\epsilon$ for the sum. Use these tolerances with (37) and choose $n$ sufficiently large. This encloses each optimum and supplies tests with the upper guarantees. At $U=0$ a static stationary mixture can reproduce the initial letter law, giving $D_0=0,\ R_0=1/2,\ B_0=1$. $\square$

Theorem 8 concerns optimization over a class. Poissonization replaces a candidate with another one in the class. It provides no uniform recovery of a particular hidden trajectory or its observed switch times from samples, as (11) demonstrates.

## 12. The exact obstruction to reliable testing with two budgets

Suppose the target output law $P$ is stationary and ergodic under shift by one time unit, and has the path regularity of Section 11. Define $w$ as the supremum of zero and all $0<\beta\le1$ for which there exists a stationary standard Borel pure-jump realization of the full target law with finite activity $a$ and finite dissipation rate $\sigma$ satisfying

$$
 \beta a\le A,\qquad \beta\sigma\le S. \qquad\text{(38)}
$$

Whenever $w>0$ the supremum is attained by Proposition 7 with bounds $A/\beta,S/\beta$ along a sequence approaching $w$. This use of exact realizability allows arbitrary standard Borel jump spaces.

**Theorem 9 (one start, unbounded duration).** In the experiment with all switch times,

$$
 \lim_{U\to\infty} B_U=w,\qquad
 \lim_{U\to\infty} R_U=\frac{w}{1+w}. \qquad\text{(39)}
$$

If only readings at spacing $\tau>0$ are available, assume ergodicity under that shift and use $w_\tau$ defined by requiring agreement on all sampled words in (38). The same two formulas hold for the risks of these readings with $w_\tau$ in place of $w$. In general $w_\tau\ge w$. When the hypotheses of Theorem 8 also hold, the limits for all switch times are the same even for finite competitors, or for finite irreducible competitors when $A>0$. In the fixed-spacing experiment the corresponding assertion follows from Section 11.3. These limits optimize separately at each duration.

*Proof.* For an allowed $\beta$, mix its realization with a static state in proportions $\beta,1-\beta$ at the stationary start. If a test accepts the target with probability $u$ under $P$, then the two errors are at least $1-u$ and $\beta u$. The sum is at least $\beta$ and the maximum at least $\beta/(1+\beta)$. Take the supremum.

Enumerate the finite letter cylinders with nonnegative rational observation times. Let $E$ be the event that for each such cylinder the average of its indicator over shifts $0,1,\ldots,n-1$ tends to the target probability. Ergodicity gives $P(E)=1$. For any stationary competitor, on its two-sided hidden path the forward and backward ergodic averages have the same almost sure limit, the conditional expectation given the shift-invariant sigma-field. The finitely many backward shifts using a future time can be dropped for each cylinder. Thus $E$ is measurable modulo null sets from either past or future alone. Conditional independence given the current hidden state implies $\Pr(E\mid X_0)^2=\Pr(E\mid X_0)$. Hence $E$ equals $`\{X_0\in C\}`$ almost surely for a measurable set of states $C$.

Invariance under the unit shift gives matching membership in $C$ at times zero and one. At any $0< t<1$ a positive probability of different membership at zero and $t$ would give positive probability of a difference at one by requiring no jump from $t$ to one, since exit rates are finite. Membership therefore agrees simultaneously at all rational times and hence, by piecewise constancy, along the trajectory. There is no stationary flow across the boundary of $C$. Restricting to $C$ and renormalizing gives a stationary Markov jump process with unchanged rates on its component. Both budgets decompose as weighted averages of nonnegative within-component costs. For $\beta=\Pr(E)>0$ this component satisfies (38), and the expectation of each time average under the restriction is its cylinder probability by stationarity. Bounded convergence gives exact agreement on all rational cylinders and thus all observation times. Consequently $\Pr(E)\le w$ for every competitor.

For a uniform finite-time test fix $\varepsilon>0$. For each cylinder and each integer precision index $l\ge1$ choose a starting sample size after which the error of all averages is at most $1/l$, except on a target event of probability at most a prescribed share of $\varepsilon$. Sum these shares over cylinders and precision indices to at most $\varepsilon$. Enumerate the resulting countable set of individual finite inequalities, and take $E_j$ to require the first $j$. Then $P(E_j)\ge1-\varepsilon$, the events decrease, and their intersection lies in $E$. For some finite $j$ every competitor has probability at most $w+\varepsilon$ of $E_j$. Otherwise take a violating sequence and use Proposition 7. Each fixed earlier $E_i$ depends on finitely many readings and its probability passes to the limit. The limit would give $E$ probability at least $w+\varepsilon$, a contradiction.

For the sum of errors accept on $E_j$. For the maximum accept with probability $1/(1+w)$ on $E_j$ and zero otherwise. Letting $\varepsilon$ go to zero proves (39). For a sampled record enumerate grid cylinders, shift by $\tau$ and use the no-jump argument for times between zero and $\tau$. This proves the fixed-spacing version. $\square$

**When the two weights agree.** For a target with representation (1) and $S=0$, one has $w_\tau=w$ for every $\tau>0$. In fact, on any positive-weight component in the definition of $w_\tau$ the dissipation vanishes. Its jump realization is reversible. Equality on the sampled words gives the isometry of Section 2, which intertwines every $P_u$ by self-adjoint spectral calculus. Thus the same component already realizes the entire target path, with the same activity. This argument concerns the exact component weights. It gives no fixed-time path error bound for a particular approximate grid fit.

**Calibration with the first example.** For the rate-one flip of Section 4.1, all jumps of its two-state realization are visible. Any jump realization must have activity at least one by counting switches, and the target is mixing by its two-state transition probabilities. Thus $w=\min(1,A)$ for all $S\ge0$. With $A=1/2$ the two limiting risks are $1/2$ and $1/3$. The larger-error optimum cannot in general be obtained by halving the sum optimum. For $S=0$ and a target satisfying Sections 1 and 12, (38) also gives the direct substitution $`w=\min(1,A/A_*)`$ when $`0< A_*<\infty`$. If $`A_*=0`$ then $`w=1`$ by attainment. If $`A_*=\infty`$ then $w=0$ at every finite $A$ for $S=0$. The latter assertion requires exclusion of all exact reversible jump realizations of finite activity, including those on uncountable spaces.

## 13. Relation to prior results

The comparisons below specify the objects being optimized.

**Finite words and intermediate times.** [Schönhuth, equations (6.11)–(6.12)](https://arxiv.org/pdf/1101.3712#page=17) gives the determining length $2r-1$ for process functions of rank at most $r$. For two letters the length $2(r-d)+3$ coincides numerically. Here the rank of a competitor is unrestricted, and Proposition 1a controls off-grid probabilities in physical time with error. The return probability in Section 2.2 is the classical [Karlin–McGregor formula as given by van Doorn](https://link.springer.com/article/10.1007/s10959-015-0659-z), $P_{00}(t)=\int e^{-yt}\psi(dy)$, with $y=-\log(x)/\tau$. The pairing of two such return laws uses truncated moment matching.

The separate length $m+r-1$ in Appendix C uses **both** dimensions. This is the weighted-automaton equivalence argument in [Kiefer, Murawski, Ouaknine, Wachter and Worrell, Proposition 3.1](https://lmcs.episciences.org/908/pdf#page=5), attributed there to Tzeng. Take their dimension $n=m+r$ over $\mathbb R$ and use the direct sum in C.1, with the stationary expectations subtracted. A nonzero difference of the word laws then has a witness of length at most $n-1$. This step of Theorem E decides agreement of samples. The estimate for switches between samples additionally uses the hidden generators.

**Prediction points and conductances.** [Petkov, Lemma D.2](https://hexagonmath.org/pdf/2611.00658v1#page=18) gives a finite reversible reduction when every function of an invariant observation space is constant on a common finite partition. In orthonormal coordinates his class values $v_i$, masses $\mu_i$ and limiting conductances $c_{ij}$ give precisely the atomic substitutions $x_i=v_i$, $\mu=\sum_i\mu_i\delta_{x_i}$, $w=\sum_{i\ne j}c_{ij}\delta_{(x_i,x_j)}$ in (7). In particular $\sum_j c_{ij}(x_j-x_i)=\mu_i Qx_i$, and orthonormality gives the first identity in (7). The lemma obtains bounded conductances using positive separation of distinct class values. Theorem 3 allows a continuum of prediction points and minimizes total flow, including a reduction when its marginal is singular. [Petkov, Theorem 3.3 and Corollary 3.4](https://hexagonmath.org/pdf/2611.00658v1#page=4) give a reversible observation law with completely positive mirrored matrices but no equilibrium extension, using a polygon and saturation of a second moment. Section 7 also exploits saturation, with quantitative error and a rotation constraint to bound mass per state.

**Hidden flows and reversal.** [Skinner and Dunkel, equations (2)–(3)](https://math.mit.edu/~dunkel/Papers/2021SkDu_PNAS.pdf#page=3) minimize entropy production among mechanisms fitting all or selected observables. Taking those observables to be word probabilities gives the same principle of varying the hidden mechanism. Theorem 3 instead minimizes mean jump count in the reversible limit and specifies its compact flow constraints and dual bounds. [Ehrich, Section 4](https://arxiv.org/pdf/2105.08803#page=13) discusses optimizing hidden entropy production with the number of hidden states assumed known. Section 11 allows the hidden state space to vary without a size bound and fixes two simultaneous flow budgets.

**Fluctuation bounds.** These inequalities hold for one given chain, whereas Theorem 3 takes an infimum over all chains with a given output. The thermodynamic uncertainty relation, proposed by [Barato and Seifert](https://arxiv.org/pdf/1502.05944#page=1) and proved by [Gingrich, Horowitz, Perunov and England](https://arxiv.org/pdf/1512.02212#page=1), bounds the relative variance of a steady current from below by the dissipation. For a target (1) every current read from the output has mean zero by time symmetry, so the relation forces no dissipation. The kinetic uncertainty relation of [Di Terlizzi and Baiesi, equation (8)](https://arxiv.org/pdf/1809.06410#page=4) uses the mean number of jumps. Let $X$ count the visible switches in $[0,t]$, with $\mathbb E X=\nu t$. Every finite chain with this output then has

$$
 A\ge \frac{\nu^2t}{\mathrm{Var}X} .
$$

The right side depends only on the output law, so it is a lower bound of the kind that Theorem 3 makes exact. The speed limit of [Shiraishi, Funo and Saito](https://arxiv.org/pdf/1802.06554#page=1) bounds the time needed to change the distribution of the state through dissipation and activity. Our machines are stationary, so that distance is zero.

The arithmetic rates in Section 2 are exactly those of [Aznagulov, Lemma D.0, version 2](https://arxiv.org/html/2609.14623v2#S7). Substitution of $F_{xy}=\pi_xq_{xy}$ into the averaged flow gives $\bar F_{xy}/\pi_x=(q_{xy}+q^\dagger_{xy})/2$. That lemma gives the oriented relative entropy inequality $`D(\mathsf P\|\mathsf R)\le u\sigma/4`$. [Petkov, equations (90)–(92)](https://hexagonmath.org/pdf/2611.00658v1#page=24) uses the same rates and constant to transfer a finite-observation separation. In (5) the estimate linear in $\sigma$ is in TV **after averaging orientations**.

For the geometric kernel the analogous continuous-time formula is [Lebowitz and Spohn, equation (2.14)](https://arxiv.org/pdf/cond-mat/9811220#page=6) at tilt $1/2$. Its off-diagonal entries are $\sqrt{q_{xy}q_{yx}}$ and its diagonal is $-q_x$. Conjugating by $\mathrm{diag}(\sqrt\pi)$ with the inverse on the left gives $\sqrt{q_{xy}q^\dagger_{xy}}$. [Diaconis and Miclo, Theorem 1.4](https://alea.impa.br/articles/v6/06-09.pdf#page=4) give these same off-diagonal rates for the equilibrium generator minimizing relative entropy rate toward a reference generator at fixed $\pi$. They restore zero row sums. In the geometric mean of path measures, retaining the original diagonal accounts for the mass lost between jumps.

For a finite irreducible step $P$ with strongly connected common support of $P$ and $P^\dagger$, [Wolfer and Watanabe, Theorem 6.1](https://arxiv.org/pdf/2106.05669#page=23) give both the arithmetic projection $(P+P^\dagger)/2$ and the reverse-divergence projection obtained by stochastic rescaling of $P_{ee}(x,y)=\sqrt{P_{xy}P^\dagger_{xy}}$. The matrix $G$ in Section 6 is exactly their $P_{ee}$ before rescaling. We keep its row deficits to compare the weights of entire words, also on countable spaces. The applications here use the resulting positive kernels to control finite-window errors and the rare change event in (30). [Aznagulov's discussion in Section 10](https://arxiv.org/html/2609.14623v2#S10) describes a geometric-mean TV argument in the separate manuscript listed there as reference 10. This comparison is limited to that description. The particular memory and testing bounds here are stated for the rotation target of Section 5.

**Missed switches.** [Colquhoun, Hawkes and Srodzinski, Section 2](https://www.onemol.org.uk/Colquhoun-Hawkes-Srodzinski%201996-ocr.pdf#page=3) write the density for an open interval followed by a transition to a closed state in an aggregated finite chain. For the ideal recording case their block is $e^{tQ_{AA}}Q_{AF}$, the factor $P(t)$ of Appendix B with $A,F$ the two letter classes. Their finite-resolution mechanism omits short stays according to a specified dead time. In Appendix B the input is a law of snapshots. The estimates bound TV for the original continuous record, with the hidden rates allowed to vary across candidates.

**Deleting time and comparing laws.** The trace generator in K.5 is the restriction in [Beltrán and Landim, Corollary 6.2 and Proposition 6.3](https://arxiv.org/pdf/0910.4088#page=37) with time weight $\mathbf1_G$. For $x\ne y$ in $G$, their formula gives $P^G_{xy}=P_{xy}+\sum_{z\notin G}P_{xz}\Pr_z(X_{\tau_G}=y)$, with $\tau_G$ the first hit of $G$. Their invariant measure restricts to $\pi$ on $G$ and normalizes to $\pi_G$. This applies separately on recurrent components. For one omitted state $a$ of positive exit rate, put $J_{ij}=\pi_iP_{ij}$ including $J_{aa}<0$. Then $\pi(G)\pi_G(i)P^G_{ij}=J_{ij}-J_{ia}J_{aj}/J_{aa}$. This is the stationary algebra of [Jia, Section 5, equations (14)–(16) and the subsequent log-sum estimate](https://arxiv.org/pdf/1605.03499#page=9). Jia studies elimination of transient states of a fast process in a two-time-scale approximation. The trace here uses a changed clock exactly, accounting for the factor $\pi(G)$ in (K16). The link to path TV needs control of the probability of ever entering the omitted set as well as its stationary mass.

[Hilder and Sharma, Theorem 3.1](https://arxiv.org/pdf/2201.10256#page=9) bound relative entropy between a coarse marginal and the corresponding effective distribution at time $t$, under a conditional logarithmic Sobolev inequality. When both are initialized at the corresponding stationary distributions these marginals already agree. In (K1) the entire stationary record can differ, including the distribution of its first change. The argument uses finite word probabilities and a visible rate or probability of a constant interval, with no uniform conditional relaxation assumption.

**A trace of correlations.** [McGibbon and Pande, equations (13)–(15)](https://arxiv.org/pdf/1407.8083#page=4) give a generalized matrix Rayleigh quotient taking the trace of a projected time correlation against an inverse overlap matrix. With the coefficient matrix equal to identity the expression is $\mathrm{tr}(CS^{-1})$ in their notation. In (M1) the analogous correlation matrix has entries $`\mathbb E[\mathbf1_{\{\text{constant}\}}W_\ell^-(0) W_k^+(a)]`$ and the overlap matrix is fixed at the target $G$. The propagation is killed at a switch. For nonequilibrium candidates the exterior words have opposite orientations and the observed correlation matrix may be nonsymmetric. The conclusion in (M2) is a bound on the complete path law from observable errors and dissipation. Its proof uses a separate energy projection and the scalar bound in (M6).

**Three observations.** [Gassiat, Cleynen and Robin, Theorem 2.1](https://arxiv.org/pdf/1306.4657#page=3) identify the parameters up to permutation from three consecutive observations of a stationary hidden Markov model of known size with a full-rank transition and linearly independent emission distributions. Two states showing the same fixed colour have identical emission distributions. In Appendix L the hidden size of the candidate is unrestricted and we seek the output law. We allow any gaps. The [indexed abstract](https://portal.mardi4nfdi.de/wiki/Correlation_functions_of_a_function_of_a_finite-state_Markov_process_with_application_to_channel_kinetics) of [Fredkin and Rice (1987)](https://doi.org/10.1016/0025-5564(87)90072-1) describes recovery of lagged moments of all orders from the first three. We could not check the hypotheses in the full text. For binary colours, all three-time probabilities are equivalent to all moments up to order three at arbitrary lags, by inclusion and exclusion. Within the present symmetric class $H_1=V$ suffices for equilibrium identification by triples. The pair in L.6 has a direction absent from $H_1$ even at $\theta=0$, where the four generator eigenvalues are distinct. This gives an explicit limit on unconditional use of a three-moment rule.

**Equivalence of hidden generators.** [Rydén's abstract](https://www.cambridge.org/core/journals/journal-of-applied-probability/article/abs/on-identifiability-and-order-of-continuoustime-aggregated-markov-chains-markovmodulated-poisson-processes-and-phasetype-distributions/FE3D6254299BA201DF0943B2817B4A74) defines the order of an aggregated Markov chain by minimizing the number of hidden states representing its observable law. Equation (14) constrains dissipation as well and permits a finite error. The changes of basis in Section 10.3 have the block structure described in [Kienker's abstract](https://pubmed.ncbi.nlm.nih.gov/2471201/) and in [Wagner and Timmer, equation (1)](https://jeti.uni-freiburg.de/papers/detailed_balance_printed.pdf#page=2). In their stochastic coordinates use $S=D_{Jv}^{-1}U^*D_{v'}$, where $D_f$ denotes multiplication by $f$. This matrix fixes the unit and commutes with every letter projection. Conjugation by $S$ takes the operator $D_{Jv}^{-1} B_n D_{Jv}$ to the stochastic matrix in Section 10.4. Here the operator before conjugation can have negative entries. Section 10.3 needs entrywise estimates showing how the transformation restores positivity under the stated arithmetic condition. The shears of (D5) have a different role. They can mix letters, and equality of sampled words follows on a quotient from the cancellations in (D3). Their continuous-time output paths can differ.

**Auxiliary states between samples.** [Owen, Kolchinsky and Wolpert, Definitions 2–3](https://arxiv.org/pdf/1709.00765#page=5) allow a time-dependent generator, tailored to each initial distribution, to approximate a specified transition matrix at an endpoint with arbitrarily low entropy production. Hidden states appear in an extension having that matrix as a principal submatrix. [Their Theorem 8](https://arxiv.org/pdf/1709.00765#page=8) bounds the required additions by nonnegative rank minus one. In Appendix E the analogue of the prescribed matrix for the fully observed target is $e^B$ (transposed for their probability convention). Each refinement has its own single time-homogeneous generator and is used from stationarity. The constraint is exact equality of projected **words** at every length. Extra states may be occupied at sample times. The required change in the law of the intervening path enters the state-count problem explicitly.

**State count and entropy.** [Löhr, Section 3 and Theorem 26 of the author's manuscript](https://www.researchgate.net/publication/257682843_Predictive_models_and_generative_complexity) treats minimum stationary internal-state entropy over generators and its lower semicontinuity for discrete processes. Here the output is fixed by the current state and the admissible class carries a dissipation budget. In the terms of [Ruebeck, James, Mahoney and Crutchfield, Section I](https://arxiv.org/pdf/1708.00113#page=1), the statistical complexity $C_\mu$ is the state entropy of the minimal predictive model, the $\epsilon$-machine, and the generative complexity $C_g$ is that of the minimal generative model. The least stationary entropy in Theorem 4 is of the generative kind, under these two further requirements. [Pagès and Pham](https://doi.org/10.3150/bj/1130077599) use finite quantization to approximate nonlinear filters from discrete observations. Theorem 2 uses a projection on future-word coordinates and sums over all output switches, with the quadratic loss (6) before Poisson averaging.

The [finite driven rotation construction](https://github.com/rykwfcyd-spec/terra-incognita-open/tree/main/studies/hidden-dissipation) already realizes this family and gives exact-law cost of order $m^{-6}$ for $\sqrt2-1$. In our notation set $\xi=0$, take $N\asymp s^{-1/6}$ and invert to recover that order. Section 8 changes the distribution within the type-one plus group to preserve the required second moment with less stationary mass on the phase grid. The tail lower bound in Section 7, the nonzero error experiment, the two partitions of equal size and the testing results address different comparisons. The [eight-layer rotation example](https://github.com/rykwfcyd-spec/terra-incognita-open/tree/main/studies/rotation-states) has a different target with no finite all-time driven realization at irrational angles. Its $t^{-1/3}$ sampled equilibrium exponent alone cannot distinguish the readings in Theorem 6. [Jia, Theorem 1](https://arxiv.org/pdf/1605.03502#page=5) gives uniqueness of a reversible embedding when a finite transition matrix is given. Here the observation law specifies neither the hidden transition matrix nor its dimension.

**Hidden jump counts.** In discrete time, [Aldous, Theorem 13.5](https://www.stat.berkeley.edu/~aldous/Papers/me22.pdf#page=113) represents an invariant tree process through a Markov tree process. [Definition 13.16 and Corollaries 13.19–13.20](https://www.stat.berkeley.edu/~aldous/Papers/me22.pdf#page=118) identify the resulting line restrictions with functions of stationary reversible Markov chains and give weak closure. The coordinates in N.1 also describe experiments on trees. A product of two coordinates samples conditionally independent branches from one state, and a time operator extends the stem. We use one common rational-time trajectory law to constrain actual changes. The continuous-time count criterion and the variation estimate for the full marked list in N.4–N.5 need extra arguments. [Bladt and Peralta, Theorem 3](https://arxiv.org/pdf/2204.02954#page=9) use Poisson times in homogeneous approximations of time-inhomogeneous Markov jump processes, with a strong approximation in the Skorokhod metric. In N.4 the starting process is stationary, reversible and time homogeneous, possibly with unbounded rates. Equation (N4) controls a density on the simplex, which gives a different type of convergence.

[Aït-Sahalia and Jacod, equation (1)](https://arxiv.org/pdf/0908.3095#page=2) study an activity index obtained from the powers of the jump sizes summed **along a path**. The exponent $\alpha$ of Theorem S concerns the distribution of the number of hidden jumps at stationarity. The explicit equilibrium motion in O.1–O.2 has only finitely many jumps on every bounded time interval almost surely. Mixing large finite rates already gives examples of heavy count tails in a chosen process. The lower bound in (O3) holds for all admissible realizations of the specified binary law, including the lower limits along sequences with vanishing grid error and dissipation.

**Limits and tests.** [Backhausz and Szegedy, Theorem 3.6 and Section 4](https://arxiv.org/pdf/1811.00626#page=15) prove compactness for weak equivalence classes of Markov graphops and build limit objects via observables. In Proposition 7 the coordinate identities retain a family of transitions at rational times. The additional jump-count bound gives piecewise constant paths, and the two-time entropy estimate passes to a rate kernel. [Daskalakis, Dikkala and Gravin](https://proceedings.mlr.press/v75/daskalakis18a.html) study identity testing of directly observed symmetric Markov chains from a single trajectory. Section 9 compares an observed process with a class of hidden generators. [Ryabko, Theorem 1](https://arxiv.org/pdf/1107.4165#page=5) ties uniform consistency for stationary ergodic hypotheses to the components of laws in their closures. Section 12 allows nonergodic alternatives from the start. It lifts a common observed component to an invariant set of a hidden jump process, checks both costs under restriction, and computes two numerical limiting risks, including positive limits.

[Aznagulov, Theorems A and B](https://arxiv.org/html/2609.14623v2#S3) proves closure at bounded hidden dimension under local weak Skorokhod convergence to an ergodic law and minimizes entropy production plus a positive price per occupied state. Proposition 7 instead permits growing dimension, imposes an activity bound along with the dissipation bound and takes limits of finite-dimensional distributions. The four-state example distinguishes this convergence from control of individual visible excursions.

**Conditioning a finite record.** The change of rates in Section 9.1 is the generalized Doob transform in [Chetrite and Touchette, equations (76) and (78)](https://arxiv.org/pdf/1405.5157#page=19). Put $L=R$, $h=f$ and change the initial density relative to $\pi$ to $f^2$. The resulting endpoint factor is $f(X_0)^2 f(X_{k\tau})/f(X_0)$, as used after (26). The transformed flow also has the form in [Bertini, Faggionato and Gabrielli, Proposition 1.7](https://arxiv.org/pdf/1212.6908#page=5). In their reversible setting set $\mu_x=f(x)^2\pi_x$ and $r(x,y)=R_{xy}$. Their minimizing flow $\sqrt{\mu_x\mu_y R_{xy}R_{yx}}$ becomes $\pi_x R_{xy}f(x)f(y)$. It minimizes the empirical-flow rate function at fixed occupation measure. Equation (24) requires a finite-window estimate after conditioning on an arbitrary event of probability $p$. Smoothing the square root of the averaged occupancy and comparing the two orientations yield a statistical term of order $\sqrt{(1+\log(1/p))/N}$, with the factor $1/p$ confined to the dissipation term.

**Cost of distinguishing a law.** [Aznagulov, equation (3)](https://arxiv.org/pdf/2609.37205#page=1) varies a minimum gap $\tau_0$ and counts expected observations of a fully observed irreversible normal alternative against finite hidden equilibrium models of unrestricted size. The scale is $\exp(2\gamma_{\rm irr}\tau_0)\log(1/\alpha)$ at error level $\alpha$. [Equations (6)–(8)](https://arxiv.org/pdf/2609.37205#page=2) use two randomized gaps and an antisymmetric current score without an upper bound on the null's mixing time. That score has zero mean on our time-symmetric rotation target. In Section 9 the observed law has an equilibrium realization, the candidate state cap varies and the score in (28b) is invariant under reversal.

[Gladden, Theorems 1 and 2](https://hexagonmath.org/pdf/2612.03983v1#page=2) gives a binary time-symmetric law agreeing with a telegraph chain on a positive initial window yet requiring order $1/\varepsilon$ entropy production to approximate a specified longer window to path TV $\varepsilon$, also for a suitable shrinking mesh in the grid comparison. Such exact short-window agreement followed by a discrepancy cannot occur under (1). For any fixed word and list of gaps, multiplying all gaps by a common scalar gives an analytic probability as a function of that scalar. Agreement on small positive scalars extends to every scalar, determining the path law. This is why a finite symmetric representation matters when comparing the two approximation problems.

**Exact sampling with hidden states.** [Bauer, Seifert and van der Meer, equations (7)–(8)](https://arxiv.org/pdf/2412.15642#page=3) start from the measured conditional transition probabilities between all physical states, the entries of $e^{\Delta t L_0}$ in a column convention. Appendix C starts from colour probabilities with the number and transitions of the underlying states unspecified. It bounds a discrepancy of continuous records without recovering a generator. The response argument (C4) is a version of the classical bound comparing peak gain and frequency response. [Boyd and Doyle](https://stanford.edu/~boyd/papers/pdf/peak_RMS_gain.pdf#page=1) prove the discrete-time bound with factor $2m+1$ and credit Gohberg and Doyle for the continuous-time result. Formula (C4) treats the strictly proper continuous-time case by a finite-rank trace.

[Malloy, Tang and Nowak, Sections I–II](https://arxiv.org/pdf/1209.1380#page=2) compare adaptive and predetermined sample counts when seeking one atypical population. They optimize the expected sample count with independent observations within each population conditional on its type. Appendix A uses independent stationary starts of a common hidden process, within-run dependence and separate hard caps on time and starts. The decision concerns the law of the common process.

[Continue to Appendices A–D](PROOF-3.md)
