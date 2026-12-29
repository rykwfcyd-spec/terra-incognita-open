# Appendices E–G

[Sections 1–8](PROOF.md) · [Sections 9–13](PROOF-2.md) · [Appendices A–D](PROOF-3.md) · **Appendices E–G** · [Appendix H](PROOF-5.md) · [Appendix I](PROOF-6.md) · [Appendices J–K](PROOF-7.md) · [Appendices L–O](PROOF-8.md)

## Appendix E. Exact samples of an arbitrary finite equilibrium chain

We extend the state-count conclusion to every nonconstant reading of a finite irreducible equilibrium chain. We also determine when short visits through a third colour attain the larger coefficient in (B9). The extension needs two facts. One can give a generator positive rates between all pairs without spoiling exact samples. One can then specify both ends of a short visit.

### E.1. Statements

**Theorem G (finite equilibrium target).** Let $B$ be any finite irreducible reversible generator with stationary probability $\pi$. Give its states deterministic colours with at least two colours used. Let $v_0$ be the mean observed switch rate and $A_0$ the total mean jump rate. For every fixed $\Delta>0$ and all small $s>0$, there are finite stationary continuous-time machines with all off-diagonal rates positive and entropy production at most $s$, matching **every sampled word** at unit spacing, such that

$$
 m=O((\log(1/s))^2),\qquad
 A\to A_0+\Delta,\qquad v\to v_0+\Delta,\qquad
 D_{\rm path}\to 1-e^{-U\Delta/2}.
 \qquad\text{(E1)}
$$

The same sequence works for every fixed $U>0$. It even matches the sampled law of the original physical states under a refinement of the colour map, with vanishing conditional entropy of the new state given the original state. Thus (B9) is attained on two colours with exact grid agreement. For any number of colours, keeping any fixed path TV gap in $(0,1)$ requires and suffices to use order $(\log(1/s))^2$ states under exact sampling and $\sigma\le s$, with no prescribed activity cap. Indeed choose $\Delta$ with strict slack for sufficiency and apply Theorem E for necessity. The finite equilibrium target satisfies (1) with the usual stationary inner product.

For the next formulation let the states of $B$ themselves be the $d$ colours. Regard $\pi$ as a row, put $P=\mathrm{diag}\pi$ and $f_{ij}=\pi_i B_{ij}$ for $i\ne j$. Choose

$$
 C=\sum_l a_l w_l w_l^{\mathsf T},\qquad
 a_l>0,\quad w_l\ge0,\quad \mathbf1^{\mathsf T}w_l=1,\quad
 (w_l)_{h_l}=0\text{ for some }h_l,\qquad
 C_{ij}\le f_{ij}\quad(i\ne j).
 \qquad\text{(E2)}
$$

The sum is finite, possibly empty. Define $`a_*=\mathbf1^{\mathsf T}C\mathbf1`$, $`\Delta(C)=a_*+\mathrm{tr}C`$, $G=B-P^{-1}C$. The matrix $G$ is a generator with killing. Its off-diagonals are nonnegative, its row sums nonpositive.

**Theorem H (intermediate colours).** Under the same state and entropy production bounds and exact sampling as in Theorem G, one can obtain

$$
 v-v_0\to\Delta(C),\qquad
 D_{\rm path}\to 1-\pi e^{UG}\mathbf1 .
 \qquad\text{(E3)}
$$

In particular for the chain jumping uniformly to the other $d-1$ colours at total rate $v_0$, every $\Delta\ge0$ attains (B9). For a general $B$ equation (E3) is an attainable family. Section E.6 below establishes optimality after an independent exponential stopping time.

### E.2. Filling missing edges with bounded rates

We first give an operation on any finite irreducible generator with bidirectional support. Stationarity is assumed, detailed balance is unnecessary. For each small $x>0$, it yields a refinement with positive rates on **all** distinct pairs, bounded size and maximum rate independent of $x$, and unchanged sampled words at all lengths. The added mass, changes of ordinary rates, mean activity and entropy production, and additional conditional entropy can be made $O(x^D)$ for any fixed $D>0$. All positive masses and rates are at least $x^C$ for some fixed $C$. By an ordinary rate we mean the rate between the retained representatives of two original sites. The reference measure for functions is always the current stationary distribution.

Take a centre $h$ with two distinct neighbours $i,j$ which are not neighbours of one another. For current dimension $n$ and site indicators $c_i$, set $\phi=c_i/\pi_i-c_j/\pi_j$. For a large $\ell$ set $z=-\ell\pm2\pi i k$ for $1\le k\le n$, where $i$ in this complex expression is the imaginary unit. With $p(z)=\det(zI-B)$ use the column and row

$$
 X_z=\frac{p(z)^2}{\prod_{\zeta\ne z}(z-\zeta)}(zI-B)^{-1}\phi,
 \qquad Y_z=\phi^*(zI-B)^{-1}.
$$

Take $\ell>2\max_i(-B_{ii})$ to avoid poles. On each real two-plane let $H$ multiply by the corresponding upper-half-plane $z$, let $Y$ return the real and imaginary parts of $Y_z v$, and let $X$ sum $2\mathrm{Re}(X_z u_z)$ for complex inputs $u_z$ on those planes. Then

$$
 XY=0,\qquad X H Y=\phi\phi^*,\qquad X e^{kH}Y=0\quad(k=0,1,\ldots).
 \qquad\text{(E4)}
$$

Indeed pair conjugate terms and apply Lagrange interpolation to
$`\mathrm{adj}(zI-B)\phi\phi^*\mathrm{adj}(zI-B)`$
and to $`z`$ times this polynomial. The coefficients in degree $`2n-1`$ are respectively zero and $`\phi\phi^*`$. Also $e^{kH}=e^{-k\ell}I$. The rows and columns satisfy $Y1=X^*1=0$. By cancelling the resolvents, $XH-BX$ has output supported on $i,j$ and $YB-HY$ uses input only there.

Take a direct sum over all missing unordered pairs in the neighbourhood of $h$, of total real dimension $q$. If $q=0$ there is nothing to do. For each coordinate add a pair of sites of mass $\mu/2$ each in the class $h$, leaving mass $\pi_h-q\mu$ at its representative. Use the pair differences with values $\pm1/\sqrt\mu$ for the $q$ coordinates. For the remaining mean-zero functions constant within each pair use D.4's auxiliary basis, with $P'=\pi_h$, each group of mass $\mu$, and no return site. On this latter space act by

$$
 H_m=-(\ell/2)I+\frac{\ell}{8q}(\mathbf1\mathbf1^*-qI).
$$

Extend $X,Y$ by zero on this space, multiply both by $\eta>0$, and let $\mathcal H=H\oplus H_m$. Use the shears (D5) with this $B,\mathcal H,X,Y$. The proof in D.3 applies, since all added coordinates have letter $h$ and (E4) holds. The four blocks are

$$
 B-X\mathcal H Y,\quad X\mathcal H-BX,\quad
 YB-\mathcal H Y-YX\mathcal H Y,\quad
 \mathcal H+Y(X\mathcal H-BX).
 \qquad\text{(E5)}
$$

The first block subtracts $\eta^2\sum\phi\phi^*$ from $B$, adding exactly $\eta^2$ of flow in each direction on each chosen pair. By the support properties, the two cross blocks touch only old neighbours of $h$ outside its class. Thus no other old missing edge receives a perturbation.

To verify positivity take $\ell\ge10\max_i(-B_{ii})$ and $\ell\ge1000q(1+2\pi n)$. Start with $\eta=0$ and use densities relative to the destination mass. Between the representative and a pair, the mean coordinates add $\ell/(2\pi_h)+O(\mu)$ to $B_{hh}/\pi_h$, by the row and column sums of $H_m$. For the two sites of one pair, the coefficient of $1/\mu$ is $\ell+(H_m)_{ii}\ge3\ell/8$. Between distinct pairs it is at least $\ell/(8q)-2\pi n>0$. The remaining terms are bounded as $\mu\downarrow0$ for the current matrix. Each negative diagonal density is multiplied by its site mass to get an exit rate, so all exits stay bounded. Take $\mu$ small, then take $\eta$ small enough to retain the signs and increase no exit by more than one. The new edges outside $h$ are positive by (E5).

Order the original vertices so each after the first has an earlier neighbour. Process each representative as centre once. The union of processed sites, their copies and their neighbours forms a clique after each step. The next centre belongs to that clique, all its neighbours become mutually adjacent, and its copies share that neighbourhood and are adjacent to each other. At termination all sites are adjacent. Each refinement preserves the sampled words of its predecessor.

Here are details of uniformity in $x$. The number of operations and each intermediate dimension have fixed upper bounds. The centres used for splitting have mass bounded below, since each is an unsplit original vertex. The successive $\ell$ can be chosen independent of $x$ by the exit bound. If old masses and positive rates are at least $x^{C_1}$, resolvents are uniformly bounded in the maximum norm by the series in $B/z$. All coefficients including ratios of site masses are bounded by a fixed power of $1/x$. First take $\mu=x^{C_2}$ with $C_2$ sufficiently large, then $\eta=x^{C_3}$ with $C_3$ sufficiently large. This preserves at least half of every previous positive margin, makes changes of representative rates and flows involving new sites as small a power of $x$ as needed, and retains a power lower bound on new positive rates. The latter follows from the displayed strict bounds within the class, the old rates times the new mass fractions across its boundary, and the explicit new flows $\eta^2$. Flow ratios have logs of size $O(\log(1/x))$. Changed old positive flows can be kept within a factor two, so the change of entropy production is controlled by the flow changes times a fixed power of $1/x$. New flows and new masses cost at most their total times $O(\log(1/x))$ in entropy production and entropy respectively. Taking the powers successively with slack proves the claimed bounds.

### E.3. Inserting one brief visit

Start with a full positive generator $B$, possibly nonreversible. Use one term $a w w^{\mathsf T}$ of (E2) with $w_h=0$. Extend $w$ by zero on all earlier auxiliary and return sites. Assume that each outside flow $\pi_i B_{ij}$ for distinct $i,j\ne h$ exceeds $a w_i w_j$. We split $h$ into a representative $b$, a brief visit site $0$ and auxiliaries. Put

```math
 p=\pi_h,\qquad
 \phi=\sum_j w_j c_j/\pi_j-c_h/p,\qquad N=\|\phi\|^2>1/p .
```

Use one copy of $H,x,y$ from D.3, including the factor $\sqrt{a/R}$. Set $`X=-\phi x^*`$ and $`Y=y\phi^*`$ in (D5). Use D.4 with $P=p$, $\tau_*=1-R^{-1/3}$, $\kappa=1/100$, and $\epsilon>0$ sufficiently small. The lower speed cutoff $S_0$ will be taken large after fixing $\epsilon$, and $R$ large last. By (D3) the sampled laws and stationarity are preserved as before.

Write $b_{ij}=B_{ij}/\pi_j$ for the old density and $q_{uv}$ for the new one. Locally put $L=-H^*x$, $Z=-Hy$, $a_R=-x^*Hy=a+O(1/R)$, $g=\langle\phi,B\phi\rangle$. For distinct outside sites the flow change is exactly $-a_R w_i w_j$ by (E5). For an inside site $u$ and outside $k$, the same block product gives

$$
 \begin{aligned}
 q_{uk}&=(1-y(u))b_{hk}+y(u)\sum_j w_j b_{jk}
       +\frac{w_k}{\pi_k}\big(a_R/p+Z(u)-a_R N y(u)\big),\\
 q_{ku}&=(1-x(u))b_{kh}+x(u)\sum_j w_j b_{kj}
       +\frac{w_k}{\pi_k}\big(a_R/p+L(u)\big).
 \end{aligned}
 \qquad\text{(E6)}
$$

For two inside sites,

$$
 \begin{aligned}
 q_{uv}={}&H(u,v)+b_{hh}-a_R/p^2
 +y(u)\big(\sum_j w_j b_{jh}-b_{hh}\big)
 +x(v)\big(\sum_j w_j b_{hj}-b_{hh}\big)+g y(u)x(v)\\
 &-Z(u)/p-L(v)/p+y(u)\big(a_R N/p+N L(v)\big).
 \end{aligned}
 \qquad\text{(E7)}
$$

The direction of the two sums in each formula matters when $B$ is not reversible.

**Signs.** For $l\ne0$ write $u_l,v_l,A_l,D_l$ for the coordinates of $y,x,Z,L$ divided by $\sqrt{\mu_l}$ at an auxiliary site and set these four numbers to zero at $b$. In a block $u_l=v_l=\kappa$ and $(4/5)\kappa R_l\le A_l,D_l\le\kappa R_l$. At the terminal site the four numbers are $\epsilon/S,-\epsilon/S,\epsilon,-\epsilon$. The common terms of the basis in D.4, bounded by (D4), give uniformly

$$
 \begin{aligned}
 y(l)&=u_l+O(1/R),& x(l)&=v_l+O(1/R),\\
 Z(l)&=-a/p+A_l+O(R^{-1/3}),&
 L(l)&=-a/p+D_l+O(R^{-1/3}).
 \end{aligned}
 \qquad\text{(E8)}
$$

Indeed the coordinate at zero contributes $`-a/(\tau_*\sqrt{p(p-\mu_0)})`$ to the second line. All auxiliary common terms are bounded by a constant times $`\sum_{\rm aux}\mu_l(1+R_l)=O(1/R)`$. At zero $`x(0)=y(0)=t=\tau_*\sqrt{(p-\mu_0)/p}`$ and $Z(0)=L(0)=Rt$.

If $w_k=0$, both sums in (E6) contain only positive densities. At zero and in the blocks the mixtures are convex for large $R$, at $b$ the densities converge to their old values, and at the terminal site the signed perturbation is as small as needed by the choice of $\epsilon$. If $w_k>0$, at $b$ the $a_R/p$ term cancels the leading common contribution in (E8). Terminal perturbations again cost $O(\epsilon)$ in the limit. In the blocks choose $S_0$ large enough that the positive terms from $A_l,D_l$ dominate the bounded terms, including possible old diagonal contributions. At zero the densities in both directions are $Rt w_k/\pi_k+O(1)$.

For distinct $u,v\ne0$ inside the class, D.5's calculation now gives
$H(u,v)\ge 7(R_u+R_v)/(20p)-O(1)$.
In fact the common basis coefficients approach $1/p$ at $b$ and $1/(2p)$ at auxiliary sites. The negative parts contributed by $-Z(u)/p-L(v)/p$ cost at most $\kappa(R_u+R_v)/p+O(1)$. The term in $N y(u)L(v)$ obtained by multiplying the local amplitudes of $y$ and $L$ is nonnegative except possibly at the terminal destination, where $D_v=-\epsilon$. Its $O(1/R)$ coefficient error can be absorbed in an arbitrarily small multiple of $R_v/p$. The terms that remain bounded in the limit are bounded independently of $S_0$, by (E7)–(E8). Hence a large enough $S_0$ gives positive signs. For $l\ne0$, $H(0,l)=H(l,0)=R/p$ and

$$
 \begin{aligned}
 q_{0l}&=(1-t)R/p+(Nt-1/p)D_l+O(1),\\
 q_{l0}&=(1-t)R/p+N u_l Rt-A_l/p+O(1).
 \end{aligned}
$$

Here $Nt-1/p\to N-1/p>0$, $D_l\ge-\epsilon$, $A_l\le u_l R$ and $(1-t)R\ge R^{2/3}$. This completes the sign check.

**Flows.** The stationary flows between $k$ and $0$ are $a w_k+O(R^{-1/3})$ in each direction, with difference $O(1/R)$ by (E6). The rate from $0$ to $k$ is $Rw_k+O(R^{2/3})$. By (E7) the exits at auxiliary sites are at most $C(1+R_l)$, so all flow touching them is $O(1/R)$ by (D4). The two flows between $b$ and $0$ are $O(R^{-1/3})$. Thus with probability tending to one a visit from a site with $w_k>0$ returns promptly to a site drawn with law tending to $w$. Rates between $b$ and old outside sites change by $O(R^{-1/3})$. The only other changes of order one on ordinary edges are the stated symmetric subtractions. The small masses cost $O((\log R)/R)$ in extra entropy. New edges of small flow cost $O(R^{-1/3}\log R)$ in entropy production, since every positive rate and mass has an inverse bounded by a power of $R$. The large visit flows cost $O(R^{-1}\log R)$ by pairing the two orientations. We account for the changed old flows separately below.

**Uniform choices for repetition.** Put $z\downarrow0$. Suppose the current size, rates, reciprocal positive rates and reciprocal masses are bounded by $z^{-C}$, as are $a,1/a$, the reciprocals of positive $w_i$ and the reciprocals of the flow margins. In this application $w$ is fixed. One may achieve errors below any fixed $z^D$ in the preceding estimates, using relative-to-$`R`$ error for the return rates. To see this, choose $\epsilon=z^{C_1}$ for the terminal perturbations, then $S_0=z^{-C_2}$ to dominate the bounded terms in the signs. Finally take $R=z^{-C_3}$ with the exponents successively large enough. The constants multiplying $R^{-1}$ or $R^{-1/3}$ in (E8) are bounded by fixed powers of the earlier scales, independently of $C_3$. In particular the block sums in (D4) have uniform upper bounds for increasing $S_0$, and the terminal term in $\sum_{\rm aux}\mu_l(1+R_l)$ is at most $C a(1+S_0)^3/(R\epsilon^2)$. Terms with a speed factor in the sign estimates are compared with that speed. At $0$ the bounded remainders are covered by the $R^{2/3}$ margin. Thus all selected margins can be retained with fixed slack. The new masses and positive rates again have power lower bounds by (D2), the site masses and the sign estimates. Their upper bounds are powers as well, and there are only $O((\log(1/z))^2)$ new sites. This argument permits any fixed number of successive operations. On old edges with no prescribed subtraction one can also make the total entropy production change smaller than $z^D$, by the same derivative bound on positive flows as in E.2.

### E.4. Combining the visits

For Theorem H first apply E.2 with $x=s$ and changes $O(s^4)$. On the retained original sites implement each term in (E2) using amplitude $(1-s)a_l$, with $z=s$ in E.3. The receiver is the current representative of $h_l$. On every original edge of positive flow the remaining ordinary flow after the prescribed subtractions is at least $s f_{ij}$ before errors. Both directions therefore retain at least $s f_{ij}/2$ after errors of total size $O(s^4)$. If originally $f_{ij}=0$, every product $(w_l)_i(w_l)_j$ vanishes and there is no subtraction. All extra sites from earlier operations have weight zero in every later $w_l$. For the positive margins on those edges use the power bounds from E.2 and E.3. At every stage take the new errors sufficiently small to maintain those bounds.

The subtractions are symmetric. On each originally positive ordinary edge the flow difference of the two orientations is $O(s^4)$ throughout, so its entropy production is $o(s)$ by the margin just proved. The remaining changes and costs may each be kept $O(s^2)$ by E.2 and E.3, including the costs of the large return flows. There are a fixed number of splittings. Thus total entropy production is at most $s$ for small enough $s$, with the stated order of state count and vanishing extra conditional entropy. For $C=0$ one can simply use the original generator, or use E.2 if strictly positive rates are desired.

The total direct flow removed between distinct ordinary sites tends to $`a_*-\mathrm{tr} C`$. The visits contribute $`2a_*+o(1)`$ switches per time, since $h_l$ differs from every site in the support of $w_l$. Other auxiliary flow is $o(1)$. This proves the first limit in (E3).

Before any brief visit, the remaining ordinary rates tend to $B_{ij}-C_{ij}/\pi_i$ for $i\ne j$. The visit rate at $i$ tends to $\sum_j C_{ij}/\pi_i$. This yields the killed generator $G$, including diagonal $B_{ii}-C_{ii}/\pi_i$. On any fixed interval the submeasure of ordinary paths with no visit converges in TV to that killed path measure. This follows by coupling the finitely many convergent rates including killing. The chance of starting on other sites or of using an unintended auxiliary edge is $o(1)$ by stationarity. The limiting killed law is dominated by the target path law, since both the off-diagonal factors and the holding exponentials are bounded by the corresponding target factors. This gives common mass at least $\pi e^{UG}\mathbf1-o(1)$.

Conversely, except with probability $o(1)$ a first brief visit produces two switches a vanishing time apart within the interval. Take separation at most the inverse square root of the smallest first speed among the finitely many insertions. The probability of a first visit within this distance of the end tends to zero by its bounded initiation rate on the ordinary sites. Later refinements preserve earlier visit rates up to vanishing error, and the return destination lies in the prescribed support with probability tending to one. A fixed finite target has vanishing probability of such a close pair. This proves (E3).

For Theorem G take one term per physical site $i$, with $w=c_i$, weight $\pi_i\Delta/2$ and receiver of a **different observed colour**. These are pure returns. There is no subtraction from an ordinary off-diagonal. The total added activity and observed switch rate both tend to $\Delta$, irrespective of which ordinary jumps are visible. The killed law on physical paths is now $e^{-U\Delta/2}$ times the target, so the same domination and close-pair argument works after applying the colour map. The sampled identities before applying that map were retained throughout. This proves (E1). $\square$

### E.5. The switch budget when all other colours are equally likely

For $d\ge3$ take $\pi_i=1/d$ and $B_{ij}=v_0/(d-1)$ for $j\ne i$. At each $h$ use the uniform $w$ on all colours except $h$ with weight $a_1/d$. Add a pure return of weight $a_2/d$ at each starting colour. Omit zero weights. Set

```math
 a_1=\min\{(d-1)\Delta/d,\ v_0(d-1)/(d-2)\},\qquad
 a_2=\frac{\Delta-a_1 d/(d-1)}{2}.
 \qquad\text{(E9)}
```

The first collection contributes $a_1 d/(d-1)$ extra switches and uses $a_1(d-2)/(d-1)$ of total direct flow, equally on all distinct ordered pairs. The second adds $2a_2$ switches, using no direct flow. Thus (E2) holds, $\Delta(C)=\Delta$, and

```math
 G\mathbf1=-(a_1+a_2)\mathbf1,\qquad
 a_1+a_2=\min\{(d-1)\Delta/d,(v_0+\Delta)/2\}.
```

This gives equality in (B9) even under exact sampling, for every $U$. At $\Delta=dv_0/(d-2)$ the direct transitions are exhausted in the limit. Beyond that point the extra allowance buys pure returns. For two colours only pure returns are possible in (E2), and Theorem G already gives equality. $\square$

### E.6. An independently stopped record

For a general chain on its colours in Theorem H, let the observer also record an independent exponential stopping time of rate $\lambda>0$, and the full path up to it. Use sequences of finite continuous-time machines with vanishing entropy production and vanishing TV error for three consecutive unit-spaced readings, and $\limsup v\le v_0+\Delta$. Three readings are sufficient for Section 2 because the target states are the colours. Write $\mathcal C_\Delta$ for (E2) subject to $\Delta(C)\le\Delta$.

**Theorem I (optimal stopped discrepancy).** The largest possible upper limit of stopped-record TV is

```math
 1-\min_{C\in\mathcal C_\Delta}
        \lambda\,\pi(\lambda I-B+P^{-1}C)^{-1}\mathbf1 .
 \qquad\text{(E10)}
```

It is the same under exact agreement of sampled words of every length. This is a finite-dimensional convex minimization. Indeed any conic combination in (E2) reduces to at most $d(d+1)/2$ terms by linear dependence and elimination of coefficients up to the first zero. The total coefficient is at most $\Delta$, and the possible $w$ form a compact set. Thus the feasible set is compact. The inverse quadratic form is convex by the variational identity used below. We retain the actual cone in (E2), including the zero-coordinate condition.

*Proof.* Stopped-record TV is $`\int_0^\infty \lambda e^{-\lambda t}D_{\rm path}(t)\,dt`$ since the duration is observed and has a common density, and the conditional path laws have the joint densities of switches including no-switch atoms. Passing to equilibrium companions changes this integral by $o(1)$ by bounded convergence, preserving $v$. Write $Q_n,\mu_n$ for these companions and $P_n$ for their diagonal matrices of colour probabilities.

Fix $0< h<1/\lambda$. Superpose the stopping clock with an independent Poisson clock of rate $1/h-\lambda$. The pieces have independent exponential lengths of mean $h$, with independent geometric count on the positive integers of parameter $\alpha=\lambda h$. Let $T_h=(I-hQ_n)^{-1}$ be the full transition over a piece and $K_h$ the transition keeping at most one switch in that piece. These are self-adjoint contractions by reversibility, positivity of the entries and row sums at most one. The probability of at most one switch in every piece equals

$$
 S_{n,h}=\langle1,\alpha K_h(I-(1-\alpha)K_h)^{-1}1\rangle_{\mu_n}.
$$

For each fixed duration the argument of (B10) gives common mass at least the candidate mass in $G_\rho$ up to a term tending to zero. Integrate the positive part of this deficiency by bounded convergence. On the event used for $S_{n,h}$ a close pair requires a switch within $\rho$ of a piece boundary. Endpoints can be included at the same cost. By stationarity, independence of the clocks and the finite expected number of pieces this costs $O_h(v\rho)$. Letting $\rho\downarrow0$, the upper limit of stopped TV is at most $1-\liminf_n S_{n,h}$.

Use the superscript $c$ for orthogonal compression to functions of the colour, with inner product given by $P_n$. These masses tend to $P$ and are positive for large $n$. For positive definite $M$,

```math
 \langle f,M^{-1}f\rangle
 =\sup_g\{2\langle f,g\rangle-\langle g,Mg\rangle\}.
```

Restrict $g$ to functions of the colour and use the identity for $K_h(I-(1-\alpha)K_h)^{-1}$ obtained by subtracting $I$ from the inverse. This gives

$$
 S_{n,h}\ \ge\ \frac{\alpha}{1-\alpha}
 \big(\langle1,(I-(1-\alpha)K_h^c)^{-1}1\rangle_{P_n}-1\big).
 \qquad\text{(E11)}
$$

For fixed $h$, $T_h^c\to(I-hB)^{-1}$ by the off-grid result and integration. Write
$P_n(T_h^c-K_h^c)/h=C_2+C_3$,
where $C_2$ counts joint endpoint probabilities divided by $h$ for exactly two switches and $C_3$ for at least three. Each is symmetric and entrywise nonnegative. Put

$$
 C'=C_2+\mathrm{diag}(C_3\mathbf1).
$$

The difference $C'-(C_2+C_3)$ is a graph Laplacian, hence positive semidefinite. Replacing $K_h^c$ in (E11) by $T_h^c-hP_n^{-1}C'$ decreases the right side by the inverse variational formula. This argument uses the order of inverses and makes no assumption about operator monotonicity of exponentials.

The matrix $C_2$ lies in the cone in (E2). In the Gram representation in B.10 for middle colour $j$ use

```math
 (h^{-1}I-L_j)^{-1}
 =\int_0^\infty e^{-t/h} e^{t L_j/2} e^{t L_j/2}\,dt .
```

Each half is entrywise nonnegative. Expanding in hidden sites and integrating gives outer products of nonnegative vectors with zero $j$ coordinate. Normalize each nonzero vector by its sum. The finite representation follows by compactness at bounded coefficient sum. The diagonal part of $C'$ uses point masses. For a single piece with switch count $N$, $N-\mathbf1_{\ne}=1+\mathbf1_{=}$ on two switches and is at least two on three or more. Therefore

$$
 \Delta(C')\le v-\Pr(\ne)/h,\qquad
 C'_{ij}\le (P_n T_h^c)_{ij}/h\quad(i\ne j).
$$

For fixed $h$ take a subsequence at the lower limit of $S_{n,h}$ along which $C'$ converges. Then send $h\downarrow0$ along a further sequence with a limit $C$. The coefficient sums stay bounded. Since $(I-hB)^{-1}=I+hB+O(h^2)$, the displayed inequalities give $C\in\mathcal C_\Delta$. In this order of limits the matrix inverted in (E11) after the replacement has the form $h(\lambda I-B+P^{-1}C+o(1))$. The limiting bracket is positive definite in the $P$ inner product. Substitution gives the upper bound in (E10). Conversely take a minimizer and use Theorem H, then integrate (E3) by bounded convergence. This gives (E10), since the Laplace integral of $e^{tG}$ is the resolvent. For $d=2$ take $C=(\Delta/2)P$ and integrate (B9) to see that the optimal value is $\Delta/(2\lambda+\Delta)$. $\square$

### E.7. Finite calculations

**Filling one missing pair.** Use the three-site path with adjacent rate one, viewed from its uniform stationary law. The missing pair consists of the endpoints. Use spacing $\pi$ as in D.7, so the three rotation frequencies are $2,4,6$. Set $q=6$, $\ell=2^{16}$, $\eta=2^{-96}$, $p=1/3$, $t=1/1024$. Write

$$
 u=(1-qt^2/p)/(1+qt^2/p),\qquad
 \sqrt{\mu}=2t/(1+qt^2/p).
$$

Then $p u^2=p-q\mu$, giving rational values for every basis function. The large dyadic decay exceeds the required bound with these frequencies. The small dyadic weights allow explicit sign checks even for the new edge. Here $p(z)=z(z+1)(z+3)$ denotes the characteristic polynomial of the path, and $\phi=(3,0,-3)^{\mathsf T}$ has eigenvalue $-1$. Thus at $z=-\ell+i k$ the two resolvents on $\phi,\phi^*$ act by $1/(z+1)$. In the denominator of $X_z$ the product of differences is $i\prod_{l\ne k}(k-l)$ over the six signed frequencies. The routine **fill_edges** uses these identities and (E5) to compute the complete 15-state generator. It checks the inverse basis, stationarity, all row sums, the 210 positive directed rates, and the two new endpoint flows $\eta^2=2^{-192}$. On the difference coordinates $e^{k\pi H}=e^{-k\pi\ell}I$ for integer $k$, so the zero product $XY$ checked in the script suffices for the cancellation. The centre's mean coordinates have zero coupling to $X,Y$.

**Uniform chain.** Take $d=3$, $v_0=1$, $\lambda=1$. The transition between the two regimes in (E9) occurs at $\Delta=3$. The routine **intermediate_colours** uses zero, one value below the transition, the transition and one above it, $\Delta=0,1,3,5$. It sums the matrices in (E2) explicitly, checks all directed flow constraints, and verifies $(I-G)^{-1}\mathbf1=\mathbf1/(1+a_1+a_2)$ by multiplication. Equation (E10) gives stopped TV limits $0,2/5,2/3,3/4$ respectively. Optimality here also follows directly by integrating (B9), with equality from E.5.

## Appendix F. A discrete clock finer than the observations

Return to Section 10 and the $p=2$ readings. These are 52 or 104 letters, or 72 with no fixed centre. Write $K$ for the candidate transition, $k$ for the number of steps between readings, $t$ for the observation gap, and $h=t/k$ for the step duration. We require every word of the projected $K^k$ chain to match the target at spacing $t$. The hidden one-step flow relative entropy is at most $hs$. We retain the same $K$ and the same deterministic labels at every step. Fix $0< t\le T_0$ with $h+\sqrt s\to0$. Put

$$
 \eta=\sqrt s,\qquad
 N_0=\mathcal A_\alpha(h^2+\eta),\qquad
 N_1=\mathcal A_\alpha(h^2+\sqrt{ht\eta}+\eta).
 \qquad\text{(F1)}
$$

**Proposition J (general lower bounds).** Every finite or countable candidate satisfies

$$
 \pi(S^c)\ge B_c/12-C(N_1^{-1/2}+|S|/N_1),\qquad
 H(\pi)\ge (B_c/12)\log N_1-C .
 \qquad\text{(F2)}
$$

Thus a finite candidate has at least $cN_1$ states. By using the one-step constructions of Section 10 at spacing $h$ and discarding intermediate readings, there is a candidate with $O(N_0)$ states and entropy at most $(B_c/12)\log N_0+C$. In particular these orders match for $\eta=O(h^3/t)$ or $ht=O(\eta)$. If $k$ stays bounded they match throughout. We first give two cases in which spectral information removes the middle term without any restriction on $k$.

### F.1. Exact recovery from the sampled transition

If $K$ is finite and normal in the stationary inner product, $K^\dagger K=KK^\dagger$, there is a reversible transition at spacing $2h$ on the very same states and weights giving the exact target words at that spacing. This yields the stronger lower bounds (F2) with $\mathcal A_\alpha(h^2)$, irrespective of the dissipation allowed. They match the reversible construction at spacing $h$.

To see this, put $L=K^k$. Replacing each transition in a sampled word by any real polynomial in $L$ preserves equality if one uses the corresponding polynomial in $B(t)$ on the target. Expand into monomials and sum out unspecified positions. A power zero simply multiplies simultaneous letter projections. In particular the minimal polynomial of $L$ annihilates $B(t)$, by inserting it between arbitrary words and using the two spanning word spaces on the target. Thus all eigenvalues of $B(t)$ occur in $L$. Interpolate a real polynomial with values $|z|^{2/k}$ at the distinct eigenvalues $z$ of $L$, possible by conjugate symmetry. Normality gives $K^\dagger K$ upon application to $L$ and $B(2h)$ upon application to $B(t)$. The former transition is nonnegative, stochastic and self-adjoint. Theorem 6 applies. In particular the minimum order among finite normal transitions is $\mathcal A_\alpha(h^2)$.

For a finite transition $K$, normality can be relaxed if we retain a dependence on the dissipation budget. Suppose a fixed positive integer $l$ has the following property. Nonzero eigenvalues of $K$ with the same $`k`$th power have the same $`l`$th power, and all Jordan blocks at zero have size at most $l$. Then (F2) holds with $N_0$. Indeed $K^{2l}$ is a real polynomial in $L$. The same polynomial argument with the two spanning spaces places the spectrum of $B(t)$ in that of $L$ independently of normality. At $z=\lambda^k\ne0$ interpolate the germ
$\lambda^{2l}(1+(w-z)/z)^{2l/k}$
through one less than the largest Jordan order involved. All branches give the same germ by assumption, the data respect conjugation, and at zero impose divisibility by $w^l$. The interpolation exists by relatively prime powers of distinct linear factors. On a positive sampled eigenvalue the corresponding $\lambda^l$ is real by comparison with the conjugate root, so the value is $|\lambda|^{2l}$. The target transition is therefore $B(2lh)$. The entropy production bound for this new transition follows by retaining the endpoints of a stationary $2l$-step path. Apply Theorem 6 and absorb fixed factors in (13).

At sufficiently small $t$ the latter lower orders are attained within that restricted class. The reversible construction (32) is positive definite on its invariant subspace and the orthogonal complement, so positive eigenvalues have no distinct coincident $`k`$th powers. In the driven regime the Section 8 generators have uniformly bounded exits, hence uniformly bounded imaginary parts of eigenvalues by the row disk bound. Exponentiation at small enough $t$ identifies no distinct generator eigenvalues. Sampling those generators at $h$ therefore satisfies the condition with $l=1$.

### F.2. Interpolation with a letter projection

We need a uniform estimate for the case of arbitrary internal steps. Let $W$ be a self-adjoint substochastic operator with nonnegative entries and spectrum in $[0,1]$ on our probability space. Let $E$ multiply by a letter indicator. Assume $`\|[W^j,E]\|_{4\to2}\le K_0`$ for $0\le j\le k$, with $[A,E]=AE-EA$. For $0\le j\le k$ write

$$
 g_j(x)=\frac{1-x^j}{1-x^k},\qquad g_j(1)=j/k.
$$

Then uniformly in $j,k$,

```math
 \|g_j(W)\|_{4\to4}\le C,\qquad
 \|[g_j(W),E]\|_{4\to2}\le C K_0 .
 \qquad\text{(F3)}
```

We give details since a bound only in $L^2$ would lose the short-time factor. Put $D=W^k$, $X=W^j$, $q=j/k$ and let $p_q$ be the degree-six Taylor polynomial of $x^q$ at one. The remainder $X-p_q(D)$ has an absolutely summable expansion in products of at least seven and at most a fixed number of factors $I-W^b$, $0\le b\le k$, with the total absolute coefficient sum uniformly bounded.

For the expansion use $L(x)=-\sum_{a=1}^6(1-x)^a/a$. For $j< k$ write $2j=ek+j'$ with $e=0,1$ and $0\le j'< k$, and set $X'=W^{j'}$. Then

$$
 2(L(X)-qL(D))-(L(X')-(j'/k)L(D))=
 2L(X)-L(X^2)+L(D^e X')-eL(D)-L(X').
$$

The two defects on the right have total degree at least seven in the differences from one, since the corresponding logarithm identities hold through degree six around one. Divide by two and iterate. The bounded polynomial remaining after $b$ iterations is multiplied by $2^{-b}$. This gives the required expansion for $L(X)-qL(D)$. For the degree-six Taylor polynomial $H$ of the exponential at zero use

$$
 X-p_q(D)=X-H(L(X))+
 H(L(X))-H(qL(D))+H(qL(D))-p_q(D).
$$

The two outer defects vanish through degree six and the middle difference is a bounded polynomial multiple of the preceding log defect. All degrees and coefficient sums are uniformly bounded for $q\in[0,1]$. The case $j=k$ is immediate.

For $U=X-p_q(D)$ the scalar geometric series gives

$$
 g_j(W)=\frac{I-p_q(D)}{I-D}
       -\sum_{r\ge0}D^{\lfloor r/2\rfloor} U D^{\lceil r/2\rceil}.
$$

The initial quotient is a polynomial, with value $q$ at one, and $U$ is zero there. For a product $V_a$ of $a$ difference factors the spectral theorem and $1-x^b\le1-x^k$ give
$`\|D^r V_a\|_{2\to2}\le C_a(1+r)^{-a}`$.
The infinity norm is at most $`2^a`$, so interpolation gives $`\|D^r V_a\|_{4\to4}\le C_a(1+r)^{-a/2}`$. This proves convergence and the first bound in (F3). In a commutator with either exterior power of $D$, telescope at cost at most $r K_0$ and use the other power with all the differences. In a commutator with one difference, use the remaining differences with the powers on the left in $L^2$ and on the right in $L^4$. The $`r`$th bound in $L^4\to L^2$ is thus at most $C K_0(r(1+r)^{-7/2}+(1+r)^{-3})$, summable. The polynomial term satisfies the estimate by telescoping. This proves (F3), with the dual commutator estimate $L^2\to L^{4/3}$ as well.

### F.3. A long average and a short average

We prove (F2). If $\eta\ge h$, the proof of Sections 6–7 at the internal step, on a bounded positive observation spacing as in Section 10.1, gives lower bounds at scale $h+\eta=O(\eta)$. This works with 52 letters using their own site projections, and with the other two readings by retaining two colours. If $t^2\le\eta$, use Theorem 6 on $K^k$ by data processing, at scale $t^2+\eta=O(\eta)$. It remains to treat $\eta\le\min(h,t^2)$.

Use the full given alphabet. Put $G_{xy}=\sqrt{K_{xy}K^\dagger_{xy}}$, $W=G^2$, $S=(W-I)/(2h)$, $B=B(2h)=e^{2hQ}$ in this subsection, and $Q_h=(B-I)/(2h)$. Choose $n=k\lceil1/(2t)\rceil$, $b=2nh\in[1,1+2T_0]$. Define $J$ by (15) on the grid of gap $b$, with $W^n$ as transition and $\xi=0$. The choices are uniformly bounded as in Section 10.1. Powers of $W$ have spectrum in $[0,1]$, and

```math
 \|W^j J-JB^j\|_2\le C\eta\qquad(0\le j\le n)
 \qquad\text{(F4)}
```

by applying (15) in each eigenvector of $Q$. For $\beta=e^{2h\lambda}$, $|x^j-\beta^j|\le C|x^n-\beta^n|$ on $[0,1]$. Use the bounded derivative of $y^{j/n}$ above $\beta^n/2$ and boundedness of the values below it. For $l=n,k$ put

$$
 X_l=\frac1l\sum_{j=0}^{l-1}W^j J B^{-j},\qquad
 S X_l-X_l Q_h=(W^l J-JB^l)B^{1-l}/(2hl).
 \qquad\text{(F5)}
$$

The identity telescopes. Both $X_l$ are bounded into $L^\infty$, both differ from $J$ by $O_2(\eta)$, and $SX_n$ is bounded into $L^\infty$ with $SX_n-JQ_h=O_2(\eta)$. For $X_k$ the corresponding estimates at this stage have the extra factor $1/t$.

For maps between the two spaces write $\mathrm{diag}$ for the part respecting letters and $\mathrm{off}$ for the rest. Write $E_i$ also for the candidate letter projections when acting on the candidate space, and $c_i=E_i e$ in the target. Set $R=W^k J-JB^k$. We have

$$
 R=O_2(\eta),\qquad \mathrm{off} R=O_2(t\eta),\qquad
 R c_i=O_2(t\eta)+O_1(t\eta^2).
 \qquad\text{(F6)}
$$

The second assertion follows by (30) at gap $2t$. Its proof uses only self-adjointness of the geometric kernel, the eventwise domination by target masses, and the total mass deficit on any number of gaps. All hold for $G^{2k}$ by taking geometric means on full internal paths. The basis at spacing $b$ uses integer multiples of this gap. The target different-letter operator divided by $2t$ stays bounded for $t\le T_0$. For the third assertion use $\sum_i Rc_i=W^k1-1$ to recover the same-letter component. The deficit has mean absolute size at most $t\eta^2$ and magnitude at most one.

We may take $K_0=Ct$ in (F3). In fact put $U_j=\mathrm{off} W^j$, $f_j=U_j1$. By (F4) and the fixed target's bounded rates, $0\le f_j\le Ct+e_j$ for $j\le k$ with $`\|e_j\|_2\le C\eta`$ and $e_j\ge0$. The self-adjoint operator $U_j$ is a contraction. Thus
$`\|U_j f_j\|_2\le Ct\|f_j\|_2+\|e_j\|_2\le C(t^2+\eta)\le C't^2`$.
Weighted Cauchy–Schwarz gives $`\|U_j f\|_2^2\le\langle U_j f_j,|f|^2\rangle`$, and $|[W^j,E_i]f|\le U_j|f|$.

We claim the two improvements

$$
 \mathrm{off}(X_k-J)=O_1(t\eta),\qquad
 (X_k-J)c_i=O_1(t\eta).
 \qquad\text{(F7)}
$$

On a target eigenvector with eigenvalue $\beta$ of $B$, the map $W^jJ-J B^j$ equals $R$ followed by the multiplier $(x^j-\beta^j)/(x^k-\beta^k)$ on $W$, extended continuously. It differs from $g_j(x)$ by $O(t)$ uniformly. Indeed it is the divided difference of $y^{j/k}$ between $x^k$ and $\beta^k$ in place of $x^k$ and one. For small $t$, use uniform second derivative bounds on $[1/2,1]$ if $x^k\ge1/2$, and denominators separated from zero otherwise. For $t$ bounded below the original comparison (F4) and the same divided difference bound with cutoff $\beta^k/2$ suffice. Since $B^{-j}=I+O(t)$,

$$
 W^jJ B^{-j}-J=g_j(W) R+O_2(t\eta).
$$

Commuting letter projections past $g_j(W)$ costs $O_{4/3}(t\eta)$ by (F3) and (F6), and $g_j(W)$ has uniformly bounded $L^2$ norm. This proves the first bound of (F7). For the second, the deficit in (F6) has $L^{4/3}$ norm at most $(t\eta^2)^{3/4}\le C t\eta$, and (F3) gives boundedness of $g_j(W)$ there by duality. Average the resulting estimates.

### F.4. The rate estimate

From (F5) at $l=k$ and $B^{1-k}=I+O(t)$,

```math
 \begin{aligned}
 S X_k-JQ_h&=O_2(\eta/t),\\  \mathrm{off}(SX_k-JQ_h)&=O_2(\eta),\\  (S X_k-JQ_h)c_i&=O_2(\eta)+O_1(\eta^2),\qquad
 \|S X_k\|_\infty\le C/t.
 \end{aligned}
```

The cross-letter estimate uses (F6) on $R$ and the full $L^2$ estimate on $R(B^{1-k}-I)$. In Section 6.2's minimization take $`v=(X_k c_i)_i`$. Here $`\mathbb E|v-c|\le Ct\eta`$ by (F7), and for large enough fixed $`C_0`$,
$`\mathbb E(|Sv|-C_0)_+\le C\eta^2`$.
This follows by bounding the excess from an $O_2(\eta)$ term above a fixed threshold by its second moment times a constant, and using $L^1$ for the remaining error. In the supporting plane inequality the extra cost is at most $`\|u-v\|_\infty C\eta^2\le C't\eta`$. Thus we obtain exactly as there

$$
 0\le D\le C,\quad \mathbb E D\le Ct\eta,\qquad
 A'=S(I-DS)^{-1}=L+F
$$

with $F$ the uniformly bounded different-letter part. Use **this same $D$** for both averages.

Set $X'_l=(I-DS)X_l$, $L_h=\mathrm{diag} Q_h$, $F_h=\mathrm{off} Q_h$. For $l=k$, $X'_k-J=O_1(\eta)$ by the $C/t$ bound. For $V=\mathrm{off} X'_k$ we have $V=O_1(t\eta)$ since the off part of $S X_k$ is bounded plus $O_2(\eta)$ and $`\|D\|_2\le C\sqrt{t\eta}`$. Take the off part of $A'X'_k=SX_k$ and use the bound on $F$ to get
$FJ=JF_h-LV+O_1(\eta)$.
For the diagonal blocks take $Y=\mathrm{diag} X'_n$ from the long average. It satisfies $Y-J=O_1(\eta)$ and $LY-JL_h=O_1(\eta)$ by the diagonal part of the analogous identity.

With $a\ge1$, let $R_a=a(aI-L)^{-1}$, $R_a^0=a(aI-L_h)^{-1}$, now normalized to be contractions. The long-average equation gives $R_aJ=JR_a^0+O_1(\eta)$ uniformly in $a$ by applying $R_a/a$ to $aY-LY$. Apply $R_a$ to the short-average equation using $R_a L=a(R_a-I)$. It follows that

$$
 R_a F R_a J=J R_a^0 F_h R_a^0+O_1(\eta+a t\eta).
 \qquad\text{(F8)}
$$

On the target $L_h=-D_0+O(h)$ and $R_a^0=a(aI+D_0)^{-1}+O(h/a)$. The adjacent blocks of $F_h$ have the prefactor $1-h(d_i+d_j)$ from (31). Divide the corresponding candidate blocks in (F8) by this factor and by $a/(a+d_i)$ and $a/(a+d_j)$, all bounded away from zero. This preserves nonnegativity, symmetry and boundedness. It supplies the adjacent rates on the image of $J$ to error

$$
 O_1(h^2+h/a+\eta+a t\eta).
$$

For a paired leaf only the member at the adjacent centre matters when applying the block to the pair indicator, just as after (31). Each centre and its own waiting copy remains a singleton letter. Take $a=\max(1,\sqrt{h/(t\eta)})$ when $\eta>0$, and $a=1/h$ otherwise. If the maximum selects one then $h\le t\eta=O(\eta)$. Thus Sections 7.2–7.4 give (F2) with the scale in (F1). $\square$

## Appendix G. A construction for the 52 names at fixed spacing

The middle term in (F1) can change the exponent. This appendix gives the construction with the fewest types of sites, using the original 52 names and $t_0\le t\le T_0$ with $t_0>0$. In this range we can use a single pair of commuting matrices on the square. We do not assume that trick for the waiting copies with their different rates.

**Theorem K.** In this experiment (F2) is sharp in entropy up to $O(1)$ for every fixed irrational angle. One may leave stationary mass $1/24+o(1)$ outside a bounded number of states. For every fixed $0<\beta<1$, the minimum finite state count satisfies

$$
 c N_1\le m_{\min}\le C_\beta(N_1+h^{-\beta}).
 \qquad\text{(G1)}
$$

If $`\|n\alpha\|_{\mathbb Z}\ge c n^{-w}`$ for some finite $w$ and every integer $n\ge1$, the order is $N_1$. In particular for $\alpha=\sqrt2-1,\ t=1,\ h=1/k,\ s=h^4$,

$$
 m_{\min}\asymp h^{-1/2},\qquad
 \inf H(\pi)=\tfrac1{48}\log(1/h)+O(1).
 \qquad\text{(G2)}
$$

Requiring exact agreement at **every** internal step in this last experiment gives order $h^{-2/3}$ and entropy $\tfrac1{36}\log(1/h)+O(1)$ by Theorem 6. Both experiments charge the same per-step budget $hs$. The change of exponent is unavailable to finite normal transitions by F.1.

### G.1. Plan and algebra

Outside the range $\eta\le c_0 h$ and $\eta\ge C_0 h^3$ the upper bound in Proposition J already suffices with constants depending on $c_0,C_0$. Choose $c_0$ small and $C_0$ large. In the remaining range put

$$
 r=\sqrt{h/\eta},\qquad a=\epsilon h/r,\qquad z=1-rh.
$$

Here $r$ is a rate parameter. Its lower bound can be made large and the upper bound on $rh$ small. The small constant $\epsilon>0$ is chosen last. We seek a polygon of size $n$ with $\Delta_n$ as in Section 10.2 of order at most $a$. For a generic interpolation of the angle, (32) alone required $O(h^2)$ instead. Our construction moves a type coordinate through angle $a$ toward a sign on two other types. A coupling to a second coordinate creates positive probability on the rotated edge. A further term cancels a possibly negative transition to leaves. This term should affect one step and disappear in sampled words.

Take the space $V$ of Section 5.1 with target step $B=e^{hQ}$, embedded isometrically with its unit and letters in a finite weighted space. On its orthogonal complement use a matrix $H$. For $X:V^\perp\to V$, $Y:V\to V^\perp$ annihilating constants in the sense $X^*1=Y1=0$, form the two shears (D5) and put $K=D_1(B\oplus H)D_1^{-1}$. If

$$
 X w Y=0\quad\text{for every product of }H^k\text{ and letter projections, including the empty product},
 \qquad\text{(G3)}
$$

the quotient proof in D.3 gives all sampled words. Now $K1=K^*1=1$ and the one-step blocks are (E5), with $H$ for $\mathcal H$. We need only check entrywise signs, entropy production and the size and weights.

### G.2. Replacing a fast sampled power

Fix $0<\beta<1$. For any sufficiently small prescribed $\rho>0$, and a sufficiently large fixed lower rate $R_0\le r$, there exist bounded-dimensional real matrices $Z_p$, unit vectors $A_p,D_p$, real nonzero coefficients $b_p$ and rates $L_p\in[R_0,r]$ such that

```math
 z^{jk}=\sum_p b_p A_p^* Z_p^{jk} D_p\quad(j=0,1,\ldots),\qquad
 \|Z_p-(1-hL_p)I\|\le\rho hL_p,\qquad
 |b_p|\le C(1+L_p)^{-12}.
 \qquad\text{(G4)}
```

There are $O(1+r^\beta)$ terms and boundedly many per unit rate interval. The dimension bound can be fixed before $\rho$ is chosen.

Start with a scalar term at $R_0$ and telescope from $L$ to $L'=\min(r,L+L^{1-\beta})$. The step count follows from the increments of $L^\beta$. For even $D$ with $\beta D\ge12$ take a complex upper bidiagonal matrix with diagonal

$$
 w_0=1-hL',\qquad
 w_1,\ldots,w_D=(1-hL)\exp(\pm 2\pi i b/k),\quad 1\le b\le D/2
$$

and superdiagonal $\gamma hL$. The nodes are distinct for large $k$. The top-right entry of $f(Z)$ for a polynomial $f$ is $(\gamma hL)^D$ times the leading coefficient of its degree-at-most-$`D`$ interpolant at these nodes. This follows by reducing modulo the characteristic polynomial and counting the $D$ superdiagonal steps. If $f(w)=w^{jk}$ all nodes except $w_0$ give the same value. Multiplying the entry by
$\prod_{b=1}^D(w_0-w_b)/(\gamma hL)^D$
gives the desired difference between the two rates. The multiplier is real and bounded by $C L^{-\beta D}$ since $1/k=h/t$. Use real and imaginary parts as real coordinates and select the real endpoints. Choose $\gamma$ small, then $R_0$ large, for the norm bound. The starting scalar has coefficient one, absorbed by the fixed constant in (G4).

For an orthogonal projection $P_1$ commuting with $T$, put $P_0=I-P_1$ and $H(z)=T(P_0+zP_1)$. Then $H(Z)=(TP_0)\otimes I+(TP_1)\otimes Z$. In a word in $H(Z)^k$ and letter projections acting on the first factor, the second-factor dependence is a polynomial in $Z^k$ with exactly the coefficients obtained in the scalar case. In particular (G4) replaces **every** such word in matrix elements, using $A_p,D_p$ at its ends. No commutation of letter projections with $P_1$ is needed.

We also need to decrease one diagonal by order $h$ without changing sampled matrix elements on the original coordinates. On a plane use $F=(1-L_g h)\mathrm{Rot}(2\pi/k)$, with a large fixed $L_g$. Apply the shears of G.1 to $1\oplus F$ with $Y=\kappa(1,0)^{\mathsf T}$, $X=\kappa(0,1)$ and small $\kappa>0$. Call this three-dimensional matrix $G$. Its first diagonal is $1-\kappa^2(1-L_gh)\sin(2\pi/k)=1-b_gh$ with $0< c_g\le b_g\le C_g$ for small $h$. Its links between the first and last two coordinates are $O(\kappa(L_g+1/t_0)h)$. Its last block differs from $(1-L_g h)I$ by $O((1/t_0+\kappa^2(L_g+1/t_0))h)$. These follow from (E5). Since $F^k$ is scalar, $G^k$ preserves the line of $Y$ in the plane and sends the first unit vector $e_0$ to itself plus a vector on that line. Thus in a tensor product with $G$ the two extra coordinates for each original coordinate may be assigned together to another letter. All sampled words between first coordinates remain unchanged. This uses the invariant line and the quotient, also when the assigned letter depends on the original coordinate.

### G.3. Ordinary sites and the signed coordinates

Retain the letter masses $1/8$ per centre and $1/96$ per leaf. Each leaf is one state. Within a centre give mass $1-\sigma$ to ordinary states and $\sigma$ to auxiliary states, conditionally on that letter. In this appendix $\sigma$ denotes this small fraction only. Conditional on the ordinary states, split equally among the three types. Within type one take a regular $n$-gon of radius $2-\sqrt h$ and weight $\gamma=(2-\sqrt h)^{-2}$, and a point of weight $1-\gamma$ at zero. Split each of types two and three into two equiprobable signs.

Use the following orthonormal local functions in the conditional law on ordinary states.

- $d=(2,-1,-1)/\sqrt2$ and $e'=(0,\sqrt{3/2},-\sqrt{3/2})$ are type contrasts.
- $u$ is the sign times $\sqrt{3/2}$ on types two and three and zero elsewhere. For $u^-$ reverse its sign on type three.
- $w$ takes values $\sqrt{3(1-\gamma)/\gamma}$ on the polygon and $-\sqrt{3\gamma/(1-\gamma)}$ at the point within type one. It vanishes elsewhere.

Extend mean-zero functions by zero on auxiliary sites and multiply them by $\sqrt{8/(1-\sigma)}$ for global normalization. Letter constants use the whole letter. Embed the target $V$ by keeping constants, $e'$ and the two normalized first harmonics and replacing $d$ by
$d'=d\cos a+u\sin a$. In the complement use $U=u\cos a-d\sin a$. All these choices preserve the letter subspaces. Subscripts denote centres.

In the target coordinates each normalized $d_i$ has its own unit leaf contrast $f_i$ with

$$
 Qd_i=-3d_i+q f_i,\qquad Q f_i=q d_i-f_i,\qquad q=\sqrt7/4.
 \qquad\text{(G5)}
$$

Indeed the leaf value of $Qd_i$ is $`\sqrt8\,g\cdot d/4`$ on local leaves. Averaging $(g\cdot d)^2$ over the six permutations gives seven. Summing over signs removes the phase term and the permutation covariance is scalar on the plane of type contrasts. Thus the planes in (G5) are invariant, mutually orthogonal and orthogonal to the invariant space of functions constant on each centre and each set of its twelve leaves. In the two-dimensional matrix of $B$ on any such plane write $B_{df}=qh+O(h^2)$ and $B_{ff}=1-h+O(h^2)$.

Let $A$ be square adjacency, $M$ the permutation interchanging $0,3$ and $1,2$. It is symmetric and commutes with $A$. Choose a small fixed $\chi>0$ and $0<\psi<\pi/4$ with $r\sin\psi\cos\psi=\chi$. On the ordered lists of $U,w$ coordinates set

$$
 P_1=\begin{pmatrix}
 \cos^2\psi I&\sin\psi\cos\psi M\\
 \sin\psi\cos\psi M&\sin^2\psi I
 \end{pmatrix},\qquad
 T_0=\exp(h(-3I+A/3)),\qquad
 T=T_0/(1-rh\sin^2\psi).
$$

Here $T_0$ in a matrix expression denotes this square matrix. The projection $P_1$ commutes with $\mathrm{diag}(T,T)$. Use the matrix $H(z)$ in G.2 with that doubled $T$. Its blocks are

$$
 H_{ww}=T_0,\qquad H_{Uw}=H_{wU}=-\chi h TM,\qquad
 H_{UU}=(1-rh\cos^2\psi)T .
 \qquad\text{(G6)}
$$

With $b$ the common diagonal of $H_{UU}$, put $bI$ on $u^-$ and put the restriction of the ordinary interpolated polygon exponential from Section 10.2 on the harmonics orthogonal to constants and first harmonics. That final space can be empty. These exhaust the ordinary complement. We have $B_{ff}-b\asymp rh$ since $r$ is large and $rh$ small. Define the ordinary parts of the shears by

```math
 Y_0=v\sum_i U_i f_i^*,\qquad X_0=-Y_0^*,\qquad
 v=-\frac{B_{df}\tan a}{B_{ff}-b},\qquad |v|\asymp a/r=\epsilon\eta .
 \qquad\text{(G7)}
```

In particular $B_{df}\sin a+(B_{ff}-b)v\cos a=0$ exactly.

**Copies of the signed system.** For each term of (G4) use $H_p=H(Z_p)\otimes G$. For an original coordinate at centre $i$ keep its first component there and assign the other two components together to $M(i)$. Each real coordinate of this tensor system is a unit sign on an equiprobable pair of states of conditional group mass

$$
 \mu_p=C_* v^2 |b_p| L_p^2 .
$$

Write $\widehat U_i$ for the formal $U_i$ coordinate inside that tensor. Put

```math
 \begin{aligned}
 Y_p&=v\sqrt{|b_p|}\sum_i(\widehat U_i\otimes D_p\otimes e_0)f_i^*,\\  X_p&=v\mathrm{sign}(b_p)\sqrt{|b_p|}
            \sum_i f_i(\widehat U_i\otimes A_p\otimes e_0)^* .
 \end{aligned}
```

By (G4) and the invariant-line operation, their contributions to (G3) cancel $X_0 w Y_0$ for every word. The signed part of $X H Y$ has form $\sum D_{ij}f_i f_j^*$, with

```math
 D_{ij}=D_{ji},\qquad |D_{ij}|\le C v^2 rh\,h^{d(i,j)},
 \qquad\text{(G8)}
```

where $d(i,j)$ is square distance. Indeed each $UU$ block uses $T_{ij}$ times identical coefficients for all centre pairs and $T_{ij}=O(h^{d(i,j)})$. In those coefficients the identity portions cancel by (G4) at $j=0$. The remaining factors are $O(rh)$ in the ordinary block and $O(hL_p+h)$ in the copies, summable with weights $|b_p|$.

Add one further group per $p$ at each centre, also of mass $\mu_p$, with a bounded number of equally likely points specified in G.5. The number of groups per $p$ is bounded independently of the chosen $\rho$ in (G4). With $\mu_a=\mu_p$ for a group $a$ at level $p$, we have at each centre

$$
 \sigma=\sum_a\mu_a,\qquad
 \sum_a\mu_a(1+L_p)^j\le C v^2\quad(0\le j\le6).
 \qquad\text{(G9)}
$$

Here $p$ in a summand is the level of that group. This uses the decay in (G4) and bounded count per unit rate interval.

### G.4. Making the sign coordinates fit inside positive transitions

We describe the remaining blocks of $H$ before applying the shears. Use the basis of D.4 for group means, with ordinary group of conditional mass $\mu_0=1-\sigma$ and no visit site. Thus at a centre, in conditional normalization,

$$
 g_a(0)=-\sqrt{\mu_a/\mu_0},\qquad
 g_a(b)=\mathbf1_{a=b}/\sqrt{\mu_a}-\sqrt{\mu_a}/(1+\sqrt{\mu_0})\quad(b\ne0).
$$

Multiply by $\sqrt8$ for global normalization. Use independent group-mean blocks for different $p$. Below write $L=L_p$ and compare centre densities per conditional destination probability. Global densities on such pairs differ by the fixed factor eight.

For each pair supporting a sign coordinate let $\lambda_a=L$ for all $U$ coordinates, and $\lambda_a=c_g,L_g,L_g$ for the three components of a $w$ coordinate respectively. The additional group has scale $\lambda_a=K_0 L$ for a large constant $K_0$. We record the bounds on the sign matrix $H_p$ used below. For any prescribed small $\delta>0$,

- Each sign diagonal is positive and equals $e^{-3h}-d_a h$ where $c\lambda_a\le d_a\le C\lambda_a$.
- Distinct sign coordinates in the same letter have entries of absolute size at most $\delta h\min(\lambda_a,\lambda_b)$.
- At distance $j=1,2$, the corresponding coordinates at the two letters have absolute entries at most $(3^{-j}+\delta)h^j$. Noncorresponding coordinates have bound $\delta h^j$.

To verify this, before tensoring with $G$ the three blocks are
$T\otimes(\sin^2\psi I+\cos^2\psi Z_p)$,
$T\otimes(\cos^2\psi I+\sin^2\psi Z_p)$ and
$TM\otimes\sin\psi\cos\psi(Z_p-I)$.
The diagonal of $T$ differs from $e^{-3h}$ by $O(h\chi^2/r+h^2)$. Its off-diagonals at distance $j$ are $3^{-j}h^j+O(h^{j+1})$. In the second block the diagonal discrepancy is again $O(h\chi^2/r+h^2)$ before the additional loss of at least $c_g h$ from $G$. In the first block the loss is comparable to $Lh$. In the third block the factor of $TM$ is $O(\chi Lh/r)$. Terms changing an index within $Z_p$ cost at most $\rho Lh$ in the first block and $O(\rho h\chi^2/r)$ in the second. The rotation in the last two coordinates of $G$ costs $O((1/t_0+\kappa^2(L_g+1/t_0))h)$, small relative to $L_g h$ for large $L_g$ and small $\kappa$. Between the first and the last two coordinates the change of assigned letter by $M$ can raise the distance by at most one and the $G$ entry supplies the extra factor $O(\kappa (L_g+1/t_0)h)$. If both assignments change the square distance is preserved. The same distance rule holds for the $M$ in the third block, paid for by its factor $O(\chi Lh/r)$. For same-letter terms changing assignments there is at least one more power of $h$ than needed. These estimates give the three bounds by taking $L_g$ large, $\kappa,\chi,\rho$ sufficiently small, $R_0$ sufficiently large and then $h$ and $rh$ small. The lower diagonal constant $c$ can be fixed independently of the requested small $\delta$ by using the actual scale $c_g$ for the first $w$ component.

On all $g_a$ at level $p$ use a symmetric matrix $C$ as follows. Its same-centre block is $e^{-3h}I+hW$ where

$$
 W_{aa}=-c_2\lambda_a,\qquad W_{ab}=c_3\min(\lambda_a,\lambda_b)\quad(a\ne b).
$$

At distance $j=1,2$ take $h^j(b_j I+c_4\mathbf1\mathbf1^*)$ with $b_1=1/2,b_2=1/4$ in this formula only, matching corresponding coordinates. Choose $c_2$ below one quarter of the diagonal lower constant. For the maximum group count $q$ per centre at one level, take $q c_3< c_2/4$, $q c_4<1/20$ and $\delta$ sufficiently below $c_3,c_4$.

Subtract $e^{-3h}I$ on the **whole centre** when considering off-diagonal entries there. If $w_b$ is the row sum of $W$ at group $b$, then $-w_b\ge3 c_2\lambda_b/4$. For two auxiliary groups $b,c$ the conditional density contributed by the remaining group means divided by $h$ equals

$$
 \mathbf1_{\text{same level}}W_{bc}/\mu_b
 -\frac{w_b+w_c}{1+\sqrt{\mu_0}}
 +\frac{\sum_a\mu_a w_a}{(1+\sqrt{\mu_0})^2}.
 \qquad\text{(G10)}
$$

The last sum includes all levels. This is the direct expansion of $g_a$ on both sides using equal mass within a level. For an ordinary and an auxiliary endpoint it is $-w_b/\sqrt{\mu_0}+O(v^2)$, and for two ordinary endpoints $O(v^2)$ by (G9). Thus there is a positive contribution of order at least $h\lambda_b$ between group $b$ and an ordinary point, at least $h(\lambda_b+\lambda_c)$ between different auxiliary groups, and in addition a positive multiple of $h\min(\lambda_b,\lambda_c)/\mu_b$ for distinct groups at one level. In the last case the sign entries consume only a small fraction of that last bound. For opposite sites of one pair the sign diagonal deficit contributes $h d_a/\mu_a$ against the cost $h c_2\lambda_a/\mu_a$. True self-transitions remain positive, with loss $O(hL)$ from one. The letter-constant block differs on the same centre from $e^{-3h}$ by $O(h^2)$, absorbed by the displayed bounds for pairs involving auxiliary sites.

At distance $j=1,2$ the constant-to-constant component gives density $h^j(1+O(h))$, from the two shortest routes for distance two and one edge for distance one. The analogue of (G10) subtracts at most $(b_j+q c_4)/\sqrt{\mu_0}+O(v^2)$ times $h^j$ with an ordinary endpoint and $2(b_j+q c_4)/(1+\sqrt{\mu_0})+O(v^2)$ times $h^j$ with both endpoints auxiliary. Nonconstant ordinary components vanish at auxiliary endpoints. Thus for pairs touching auxiliaries a fixed multiple of $h^j$ remains. At the same level there is in addition the positive $h^j/\mu_b$ coefficient, strictly exceeding the absolute sign coefficient by the gaps $1/2-1/3$ and $1/4-1/9$ or by $c_4-\delta$ for noncorresponding coordinates. With two ordinary endpoints the group-mean correction is $O(v^2h^j)$.

### G.5. Supplying enough probability to reach another centre's leaves

A sign term at centre $j$ can affect a leaf of centre $i\ne j$ at order $h^{d(i,j)}$. The direct probability there is only of order $h^{d(i,j)+1}$. We use the additional group at each centre to supply equal positive entries in both directions at the larger order. This step is needed even if the coefficient of the sign term is small.

Within the additional group at level $p$, centre $i$, take an orthogonal decomposition of its mean-zero functions into a line with unit vector $e_i$ and a space $D_i$. Use one more equimass point than the dimension of this mean-zero space. At this level on the lines, group means, and $D_i$ spaces in that order, use

```math
 H_m=\begin{pmatrix} C_L&F&0\\0&C&E\\0&0&Z\end{pmatrix},
 \quad C_L=(1-2K_0 Lh)I,\quad
 V_i=c_5\sum_{j\ne i} h^{d(i,j)}
                \sum_{a\text{ sign pair at }j\text{ in level }p}g_a,\quad
 F=\sum_i e_i V_i^*,\quad E=\sum_i V_i A_i^* .
 \qquad\text{(G11)}
```

Here $C$ is the preceding group-mean matrix, $A_i$ acts on $D_i$, and $c_5$ is small. In (G11) all coordinates are orthonormal in the global space. We choose a block diagonal $Z$ and vectors $A_i,B_i$ of bounded norm in $D_i$ with

$$
 A_i^* B_i=1,\qquad H_m^k B_i=\zeta B_i,\qquad 0<\zeta<1.
 \qquad\text{(G12)}
$$

Indeed put $`C'=\left(\begin{smallmatrix}C_L&F\\0&C\end{smallmatrix}\right)`$ of dimension $p_0$. For even $n_0\ge p_0+1$ let $Z$ on each $D_i$ consist of real planes representing multiplication by conjugate pairs

$$
 z_j=(1-2K_0Lh)\exp(\pm2\pi i b\lceil L\rceil/k),\qquad
 1\le b\le n_0/2.
$$

Take $rh$ sufficiently small for these points to be distinct, nonreal and at mutual distances at least $c Lh$. The spectrum of $C'$ is real. All $z_j$ have the same $`k`$th power $\zeta$. Define

$$
 \beta_j=\frac{\det(z_j I-C')(z_j-1)^{n_0-1-p_0}}
                    {\prod_{l\ne j}(z_j-z_l)} .
$$

These are uniformly bounded since $`\|I-C'\|=O(Lh)`$ and $|z_j-1|=O(Lh)$, with constants allowed to depend on $K_0$. Lagrange interpolation of the monic numerator gives $\sum_j\beta_j=1$. Multiplying by $(z_j I-C')^{-1}$ leaves a polynomial numerator of degree at most $n_0-2$ by the adjugate identity, so $\sum_j\beta_j(z_j I-C')^{-1}=0$. In each upper-half-plane coordinate let $B_i$ have complex entry one and let $A_i^*$ take twice the real part after multiplication by $\beta_j$, summing the results. In the upper-right block of the $`k`$th power the contribution on $B_i$ is
$\sum_j\beta_j(z_j^k I-(C')^k)(z_j I-C')^{-1}(0,V_i)$,
which vanishes. This proves (G12). The dimensions are fixed by the number of groups before $K_0$ is chosen, and $\beta_j$ are bounded uniformly for $c_5\le1$.

On the additional group's internal mean-zero functions the matrix is $(1-2K_0Lh)I+O(Lh)$ with the remainder from rotation angles bounded independently of $K_0$ if $2K_0Lh<1$. Choose $K_0$ large after the dimensions. For two distinct points of that group the scalar loss gives a positive $2K_0Lh/\mu_p$ in the conditional density after subtracting the common identity, up to $O(h/\mu_p)$ from the baseline $e^{-3h}$. This dominates the $c_2 K_0 Lh/\mu_p$ cost of the group mean and all rotation terms. Between distinct centres the blocks $F,E$ in (G11) use at most $C c_5 h^j/\mu_p$ on corresponding level pairs, and $C c_5 h^j$ elsewhere, by expansion of the single group-mean basis factor. Taking $c_5$ small preserves the margins in G.4. The self-transition probabilities stay positive for sufficiently small $rh$.

Finally let $\phi_i$ be minus one on centre $i$, plus one on all its twelve leaves and zero elsewhere. It has mean zero. At level $p$ add to $X,Y$

```math
 X_m=\tau_p\sqrt{\mu_p}\sum_i\phi_i e_i^*,\qquad
 Y_m=-\tau_p\sqrt{\mu_p}\sum_i B_i\phi_i^*,\qquad
 \tau_p=c_6/L
 \qquad\text{(G13)}
```

with small $c_6>0$. Each $B_i$ is supported on a single letter and its line is invariant at a sampled step. It is annihilated by $X_m$. Thus (G3) still holds and $X_m H_m Y_m=0$ by the zero upper-right block. The space of parent and leaf-set constants is invariant under $B$ and orthogonal to (G5). Hence there are no mixed quadratic contributions between these shears and the sign shears.

In the group-mean rows of $Y_mB-H_mY_m$ we get
$\tau_p\sqrt{\mu_p}\sum_i V_i\phi_i^*$,
with exactly the transpose from $X_m H_m-BX_m$. By the first term of $g_a$ this adds density $c_7\tau_p h^{d(i,j)}$ to either direction between a sign pair at $j$ and any leaf at $i\ne j$, for a fixed $c_7>0$. The common part of $g_a$ contributes only $O(v^2 h^{d(i,j)})$ after summing (G9). At other groups and ordinary states only this common correction remains. The negative part directed to centre $i$ costs $O(c_6 h^{d(i,j)})$ and fits in G.4.

### G.6. Checking the ordinary probabilities

We compare densities to the construction (32) with $t=h$, $\sigma=a=0$ and the same polygon. Use equiprobable signs on types two and three, redrawing a sign after returning to a type. In this comparison the $u,u^-$ blocks both equal $e^{-3h}I$ and the $w$ block equals $T_0$ since only a type-one to type-one edge preserves the polygon versus zero-point distinction. As in Section 10.2 keep the positive interpolated products and the exact contributions of paths touching a point. The only correction of undetermined sign is between polygon endpoints via the twisted edge $0,3$, bounded by $C\Delta_n h^l$ where $l$ is the least number of edges for such a route. All bounds below are uniform in $n$.

The positive part gives the following lower bounds on densities, with the same bounds in reverse.

- Within one centre or between opposite centres every pair has at least $c h^2$ via an intermediate neighbour of type two. For adjacent centres there is a $c h$ bound unless both endpoints are type one. Even there a three-step detour via other types gives $c h^3$.
- For a centre and its own leaf the direct term is proportional to $h b_{g,a}$ in Section 5's notation. Where that function is zero a three-step detour through a neighbour and back in an allowed type still gives $c h^3$. A centre and a leaf of a different centre at distance $j$ have density at least $c h^{j+1}$. One can choose a permitted type two or three on the last centre move.
- For distinct leaves with parent distance $j$ the bound is $c h^{j+2}$. With the same parent there is a type allowed by both leaves, using the zero point if that common type is one. With different parents choose permitted types separately.

For clarity, examine first the ordinary coordinates without rescaling by $1/\sqrt{1-\sigma}$.

**Two centres.** Within one centre, replacing $e^{-3h}$ by $b$ on both $u,u^-$ adds probability to opposite signs in each type and cancels between types two and three. The decrease on an actual diagonal is $O(rh)$. Rotating $d,u$ to $d',U$ changes the remaining same-centre terms by $O(a|B_{dd}-b|)=O(\epsilon h^2)$. The same-centre $Uw$ entry is $O(\chi h^2)$. Thus one retains a fixed fraction of the $h^2$ bound for sufficiently small $\epsilon,\chi$ and the diagonal stays positive.

At centre distance $j=1,2$ the absolute $UU$ coefficient is at most $(T_0)_{ij'}$ for the corresponding centres $i,j'$, by (G6) and $\cos^2\psi\ge\sin^2\psi$. On types two and three its adverse contribution to conditional density has leading coefficient at most $(3/2)3^{-j}$ times $h^j$, up to $O((a+h)h^j)$. The direct conditional density has leading coefficient one for adjacent centres with an endpoint of those types. For opposite centres with both endpoints of those types the same coefficient one comes from the two two-step routes with arbitrary intermediate type. With one type-one endpoint the $UU$ term is $O(a h^j)$. The $Uw$ correction is at most $C\chi h^j$ in these comparisons.

For adjacent endpoints $x,y$ both of type one the $UU$ term is $O(a^2 h)$ and the $Uw$ contribution is exactly

```math
 \sqrt2\,\chi h\sin a\,(TM)_{ij'}(w(x)+w(y)).
 \qquad\text{(G14)}
```

On an edge paired by $M$ we have $`(TM)_{ij'}=1+O(h)`$. If either endpoint is on the polygon the sum of $`w`$ values is bounded below by a positive constant because $`\gamma`$ stays strictly below $`1/2`$. If both are the zero point there is already a positive direct term of order $`h`$. On other adjacent edges $`(TM)_{ij'}=O(h^2)`$. In particular (G14) pays for the possibly signed interpolation term on the twisted edge when

$$
 \Delta_n\le c_1\chi a
 \qquad\text{(G15)}
$$

for sufficiently small $c_1$. For the other adjacent edges a route using the twist takes at least three steps. For identical or opposite centres it takes at least two. The original positive lower bounds suffice there. We retain positive fixed fractions of all the lower bounds.

**Leaves and additional shear terms.** On the $(d_i,f_i)$ plane of (G5), the coefficient of $`u_i f_i^*`$ from $`B`$ and the linear shear is exactly zero by (G7), and the same holds in reverse. The $`d_i f_i^*`$ change is $O(h a^2)$ since the coefficient becomes $B_{df}/\cos a$. The same-centre $w f_i^*$ term is $O(\chi h^2|v|)$ and the cubic term from $Y X H Y$ is $O(|v|^3rh)$ by (G8). All fit inside an arbitrarily small multiple of $h^3$. At another parent of distance $j$ these changes cost at most $C(|v|+|v|^3 rh)h^j$, small against $h^{j+1}$ because $|v|=O(\epsilon h/r^2)$. The leaf-to-leaf change in (G8) costs at most $C v^2 r h^{j+1}$, with $v^2r/h=O(\epsilon^2 h/r^3)$.

Within a centre $B_{df}$ produces further shear terms $O(h|v|)$ between $d'$ and $U$. For the quadratic block $Y(XH-BX)$ on ordinary coordinates the bound is $O(v^2rh)$ at one centre and $O(v^2 h^j)$ at distance $j=1,2$. In fact the diagonal factor uses $B_{ff}-b=O(rh)$, and the other factors come from (G6). These fit the $h^2$ and $h^3$ margins, using $v^2 h=O(\epsilon^2 h^3)$ on adjacent type-one pairs.

**Restoring auxiliary mass.** On the ordinary part of a centre every mean-zero function acquires the same factor $1/\sqrt{1-\sigma}$. To keep the estimates uniform for large $n$, take out $e^{-3h}I$ on the whole centre before estimating. In a same-centre block the constant remainder is $O(h^2)$. The nonnegative kernels of paths confined to the polygon can be kept with their full new scale $1/(1-\sigma)$. This avoids estimating individual point densities of a deterministic shift by a uniform constant. Equivalently in each ordinary block one may multiply the two-nonconstant terms and the corresponding constant term by the same new factor and subtract only the extra constant term. Between centres the base target takes constants to constants, without mixed terms. Between a leaf and a centre there is only one centre endpoint to rescale. Thus the adverse constant corrections are $O(\sigma h^j)$ between centres at distance $j$, $O(\sigma h)$ to a local leaf, and $O(\sigma h^{j+1})$ to a leaf of a different parent. The signed corrections already estimated change by bounded factors. The ordinary pairs receive group-mean terms of order $v^2 h$ at one centre or on adjacent centres and $v^2 h^2$ on opposite centres, as well as the $O(v^2 h^j)$ terms of G.5 to another parent and its leaves. By (G9) these fit the margins after the fixed auxiliary constants have been chosen and $\epsilon$ taken sufficiently small.

### G.7. Auxiliary probabilities and cost

Evaluate the remaining blocks of (E5) at individual sites. Each internal unit coordinate of an auxiliary group has absolute value at most $C/\sqrt{\mu_p}$ on its support. Thus the amplitudes of $X_p,Y_p$ at those points are bounded by $`C/(\sqrt{C_*}L)`$, and those of (G13) by $`C\tau_p`$. All following constants can be fixed before selecting $`c_6,C_*,\epsilon`$.

For the sign pairs consider $X_p H_p-B X_p$ and $Y_p B-H_p Y_p$. At the original letter $H_p-I=O(h L)$ and otherwise the relevant blocks have order $h^j$ at distance $j$. Formula (G5) localizes the $B$ term to the same centre and its leaves. This gives the following estimates.

- The change to one's own centre or its leaves is $O(h/\sqrt{C_*})$. The constant-to-leaf contribution there is bounded below by $c h$ because each leaf has a strictly positive average rate. G.4 supplies the same-letter margin.
- Toward another parent's leaves the change is at most $`C h^j/(\sqrt{C_*}L)`$. The cubic term $`-Y_p X H Y`$ has bound $`C v^2rh\, h^j/(\sqrt{C_*}L)`$ by (G8), also for $j=0$. For $j\ge1$ choose $C_*$ large enough to charge these terms to less than half the gain $c_7 c_6 h^j/L$ from G.5. The common error $O(v^2h^j)$ there is small compared with the constant-to-leaf margin $c h^{j+1}$.

For the additional group, applying $H_m-I$ inside its letter in (G13) costs at most $C h L\tau_p=C c_6 h$. The other group-mean terms were computed in G.5. The action of $B$ on $\phi_i$ at a distinct centre and its leaves at distance $j$ is bounded respectively by $C h^j$ and $C h^{j+1}$ by the number of edges required to reach the support. With the factor $C\tau_p$ these fit the ordinary positive backgrounds for small $c_6$.

For the quadratic term $Y(XH-BX)$ the sign and additional systems have zero mixed terms by (G5). Within the sign system the contractions across $B$ use only $B_{ff}$ at the same parent. Within the additional system they use $\langle\phi_i,B\phi_j\rangle=O(h^{d(i,j)})$. For coincident parents subtract the identity in both $H$ and $B$ before taking bounds. At least one endpoint in an auxiliary group then gives bounds
$`C(c_6+1/\sqrt{C_*})h`$ at the same letter and $`C(c_6+1/\sqrt{C_*})h^j`$ between centres at distance $j$. For example the same-letter $O(Lh)$ is multiplied by a factor $O(1/L)$ from that level, and on an ordinary endpoint $rh|v|=O(ah)$. For group means evaluated away from their own groups, the common contributions sum using (G9). All these terms fit the margins in G.4.

Thus every off-diagonal involving an auxiliary point has a forward and reverse density comparable to the same positive quantity. Within a group the common scale is the diagonal loss divided by group mass. Between groups at one level it includes the symmetric group-mean term and the smaller background in (G10) or its different-letter counterpart. The gain to other parents' leaves is equal in both directions. Each auxiliary point at level $p$ leaves itself with probability $O(hL)$ since its diagonal loss before rescaling back from densities is at most $O(hL/\mu_p)$. Stationarity and (G9) therefore bound the entropy production from all such pairs by $C h v^2$ per step.

For ordinary pairs the base matrix, the main complement and the linear shear with $X_0=-Y_0^*$ are self-adjoint. Group means contribute symmetrically on ordinary endpoints. In particular the leaves have symmetric change (G8). Remaining directional differences in density have the following upper bounds.

- Between a centre and its own leaf the bound is $C|v|^3rh$. At a leaf of another parent include the $O(v^2 h^j)$ common correction from G.5 as well. For the latter pair the cubic term is $`O(|v|^3 rh\, h^j)`$.
- Within one centre the bound is $C v^2rh$, and between centres at distance $j$ it is $C v^2h^j$.

For two positive densities the paired entropy production divided by the product of masses is at most the squared difference divided by the smaller density. With G.6's lower bounds the preceding contributions are $O(hv^2)$, uniformly in the ordinary states. For instance $v^4 h^2/h^3=O(hv^2)$ on adjacent centres, $v^4 r^2h^2/h^2=O(hv^2)$ within a centre, and $v^6r^2 h^2/h^3=O(hv^2)$ at one's own leaf by (G7). Summing the mass products preserves the bound. True self-transitions have zero cost.

To make the choices simultaneous, first fix $\beta$ and the dimension bounds in (G4), hence the group counts. Choose $c_2,c_3,c_4$ with the fixed fractional diagonal margin of G.4 and then the required $\delta$. Take $L_g$ large, $\kappa$ small and positive, then $\chi,\rho$ small enough and $R_0$ sufficiently large. Fix the additional group sizes, then $K_0$ and the upper bound on $rh$. Choose $c_5,c_6$ small, $`C_*`$ large and finally $`\epsilon`$ and the upper bound on $`h`$ small enough. Constants in (G9) may depend on $`C_*`$ but the ordinary errors containing them are multiplied by $v^2$. The resulting per-step entropy production is at most $C h\epsilon^2\eta^2\le hs$.

### G.8. State count and entropy

With $t$ bounded above and below in this range, the argument of $\mathcal A_\alpha$ in $N_1$ is comparable to $h/r$. A sufficiently large fixed multiple of $N_1$ as $n$ meets (G15) by (13). There are $O(n+1+r^\beta)$ states and $r\le C/h$. Every phase on every polygon has equal mass and their total mass is

$$
 (1-\sigma)\gamma/6=1/24+O(\sqrt h+v^2).
$$

The additional groups have total mass $O(v^2)$ and entropy $O(v^2(1+|\log |v||))$. To see the latter, bound $\mu_p$ by $C v^2(1+L_p)^{-10}$, use monotonicity of $x\log(1/x)$ at sufficiently small masses and sum over the bounded number of terms per unit interval. The remaining ordinary states have bounded count. Since (13) gives $N_1=O(1/h)$ by using the trivial nearest-integer bound, the total entropy is at most $(1/24)\log N_1+O(1)$. This proves (G1) and the mass assertion by (F2). If the stated power bound on rational approximation holds, $N_1\ge c h^{-1/(w+2)}$ in the intermediate range. Choose $\beta<1/(w+2)$. Finally the two arguments $h^2+\eta$ and $h^2+\sqrt{ht\eta}+\eta$ at $t=1,\eta=h^2$ have orders $h^2$ and $h^{3/2}$. Substituting into (13) gives (G2). $\square$

### G.9. An interpolation identity and three arithmetic scales

For a finite example of the polynomial identity in G.2 use $k=4$ and one conjugate pair. Take diagonal $14/16,15i/16,-15i/16$ and superdiagonal $1/16$. Multiplication of the top-right element of the $`j`$th power by 421 gives $(14/16)^j-(15/16)^j$ when $4$ divides $j$, since $421=14^2+15^2$. At $j=1$ the matrix element vanishes and the difference is $-1/16$. The routine **finer_clock** checks the five multiples of four from zero through sixteen and the first power, using rational real and imaginary parts. This example isolates the interpolation. It uses a smaller degree than the decay estimate in (G4).

For (G2) the same routine uses $k=2^8,2^{12},2^{16}$, successive equal increments on a logarithmic scale with $h^{3/2}$ rational. It computes the first integer in (13) at both $2h^2$ and $2h^2+h^{3/2}$ by testing every integer from three up to success. For each $n$ let $b=\lfloor\sqrt{2n^2}\rfloor$. At tolerance $u$, accept exactly if $(b+un^2)^2\ge2n^2$ or $(b+1-un^2)_+^2\le2n^2$. The three ordered pairs $(N_0,N_1)$ are $(29,12),(169,70),(985,239)$. They evaluate the arithmetic scales in the bounds.

[Continue to Appendix H](PROOF-5.md)
