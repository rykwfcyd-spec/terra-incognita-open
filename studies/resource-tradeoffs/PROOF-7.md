# Appendices J–K

[Sections 1–8](PROOF.md) · [Sections 9–13](PROOF-2.md) · [Appendices A–D](PROOF-3.md) · [Appendices E–G](PROOF-4.md) · [Appendix H](PROOF-5.md) · [Appendix I](PROOF-6.md) · **Appendices J–K** · [Appendices L–O](PROOF-8.md)

## Appendix J. Total state count and the mass on frequently used states

For general irrational angles the number $N_1$ need not give the order of the minimum state count. We show how that count and the concentration of stationary mass can separate. The experiment is still the one in Appendix F, with any of its three readings. Write $m$ for the number of occupied states of a finite candidate and $k$ for its steps per reading.

**Theorem N.** For $0<\eta=\sqrt{s}\le h$ and $h$ small,

```math
 m\ge c\,\mathcal A_\alpha\!\left(h^2+(h\eta^2)^{1/3}\exp(C\sqrt m)\right).
 \qquad\text{(J1)}
```

For an upper bound choose any $0<\tau\le\min(t,1)$, put $x=\sqrt{h\tau\eta}$ and suppose $x\ge C_0(h^2+\eta)$ for a sufficiently large fixed constant. Then

$$
 m_{\min}\le C\big[\mathcal A_\alpha(x)+(1+\log(x/\eta))^2\big].
 \qquad\text{(J2)}
$$

One can always also use the $O(N_0)$ upper bound of Appendix F. At $\tau=\min(t,1)$ the upper construction of (J2) has the entropy and mass conclusions of Theorems L and M. These bounds and (F2) do not identify the minimum state order for every irrational number and every choice of the parameters.

There is a single irrational $\alpha$ and a sequence $h\downarrow0$ with $t=1,\ s=h^4$ such that for all three readings, writing $M=m_{\min}$,

$$
 M\asymp(\log(1/h))^2,\qquad N_1\asymp M^{1/4},\qquad
 \inf H(\pi)=\frac{B_c}{48}\log M+O(1).
 \qquad\text{(J3)}
$$

Along this sequence a machine of order $M$ can place probability tending to one on $O(M^{1/4})$ states. The positive tail in (F2) applies to sets small relative to $N_1$. It cannot in general be extended to every set of size $o(M)$.

### J.1. An estimate for spectral projections

Set $U=(K+K^\dagger)/2$, $T=K^2$, $P=U^2$. All norms below use the stationary weights. For $0< b<1/4$ put $\rho=1-b$ and avoid eigenvalue moduli of $T,P$. Let $\Pi_C$ project onto the generalized eigenspaces inside this circle for $C=T,P$, using the projection along the other generalized eigenspaces. Put

$$
 D_C=\prod_{\lambda\in\mathrm{spec} C}
       \frac{1-\rho|\lambda|}{|\rho-|\lambda||}
$$

with algebraic multiplicities. Then

```math
 \|\Pi_T-\Pi_P\|_{\infty\to2}
 +\|\Pi_{T^\dagger}-\Pi_P\|_{\infty\to2}
 \le C m^2 D_T D_P \eta\sqrt{h/b}.
 \qquad\text{(J4)}
```

Write $R_C(z)=(zI-C)^{-1}$ for $z=\rho\exp(\mathrm i\theta)$. The contraction $(zI-T)(I-\bar z T)^{-1}$ has determinant of modulus at least $D_T^{-1}$. Indeed the contraction follows by subtracting its squared action from the identity, leaving the conjugate of $(1-|z|^2)(I-T^\dagger T)$ by the inverse factor. Each eigenvalue gives a ratio $|z-\lambda|/|1-\bar z\lambda|$ minimized at alignment of the arguments. Hence the smallest singular value is at least $D_T^{-1}$, and

```math
 \|R_T(z)\|_{2\to2}\le D_T/b,\qquad
 \int_{-\pi}^{\pi}\|R_T(z)^* f\|_2^2\,\frac{d\theta}{2\pi}
 \le C D_T^2\|f\|_2^2/b.
 \qquad\text{(J5)}
```

For the second bound put $z'=1/\bar z$. The resolvent identity gives $R_T(z)=[I+(z'-z)R_T(z)]R_T(z')$. The factors commute. The bracket has norm at most $C D_T$. For $R_T(z')^*f$ use Parseval on the powers of the contraction $T^\dagger$, with geometric weights $\rho^{j+1}$.

For the self-adjoint stochastic $P$ we also need

```math
 \|R_P(z)\|_{\infty\to\infty}\le C m^2 D_P/|1-z| . \qquad\text{(J6)}
```

First note that any product $F$ of $l$ factors $(w-\lambda)/(1-\lambda w)$ with $0\le\lambda<1$ has Taylor coefficients $a_j$ satisfying $\sum_{j\ge0}|a_j|\le1+2l$. The two matrices $`(a_{i+j+1})_{i,j\ge0}`$ and $`(a_{i+j+2})_{i,j\ge0}`$ have norm at most one. They are compressions of multiplication by $F$ on the unit circle, from negative powers to nonnegative powers, shifting the input by one further place for the second matrix. Each has rank at most $l$ by the coefficient recurrence after multiplying by the denominator of $F$. In fact every column from index $l$ on is a combination of earlier ones. On any finite principal block multiply the diagonal by phases via left row multiplication and take the trace as in (C4). The sum of absolute diagonal entries is at most $l$. The two diagonals cover all positive orders, proving the bound.

Take $F$ over the eigenvalues of $P$ less than one. Then $|F(z)|\ge1/D_P$ and $F(P)(I-E)=0$ for $E=\lim_{j\to\infty}P^j$, the projection at one. This limit exists since the spectrum is in $[0,1]$, and is an infinity-norm contraction even for reducible $P$. Telescope $F(z)I-F(P)$ and multiply by $R_P(z)(I-E)$. A single divided difference of a factor is
$(1-\lambda^2)/[(1-\lambda z)(1-\lambda w)]$.
On $P$ its infinity norm is at most $4/|1-z|$ by the geometric series and $|1-\lambda z|\ge|1-z|/2$. The scalar partial products have modulus at most one and the partial products on $P$ have infinity norm at most $1+2m$. Sum over at most $m$ factors, divide by $F(z)$ and include $E/(z-1)$ to prove (J6).

Write $A=(K-K^\dagger)/2$. The one-step relative entropy bound gives

```math
 \|Af\|_1\le C\eta\sqrt h\,(\|f\|_2^2-\|Uf\|_2^2)^{1/2}.
 \qquad\text{(J7)}
```

Indeed $\sum_{ij}\pi_i A_{ij}^2/U_{ij}\le C h\eta^2$, omitting zero denominators, by $(a-b)\log(a/b)\ge2(a-b)^2/(a+b)$. Subtract $Uf(i)$ from $f(j)$ within row $i$ and use Cauchy–Schwarz. The second factor is the averaged row variance. Also
$`\mathrm{Re}\langle y,T^\dagger y\rangle=\|Uy\|_2^2-\|Ay\|_2^2`$
by expanding $(U-A)^2$. For $g=R_T(z)^*f$ with $`\|f\|_2=1`$, either $y=g$ or $y=K^\dagger g$ satisfies $T^\dagger y=\bar z y-f'$ with $`\|f'\|_2\le1`$. Since $T-P=KA+AU$, (J7) gives

```math
 \|(T-P)^*g\|_1
 \le C\eta\sqrt h\big[(\sqrt b+|\theta|)\|g\|_2+\sqrt{\|g\|_2}\big].
```

Integrate $R_T(z)(T-P)R_P(z)$ along the circle, pairing with $f$ and an input bounded by one. In (J6), $|1-z|\asymp b+|\theta|$. The function $(\sqrt b+|\theta|)/(b+|\theta|)$ has bounded angular $L^2$ norm. For the last term use Hölder with exponents $4,4/3$ and $`\|(b+|\theta|)^{-1}\|_{4/3}\le C b^{-1/4}`$. Equation (J5) now gives (J4) by the contour formula, applying the same argument to $K^\dagger$. No lower bound on an individual stationary mass has been used.

### J.2. What exact samples imply at every speed

Let $E_R$ denote the orthogonal projection of $(I-P)/h$ on $[R,\infty)$ and $c_i$ an observed letter indicator. For $R_0\le R\le1/h$, with $R_0$ a sufficiently large fixed constant, we claim

```math
 \|E_R c_i\|_2\le C\eta \exp(C\sqrt m)/\sqrt R .
 \qquad\text{(J8)}
```

First suppose $R\ge R_0 e^{2\sqrt m}$. Choose $b/h$ between $R e^{-2\sqrt m}/2$ and $R e^{-\sqrt m}/2$. For an eigenvalue with $a=1-|\lambda|$, its contribution to $\log D_C$ is at most $\log((a+b)/|a-b|)$. This has bounded integral over $db/b$ on $(0,\infty)$, by substitution $b/a$ when $a>0$, and is zero for $a=0$. The logarithmic singularity at one is integrable. The log length of the interval is $\sqrt m$, so choose $b$ there with $D_T D_P\le\exp(C\sqrt m)$.

The circle lies inside every eigenvalue modulus of $B(2h)$ and $E_R$ is a subprojection of $\Pi_P$. The projection $\Pi_T$ is a real polynomial in $T^k$. Interpolate the constants one and zero with enough derivatives zero on the two parts of its spectrum, including also value zero on $B(2t)$. Equal $`k`$th powers have equal moduli, so these conditions are compatible even for colliding eigenvalues. Exact sampled words, here just two letters separated by any even number of reading gaps, give

$$
 \langle \Pi_{T^\dagger}c_i,\Pi_T c_i\rangle
 =\langle c_i,\Pi_T c_i\rangle=0 .
$$

The two vectors are within the bound in (J4) of the same vector $\Pi_P c_i$. Expanding their inner product gives $`\|\Pi_P c_i\|_2`$ at most a constant times that bound. Absorbing $m^2$ and the ratio $\sqrt{Rh/b}$ into the exponential gives (J8).

For the other speeds repeat the long-grid construction (F4)–(F5) with $W=P=U^2$, using $n=k\lceil1/(2t)\rceil$ there. This substitution is valid. On finite internal paths $U$ dominates the geometric step entrywise, and the total mass difference on any bounded time interval is $O(\eta^2)$ by Section 6.1. The geometric path measure in turn is dominated by the orientation mixture. Both orientations project to the exact law on the chosen grid. Thus the glued inner products for $U$ have error $O(\eta^2)$, giving $J^*J=I+O(\eta^2)$ and (F4). Write $X=X_n$, $S=(P-I)/(2h)$ and $Q_h=(B(2h)-I)/(2h)$. Then

$$
 X-J=O_2(\eta),\qquad SX-JQ_h=O_2(\eta).
$$

Both $J,X$ are uniformly bounded into $L^\infty$ and $J$ carries the target letter indicators to the actual ones. On the range of $E_{R_0}$ the norm of $P^n$ is at most $e^{-R_0/2}$, separated from the fixed lower bound on the eigenvalues of $B(2nh)$ for large $R_0$. Hence $E_{R_0}J=O_2(\eta)$ by (F4) on each eigenvector. This proves (J8) also for $R< R_0 e^{2\sqrt m}$ after increasing the exponential constant. Moreover $E_R X=O_2(\eta/R)$ by the equation for $SX$.

### J.3. Recovering the type coordinates at better precision

Use $Z_i=(J-X)c_i$ with $c_i$ now the target indicator. Put $H_m=\exp(C_1\sqrt m)$ for the exponential in (J8). Then for $R_0\le a\le1/h$,

```math
 \|E_a Z_i\|_2\le C\eta H_m/\sqrt a,\qquad
 \|(I-E_a)S Z_i\|_2\le C\eta H_m\sqrt a .
 \qquad\text{(J9)}
```

For the second estimate split the speeds between $R_0$ and $a$ into dyadic intervals. Multiply the upper speed on each by the projection bound at its lower end and sum a geometric series. Below $R_0$ use $X-J=O_2(\eta)$. The same argument up to $1/h$, including the endpoint, gives $`\|SZ_i\|_2\le C\eta H_m/\sqrt h`$.

Decompose $S=L+F$ into its same-letter and different-letter blocks and likewise $Q_h=L_h+F_h$. The different-letter row sum $k_F=F1$ has bounded $L^2$ norm since (F4) at $j=1$ gives error $O_2(\eta/h)$ in $S J c_i-JQ_h c_i$ and $\eta\le h$. By symmetry $F$ maps $L^2$ boundedly into $L^1$. For $Y=\mathrm{diag} X$, $V=\mathrm{off} X$, the diagonal and off-diagonal equations are therefore

$$
 LY=J L_h+O_1(\eta),\qquad FJ=J F_h-LV+O_1(\eta),
 \qquad Y-J,\ V=O_2(\eta).
 \qquad\text{(J10)}
$$

For the normalized resolvents of F.4 this gives $R_aJ=JR_a^0+O_1(\eta)$.

Apply $S$ to $Jc_i=Xc_i+Z_i$ and restrict to the other letters. The left side there is $FJc_i$. In the last term split at speed $a$ as in (J9). Its low part costs $C\eta H_m\sqrt a$, and the $F$ part of $S E_a Z_i$ costs at most $C\eta H_m/\sqrt a$ in $L^1$. The remaining term is $L$ applied to the restriction of $E_a Z_i$ to the other letters. Using $R_a L=a(R_a-I)$ gives

$$
 R_a F J c_i=J R_a^0 F_h c_i+O_1(\eta H_m\sqrt a).
$$

As after (F8), $L_h$ at a centre is minus its exit times identity up to $O(h)$, and (31) applies at $2h$. Applying the last equation from each leaf to its parent and dividing by the positive leading factors gives all the $J b_{g,\pm}$ there with negative part of integral at most

$$
 C(h^2+h/a+\eta H_m\sqrt a).
$$

In a pair of leaves only one is reachable from that parent in one step. The other is at distance at least three and changes the last bound by $O(h^2)$.

Choose $a=(h/\eta)^{2/3}$ clipped to $[R_0,1/h]$. At the lower cutoff $h=O(\eta)$, and at the upper cutoff $\eta\le h^{5/2}$. The resulting bound is at most a constant times

$$
 \delta=h^2+(h\eta^2)^{1/3} H_m^2 .
$$

If $\delta$ is bounded below by a fixed positive constant, (J1) follows by increasing constants, so take it small. At the original centres only, Section 7.2 now gives (18) with error $O(\delta)$, since their letters are singletons and $\sum Jp_j=1$ there. In particular we can round the types in $L^1$ to this accuracy. We also have

```math
 0\le k_F\le C+e,\qquad \|e\|_2\le C\eta H_m/\sqrt h\le C\sqrt\delta .
 \qquad\text{(J11)}
```

This uses (J9) up to $1/h$ in $S Jc_i=JQ_h c_i+SZ_i+O_2(\eta)$, and $\eta^2/h\le(h\eta^2)^{1/3}$ when $\eta\le h$. Consequently a bounded function of $L^1$ size $O(\delta)$ has integral against $k_F$ of order $O(\delta)$ by Cauchy–Schwarz. This permits rounding even when the different-letter row sums have no uniform pointwise bound.

### J.4. Comparing the angles without dividing by a small mass

At an original centre let $y$ be the list of its coordinates under $Y$ in (J10), including its constant $y_0$, and $d$ its total exit. We have $`\|Ly+dy\|_1\le Ch`$ and $`\|y_0-1\|_2\le C\eta`$ within the centre. All coordinate functions here are uniformly bounded. On this letter $L1=-k_F$. Set

$$
 \Gamma(x)=\sum_{x'\ne x} L(x,x')|y(x')-y(x)|^2
$$

using only the same letter. For bounded $g$,

```math
 \langle k_F-d,g\rangle=\langle y_0-1,Lg\rangle+O(h\|g\|_\infty)
```

by the equation for $Ly_0$. For $g$ a bounded Lipschitz function of $y$, the row bound $-L(x,x)\le1/(2h)$ gives
$`\|Lg\|_2\le C_g(1+\sqrt{\mathbb E\Gamma/h})`$
by Cauchy–Schwarz on the differences and $`\|k_F\|_2\le C`$. Integrals here use the unnormalized restriction of $\pi$. Apply the last two estimates to $g=|y|^2$. Symmetry gives

$$
 \mathbb E\Gamma=-2\langle y,Ly\rangle-2\langle k_F,|y|^2\rangle
 \le C h+C\eta\sqrt{\mathbb E\Gamma/h}.
$$

Thus $\mathbb E\Gamma\le C h$ since $\eta\le h$. We obtain a uniform $L^2$ bound on $L\psi(y)$ for every function of bounded value and Lipschitz constant on the fixed coordinate range.

Pair the second equation of (J10) with $\psi(y)$ supported on the centre. Move $L$ onto that test function at cost $O(\eta)$ using $`\|V\|_2`$. One may replace $`Y`$ in the test by $`J`$ since their difference is $`O_2(\eta)`$ and $`FJ`$ is bounded in $`L^2`$ by $`k_F`$. Dividing the adjacent centre blocks by the factor in (31) at $`2h`$ therefore gives the two adjacent identities of Section 7.3 to error $`O(h^2+\eta)`$ **against such tests** before rounding. Denote the corrected blocks by $`T_{ij}`$.

Use the same nonnegative joint measure $3\nu_i(x)T_{ij}(x,y)/a_i$ on the type-one sets as in Section 7.3. The indicator of the type-one set can be replaced by the first type coordinate clipped to $[0,1]$ at integrated cost $O(\delta)$ even with either row or column weights, by (J11). The same applies to the replacement of $Jz$ outside that set by zero. Hence for $x_1=e^{\mathrm i\theta_{ij}} Z_i$, $y_1=Z_j$ the measure has marginals equal to the indicated laws up to $O(\delta)$ against bounded Lipschitz functions, and the integral of $(y_1-x_1)\psi(x_1)$ is $O(\delta)$ for those functions. For the second marginal use the reverse block and $\pi(D_i)a_i=\pi(D_j)a_j+O(\delta)$ from (18). The respective second moments are $1+O(\delta)$. Testing the mean equation by the real and imaginary coordinates of $x_1$ therefore gives $\int|y_1-x_1|^2=O(\delta)$. Taylor expansion with Lipschitz first derivatives and the mean equation now compare the two angular distributions at each edge. Summing around the square, with $Z=Z_0$ under $\nu_0$,

```math
 \left|\mathbb E[f(e^{2\pi\mathrm i\alpha}Z)-f(Z)]\right|
 \le C\delta \|f\|_{C^{1,1}}
```

on a fixed disk containing the coordinate range. The norm bounds the value, first derivatives and their Lipschitz constants.

For a periodic 1-Lipschitz angular function $g$ let $\bar g$ be its uniform circle average, and $G$ a periodic primitive of $g-\bar g$ with zero average. Then $f(z)=|z|^2 G(\arg z)$ extended by zero has uniformly bounded $C^{1,1}$ norm. Away from zero the gradient is radius times a bounded Lipschitz angular vector. Its extension to zero is Lipschitz by comparing radii first and then the shorter circular arc. Use the $q,\phi$ of Section 7.4 with $N'=\mathcal A_\alpha(\delta)$. Summing $q$ rotated tests, dividing by the signed small angle and taking the first-order remainder gives

$$
 |\mathbb E[|Z|^2(g(\arg Z)-\bar g)]|\le C(q\delta/\phi+\phi)\le C'/N' .
$$

The value of the argument at zero is immaterial. Take $g$ equal to circular distance to the set of nonzero arguments occurring in $Z$. This set has at most $m$ points and is nonempty by the second moment. Its mean distance is at least $\pi/(2m)$ since a gap of length $l$ contributes $l^2/4$ to the distance integral. The left side equals $`\bar g\,\mathbb E|Z|^2`$. Hence $m\ge cN'$, which is (J1) after absorbing the squared exponential into $C$.

### J.5. Reducing the number of auxiliary states

We prove (J2) using the constructions of H and I. We can take their time unit to be any $\tau$ in (J2), because

$$
 r=\sqrt{h/(\tau\eta)},\qquad x=h/r,\qquad
 u=\tau r=x/\eta,\qquad rh=h^2/x .
$$

Thus (H1) holds for large $C_0$. All frequency indices already include $\lceil t/\tau\rceil$, so angles in units $h/\tau$ stay within a factor two of their prescribed values. The powers are still the actual $`k`$th powers. No divisibility condition on $\tau/h$ is involved. Choose the polygon size a sufficiently large fixed multiple of $\mathcal A_\alpha(x)$.

The goal is to use only $O((1+\log u)^2)$ extra sites. In (G4) and (I9) change the increments of the dimensionless rates to $l'=\min((1+c)l,u)$ for a small fixed $c>0$. Use a degree $m_l$ equal to the smallest even integer at least $C_1\log(1+l)$, with $C_1$ sufficiently large. There are $O(1+\log u)$ levels counting the bounded number of scalar or angular choices per increment. The real interpolation dimension $q_p$ at level $p$ is $O(1+\log l)$. In the top-right-entry calculation the ratios of nodal differences to the superdiagonal are bounded by

$$
 C\left(c+\frac{m_l}{l}\right)/\delta_1 .
$$

The initial angular index of each group of nodes is common in their differences, so only the increment of frequency needs this bound. Choose $c$ small compared to the fixed superdiagonal coefficient $\delta_1$, then the initial rate large. The ratios are at most $1/2$. The five inverse-moment weights in I.4 are still bounded, as is the norm of $P_a(Z)$ there by its fixed degree. We obtain

$$
 |b_p|\le C(1+l)^{-16},\qquad \sum_p q_p\le C(1+\log u)^2 .
 \qquad\text{(J12)}
$$

The norm bounds can use the maximum absolute row or column sum, since $Z_p$ is bidiagonal over the complex numbers. Increasing the initial rate and decreasing the common size of the angular offsets relative to $l$ makes the normalized deviation as small as needed after choosing $\delta_1$ small.

The previous dimension bound for (H2), applied directly to all $q_p$ coordinates, would be insufficient. We explain why the routing can be done in a fixed dimension **before** substituting the interpolation matrix.

**One complex variable.** Replace $Z_p$ by the scalar $1-hL+hL y$ on a disk $`|y|\le c_*`$ of sufficiently small fixed radius. In the endpoint formulas $`w_*=L(1-y)`$. Use transposes in algebraic expressions, without complex conjugation of $y$. All entry estimates of H.4 and I.7 hold in this disk. Indeed the fixed projections of the original $H_0$ and the choice of $E$ are independent of $y$. The estimates involving the variable use $`|w_*|\asymp L`$ and finite powers of $`1-hw_*`$. The diagonal $Z_p^j$ in a fast block has variation of size $O_J(c_* hL)$ from its value at zero. The slow adjustments on $P_s$ are constant. The improved bounds at components touching $E$ follow from the same polynomial expansion (I16). The argument of I.6 uses the same bounded power series and applies also with this scalar variable.

Apply H.1 now in these fixed dimensions. At each route split a rank-one product into a column and row with the prescribed bounds by rescaling with fixed numbers, allowing one factor to vanish. In (H2) absorb the scalar $\theta$ into either of them and use their bilinear pairing through the resolvent for $\rho(w)$. No division by the actual length of a variable vector is needed. The coefficients of the characteristic polynomials are holomorphic in $y$, and the specified roots for the extra coordinates are uniformly separated from the spectrum. This follows at the two scales from H.4 and the exact determinant formula for earlier additions. Choose $c_*$ small enough for the initial fast spectrum. The perturbed roots $d_j$ are holomorphic since each is the unique simple root in a fixed small disk around its assigned point. For instance the integral of $w q'(w)/q(w)$ around that disk divided by $2\pi\mathrm i$ gives the root. The residues are holomorphic and bounded. For a conjugate pair at real $y$ form real-coordinate blocks using the sum of the two root functions and their difference divided by $\mathrm i$, and likewise for the residues. These expressions are holomorphic on the disk and real on the real interval. The dimension, the number of steps and the required frequency bounds of H.1 now depend only on the original scalar construction.

The compressed word identities hold first for real $y$, hence throughout the disk. In every entry substitute

$$
 Y_p'=[Z_p-(1-hL)I]/(hL)
$$

by power series. This preserves all sums, products and identities since the substituted functions commute. In particular all sampled powers and projected products agree with the required ones. The scalar construction has merely acquired the factor $q_p$ in dimension. Entry bounds also hold uniformly upon substitution. The scalar real-coordinate indices of $Y_p'$ have bandwidth at most two and the maximum absolute row and column sums can be made below $c_*/16$. For an analytic scalar entry bounded by $A$ throughout the disk, the power series and Cauchy's estimates give

```math
 |f(Y_p')_{ij}|\le C A\,2^{-|i-j|}.
 \qquad\text{(J13)}
```

Indeed a nonzero contribution at distance $d$ uses degree at least $d/2$. By reducing the norm bound we can additionally make the off-diagonal coefficient arbitrarily small relative to $A$. Absolute row and column sums in (J13) are bounded independently of $q_p$.

**The wait endpoint.** In I.8 a newly added block next to $w_W$ must use that wait's own interpolation index to implement the same-sign split. Put the constant factor of (H2) at this end. In fact its real-plane input is fixed and the corresponding output carries the residues. Transpose the construction if needed. Split off this end first using the fixed link bound independent of $y$, and put the variable factor on the remaining route. If both ends are waits split the other end next. They belong to different parents, leaving at least one centre link between the two added blocks. In the special local route of I.8 use the constant end on the wait as well.

The internal two-plane rotation in such an added block can depend slightly on $y$. Its difference from the specified plane is bounded by $C|\theta|h L$ by the root estimate in H.1. The entry being removed next to the wait is at most $\xi h/L$ for a route of distance at least two, or $\xi h/r^2$ for the local special route. With waits at both ends the second split still has at least two edge lengths to process, with arbitrarily small coefficients by the product bounds in H.1. Thus the variation in the actual step has magnitude at most $C\xi' h/L\le C\xi' h\tau$. Between indices it has also the decay (J13). The unsigned functions in I.8 receive the identical internal matrix, with all indices of one directed route in the same triangular block. Within an index the number of subpoints stays bounded. Between different indices the variable part fits the small same-centre allowance for distinct paired groups described next.

**Keeping the row estimates.** For each scalar group in H or I use $q_p$ groups at level $p$, one per real interpolation index, in each copy. In (H10) multiply $\nu_p$ and $\mu_p$ per group by $q_p^2$. For I use $s_0=\sum_p q_p\nu_p$ with these new per-group values. The factor in the total mass is at most $q_p^3$. By (J12) the estimates through the sixth weighted moment in (I21) and the entropy estimates in H.7 still hold, summing over the geometrically spaced $l$ with a possible shorter last increment.

For links between categories of groups use the row-stochastic symmetric weights

$$
 W_{ij}=\frac{2^{-\mathrm{dist}(i,j)/2}}
                 {\sum_b 2^{-\mathrm{dist}(i,b)/2}},
$$

where distance is cyclic on $q_p$ indices. The denominator is independent of $i$ and bounded above and below by positive constants. Multiply the small positive off-diagonal link coefficients in H.5 and I.10 by these weights. Keep the main transported components such as $T_{CW}$, its prescribed fractional increase and the extra corresponding-$`w`$ coefficient between neighbouring centres on the identical index only. For a mixing within one category omit the true diagonal from the links and subtract the resulting row sum on the diagonal. For a new link between distinct indices of the same category use the corresponding small same-letter coefficient, with this zero-row-sum convention. Thus the absolute loss used by that extra mixing is bounded by that small coefficient. In particular on paired waits take it small relative to $\alpha_W \tau^3$ in the units of $W_W$. Terms moving an index in a plane or between groups are covered because (J13) decays faster than the positive weights, and the diagonal plane rotations were made a small fraction of their prescribed mixing after fixing the scalar dimension. The split blocks at waits use the preceding $C\xi' h\tau$ estimate. The equal-index main links retain their original margins.

The actions on vectors constant across the indices of a category are unchanged. In (I22) and the corresponding $V_i$ use the same coefficient $\sqrt{\nu_p/s_0}$ at each index. This is the normalized direction since $s_0=\sum q_p\nu_p$. The invariant restriction of I.10 thus has bounded dimension and the same norm bound. The weighted row sums at the common group use $\sum q_p\nu_p/s_0=1$. All other row estimates use $\sum_j W_{ij}=1$ or the corresponding column sum. This proves the background estimates (G10) and (I25) uniformly. In H.6 and I.12 the sitewise endpoint bounds gain a factor $1/q_p$ from the mass. Their multiplication by the new blocks costs bounded absolute row or column sums by (J13). The fixed-dimensional contractions such as (I20) still use unit endpoint vectors and bounded operator norms. These observations preserve the sign, entropy production and diagonal probability estimates, including the terms that touch different levels. The state count in (J12), with a bounded number of sites per interpolation index and the polygon cost, gives (J2).

### J.6. An angle separating the two notions of size

Set $q_1=4,\ q_{j+1}=q_j 2^{q_j^2}$ and $\alpha=\sum_{j\ge1}1/q_j$. The partial sum $p_j/q_j$ is reduced because the denominators are powers of two and the new numerator is odd. The remainder $u_j$ lies strictly between $1/q_{j+1}$ and $2/q_{j+1}$. A fixed rational denominator is impossible by the distance between distinct rationals. Write

$$
 q=q_j,\quad x_j=u_j/q,\quad k_j=\lfloor x_j^{-2/3}\rfloor,\quad
 h=1/k_j,\quad t=1,\quad \eta=h^2 .
$$

We have $h^{3/2}\asymp x_j$, $\log(1/h)\asymp q^2$. The denominator $q$ meets (13) at $x_j$. Every smaller denominator has distance at least $1/q-q u_j\ge 1/(2q)$ from an integer for large $j$, so $N_1\asymp q$ by constant-factor invariance of (13). Take $\tau=1$ in (J2) to obtain $M=O(q^4)$.

Suppose a candidate has $m\le c_0(\log(1/h))^2$ with sufficiently small $c_0>0$. Then the argument in (J1) is at most $h^{3/2+c_1}$ for a fixed $c_1>0$, since $(h\eta^2)^{1/3}=h^{5/3}$. Every $n\le q^4$ fails (13) for this smaller tolerance, for large $j$. For a nonmultiple of $q$ the distance is at least $1/q-q^4 u_j\ge1/(2q)$. For a multiple the distance is $n u_j$, so the ratio to $n^2$ is $u_j/n\ge x_j/q^3>h^{3/2+c_1}$. Hence (J1) gives $m\ge c q^4$. A candidate above the assumed logarithmic threshold already has this order as a lower bound. This proves the state comparison in (J3). Theorems L and M give the entropy formula since $\log M=4\log q+O(1)$. The construction of J.5 uses $O(q)$ ordinary states and total auxiliary mass $O(\eta^2)$, proving the concentration statement. $\square$

### J.7. Resolving the first denominator by interval arithmetic

In **sparse_angle** we use the first index of J.6. The second denominator is $q_2=262144$. Since $q_3>q_2^4$ and later denominators at least double, we have

$$
 1/q_2< u_1<1/q_2+2/q_2^4 .
$$

At both endpoints of the resulting interval for $x_1=u_1/4$ the inequalities $k^3 x_1^2\le1<(k+1)^3 x_1^2$ give $k=10321$. For $N_0,N_1$ the tolerances are $2/k^2$ and $(2+\sqrt k)/k^2$. For each integer from three up to the respective first success use the distance to an integer at the lower endpoint of the interval for $n\alpha$, with error at most its length since the distance is 1-Lipschitz. Move the rational term to the left and square only if positive for the comparison with $\sqrt k$. This gives $(N_0,N_1)=(204,4)$. The smaller illustrative tolerance $x_1/q_1^4$ gives $\mathcal A_\alpha(x_1/q_1^4)=1024$. At multiples of four up to that point one has $n u_1<1/2$ and the same $u_1$ cancels from both sides of the inequality. At every nonmultiple the lower distance bound suffices to exclude it. These exact evaluations concern (13). They do not bound $M$ in (J3) numerically.

## Appendix K. Finite path bounds from one extra observation

[Theorem C](PROOF-3.md#b7-one-probability-without-rate-bounds) determines whether a sequence converges. We now bound its error at finite precision. The extra observation can be a mean number of switches or the probability of a whole interval without a switch. The side of the error that matters is different in the two cases.

**Theorem O.** Use the symmetric target (1) and a finite stationary continuous-time candidate. As in Appendix C choose the fixed grid spacing as time unit. Let $\xi$ bound the joint TV error on the $2\ell+3$ grid of Section 1, let $s$ bound the dissipation rate, and set $\epsilon=\xi+s$. Let $v,v_0$ be mean **visible** switch rates and $h(T),h_0(T)$ probabilities of no visible switch on $[0,T]$. Subscript zero refers to the target. For arbitrary fixed $U,T>0$ and path TV error $\mathcal D_U$, put

$$
 a(\epsilon)=
 \begin{cases}
 \epsilon &\text{if the target colour process is Markov},\\
 \sqrt\epsilon &\text{in general}.
 \end{cases}
$$

Then

$$
 \begin{aligned}
 v&\ge v_0-C\epsilon,&
 h(T)&\le h_0(T)+C_T a(\epsilon),\\
 \mathcal D_U&\le C_U\big[a(\epsilon)+(v-v_0)_+\big],&
 \mathcal D_U&\le C_{U,T}\big[a(\epsilon)+(h_0(T)-h(T))_+\big].
 \end{aligned} \qquad\text{(K1)}
$$

If the target colours are Markov, it suffices that $\xi$ bound the TV errors for each of the two-time laws at lags zero, one and two. The constants have no dependence on the candidate's dimension, masses or rates. No common bound on the expected number of hidden jumps is needed. Theorem D gives an asymptotically sharp function of a fixed excess in the switch rate. Here the issue is how small the path error is when the excess is itself small. Matching either additional observation exactly still leaves a square-root error possible for a target with memory, as shown below.

### K.1. What the excess measures

Use $K_\pm,S,A',D,E,W,\gamma_\pm,\gamma$ of C.1 and C.4. Thus $K_+=K$ is the generator, $K_-=K^*$, $L_\pm$ are their same-letter blocks including the diagonal, $L_s=(L_++L_-)/2$, $D=I-S$, $E=I-L_s$ and $W$ multiplies by $1+\gamma$. Write $L_0=\sum_i E_i Q E_i$ for the corresponding target matrix and $\mathcal E(f)=\langle f,-Sf\rangle_\pi$ for the energy. The projections $\mathcal E_i$ continue to denote candidate letters. Put $c_i^0=E_i e$, $c_i=\mathcal E_i1$ and write $J$ for the word map built from $S$ in Lemma 1. In the Markov case one may use $V=L^2$ of the stationary colours and $J$ the lift of colour functions. The three pair laws then give all three compressions needed in (4) using (5).

Define $Z=e^S J e^{-Q}$. We have

```math
 \begin{gathered}
 Ze=1,\qquad \|Z\|_{V\to\infty}\le C,\qquad
 \|Z-J\|_2+\|SZ-ZQ\|_2\le C\sqrt\epsilon,\\  J^*Z=I+O(\epsilon),\quad Z^*Z=I+O(\epsilon),\quad
 J^*SZ=Q+O(\epsilon),\quad Z^*SZ=Q+O(\epsilon).
 \end{gathered} \qquad\text{(K2)}
```

The first line follows from (4) and $|\lambda-r'|e^{-\lambda}\le C|e^{-\lambda}-e^{-r'}|$ on $\lambda\ge0$ for each target decay rate $r'$. To see the second line, the three compressions $J^*e^{jS}J=e^{jQ}+O(\epsilon)$ are known for $j=0,1,2$. For $x\log x$ and $x^2\log x$ on $[0,1]$, subtract the linear interpolant at the two target step eigenvalues of a matrix entry, using value and derivative if they coincide. The remainder is the product of the two linear factors times a bounded function. On $e^S$ each end factor costs $O_2(\sqrt\epsilon)$ by (4). This argument works for any continuous function on $[0,1]$ twice continuously differentiable near the target step spectrum.

The mean rate is $v=\sum_i\mathcal E(c_i)$, since each directed change occurs in two squared indicator differences and the form has factor $1/2$. In (3), or by differentiation at zero, $v_0=-\sum_i\langle c_i^0,Qc_i^0\rangle$. Consequently

```math
       \sum_i\|c_i-Zc_i^0\|_D^2=v-v_0+O(\epsilon).
 \qquad\text{(K3)}
```

Indeed the squared $L^2$ errors are $O(\epsilon)$ and both cross terms of the energy expansion are controlled by (K2). This proves the lower bound on $v$. With $\delta=\epsilon+(v-v_0)_+$ we also have

```math
 \|S c_i-J Q c_i^0\|_{D^{-1}}\le C\sqrt\delta,\qquad
 \gamma=b+q,\quad \|b\|_\infty\le C,\quad \|q\|_{E^{-1}}\le C\sqrt\delta .
 \qquad\text{(K4)}
```

Use $`\|Sf\|_{D^{-1}}\le\|f\|_D`$ and then (K2). On letter $i$, $\gamma=-S c_i$. Take the $E^{-1}$ norm and restrict to that letter, using $D\le2E$. In particular (C10) and (C14) hold with $\delta$ in place of $\zeta$, with no state-count factor. It suffices to prove the path estimates for small right sides, since TV is at most one.

### K.2. Transferring paths without a factor for the number of states

We isolate the estimates that replace (C5) in C.5. Suppose $\eta\ge s$, (K4)'s decomposition of $\gamma$ holds with $\eta$ in place of $\delta$, and we have two fixed finite lists of real vectors $g_\pm$ with

```math
 \|g_\pm\|_{E^{-1}}^2\le C\eta,\qquad
 |g_\pm(x)|\le C(1+\gamma_\pm(x)).
 \qquad\text{(K5)}
```

For arbitrary choices from the two lists,

```math
 \left\|\int_0^U |e^{tL_\pm}g_\pm|\,dt\right\|_W^2\le C_U\eta,
 \qquad
 \int_0^U|\langle g_-,e^{tL_+}g_+\rangle|\,dt\le C_U\eta .
 \qquad\text{(K6)}
```

The first absolute value is pointwise. We prove both estimates, since just integrating a pointwise error against stationary probabilities would lose the weight needed after the first switch.

**The reversible estimate.** If $`\|a\|_{E^{-1}}^2\le C\eta`$ and $z(t)=e^{tL_s}a$, the spectral theorem gives

```math
 \int_0^\infty e^{-t}\|z(t)\|_2^2\,dt
 =\langle a,(I-2L_s)^{-1}a\rangle\le C\eta,\qquad
 \int_T^{2T}\|z(t)\|_E^2\,dt\le C\eta e^T(1+1/T).
 \qquad\text{(K7)}
```

For the second estimate $`\|z(T)\|_2^2\le C\eta e^T/T`$ by monotonicity. Integrate the derivative of the squared norm and use monotonicity again for the identity part of $E$. Both inequalities hold for $w(t)$ obtained by applying a fixed bounded 1-Lipschitz scalar function vanishing at zero to $z(t)$. Indeed the form of $E$ is a sum of squared same-letter differences and weighted squares. Thus

```math
 \|w(t)\|_W^2
 \le C\|w(t)\|_2^2+C\sqrt\eta\,\|w(t)^2\|_E
 \le C\|w(t)\|_2^2+C'\sqrt\eta\,\|w(t)\|_E .
```

By Cauchy–Schwarz and (K7), the $W$ norm of $`\int_T^{2T}e^{-t}|w(t)|\,dt`$ is at most $`C\sqrt\eta\,e^{-T/2}\sqrt{T(1+T)}`$. For example in the squared norm use $`T e^{-2T}\int_T^{2T}\|w(t)\|_W^2dt`$ and bound the integral of the $E$ norm by $\sqrt T$ times its quadratic integral to the power $1/2$. This is summable in norm over $T=2^j$, $j\in\mathbb Z$.

For $g_s$ satisfying (K5) with $\gamma$ in place of $\gamma_\pm$, apply this result to $|e^{tL_s}g_s|$ clipped at a large fixed $M$. Positivity and substochasticity give

$$
 |e^{tL_s}g_s|\le C(1+e^{tL_s}\gamma)\le M+C(e^{tL_s}q)_+ .
$$

The negative part of $e^{tL_s}q$ is bounded because $`q\ge-\|b\|_\infty`$. It too has the clipped estimate. The signed discounted integral equals $E^{-1}q$, of $E$ norm $O(\sqrt\eta)$ and hence of the same order in $W$. This bounds the positive part as well. We obtain the first estimate of (K6) for $L_s$, removing the discount up to $U$.

**Stopping at the first switch.** For either direction start at $x$ and stop at the earlier of an independent exponential clock of rate one and the first letter change. Include the jump at that change. Let $d_\pm(x)$ be the relative entropy of this stopped hidden path under $K_\pm$ against the stopped path under $S$. All total exits coincide. The expected log ratio is the expected integral up to stopping of

$$
 a_\pm(x)=\sum_{y\ne x}(K_\pm)_{xy}\log((K_\pm)_{xy}/S_{xy}).
$$

Indeed the log ratio sums these log factors at jumps, and before stopping each jump has its original rate. Thus

```math
 d_\pm=(I-L_\pm)^{-1}a_\pm,\qquad
 \int(1+\gamma_\mp)d_\pm\,d\pi=\int a_\pm\,d\pi\le s/2 .
 \qquad\text{(K8)}
```

The identity uses $(I-L_\mp)1=1+\gamma_\mp$ and adjointness. The last bound is the full-time relative entropy comparison of Section 2.1 applied over one unit of time. The edge inequality in B.3, summed by Cauchy–Schwarz over the changes out of each state, gives

```math
 \int\frac{(\gamma_+-\gamma_-)^2}{\gamma_++\gamma_-}\,d\pi\le Cs,\qquad
 \int(\gamma_\pm-2\gamma_\mp)_+\,d\pi\le Cs
 \qquad\text{(K9)}
```

with zero quotients at zero denominators. On the set where one rate exceeds twice the other the fraction dominates a constant times the larger rate.

For each $g_\pm$ in (K5) put $f=g_\pm/(1+\gamma_\pm)$ and $g_s=f(1+\gamma)$. The function $f$ is bounded. By $E\ge W$ and (K9), $`\|g_s-g_\pm\|_{E^{-1}}\le C\sqrt s`$. In particular $`\|g_s\|_{E^{-1}}\le C\sqrt\eta`$. With $u_\pm(t)=e^{tL_\pm}g_\pm$ and $u_s(t)=e^{tL_s}g_s$, the signed densities of the stopping time weighted by $f$ at the state immediately **before** stopping are $e^{-t}u_\pm(t)$ and $e^{-t}u_s(t)$. This holds for both possible stopping causes together. The two directions may use different $f$. Pinsker's inequality gives

```math
 \int_0^\infty e^{-t}|u_\pm(t)-u_s(t)|\,dt
 \le C\min(1,\sqrt{d_\pm(x)})
```

at each $x$. Its squared $W$ norm is $O(s)$ by (K8)–(K9), using
$1+\gamma\le C(1+\gamma_\mp)+(\gamma_\pm-2\gamma_\mp)_+$. The reversible estimate now gives the first assertion of (K6).

**A product with opposite orientations.** Write $m_\pm(t)=e^{tL_\pm}\gamma_\pm$, $m_s(t)=e^{tL_s}\gamma$. Use $`d\mu=e^{-t}dt\,d\pi`$ and $\Phi(x)=\min(x^2,|x|)$. We claim

```math
        \int\Phi(u_\pm)\,d\mu\le C\eta . \qquad\text{(K10)}
```

For the two stopped-path measures let $p,q'$ be their densities on the paths at a given stopping time, with the common $e^{-t}$ factored out. The inequality
$`|\int f(p-q')|^2\le 2\|f\|_\infty^2\int(p+q')\int(\sqrt p-\sqrt{q'})^2`$
uses Cauchy–Schwarz. Their clock densities before discount are at most one and their switch densities are $`m_\pm,m_s`$. The integrated squared difference of square roots is at most the relative entropy, as follows by Jensen applied to the affinity. By (K8), also restricting to switches and marginalizing for the second term,

```math
 \int\frac{|u_\pm-u_s|^2}{2+m_\pm+m_s}\,d\mu
       +\int(\sqrt{m_\pm}-\sqrt{m_s})^2\,d\mu\le Cs .
```

By (K7) the integrals of $u_s^2$ and $(m_s-e^{tL_s}b)^2$ are $O(\eta)$. On $m_s>M$ for a sufficiently large fixed $M$, the integral of $1+m_s$ is therefore $O(\eta)$. On $m_\pm>4M$, either $m_s\ge m_\pm/4$ or the squared difference of roots dominates $m_\pm/4$. In particular the integral of $1+m_s+m_\pm$ on the union of the two exceptional sets is $O(\eta)$. Use $|u_\pm|\le C(1+m_\pm)$ there and the bounded denominator elsewhere. This proves (K10).

Apply (K10) also to $w_\pm=e^{tL_\pm}(\gamma_\pm-b)$, which satisfies the input conditions by (K9). These two functions are bounded below by $`-\|b\|_\infty`$, so $`(w_+ w_-)_-\le C(\Phi(w_+)+\Phi(w_-))`$. On the other hand

```math
 \int w_+ w_-\,d\mu
 =\langle \gamma_--b,(I-2L_+)^{-1}(\gamma_+-b)\rangle=O(\eta).
```

The symmetric part of $I-2L_+$ dominates $E$, hence its inverse has norm at most one from the $E^{-1}$ norm to the $E$ norm, by pairing the equation with its solution. Thus $`\int|w_+ w_-|\,d\mu=O(\eta)`$. Since $m_\pm-w_\pm$ are bounded,

$$
 |u_+u_-|\le C\big[\Phi(u_+)+\Phi(u_-)+|w_+ w_-|\big].
$$

When both absolute values exceed a sufficiently large constant use the last product, and otherwise use the first two terms. Integrate and split $e^{tL_+}$ at $t/2$ to obtain the second assertion of (K6).

**Consequence for the whole record.** Let $J_\pm$ be uniformly bounded from $V$ to $L^\infty$, sending $e$ to one and preserving letters. Use $T_\pm=K_\pm J_\pm-J_\pm Q$. Suppose

$$
 J_-^*J_+=I+O(\eta),\qquad
 J_\mp^*T_\pm=O(\eta)
 \qquad\text{(K11)}
$$

and that (K5) holds for all letter blocks of $T_\pm$ on a fixed basis. Then $\mathcal D_U\le C_U\eta$. Indeed (K6) gives (C13) and the forcing integral in the equation for $Z(t)$ of C.5 with right sides $C_U\eta$. The weighted Cauchy–Schwarz bound for the term with $F_\pm$ is unchanged. Equation (C14) uses only the assumed decomposition of $\gamma$ and holds with $\eta$. Thus (C15) has right side $C_U\eta$ for the squared norm. In the stationary argument (K11) gives the initial projected error and now also a Gram error of size $O(\eta)$ multiplying the target path matrices of bounded integrated norm. The remaining estimate pairs two $O_U(\sqrt\eta)$ norms exactly as at the end of C.5. This proves the consequence without any factor depending on the hidden state count.

### K.3. Getting the projected generator error from one step

The following way of verifying (K11) is useful for either orientation. Assume $J_-^*J_+=I+O(\eta)$,
$J_\mp^*e^{K_\pm}J_\pm=e^Q+O(\eta)$ and $`\|T_\pm\|_{V\to D^{-1}}\le C\sqrt\eta`$. Then $`J_\mp^*T_\pm=O(\eta)`$. Indeed put $Y_\pm(t)=e^{tK_\pm}J_\pm-J_\pm e^{tQ}$. Each column $y$ satisfies $y'=K_\pm y+T_\pm e^{tQ}z$ for a unit basis vector $z$. From the symmetric part of $K_\pm$,

```math
 (\|y\|_2^2)'+\|y\|_D^2\le 2\|y\|_2^2+C\eta.
```

The zero initial condition gives $`\sup_{t\le1}\|Y_\pm(t)\|_2^2+\int_0^1\|Y_\pm(t)\|_{V\to D}^2dt\le C\eta`$. In the Duhamel integral for $`J_\mp^*Y_\pm(1)`$ replace $e^{(1-t)K_\mp}J_\mp$ by $J_\mp e^{(1-t)Q}$. The price is $O(\eta)$ by the integrated energy estimate paired with $T_\pm$. Thus
$`\int_0^1 e^{(1-t)Q}J_\mp^*T_\pm e^{tQ}\,dt=O(\eta)`$. In a target eigenbasis every matrix element is multiplied by a fixed positive number. This proves the assertion.

When the target is Markov take $J_+=J_-=J$ lifting the colour functions. Equations (K3)–(K4) and $`\|A'f\|_{D^{-1}}\le C\sqrt s\|f\|_\infty`$ from C.4 give the required generator error with $\eta=\delta$. The first two pair laws supply the compressions. For (K5) use $D\le2E$, the commutation of the projections with $E$, and the bound by $\gamma_\pm$ for the absolute value of $K_\pm c_i$. Applying K.2 proves the switch-count bound for Markov targets.

### K.4. Additional prediction coordinates

For targets with memory we first compare the candidate to $S$ at path cost $O_U(\sqrt s)$ by Section 2.1. The switch rate is unchanged. We give a version of the remaining argument that also works after deleting short excursions in K.5.

Let $\widehat S$ be a stationary reversible generator with its own $D,E,\gamma$ as above, marked by hats. Suppose $\widehat\gamma$ has the decomposition in (K4) with squared error $O(\eta)$. Suppose there is a uniformly bounded map $Z'$ sending $e$ to one with the following properties in the new stationary measure:

- $Z'^*Z'=I+O(\eta)$,
- for a fixed basis of letter-supported vectors including $c_i^0$, the part of each column outside its letter, and $Z'c_i^0-\widehat c_i$, are $O_1(\eta)$,
- $\widehat S Z'-Z'Q=O_1(\eta)$.

Here $O_1$ denotes the operator bound into $L^1$ or the $L^1$ bound of an individual column. We show that the path law under $\widehat S$ has error $O_U(\eta)$.

Smooth by $`V'=\int_1^2 e^{t\widehat S}Z'e^{-tQ}\,dt`$. Then $V',\widehat S V'$ are uniformly bounded pointwise. The latter follows by integrating a derivative and adding $V'Q$. The same derivative and $L^1$ contraction show that $V'-Z'$ and $\widehat S V'-V'Q$ are $O_1(\eta)$. For each letter-supported basis vector $z$, set $J_0 z$ equal to $V'z$ restricted to that letter and zero elsewhere, except that $J_0 c_i^0=\widehat c_i$. Thus $w=(J_0-V')z$ is bounded with $`\|w\|_1\le C\eta`$ and

$$
 |\widehat S J_0z|+|\widehat S w|\le C(1+\widehat\gamma).
$$

Indeed the commutator with a letter projection has only across-letter edges. With $`I_w=\int\widehat\gamma |w|\,d\widehat\pi`$ this gives

```math
 \|w\|_{\widehat D}^2\le C(\eta+I_w),\qquad
 I_w\le C\eta+C\sqrt\eta\big(\|w\|_{\widehat D}+\sqrt{I_w}\big).
 \qquad\text{(K12)}
```

For the second estimate pair the decomposition of $\widehat\gamma$ with $|w|$. Taking absolute values contracts the $\widehat E$ form. Its same-letter energy is bounded by the full energy and its killing term by $C I_w$ since $w$ is bounded. Absorption gives $`\|w\|_{\widehat D}^2+I_w\le C\eta`$. Thus $T=\widehat S J_0-J_0 Q$ has $\widehat D^{-1}$ norm $O(\sqrt\eta)$, using also that bounded columns of $L^1$ size $O(\eta)$ have $L^2$ size $O(\sqrt\eta)$. The projected residual $J_0^*T$ is $O(\eta)$ directly. In the term with $\widehat S w$ move $\widehat S$ to $J_0$ and use (K12). Every other term is $O_1(\eta)$ against bounded columns. Likewise $J_0^*J_0=I+O(\eta)$. The letter blocks satisfy (K5), so K.2 applies with both orientations equal to $\widehat S$ and both maps equal to $J_0$.

To obtain the switch-count assertion in general take $\widehat S=S$, $Z'=Z$ and $\eta=\sqrt\epsilon+(v-v_0)_+$. The hypotheses follow from (K2), (K4) and the letter identities for $J$. This proves the first path bound of (K1).

### K.5. A trace chain removes rare visits

We give a sufficient condition on columns supported in individual letters. Suppose there exist uniformly bounded $\psi_i$ supported in letter $i$ with

```math
 \sum_i\|\psi_i-Zc_i^0\|_D^2\le C\rho,\qquad \epsilon\le\rho .
 \qquad\text{(K13)}
```

Then $\mathcal D_U\le C_U(\rho+a(\epsilon))$. We can assume $\rho$ small. Although (K13) looks like (K3), it allows arbitrarily many switches at sites that the trajectory almost never visits.

Let $\psi=\sum_i\psi_i$, $`G=\{\psi\ge1/2\}`$ and $C_0=G^c$. Since $Ze=1$, $`\|1-\psi\|_D^2\le C\rho`$. In particular $\pi(C_0)\le C\rho$. The chance of *visiting* $C_0$ before $U$ is $O_U(\rho)$ under $S$. In fact for the hitting time $\tau_0$ the function $u(x)=\mathbb E_x e^{-\tau_0}$ equals one on $C_0$ and satisfies $Du=0$ on $G$. This follows by conditioning on the first jump and includes the value zero on components never hitting $C_0$. It minimizes the squared $D$ norm subject to those boundary values by orthogonality. Moreover
$`\int u\,d\pi=\langle1,Du\rangle=\|u\|_D^2`$. Compare with $\min(1,2|1-\psi|)$ and multiply by $e^U$. The visit event is time-reversal invariant on this fixed interval, so (5) gives the same bound for $K$.

We need a product estimate. For a column $w=Zz$ on the unit ball and a uniformly bounded real $f$,

```math
 \sum_{x,y}\pi_x S_{xy} f(x)^2(w(x)-w(y))^2
 \le C(\|f\|_D^2+\epsilon).
 \qquad\text{(K14)}
```

The left side equals $\langle f^2,S(w^2)-2wSw\rangle$. The term with $Sw$ costs $`C(\|f\|_2^2+\sqrt\epsilon\|f\|_2)`$ by (K2). After summation by parts the other term is bounded by the square root of the left side times $C\sqrt{\mathcal E(f)}$, using bounded $w$, symmetry of the edges and Cauchy–Schwarz. Absorb the product.

Set $\widetilde c_i=\psi_i/\max(\psi,1/2)$. It agrees with $c_i$ on $G$. The multiplier $f=1/\max(\psi,1/2)-1$ is bounded with $`\|f\|_D^2\le C\rho`$ by Lipschitz continuity and its zero at $\psi=1$. Split $f\psi_i=fZc_i^0+f(\psi_i-Zc_i^0)$. For the first product expand edge differences and apply (K14), and for the second use boundedness and the two small $D$ norms. Thus

```math
 \|\widetilde c_i-Zc_i^0\|_D^2\le C\rho,\qquad
 \mathcal E(\widetilde c_i)\le-\langle c_i^0,Q c_i^0\rangle+C\rho .
 \qquad\text{(K15)}
```

For the energy, the cross term of $Zc_i^0$ with $c_i-Zc_i^0$ is $O(\epsilon)$ by (K2). The extra term with $\widetilde c_i-c_i$ is supported on $C_0$ on its second side and costs $O(\pi(C_0)+\sqrt{\epsilon\pi(C_0)})$ by (K2).

For $P=K$ or $P=S$ delete the time spent in $C_0$, obtaining a chain $P^G$ on $G$ with stationary law $\pi_G=\pi(\cdot\mid G)$. For a function on $G$ extend it harmonically under $P$ on $C_0$ by expectation at first return. Use zero on closed components missing $G$. Applying $P$ to this extension and restricting to $G$ gives $P^G$, by conditioning on the first jump from $G$ and the return point. Returns to the same state can be discarded by memorylessness. Integrating the generator identity proves stationarity. Conditioning the initial law costs $O(\rho)$, and the paths agree until the original process visits $C_0$, so the path TV change over any fixed horizon is $O_U(\rho)$.

This operation satisfies

$$
 \sigma(P^G)\le \sigma(P)/\pi(G),\qquad
 v(P^G)\le v_0+C\rho .
 \qquad\text{(K16)}
$$

For the first inequality assign a weight to every jump string from $G$ up to the next point of $G$, including direct steps and returns to the same state. Use stationary flow on the first edge and embedded jump probabilities thereafter. Its log ratio to the reversed string is the sum of edge log flow ratios, since the internal exit factors cancel. Every edge on a component meeting $G$ is used with total weight equal to its stationary flow. Indeed on $C_0$ the incoming weight vector is the sum of the entrance vector propagated by powers of the internal jump matrix. On the relevant components this matrix is transient, and flow conservation gives the same unique solution. Components missing $G$ contribute nonnegative dissipation separately. Grouping strings by their endpoints now gives the claim by the log-sum inequality. A return to the same state contributes zero after grouping. This also gives reversibility of $S^G$.

For the second inequality let $u_i$ be the harmonic extension of $c_i|_G$ for $P$ and $a_i=\widetilde c_i-u_i$. Thus $a_i$ vanishes on $G$ and $0\le u_i\le1$. With $P=S+A_P$ we have $\langle a_i,P u_i\rangle=0$ and

$$
 \mathcal E(u_i)=\mathcal E(\widetilde c_i)-\mathcal E(a_i)-2\langle a_i,A_P u_i\rangle .
$$

The last term has magnitude at most $`C\sqrt s\,\|a_i\|_D`$ by C.4. Absorb the energy of $a_i$ and use its boundedness and support on $C_0$ for the $L^2$ term. Since $v(P^G)=\sum_i\mathcal E(u_i)/\pi(G)$, (K15) proves (K16).

For the Markov target apply K.3 to $K^G$, whose pair-law errors are $O(\rho)$ and whose switch excess and dissipation are $O(\rho)$ by (K16). For a general target first pass to $S$, then to $\widehat S=S^G$. We must avoid taking a square root of the error $\rho$ of the trace. Use K.4 with $Z'=Z|_G$ and $\eta=\sqrt\epsilon+\rho$. The Gram and letter bounds follow from (K2), boundedness and $\pi(C_0)=O(\rho)$. Apply (K4) afresh to $\widehat S$ using its grid error and switch excess $O(\rho)$ to get the required decomposition of $\widehat\gamma$. To verify the $L^1$ residual for $Z'$, extend any sup-norm unit test function $f$ on $G$ harmonically by $S$ to $\bar f$. Then

$$
 \pi(G)\langle f,\widehat S Z'z\rangle_{\pi_G}
        =\langle \bar f,S Zz\rangle_\pi .
$$

Indeed $S\bar f$ vanishes on $C_0$, so the extension of the other column there does not affect this pairing. Use (K2) and the omitted mass bound to obtain the claimed residual. K.4 and the two path comparisons now prove the consequence of (K13).

### K.6. The probability of one whole constant interval

Let $h_s(T)$ denote the probability for $S$. By reversal invariance $|h_s(T)-h(T)|\le Ts/2$. Work first with a general target, $0<\epsilon\ll1$ and one letter $i$. Write

```math
 c=c_i,\quad c^0=c_i^0,\quad
 u(t)=e^{tL_s}c,\quad y(t)=e^{tL_0}c^0,\quad
 w(t)=u(t)-Zy(t),\qquad I_w=\int_0^T\|w(t)\|_D^2dt .
```

Let $F_s=S-L_s$. The vector $F_s u(t)=Su(t)-u'(t)$ is nonnegative and supported outside letter $i$. Define $A_t(z)=\langle Zz,F_s u(t)\rangle$. Differentiation gives

```math
 \begin{aligned}
 \langle c^0,y(T)\rangle-\langle c,u(T)\rangle
      &=\int_0^T A_t(y(T-t))\,dt+O_T(\sqrt\epsilon),\\  \tfrac12(\|w(t)\|_2^2)'&=-\mathcal E(w(t))+A_t(y(t))+O_T(\sqrt\epsilon).
 \end{aligned} \qquad\text{(K17)}
```

For the first identity differentiate $\langle Zy(T-t),u(t)\rangle$. On letter $i$, $(SZ-ZL_0)y$ is $O_2(\sqrt\epsilon)$ because $(Q-L_0)y$ belongs to the other letters and $J$ preserves letters. Use (K2) at the two endpoints. For the second use $w'=Sw-F_su+(SZ-ZL_0)y$, $\langle u,F_su\rangle=0$ and that $w$ is $O_2(\sqrt\epsilon)$ off the letter. There is no uniform bound on $F_s$ and $Zz$ can be signed.

**Positive comparison vectors.** In $E_iV$ take the cone of finite nonnegative sums of word vectors starting at $i$ with arbitrary positive gaps. It includes $c^0$ and, with each word $z$, also $c^0-z$ by summing the other words on the same schedule. Since the words span the block, every nonzero functional nonnegative on the cone is strictly positive on $c^0$. The slice of such functionals with value one on $c^0$ is compact by using any fixed word basis, and is nonempty by (1). For each such functional $l$, $l(y(t))$ is nonnegative and nonincreasing. Indeed discretize a constant interval as in (3), and compare two lengths by refining the shorter mesh and adding conditions for the remaining time. The difference of the event vectors is a sum of word vectors. Analyticity and $l(y(0))=1$ now give strict positivity for every finite $t$, since a zero would force vanishing thereafter.

By compactness there is a fixed $b_0>0$ such that $y(t)-b_0c^0$ lies in the interior of the closed cone for every $t\in[0,T]$. Consequently there are finitely many actual words $z_j$ and nonnegative bounded functions $a_j$ of bounded variation with

$$
 y(t)=b_0 c^0+\sum_j a_j(t) z_j . \qquad\text{(K18)}
$$

To see this choose a small simplex around each interior point and approximate its vertices by elements of the cone so that the point stays inside. Use barycentric coordinates in a neighbourhood and pass to a finite partition of the interval. The coefficients are smooth on each piece. The same reasoning applies to any compact subset of the interior.

**Keeping the signs in the candidate.** Realize each word $z_j$ as its actual conditional function $v_j$ under $S$. Then $0\le v_j\le c$ and $`\|v_j-Jz_j\|_2\le C\sqrt\epsilon`$ by telescoping (4) along that word. For $c^0$ use $v_c=c$. Put $\lambda=\epsilon^{-1/2}$, $V_j=\lambda(\lambda I-S)^{-1}v_j$ and $R_j=V_j-Zz_j$, with the analogous definitions for $c$. Positivity gives $0\le V_j\le V_c$ and

```math
 \|R_j\|_2\le C\sqrt\epsilon,\qquad \|R_j\|_D\le C\epsilon^{1/4}.
```

Apply the normalized resolvent to $v_j-Zz_j$ using the $L^2$ contraction and its $L^2$ to $D$ norm $O(\sqrt\lambda)$. The remainder is $(\lambda I-S)^{-1}SZz_j$ with $`\|SZz_j\|_2\le C`$. For any of the fixed coefficients in (K18), their time reversals or a constant, on any subinterval $I\subset[0,T]$,

```math
 \left|\int_I a(t)\langle R_j,F_s u(t)\rangle\,dt\right|
        \le C_a\big(\sqrt\epsilon+\epsilon^{1/4}\sqrt{I_w}\big).
 \qquad\text{(K19)}
```

Indeed use $F_su=Su-u'$. Integrate the derivative term by parts, using bounded variation, $`\|u(t)\|_2\le1`$ and the $L^2$ bound for $R_j$. In the other term write $u=Zy+w$, use the uniform $L^2$ bound for $SZy$ and then the energy pairing with $w$.

Set $\Lambda=\int_0^T\langle V_c,F_su(t)\rangle dt\ge0$. By (K18)–(K19) the integral in the first line of (K17) is at least $b_0\Lambda-C(\sqrt\epsilon+\epsilon^{1/4}\sqrt{I_w})$. The integral of the $A_t$ term in the second line over any initial subinterval is at most $C(\Lambda+\sqrt\epsilon+\epsilon^{1/4}\sqrt{I_w})$. Integrate the second line to bound both $`\sup_t\|w(t)\|_2^2`$ and the energy integral, using $w(0)=O_2(\sqrt\epsilon)$. Absorb the product with $\sqrt{I_w}$ to obtain

$$
 I_w\le C(\Lambda+\sqrt\epsilon),\qquad
 \langle c^0,y(T)\rangle-\langle c,u(T)\rangle
       \ge (b_0/2)\Lambda-C\sqrt\epsilon .
 \qquad\text{(K20)}
$$

Summing over letters gives the upper bound on $h(T)$ and controls the sum of the $I_w$ by $C_T(\sqrt\epsilon+(h_0(T)-h(T))_+)$. In finite dimension $c^0=y(0)$ belongs to the span of $y(t)$ at $0< t< T$ by continuity. Replace a basis of these vectors by averages over small intervals, preserving the span. Thus for a bounded signed weight $a_i$ we have $\int_0^T a_i(t)y(t)dt=c^0$. Set $\psi_i=\int_0^T a_i(t)u(t)dt$. These columns are bounded, supported on their letters and satisfy (K13) with this last error bound for $\rho$. This proves the general assertion.

### K.7. Removing the square root for a Markov target

Let $r_i$ be the target exit rate at letter $i$, $z_0=Zc_i^0$, $c=c_i$ and $r'=r_i$. For every fixed $\theta>0$ and real $z$ supported on letter $i$ with a fixed sup-norm bound,

```math
 \mathcal E(z)-r'\|z\|_2^2\ge
       -\theta\|z-c\|_2^2-C_\theta\epsilon .
 \qquad\text{(K21)}
```

First set $f=z-z_0$. Expanding the form on the left gives

```math
 \mathcal E(f)-r'\|f\|_2^2+O(\epsilon+\sqrt\epsilon\|f\|_2).
```

The constant term uses (K2). The cross term with $(-S-r'I)z_0$ has a residual of $L^2$ size $O(\sqrt\epsilon)$ and a bounded combination of the other letter indicators, since $J$ is now the colour lift. On those letters $f=-z_0$ and the indicator pairings are $O(\epsilon)$ by $J^*Z=I+O(\epsilon)$.

For a fixed small $a>0$,

```math
 \mathcal E(f)\ge a^{-1}\langle f,(I-e^{aS})f\rangle
 \ge \frac{1-B(a)_{ii}}{a}\|f\|_2^2
             -C_a(\epsilon+\sqrt\epsilon\|f\|_2)
```

where $`B(a)_{ii}`$ is the target return probability. In fact the part of $`f`$ outside letter $`i`$ has norm $`O(\sqrt\epsilon)`$. With $`f_i=\mathcal E_i f`$, kernel positivity and symmetry give
$`\langle f_i,e^{aS}f_i\rangle\le\langle f_i^2,e^{aS}c\rangle`$.
On $`i`$ the latter semigroup column equals $`B(a)_{ii}+O_2(\sqrt\epsilon)`$ by (4), and $`\|f_i^2\|_2\le C\|f\|_2`$. Now $`(1-B(a)_{ii})/a\to r'`$ as $a\downarrow0$. Choose $a$ to approximate $r'$ within a small fraction of $\theta$, absorb the cross term and use $`\|z_0-c\|_2^2=O(\epsilon)`$ to obtain (K21).

Use $z(t)=e^{r't/2}e^{tL_s/2}c$, $`b(t)=\|c\|_2^2-\|z(t)\|_2^2`$ and $`m=\max_{0\le t\le T} b(t)\ge0`$. Then

```math
 \|z(t)-c\|_2^2=2b(t/2)-b(t),\qquad
 b'(t)=\mathcal E(z(t))-r'\|z(t)\|_2^2 .
```

The function $b$ is concave by the spectral theorem on the letter. By (K21),
$b'(t)-\theta b(t)\ge-2\theta m-C_\theta\epsilon$. Fix $\theta T$ sufficiently small and integrate the derivative of $e^{-\theta t}b(t)$ from a maximum to $T$. This gives $b(T)\ge m/2-C_T\epsilon$. Concavity and $b(0)=0$ then give $\sup_{t\le T}|b(t)|\le C_T(m+\epsilon)$. Thus $`\|z(t)-z_0\|_2^2\le C_T(m+\epsilon)`$. In the expansion preceding (K21) integrate the identity for $b'(t)$ to get

```math
       \int_0^T\|z(t)-z_0\|_D^2dt\le C_T(m+\epsilon).
```

The sum of $e^{-r_iT}b_i(T)$ over letters is $h_0(T)-h_s(T)+O(\xi)$ by the one-time masses. Hence $h(T)-h_0(T)\le C_T\epsilon$ and the sum of the maxima is bounded by $C_T(\epsilon+(h_0(T)-h(T))_+)$. The columns $\psi_i=T^{-1}\int_0^T z_i(t)dt$ satisfy (K13) with this value of $\rho$ up to a fixed factor. Apply K.5. At $\epsilon=0$ the oriented output agrees at all times by Proposition 1a, or in the Markov case by (4) at zero error using the pair laws. Thus (K1) holds also on the boundary. $\square$

### K.8. Sharp errors even when an additional observation is exact

We give two ways of reading the same perturbation. With one white state and two black states it preserves the visible switch rate and changes the probability of an entirely black record. With three black states we can also make the **total** probability of no switch at one prescribed duration agree exactly. In both cases the target generator $Q$ is symmetric with uniform stationary measure. The black states have pairwise rates one, and the white state connects to them at respective rates $1,2$ or $1,2,3$ in both directions. Write $P$ for the white stationary mass, $f$ for the black indicator and $u$ for a unit vector supported on black with $\langle u,f\rangle=0$. Fix a small constant $\kappa>0$.

**Grid error alone.** Split the white state into two equally weighted sites. On the old space and the single normalized white contrast take the self-adjoint generator

```math
 \begin{pmatrix}
 Q-\kappa^2 uu^*/R & \kappa u\\  \kappa u^* &-R
 \end{pmatrix}. \qquad\text{(K22)}
```

It kills the constant. For large $R$ the white pair has positive density from the contrast, of order $R$. The other off-diagonals are uniformly small perturbations of positive densities for small $\kappa$. Both letter indicators are orthogonal to $u$, so $v=v_0$ exactly. The all-white probability is unchanged at every duration.

On starting a unit column on the old space, denote the evolved column by $(a(t),b(t))$. Then

```math
 b(t)=\kappa\int_0^t e^{-R(t-z)}u^*a(z)\,dz
     =\kappa u^*a(t)/R+O(R^{-2}+e^{-Rt}/R).
```

Indeed contraction gives $b=O(1/R)$ from the integral and the equation for $a$ gives $a'=O(1)$, so we may integrate by parts. The term of order $1/R$ cancels the perturbation in the equation for $a$. The integrated error on a bounded interval is $O(R^{-2})$. Thus the old-space compression of the semigroup is $e^{tQ}+O(R^{-2})$, and both off-diagonal blocks are $O(R^{-1})$ by symmetry. Letter projections preserve the two summands. A product between old-space endpoints uses either no cross terms or at least two. This gives joint TV error $O(R^{-2})$ at any fixed number of times within a bounded interval.

**Dissipation alone with exact samples.** Use the integer-time blocks of D.1–D.2, with the terminal speed $S$ above a sufficiently large fixed lower bound. In this construction $S$ denotes that scalar. Set

```math
 H=(-R)\oplus\bigoplus_{j< J}H_j\oplus(-S),\qquad
 y=\frac{\kappa}{R}\begin{pmatrix}1\\(t_j b_j)_{j< J}\\\sqrt{w_J}\end{pmatrix},
 \qquad
 x=\frac{\kappa}{R}\begin{pmatrix}1\\(t_j b_j)_{j< J}\\-\sqrt{w_J}\end{pmatrix}.
```

Then $x^*e^{kH}y=0$ at every integer $k\ge0$ by (D3), and $d_R=-x^*Hy=\kappa^2/R+O(R^{-2})$ by (D4).

Represent each coordinate by the normalized contrast of a pair of white sites of equal weight within the pair. For each coordinate in block $j$ use pair mass $\mu_l=t_j^2 R_j^2/R^2$, and for the terminal coordinate use $\mu_l=w_J S^2/R^2$. These are auxiliary pairs of speeds $R_l=R_j$ or $S$. Give the first contrast an ordinary pair with the remaining mass $\mu_b$. In particular

$$
       \sum_{l\ {\rm auxiliary}}\mu_l(1+R_l)=O(R^{-2}),\qquad
       \mu_b=P-O(R^{-2}) .
$$

Use the $g_l$ of D.4 on the pair means, with $P'=P$ and no special site zero. On their span take the symmetric matrix $M$ given within a block by

$$
 M_{il}=2\big((H_j)_{il}+(H_j)_{li}\big)\quad(i\ne l),\qquad
 M_{ii}=-R_i/2-\sum_{l\ne i}M_{il}.
$$

Take zero between blocks and $-S/2$ at the terminal coordinate. By the construction in D.1, each off-diagonal row and column sum of $H_j$ is at most $(1/32+1/1024)R_j$ (one forward link and the weighted last row). Thus each off-diagonal row sum of $M$ is at most $R_i/5$.

Extend $x,y$ by zero on these means, put $\mathcal H=H\oplus M$, and use (D5) with $`X=-u x^*`$, $`Y=y u^*`$, and $Q$ in the target block. All the added coordinates are in white, so (D3) and the invariant subspace argument of D.3 give exact sampled words. The transformed generator kills the constant on both sides and its blocks are

```math
 \begin{aligned}
 K_{11}&=Q-d_R u u^*,&
 K_{12}&=u(-\mathcal H^*x)^*+(Qu)x^*,\\  K_{21}&=(-\mathcal H y)u^*+y u^*(Q-d_R u u^*),&
 K_{22}&=\mathcal H+Y K_{12}.
 \end{aligned} \qquad\text{(K23)}
```

We verify the signs and cost. Before the transformation the old target block has bounded density, strictly positive between distinct old sites. On white its constant part is a fixed negative diagonal density. Between different white pairs $i,l$, expanding the mean basis of D.4 gives a term $d_l R_i/2$ for an auxiliary endpoint $i$ and $d_i R_l/2$ for an auxiliary endpoint $l$. This uses equal masses in each block and its row and column sums $-R_i/2$. The double subtraction costs $O(\sum_l\mu_l R_l)=O(R^{-2})$ with the sum over auxiliary pairs. When both indices are in the same block there is also $`(M_{il}\pm(H_j)_{il})/\mu_l`$ in the density according to the signs. This term is nonnegative and comparable in both directions whenever nonzero. Within one auxiliary pair the opposite-site coefficient $`(M_{ll}-H_{ll})/\mu_l`$ is at least $R_l/(5\mu_l)$, and within the ordinary pair one gains $R/\mu_b$. As the $d_l$ in D.4 are bounded above and away from zero, choosing the terminal speed sufficiently large leaves a uniform positive lower bound on all off-diagonals and bounded directional ratios.

In actual function values $x,y$ are $O(\kappa/R)$ on the ordinary pair and $O(\kappa/R_l)$ on auxiliary pairs. Consequently $`\mathcal H^*x,\mathcal H y`$ are uniformly $`O(\kappa)`$, using the row and column bounds and identical masses within each block. Equation (K23) changes densities by at most $`C(\kappa+\kappa^2)`$ and preserves the preceding signs and ratios for small fixed $`\kappa`$. Total flow touching auxiliary pairs is $`O(R^{-2})`$, since their point exits are $`O(1+R_l)`$ by the diagonal entries. Away from those pairs $`K_{12}-K_{21}^*`$ has density $O(R^{-2})$, since $x=y$ and $\mathcal H^* x=\mathcal H y$ there. The ordinary contrast part of $Y K_{12}$ is symmetric there and $K_{11}$ is symmetric. Hence the dissipation is $O(R^{-2})$ by bounded ratios on the auxiliary edges and the squared-difference estimate on the other edges.

For both letter indicators $c$, $u^*c=0$. Therefore $v=v_0$ and for all real $t\ge0$

$$
 e^{tK}c=(e^{tQ}c,\ Y e^{tQ}c),\qquad
 c^*e^{tK}=(c^*e^{tQ},-c^*e^{tQ}X).
$$

At three arbitrary times the middle letter projection on the added coordinates is zero or the identity, and $XY=0$. All such laws agree exactly. At four black readings with gaps $a,t,b$, both internal projections remove every added coordinate. The difference is
$\langle f,e^{aQ}u\rangle(x^*e^{tH}y)\langle u,e^{bQ} f\rangle$.
With two black sites the outer factors have nonzero derivatives at zero, as does the middle one by the formula for $d_R$. Thus some four-time laws differ.

**A black interval.** In either construction let $L$ be the target restriction to black and put $d_R=\kappa^2/R$ in (K22). The probability of an entirely black interval of length $t$ differs from its target value by

```math
 \begin{aligned}
 \langle f,(e^{t(L-d_R u u^*)}-e^{tL})f\rangle
     &=-d_R I_u(t)+O_U(R^{-2}),\\  I_u(t)&=\int_0^t g_u(z)g_u(t-z)\,dz,\qquad
 g_u(z)=\langle u,e^{zL} f\rangle .
 \end{aligned} \qquad\text{(K24)}
```

This is Duhamel expanded twice, uniformly over $t\le U$ and the unit sphere. For (K23) the probability of an entirely white interval differs by only $O_U(R^{-2})$. Indeed in the white compression the old diagonal is unchanged and the cross blocks with the old white coordinate are $O(1/R)$ in operator norm because only multiples of $x,y$ remain there. The full white compression and each diagonal compression generate contractions by dissipativity. Two Duhamel insertions are necessary to return to the old white coordinate. For (K22) the white probability agrees exactly.

With two black sites $g_u$ is a nonzero multiple of the difference of two real exponentials. The eigenvalues are distinct, $g_u(0)=0$ and $g_u'(0)\ne0$. Hence $I_u(U)>0$ for every $U>0$. This gives a path gap of order $1/R$ by (K1) and (K24) while $v=v_0$.

With three black sites $L=\mathbf1\mathbf1^\top-\mathrm{diag}(4,5,6)$ in ordinary coordinates. No eigenvector is perpendicular to $f$, since it would then be an eigenvector of the diagonal matrix with distinct entries and have zero sum. Thus the three eigenvalues are simple and $f$ is cyclic on black. In particular the target dimension is four by invariance under $L$ on this letter. There is a unit $u_+$ perpendicular to $f$ with $I_{u_+}(T)>0$, by using a difference of just two of the three exponentials. Take a unit $u_-$ perpendicular to both $f$ and $e^{(T/2)L}f$. The nonzero combination $g_{u_-}$ has zeros at $0,T/2$. A nonzero combination of three distinct real exponentials has at most two zeros counting multiplicities, by division by one exponential followed by Rolle's theorem and the corresponding fact for two exponentials. Both zeros are simple, so $g_{u_-}(z)g_{u_-}(T-z)<0$ for $0< z< T$ except at the midpoint. Thus $I_{u_-}(T)<0$.

At each sufficiently large $R$, vary $u$ continuously on the unit circle perpendicular to $f$ in black. By (K24) and the white estimate, the two signs force an intermediate $u_R$ with $h(T)=h_0(T)$ exactly. For every unit $u$ on this circle, analyticity and cyclicity imply a fixed nonzero sign of $g_u$ just to the right of zero, so $\max_{0\le t\le U}I_u(t)>0$. This maximum is continuous in $u$ and has a strictly positive minimum on the circle. The probability of an entirely black subinterval therefore gives $\mathcal D_U\ge c_U/R$ even for $u_R$.

For any small error budget choose $R$ a sufficiently large constant times its inverse square root. This proves sharpness of the $\sqrt\xi$ and $\sqrt s$ orders separately for both bounds in (K1), even imposing $v=v_0$ and $h(T)=h_0(T)$ together. For $\xi$ the construction uses five states in the four-state target example and is reversible. For $s$ every sampled word is exact, every triple of times agrees, and $O((\log(1/s))^2)$ states suffice by (D4). This state order is necessary to retain a gap at least $c_U\sqrt s$ under exact samples by (C1).

For the linear switch excess term let $\Delta\downarrow0$ and take the machines of Theorem F separately at each $\Delta$, with limiting switch excess $\Delta$. Choose them far enough along their respective sequences for $s\le\Delta^2$, $v-v_0$ between $\Delta/2$ and $2\Delta$, and the path gaps at $U,T$ between half and twice their positive limiting values $1-e^{-\Delta U/2}$ and $1-e^{-\Delta T/2}$, respectively. The Markov version of (K1) then forces $h_0(T)-h(T)\ge c\Delta$. Its upper bound is the path gap at $T$. This also proves sharpness of the linear deficit term. In the Markov case a common small reduction of both rates of a symmetric two-state target gives linear error in $\xi$ with neither positive switch excess nor no-switch deficit. This follows from the nonzero derivative of the two-time return probability and the matrix exponential bound on a fixed grid. In the three-cycle mixture of Section 2.2 the switch rates agree, both equal to $2(a_++a_-)/3$. At a fixed lag in $(0,\min(U,\tau/2)]$ the return probability gap is a positive multiple of the mixture weight, by the same cosine formula. Thus the linear term in $s$ in the switch-count bound is needed even with exact samples.

### K.9. Enclosing a cancellation with five states

Take the four-state target of K.8 and the reversible split (K22), with $R=32$ and $\kappa=1/4$. The white pair has individual masses $1/8$, contrast values $\pm2$ and internal rate $(R-6)/2$ in both directions. On black put $u=2a/|a|$ in ordinary coordinates, for a nonzero real triple $a$ of sum zero. Then $`\|u\|_{L^2(\pi)}=1`$ and all entries of $u$ are bounded by two in absolute value. Each rate from white to black loses at most $1/4$ from a baseline of at least one. In reverse the loss is at most $1/8$ from a baseline of at least $1/2$. A black-to-black rate loses at most $d_R=\kappa^2/R=1/512$ from one. These bounds hold along the entire continuous interpolation below.

The function **silent_interval** uses eight directions. The first two are the first and second differences $(1,0,-1)$ and $(1,-2,1)$. To vary the relative size of the two consecutive differences it uses $(j,-2j-1,j+1)$ for every $j=1,\ldots,6$. For each it encloses the no-switch deficit at duration one by applying Section 10.5's **exponential_action** to the black matrices $L$ and $L-d_R aa^\top/|a|^2$ on the column of ones, then summing with weights $1/4$. The white probabilities cancel exactly. The signs in this order are $+,+,+,-,-,+,+,+$. In particular with $a=(1,-1-p,p)$, the deficits at $p=2$ and $p=3/2$ are in $[45499,45500]$ and $[-6257,-6256]$, respectively, in units of $10^{-12}$. There is a value strictly between these two settings where $h(1)=h_0(1)$ and $v=v_0$.

For every $3/2\le p\le2$, both matrix exponentials, paired between $u$ and the black indicator $f$, give functions zero at the origin with derivative

$$
     -\frac{p-1}{2\sqrt{1+(1+p)^2+p^2}}\le-\frac1{4\sqrt{14}}<-1/16 .
$$

Their second derivatives have absolute value at most $64$ by contraction and the operator norm bound $8$ for both black generators. For $0\le z\le t=1/1024$ the two functions are therefore at most $-z/32$. The exact Duhamel formula for the deficit on this shorter interval uses the product of the two functions at $z$ and $t-z$. It gives the strictly positive lower bound $d_R t^3/(6\cdot32^2)=1/(6\cdot 2^{49})$, including at the setting where the longer deficit vanishes. This uses a sign change and a uniform bound on the whole parameter interval, so no numerical choice of an exact zero is required.

[Continue to Appendices L–O](PROOF-8.md)
