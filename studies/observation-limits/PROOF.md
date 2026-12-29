# Identification from low-order marginals of a binary equilibrium process

**Continued in**

<a name="finite-precision"></a><a name="prediction-from-the-measured-marginals"></a><a name="how-close-is-the-triple-model-on-this-schedule"></a><a name="repeating-the-four-site-calculation-on-all-110-states"></a><a name="a-reproducible-finite-substitute"></a><a name="certified-arithmetic"></a><a name="representing-the-target"></a><a name="checking-the-angular-rules"></a><a name="ranks-and-coefficients"></a><a name="checking-kernel-directions"></a><a name="separation-for-the-nine-patterns"></a><a name="a-coefficient-file-for-direct-evaluation"></a><a name="a-numerical-prediction-bound-at-an-unobserved-gap"></a><a name="using-the-interval-functions"></a><a name="why-the-measured-pairs-alone-cannot-predict-this-gap"></a><a name="resolution-after-retaining-only-the-rounded-score"></a><a name="if-every-report-must-be-a-law"></a><a name="checking-positive-matrices-in-batches"></a><a name="four-coordinate-tests"></a><a name="witness-format"></a><a name="four-readings-with-a-longer-schedule"></a><a name="what-is-already-determined-by-the-gram-matrix"></a><a name="the-candidates-opposite-color-rates"></a><a name="separating-the-two-sides-of-the-square"></a><a name="separating-the-sine-at-0-from-the-waiting-copies"></a><a name="the-last-waiting-color"></a><a name="relation-to-earlier-results"></a>[Finite precision, longer schedules and prior work](PROOF-2.md)

[Overview](README.md)

## Statements

A particle carries a phase. The observer sees only its color. How much of the joint law of the colors forces the phase dynamics in every equilibrium realization?

Call the number of readings in a marginal its **order**. Fix the [target process](#the-target) below. Its law is identified by a set of probabilities if every candidate agreeing on those probabilities has the target color law. This definition compares a candidate to the specified target. It does not require identification of arbitrary pairs of candidates or of the entire hidden state.

All models are stationary Markov processes on standard Borel spaces with the color a measurable function of the current state. Use the stationary $L^2$ inner product. There is no rank bound on candidates.

- **Sampled equilibrium** uses a reversible one-step Markov operator $P$ with $0\le P\le I$ in quadratic-form order. The conclusion concerns the entire color law on the grid.
- **Continuous-time equilibrium** uses a strongly continuous self-adjoint Markov semigroup $P_t$. Its samples satisfy the preceding assumptions since $P_\tau=P_{\tau/2}^2$. The conclusion concerns all real times. Agreement then [forces a circle heat coordinate](#what-the-continuous-time-law-forces) in each of four regions.

The main results distinguish order, number of patterns and accuracy.

1. **Free timing.** One irreducible reversible [110-state continuous-time chain](#a-single-finite-model-for-every-triple) matches every marginal at up to three arbitrary real times. For every positive spacing, [all marginals of order at most four on 67 consecutive sites](PROOF-2.md#four-readings-with-a-longer-schedule) identify the law in continuous-time equilibrium. Thus four is the minimum order with free timing. The site count is sufficient.
2. **Eleven prescribed times.** Put $\tau=2^{-12}$ and $`S=\tau\{0,2,4,6,8,9,10,12,14,16,18\}`$. All marginals through order seven on $S$, together with [nine specified eight-site probabilities](#words-and-patterns), [identify the law](#why-the-nine-patterns-suffice) in both classes with their respective conclusions. One linear combination of those probabilities and a constant, nonnegative on the sampled class, suffices by its vanishing.
3. **Minimum pattern count.** With all lower orders on $S$ supplied, [every choice of eight or fewer eight-site patterns fails](#exhausting-all-choices-below-nine) in the sampled class. The [counterexamples](#turning-word-vectors-into-genuine-finite-chains) use at most 4,142 states, with positive definite reversible steps and strictly positive transition entries. Even the full sampled target has a 4,102-state realization in this class. Hence nine is the minimum in this class. The counterexamples need not admit a continuous-time equilibrium realization.
4. **Precision.** In continuous-time equilibrium, errors of size $`\epsilon`$ in the probabilities of part 2 give [prediction errors](PROOF-2.md#prediction-from-the-measured-marginals) of order at most $\epsilon$ at fixed order on a bounded interval. Retaining only the exact statistic allows errors of order $\sqrt{\epsilon}$. [Finite equilibrium chains](PROOF-2.md#a-reproducible-finite-substitute) approximate the signal arbitrarily well.

The [direct weight certificate](PROOF-2.md#a-coefficient-file-for-direct-evaluation) proves the finite assertion for part 2 independently of the compressed files. Part 3 also needs the [matrix certificates](PROOF-2.md#checking-positive-matrices-in-batches). The [worked example](#reading-one-lower-bound-witness) uses one record. For part 4, the [gap of eleven steps](PROOF-2.md#a-numerical-prediction-bound-at-an-unobserved-gap) gives a numerical bound, and the [two reporting rules](PROOF-2.md#resolution-after-retaining-only-the-rounded-score) give different resolution thresholds for a known pair. The [prior-work comparison](PROOF-2.md#relation-to-earlier-results) treats rank, positivity and extension.

### Why the candidate classes differ

For a concrete instance of the distinction in [Jia's reversible embedding criterion, Theorem 5](https://arxiv.org/pdf/1605.03502#page=7), consider

```math
 P=\frac1{24}\begin{pmatrix}17&6&1\\6&12&6\\1&6&17\end{pmatrix}.
```

Every entry is positive. Orthogonal eigenvectors $(1,1,1),(1,0,-1),(1,-2,1)$ have eigenvalues $1,2/3,1/4$. A real logarithm commutes with $P$, so on these simple real eigenspaces it must act by the real logarithms of those eigenvalues. Its entry in row 1 and column 3, numbering from 1, is $\log(27/32)/6<0$. Thus there is no continuous-time Markov generator on those three states with this step. This illustration concerns a specified transition matrix. For four of our actual counterexamples we [test the color law itself](#why-the-four-omission-examples-cannot-run-in-continuous-time), allowing even a different hidden space.

## The target

Write $\theta=2\pi(\sqrt 2-1)$. Places 0 through 3 carry circles of circumference $2\pi$. On each, the generator within the circle is $\partial_x^2$. Each of the two neighboring places in the cycle receives rate one. Transport preserves phase, except that the edge from 3 to 0 adds $\theta$ and its reverse subtracts it. At 0 there are three more destinations, the point leaves 4, 5 and 6, with respective rates $b_j(x)/6$ where

$$
 b_1=1-\cos x,\qquad b_2=(1-\cos x)^2,\qquad b_3=6-b_1-b_2.
$$

Leaf $3+j$ returns at rate one with phase density $b_j/\bar b_j$ relative to normalized uniform measure. Here bars denote uniform averages. The baseline mass $\mu$ gives each circle uniform mass $1/5$ and each leaf mass $\bar b_j/30$. These choices balance all flows.

Write $R=(3,2,2,2,1,1,1)$ for the total exit rates. At original place $v$, multiply **all** the preceding rates, including the diffusion coefficient, by $a_v=d_v/(2R_v)$, where $d_v=4^{v+1}$. Add a private waiting copy of that place, entered at rate $D_v=d_v/2$ and left at rate one. Its phase stays fixed and is returned unchanged. Give the original and waiting places the measures $\mu_v/a_v$ and $R_v\mu_v$ respectively and normalize the whole measure to obtain $\pi$. Detailed balance still holds. Original places 0 and 2 have color A. The other original places have color B. Each waiting copy has the opposite color to its original.

Let $Q$ denote the generator, $K_t=\exp(tQ)$ and $K=K_\tau$. Let $E$ multiply by the indicator $f$ of A. All computations of word probabilities stay in the real space $V$ of dimension $2(4\cdot5+3)=46$. Use the following basis on each circle, extended by zero off its place,

$$
 1,\quad \cos x,\quad \sin x,\quad \cos 2x,\quad \sin 2x .
$$

Use a constant at each point and the same bases on the waiting copies. In these coordinates the stationary inner product is diagonal. For a place of mass $p$ the constant has weight $p$ and each sine or cosine has weight $p/2$. We use ordinary coordinates for solving linear relations and the stationary inner product for Gram matrices. The total exit rate from each place is phase independent and each $b_j$ has degree at most two. Thus $Q$ and both color projections preserve $V$. The only fixed vectors of $K$ in $V$ are constants. Indeed, zero Dirichlet energy makes each circle function constant and forces equality across every edge. All eigenvalues of $K|_V$ are strictly positive.

## A single finite model for every triple

For $t,u\ge 0$ the probability of A at $0,t,t+u$ is

$$
 \langle K_t f,E K_u f\rangle.
$$

Lower orders and inclusion-exclusion give every other assignment. A triple thus needs the evolution of $f$ and inner products with one color filter.

### Why two sine contributions cancel

For $k=1,2$ let $B_k$ be the compression of $Q$ to frequency $k$ on the four circles and their waiting copies. This self-adjoint operator commutes with the quarter turn $J$ on every cosine-sine pair, $J\cos(kx)=\sin(kx)$. Let $c$ denote the cosine at place 0 and $C_k$ the real span of $B_k^j c$ for $j\ge0$. Then $C_k\perp JC_k$. Move powers to one side in the inner product and use $J^*=-J$ and commutation. Moreover $B_k+I$ is invertible. In its homogeneous equation the waiting rows force the original entries to vanish, then the original rows force the waiting entries to vanish. Its inverse sends $c$ to the waiting cosine at 0 divided by $D_0$. The inverse preserves $C_k$ by finite dimensionality.

Consequently both sine entries at 0 vanish on $C_k$. In $B_k g$ with $g\in C_k$, the sine entry at 0 also vanishes. The two neighboring sine contributions in the frame of 0 therefore sum to zero. All coupling between place constants and frequency $k$ uses only $c$. So the span of the place constants and $C_1,C_2$ contains $f$ and is invariant under $Q$.

### Finite phase variables

Let $X_1,X_2$ be independent, each with the unique mean-zero law $\mu_k$ on its indicated pair,

```math
 X_1\in\{-3/4,2/3\},\qquad X_2\in\{-1/3,3/2\}.
```

Both have second moment $1/2$. Use them at 0, replacing the two cosines. The leaf numerators are now

$$
 1-X_1,\qquad 3/2-2X_1+X_2/2,\qquad 7/2+3X_1-X_2/2 .
$$

Their minima are $1/3,0,1/2$, their sum is six, and their means are unchanged. For $k=1,2$ put $\rho_k=\cos(k\theta)$ and $\sigma_k=\sin(k\theta)$. Independently for the two frequencies, draw

$$
 {\cal L}(Y_k\mid X_k=x)=\rho_k\delta_x+(1-\rho_k)\mu_k.
$$

All entries are positive. The smaller atom of $\mu_1$ has mass $8/17$, and $\rho_1>-8/9$ since $1/2<\pi-\theta<3/5$ and $\cos(1/2)<8/9$. Also $0<\rho_2<1$. Each pair is exchangeable.

At 1, 2 and 3 use the full joint law of the two pairs. Replace cosines and sines there by

$$
 C=X_k,\qquad S=(\rho_kX_k-Y_k)/\sigma_k .
$$

These coordinates have zero means, equal second moments $1/2$ and zero cross moment. In the frame rotated by $k\theta$ they become

$$
 \rho_k C-\sigma_k S=Y_k,\qquad
 \sigma_k C+\rho_k S=(X_k-\rho_k Y_k)/\sigma_k .
$$

The unrotated sine has zero conditional mean given the two $X$ variables. The rotated sine has zero conditional mean given the two $Y$ variables.

### Dynamics and verification

Keep the place masses, colors, clocks and waiting rules. At 0 resample each $X_k$ from its marginal at rate $a_0 k^2$. At each of 1, 2 and 3 resample each pair from its joint law at rate $a_v k^2$. Transport the four variables unchanged on 1–2 and 2–3. From 1 to 0 retain the two $X$ variables, and from 3 to 0 retain the two $Y$ variables. In reverse draw the four variables conditionally on those retained. Use the new leaf numerators for both outward rates and return densities. No resampling occurs while waiting.

Every resampling and every edge is reversible. Full support of resampling and positive mean exit rates imply irreducibility. The count is $2(4+3\cdot16+3)=110$. The substitutions give an isometry preserving the color projections on the space omitting the two frequencies of sine at 0 and its copy. On the invariant subspace just constructed it intertwines generators. Internal decay, waiting, leaf couplings and both unchanged edges agree term by term. Across the other two edges the cosine pulls back in the specified frame. At 0, the separate zero conditional means of the two sine contributions reproduce their zero sum. Exponentiating on this invariant subspace proves the triple assertion for arbitrary gaps.

### Exact finite check of the identities

The check also verifies these substitutions without evaluating an exponential at a list of times. Set $t=\tan(\theta/2)$, $D=1+t^2$, $B=4t(1-t^2)$. Use $\cos\theta=(1-t^2)/D$ and $\sin\theta=2t/D$. The entries of the finite generator and its unnormalized stationary masses have denominator dividing a constant times $D^3$ with numerator degree at most six. Indeed each conditional draw uses one factor of degree two and one of degree four, and the reverse conditioning divides by fixed $X$ or $Y$ marginals. The target generator fits those same bounds. The substitution matrix $J$ with the four missing sine columns set to zero has denominator $B$ and numerator degree at most four.

The code checks the balance equations, constant, colors, the weighted Gram identity on the retained columns and $Q_{\rm finite}J=JQ$ **on those columns**, with missing columns of $J$ zero on the right. The last equality is the compressed identity, sufficient on the invariant subspace proved above. After clearing denominators the degrees are at most 12 for balance, 14 for the Gram identity, 10 for the generator identity and four for the constant and colors. Equality at $t=(350+j)/100$ for $j=0,\ldots,14$ proves the identities wherever the denominators are nonzero. All evaluations use integers or fractions. Positivity at the actual angle is a separate check using the bounds on $\rho_k$.

The same evaluations specify the **exact** generator and stationary law if desired. At the first seven nodes $t_j$ the function `triple_chain(t_j)` in [examples.py](examples.py) returns an integer matrix $R_j$, integer denominator $d_j$, integer masses $p_j$ and the A indicators, using a fixed order of states. For any entry of $R_j/d_j$ or $p_j/\sum_i(p_j)_i$ call its value $g_j$. The normalizing sum of the unnormalized stationary masses is independent of $t$. Thus the required entry at the actual half-angle tangent $t$ is

```math
  \frac{1}{(1+t^2)^3}\sum_{j=0}^6(1+t_j^2)^3g_j
     \prod_{\substack{0\le m\le6\\m\ne j}}
               \frac{t-t_m}{t_j-t_m} .
```

This is polynomial interpolation after clearing the denominator of degree six. The larger set of 15 nodes checks the higher-degree identities. The [direct numerical calculation](PROOF-2.md#repeating-the-four-site-calculation-on-all-110-states) uses a separate rational approximation to $t$ with an explicit error bound.

## Words and patterns

Set $`O=\{1,3,5,7,9\}`$ and $`D_*=\{2,4,6,8\}`$. For a finite set $u$ of nonnegative integers, its word is the function giving the conditional probability of A at all the offsets in $u$ given the starting state. The empty word is 1. In formulas we identify a set with its word. Thus $Eu$ adds 0 and $Ku$ adds 1 to every offset. For example, $`\{1,3\}`$ gives $K E K^2 f$. The candidate versions use primes and $P$ in place of $K$.

By the Markov property and reversibility the inner product of two words $u,v$ is the all-A probability on $(-u)\cup v$. An overlapping zero gives a single reading. Call the pattern of that pair $(u,v)$. Translation drops out by stationarity, reversal by self-adjointness. For positive order we can therefore label a pattern by the smaller in lexicographic order of its gap tuple and the reversed tuple. The empty word has constant probability one. Every mixed assignment follows by expanding the B indicators as $1-f$.

List the four-subsets of $O$ in lexicographic order as $h_0,\ldots,h_4$, and the three-subsets with 0 adjoined as $c_0,\ldots,c_9$. Define $h_5=O$. For a pattern of two such words shift the origin to site 9. Our nine measurements in addition to all orders through seven are

$$
 (h_i,h_i)\quad(0\le i\le4),\qquad
 (h_1,c_1),\ (h_1,c_7),\ (h_2,c_8),\ (h_3,c_6).
$$

In site units, $(h_i,h_i)$ omits $2i,9,18-2i$. For the other four pairs the omissions, in order, are $(2,14,18),(2,10,16),(4,10,14),(6,10,18)$. The four indispensable patterns will be those with $1\le i\le4$ in the symmetric list.

### Two families of words

Use the following lists, treating repeated words across lists as identical.

- $G$ consists of the subsets of $O$ of size at most three, with or without 0 adjoined. These 52 words are closed under $E$. Every $G$–$`G`$ inner product uses at most seven sites since two four-letter specifications share the center.
- $D^+$ comprises all 32 subsets of $`\{0\}\cup D_*`$. Put $`z=D_*`$ and $x=h_0$. Let $`D=D^+\setminus\{z,Ez\}`$.
- $W$ consists of $D^+$, then $h_0,\ldots,h_5$. Delete $1,f,h_5$ to get $W_0$ of length 35.
- $X$ consists of all nonempty subsets of $`\{1,3,5,7\}`$ of size at most three. The list $\mathcal T=(D,X,x,z)$ has 46 words.

The [integer checks](PROOF-2.md#certified-arithmetic) show that $G$ spans $V$ and $\mathcal T$ is a basis. Adding 1 to the offsets of any member of $\mathcal T$ gives a word in $G$ or $W$ distinct from $h_5$. The extra input $Ez$ maps to $h_5$.

The measured products do not include every pair of word lists, even at low order. For example, $`u=\{3\}`$ in $G$ and $`v=\{8\}`$ in $W$ give $\langle K^3 f,K^8 f\rangle=\langle f,K^{11}f\rangle$. No two sites of $S$ are separated by $11\tau$. The absent pair gaps within the span, in site units, are $11,13,15,17$.

Write $G,W$ also for matrices whose rows are word vectors in $V$. Fix six independent rows $N$ of relations on $G$ and coefficients $L$ with $LG=W$. In $L$ we can use the identical words of $G$ for $1,f$. Expand

$$
 Ez=\sum_{t\in\mathcal T}\alpha_t t.
$$

In formal linear combinations let $[g]=0$ for words of $G$, keeping one symbol $[w]$ for each other word of $W$. Form the two rows

$$
 v=\sum_t\alpha_t[t]-[Ez],\qquad
 d=\sum_t\alpha_t[Kt]-[h_5].
$$

For the candidate put $T=NG'$ and $Z=W'-LG'$. Rows denote vectors in the candidate Hilbert space, with matrix products against adjoints denoting Gram matrices. The actual candidate differences

$$
 H=\sum_t\alpha_t t'-(Ez)',\qquad
 H_\tau=\sum_t\alpha_t(Kt)'-h_5'=PH
$$

equal $vZ$ and $dZ$ up to linear combinations of $T$. Indeed their remaining coefficients on $G'$ are relations on $G$. In particular $Z_{h_5}$ is determined by $H_\tau,T$ and $Z|_{W_0}$. We will only need this last identity and the coefficients of the unmeasured terms.

## Why the nine patterns suffice

Form a symmetric matrix $\mathcal B$ from the Gram matrix of $`Z|_{W_0},H_\tau`$ by replacing its last diagonal by $\langle H,H_\tau\rangle$. This adds $\langle H,(P-P^2)H\rangle\ge0$. It also removes the only use of $(h_5,h_5)$. All entries are linear combinations of probabilities.

Treat the unmeasured probabilities among $`G`$–$`W`$ and $`W`$–$`W`$ products, omitting $(h_5,h_5)$, as formal variables $u$. Give equal patterns the same variable, put zero on measured entries and denote the resulting matrices by $M_{GW},M_{WW}$. Write

$$
 A(u)=N M_{GW},\qquad
 Y(u)=M_{WW}-L M_{GW}-M_{GW}^* L^* .
$$

Thus $A(u)$ records the unmeasured coefficients in $`TZ^*`$ and $`Y(u)`$ those in $`ZZ^*`$, apart from the unused diagonal. On $`\ker A`$ the unmeasured contribution $B(u)$ to $\mathcal B$ has blocks

$$
 \begin{pmatrix}
 Y|_{W_0,W_0} & (Yd^*)|_{W_0}\\
 (dY)|_{W_0} & vYd^*
 \end{pmatrix}.
$$

The coefficient of $[h_5]$ in $v$ is zero. Changes of $L$ or the extra $T$ terms in $H,H_\tau$ change the displayed map only by terms through $A$. The central finite assertion, verified below, is

$$
             A(u)=0,\quad B(u)\succeq0\quad\Longrightarrow\quad u=0. \qquad\text{(1)}
$$

If all measured probabilities agree, take $u$ to be the actual unmeasured differences from the target. Then $T=0$ since the $G$ Gram matrix agrees, and $A(u)=0$. Also $B(u)=\mathcal B$ since every target residual vanishes. Equation (1) forces every difference in the displayed products to vanish. In particular $`Z|_{W_0}=0`$ and $`H_\tau=0`$, so $Z=0$.

### Compression to one nonnegative number

The subspace $B(\ker A)$ misses the compact convex set of trace-one positive semidefinite matrices by (1). Strict separation gives $F\succ0$ orthogonal to this subspace. Indeed the separating functional must vanish on the subspace and is strictly positive on every rank-one orthogonal projection. Since the unmeasured part of $\langle F,\mathcal B\rangle$ vanishes on $\ker A$, it factors through $A$. Take a matrix $J_0$ representing this functional on the range of $A$, extended linearly to the whole space. With Frobenius inner products put

```math
 \Phi=\langle F,\mathcal B\rangle-\langle J_0,TZ^*\rangle+b\|T\|_{\rm HS}^2 .
```

The coefficients of all unmeasured terms are zero. A constant term, if present, is the coefficient of the empty event of probability one.

For clarity we give a prescription for the weights. Take orthonormal relation rows $N$ and the minimum Euclidean norm rows of $L$ solving $LG=W$, except for using the identical words for $1,f$. These choices do not affect (1). Use the exact $F\succeq m I$, $m=2^{-63}$, constructed by [projection below](PROOF-2.md#separation-for-the-nine-patterns). Expand $\langle F,\mathcal B\rangle$ in the formal unknowns using the **actual** formulas for $H,H_\tau$ including their relation terms. For its vector of unmeasured coefficients $g$, take the minimum Frobenius norm solution of $A^*J_0=g$. This equation is consistent since $g$ annihilates $\ker A$.

Put $`Z_0=Z|_{W_0}`$ and $`d_{\rm rest}=d|_{W_0}`$. Write $`H_\tau=d_{\rm rest}Z_0-Z_{h_5}+\gamma T`$ by collecting the coefficients on $G'$ in the relation basis $N$. Put

```math
 r^2=\|Z_0\|_{\rm HS}^2+\|H_\tau\|^2,\quad t=\|T\|_{\rm HS},\quad
 p=2+\|d_{\rm rest}\|_2,\quad l=\|\gamma\|_2,\quad q=\|J_0\|_F.
```

Then $`\|Z\|_{\rm HS}\le pr+lt`$. The first term in $\Phi$ is at least $mr^2$ and the absolute value of the cross term is at most $qt(pr+lt)$. Taking $b=1+ql+(qp)^2/(2m)$ yields

```math
               \Phi\ge mr^2/2+t^2\ge c(\|T\|_{\rm HS}^2+\|Z\|_{\rm HS}^2),\qquad c>0.
```

All operations here are on finite matrices over the exact reals. A different orthonormal relation basis rotates $T,\gamma$ and $J_0$ compatibly and leaves the statistic unchanged. The rounded dual matrix in the file is only an input to the projection. Substituting it directly for the exact weights would lose the cancellation. For a set of usable rounded coefficients with a rigorous error bound, see [the supplied weight file](PROOF-2.md#a-coefficient-file-for-direct-evaluation).

### Extending the agreement

If $\Phi=0$, every relation on $G$ holds on $G'$ and the map $J:G\to G'$ extends linearly to $V$ and sends $W$ to $W'$. It preserves 1, intertwines color projections by closure of $G$, and satisfies $PJ=JK$ by the basis $\mathcal T$. Thus $J^*1$ is fixed by $K$ and has mean one. Simplicity of the stationary mode gives $J^*1=1$. Applying the intertwining along each observation word proves equality of the whole grid law. Conversely, equality gives $\Phi=0$ as for the target.

In particular all $G$ inner products agree, so $J$ is isometric. If $P=P_\tau$, positive self-adjoint square roots are unique. Repeated halving gives $P_t J=J K_t$ at dyadic multiples of $\tau$. For an eigenvector $f$ of the target, $`\langle Jf,P_tJf\rangle=\|P_{t/2}Jf\|^2`$ is nonincreasing in $t$, so its exponential form extends from this dense set to every $t>0$. Expanding $`\|P_tJf-JK_tf\|^2`$ then gives $P_t J=J K_t$ for all $t\ge0$. This proves full continuous-time agreement without a logarithm on the entire candidate space.

## What the continuous-time law forces

Here is the argument linking identification to diffusion. It also proves that the finite triple model must disagree at higher order. All limits below defining actions on $V$ are finite-dimensional. Each $Jg$ is bounded because it is a linear combination of conditional probabilities.

### Locating the regions

Write $E_A=E,\ E_B=I-E$ and set

$$
 L_c=\sum_{a=A,B} E_a Q E_a,\qquad F_c=Q-L_c,\qquad
 R_w=\lim_{t\to\infty}e^t\exp(tL_c).
$$

On a main place $v$, the same-color part $L_c$ has eigenvalues $-d_v-a_vk^2$ on modes of degree $k$ (only $k=0$ at the leaves). On waiting places it acts as $-I$. Thus $R_w$ projects onto the copies. These maps preserve nonnegativity **after transport by $J$** for $F_c,\exp(tL_c),R_w$. Indeed $F_c$ is the limit of opposite-color compressions of $K_s$ divided by $s\downarrow0$. The same-color exponential is the limit of powers of $\sum_a E_a K_{t/n} E_a$. On the candidate side these are positive operations on functions at each finite stage. The closed positive cone in $L^2$ preserves the inequalities at limits.

Let $h_v^{w},o_v$ be the indicators of the waiting and main places. On the waiting indicators the operator $R_w F_c\exp(tL_c)F_c R_w$ acts diagonally with entries $D_v e^{-td_v}$. At $t=1/d_v$ the selected entry is the unique maximum. Divide by it and iterate on 1 to obtain $h_v^{w}$. Also $o_v=F_ch_v^{w}/D_v$. Their images are nonnegative, pairwise orthogonal and sum to 1, hence are indicators of an actual partition. Write $O_v$ for the image region of $o_v$.

For a mode $g$ at a main place $v$, $F_c R_w F_c$ acts by $D_v$. Apply its powers to $-C\le Jg\le C$. Since its powers on 1 have value $D_u^n$ at $O_u$ and vanish on the copies, the image $Jg$ vanishes on waiting places and at every $O_u$ with $d_u< d_v$. Applying $\exp(tL_c)$ to the same bounds removes larger $d_u$ as well, because $d_v+a_vk^2\le2d_v<4d_v$. Applying $R_w F_c$ to bounds by a multiple of the place indicator locates each waiting mode. Thus restriction to any place in $V$ corresponds under $J$ to actual restriction of functions.

### A phase, then its heat law

On each main circle let $Z,W_2$ be the images of $e^{ix},e^{2ix}$ by complex linearity. Apply $F_c$ to leaf indicators and restrict to $O_0$ to obtain nonnegativity of the images of $b_1,b_2$. A step of $F_c$ restricted to a chosen neighboring main place transports these inequalities up to positive factors. Repeated loops give every integer multiple of $\theta$. On a common full-measure set density and continuity give, for every real $\beta$,

$$
 1-\Re(e^{i\beta}Z)\ge0,\qquad
 3/2-2\Re(e^{i\beta}Z)+\tfrac12\Re(e^{2i\beta}W_2)\ge0 .
$$

The first gives $|Z|\le1$. Both conditional second moments are one by isometry, so $|Z|=1$. Setting $e^{i\beta}=\bar Z$ in the second yields $\Re(\bar Z^2 W_2)\ge1$. The second moment of $W_2$ now gives $W_2=Z^2$.

Define survival in the color on $[0,t]$ by requiring that color on a countable dense subset including both ends. The target has locally finitely many switches and a right-continuous color version. Two choices of dense set thus agree almost surely, by comparing them on their countable union and using equality of the color laws. This convention also permits adjoining any finite list of intermediate times. The Markov property gives the unnormalized endpoint semigroup for survival by concatenation. On the transported space it acts as $\exp(tL_c)$ by decreasing dyadic tests. Starting on $O_i$, survival has probability $e^{-d_i t}$ and puts all the surviving mass on $O_i$ at each specified time. Multiplying by $e^{d_i t}$ gives a Markov semigroup $S_t$ on that region. Its conditional stationary law is invariant by reversibility. With $a=a_i$,

$$
 S_t Z=e^{-at}Z,\qquad S_t Z^2=e^{-4at} Z^2 .
$$

For the phase ratio $U=\bar Z_0 Z_t$ under $S_t$, conditionally on the full starting state,

$$
 \mathbb E[U-1]=-at+O(t^2),\qquad
 \mathbb E[(U-1)^2]=-2at+O(t^2),\qquad
 \mathbb E[|U-1|^4]=6-8e^{-at}+2e^{-4at}=O(t^2).
$$

The absolute third moment is $O(t^{3/2})$ uniformly up to null sets. Binomial expansion gives $S_t Z^k=(1-ak^2t) Z^k+O_k(t^{3/2})$ for positive integers $k$. Iterate over $n$ equal subintervals using contraction in the supremum norm. The sum of errors tends to zero, giving $S_t Z^k=e^{-ak^2t} Z^k$ for all integer $k$ by conjugation. The Fourier coefficients determine the heat kernel on the circle. Iteration gives the conditional finite-dimensional laws, since the remaining survival probability depends only on the remaining length. Invariance makes all nonconstant stationary Fourier coefficients vanish. Thus the phase is uniform on each region.

In particular no finite-state equilibrium process has the full continuous-time law. This conclusion concerns the conditional coordinate at specified times and does not require a regular version of every hidden trajectory.

## Turning word vectors into genuine finite chains

A positive semidefinite word matrix alone would be too weak for a lower bound. We will construct a **single** step for every word of each counterexample, then ensure entrywise positivity and finiteness.

### Preserving every word under finite compression

First we realize **the target itself** on 4,102 states at spacing $\tau$. Use 512 equally spaced phases on each of the eight circles including waiting copies. Keep the six point states. Divide each circle's stationary mass equally among its phases, obtaining $\pi_g$. Evaluation $J$ of functions in $V$ at these states preserves the stationary inner product. Products of two of the basis functions have degree at most four and the discrete uniform average integrates all such functions exactly. Evaluation also preserves constants and both color projections.

Put $h=\tau/2$. We first build a reversible stochastic matrix $L$ with $LJ=JK_h|_V$. Separate paths by whether they visit a point state during $[0,h]$, including its endpoints.

**Paths avoiding points.** Use the circle submatrix $Q_C$ of $Q|_V$ with killing rates still in the diagonal. Its exponential $H=\exp(hQ_C)$ represents this part on the circle basis. Number the circles $0,\ldots,7$ for this construction only, originals first and then their copies in the same order. For starting and ending circles $i,j$ the phase increment is independent of the starting phase, in the sense of a subprobability kernel. The five integrals of

$$
           \phi(x)=(1,\cos x,\sin x,\cos 2x,\sin 2x)^t
$$

against this increment measure are given by entries $(0,0),(1,1),(1,2),(3,3),(3,4)$ of block $(i,j)$ of $H$ in zero-based indexing. Indeed there is no frequency mixing, and evaluation at starting phase zero picks the cosine row at each frequency. If $i=j\ge4$, first set aside the no-exit mass $\exp(-h)$ at increment zero, subtracting $\exp(-h)\phi(0)$ from the five integrals. Call the remaining vector $m_{ij}$.

For each $i\le j$ take five indices from `KNOTS` in [examples.py](examples.py), ordered by pairs lexicographically. Solve

$$
       Fz=m_{ij},\qquad F_{\cdot s}=\phi(2\pi k_s/512).
$$

All 36 systems have positive solutions by the [arithmetic check below](PROOF-2.md#checking-the-angular-rules). Use probabilities $z_s$ at increments $k_s$ modulo 512. For $i< j$ use the opposite increments for $j$ to $i$, multiplying probabilities by the ratio of place masses $p_i/p_j$. For $i=j$ average with the reflected rule. These choices reproduce the reverse moments because the killed kernel is reversible, so reversal reflects increments with exactly this mass ratio. Restore the set-aside no-exit masses. The addition formulas give the required action at **every** starting phase from the moments at zero.

**Paths visiting points.** Extend $H$ by zero on the other coordinates, giving $\tilde H$. The residual $U=K_h|_V-\tilde H$ represents the point-visiting part. Its kernel has density relative to $\pi$ given by

$$
                  B(x)^t U D_\pi^{-1}B(y)
$$

where $B$ lists the 46 basis functions and $D_\pi$ is their diagonal Gram matrix. To justify the formula on all functions, condition on successive places and jump times. Total rates depend only on place. For a circle start, the rate at the first visit to a point contributes a polynomial $b_j$ times a constant, transported backwards through rotations, heat flow and waiting. For a circle end, the last departure from a point supplies a density of the same degree transported forwards. A point erases the incoming phase, so the dependence on the two ends factors for each such history. At a point endpoint only a constant is needed. Thus the density has degree at most two separately at each circle endpoint. The sum over histories is still in this finite-dimensional space, by convergence in $L^1$ since the terms are nonnegative and the total mass is finite. Its continuous representative is nonnegative everywhere by full support. Its action on the basis determines all coefficients and gives the formula.

Use this density at grid points times the **destination** mass under $\pi_g$. Quadrature through degree four gives exactly the required action on $JV$. Symmetry of the density gives detailed balance. Adding the two parts gives $L$. It fixes 1 by the intertwining relation and has nonnegative entries. Consequently $L^2$ acts as $K$ on $JV$ and has nonnegative spectrum.

### Room for a perturbation

We need strictly positive entries, including after reserving mass on waiting states. The point leaf 6, denoted by $q$, provides a route between any two states. We first bound $`K_h(x,\{q\})`$ below.

1. In time $h/2$ reach original circle 0 using at most three jumps. From any waiting copy first return, then use a shortest route along the square or return from a leaf. The rates used are phase independent and at least $1/2$, while all total rates are at most $2^{14}$. Integrating over the ordered jump times and requiring no other jumps gives a lower bound $e^{-1}(h/4)^3/6>2^{-50}$, including starts already at 0.
2. In the remaining $h/2$ take just the jump to $q$, at elapsed time $s\in[h/4,h/2]$ in this part. Since $b_3=(1+\cos x)(4-\cos x)$, its expected rate along phase diffusion from any starting angle is at least
   $a_0(1-e^{-a_0 h/4})/2\ge h/36>2^{-19}$
   by the first heat mode, $a_0=2/3$ and $1-e^{-u}\ge u/2$ on $[0,1]$. Integrating over the interval of length $h/4$ with survival factors at least $e^{-1}>1/4$ gives probability greater than $2^{-36}$.

Thus $`K_h(x,\{q\})>2^{-86}`$ and the same holds for $L$ since the leaf indicator belongs to $V$. Reversibility shows that the contribution through $q$ at the midpoint satisfies

$$
        L(x,q)L(q,y)=L(x,q)L(y,q)\pi_g(y)/\pi_g(q)
                 \ge 2^{-172}\pi_g(y).
$$

The same argument gives $K(x,dy)\ge 2^{-172}\pi(dy)$ on the original space. The route through $q$ is disjoint from remaining without exit on a waiting circle, whose mass for the two halves is $\rho=e^{-\tau}$.

Use the step

$$
                    P_0=L^2+2^{-240}(I-JJ^*).
$$

It preserves the required action on $JV$ and makes the spectrum on its orthogonal complement strictly positive. Each place mass exceeds $2^{-22}$ by the target formula. The squared norm of the evaluation vector in an orthonormal basis of $V$ is $5/p$ on a circle of mass $p$ and $1/p$ at a point. Thus $JJ^*$ has density bounded in magnitude by $5\cdot2^{22}$ relative to $\pi_g$. Even after reserving $\rho$ on each waiting circle's diagonal, the remaining entries of $P_0$ are at least $c\pi_g(y)$ for $c=2^{-173}$. This reversible stochastic step realizes all grid words by the intertwining and the color projections.

Now take auxiliary spaces $H_A,H_B$ of at most 20 dimensions each and a self-adjoint operator $0< D_H<\rho I$ preserving the two color blocks. Choose an orthonormal eigenbasis within each block. For each eigenvector use a separate grid point on the waiting copy of circle 1 for A or 0 for B. Split that point into two states of equal stationary mass. Of its reserved diagonal mass, retain the sign with mass equal to the eigenvalue, independently redrawing the sign with equal probabilities on every other arrival at the split point. The new step acts as $P_0$ on sign-independent functions. Each normalized sign difference is an eigenvector with the prescribed eigenvalue. The new step is reversible and still has density at least $c$ relative to its split stationary measure.

Identify $V\oplus H_A\oplus H_B$ with the resulting invariant space. Its orthonormal evaluation vector has norm bounded by $`B_*=2^{16}`$. A sign difference adds $`512/p`$ to the squared norm at its own two states only, and $`(5+512)2^{22}< B_*^2`$. Extend any self-adjoint perturbation $\Delta K$ of this block by zero on the orthogonal complement. Its density has magnitude at most $`B_*^2\|\Delta K\|`$ by Cauchy–Schwarz. It suffices to have $\Delta K\mathbf1=0$ and

```math
       \|\Delta K\|<\min\{\lambda_{\min}(K|_V\oplus D_H),\ c/(2B_*^2)\}.
```

The resulting finite step has density at least $c/2$, fixes 1 and has strictly positive eigenvalues. Its word vectors are obtained inside the perturbed block because both color projections preserve it. Each auxiliary dimension has cost just one extra state.

## Four indispensable patterns

For $i=1,\ldots,4$ let $u_i$ be the word obtained from $h_i$ by subtracting one from every offset. The list consisting of

- all 16 subsets of $`\{1,3,5,7\}`$,
- the subsets of $`\{0,2,4,6,8\}`$ of size at most three and the set $`\{0,2,4,6\}`$,

with the empty word counted once, has 42 members. Adjoining $u_1,\ldots,u_4$ gives the basis $\mathcal T$ in another order. To change only pattern $(h_i,h_i)$ among the eight-site data, take $w\in V$ dual to $u_i$ in this basis. It is orthogonal to 1. With an extra unit direction $b$ of color B and any fixed $0< s<\rho$, use

$$
        K_\lambda=K|_V\oplus s I+\lambda(w\otimes b+b\otimes w)
$$

for small positive $\lambda$. The preceding construction applies with any $\lambda$ for which $`\lambda\|w\|`$ is below the stated perturbation limit, since $w$ and $b$ are orthogonal.

All subsets of $`\{0,2,4,6\}`$ and their one-step translates are orthogonal to $w$. Hence every word on $`\{0,2,4,6,8\}`$ is unchanged, by working backward in steps of two and imposing any required color at each step. For an odd-offset word a final step can add only a multiple of $b$. That multiple vanishes for three or fewer positive offsets and for all four-subsets except $h_i$. Adding the central A specification kills $b$.

Splitting any event on the eleven sites at 9, the new product from two such multiples can thus occur through order eight only for $(h_i,h_i)$. It adds $\lambda^2$ there. A half of size five can only be paired with a half of size at most three. This proves necessity of each of these four patterns even if all the other eight-site patterns are supplied.

## Sufficient conditions for a counterexample with prescribed agreements

The remaining task is to exhibit counterexamples for every choice that includes all four indispensable patterns. The following construction allows several choices to share the same witness. It gives sufficient conditions only. An unsuccessful search for a witness would imply nothing about the necessity of the patterns.

### Unknown differences and a common step

Optionally move $s$ selected $h_i$ ($i<5$) from $W_0,W$ to the known family $G$. In the remainder of this construction use $G,W,W_0$ for these modified lists. Use $6+s$ rows $N$ of relations on $G$ and $LG=W$. Form $A,Y,v,d$ as before, using zero for the measurements to keep and for every product of two known words. The diagonal $(h_5,h_5)$ remains unspecified. Impose $A(u)=0$.

For each $w\in W$ there is then a unique $a_w\in V$ with $\langle g,a_w\rangle=M_{g,w}$ for $g\in G$. Set $a_g=0$ on $G$, consistently for $1,f$. On $D^+$ we have $a_{Ew}=Ea_w$ by testing against the original 52 words closed under $E$, since inserting the central A on either side gives the same pattern. Likewise the rows for $1,f$ of $Y$ vanish and $Y(Eu,w-Ew)=0$ on $D^+$. These statements follow also by writing

$$
 Y(u,w)=M_{u,w}-\langle u,a_w\rangle-\langle a_u,w\rangle
$$

for word arguments in $W$.

We seek candidate vectors of the form

$$
              w'=(w+\lambda^2 a_w,\ \lambda n_w),\qquad
              g'=(g,0)\quad(g\in G).
$$

Write $Y_\lambda(u,w)=Y(u,w)-\lambda^2\langle a_u,a_w\rangle$. If the $n_w$ have this Gram matrix except at the unused last diagonal, all required inner products differ from the target by exactly $\lambda^2 M$. Extend $n$ linearly to formal combinations. The following two bounds will hold for all sufficiently small $\lambda>0$.

1. The Gram matrix of the $n_w$ for $w\in W_0$ stays bounded and uniformly positive definite. Vectors for $1,f$ are zero. Color projection on the auxiliary space sends $n_w$ to $n_{Ew}$ on $D^+$. In particular $`\|n_v\|`$ stays bounded away from zero since $[Ez]$ has coefficient $-1$.
2. There is a color-preserving $0< D_H<\rho I$ with least eigenvalue bounded away from zero and $n_d-D_H n_v=O(\lambda^2)$. The operator can be chosen after correcting the Gram matrix for the given $\lambda$.

Prescribe the step $t'\mapsto(Kt)'$ on the 46 inputs in $\mathcal T$ and the extra input $(Ez)'$. Its matrix of input-output inner products is symmetric. Shifting either word by one produces the same pattern up to translation, and no input is $h_5$. Replace the extra input by $(\sum_t\alpha_t t'-(Ez)')/\lambda$ and perform the identical operation on the outputs. The last pair now has main components $O(\lambda)$ and auxiliary components $n_v,n_d$. The inputs thus have uniformly bounded inverse on their span. The prescribed action differs from $K|_V\oplus D_H$ by $O(\lambda)$ there. If $C$ denotes the difference on this span extended by zero on its orthogonal complement and $\Pi$ the orthogonal projection onto the span, then $C\Pi=C$ and $\Pi C$ is self-adjoint. Adding $C+C^*-\Pi C$ to the baseline gives a self-adjoint extension agreeing on all inputs. It fixes 1. The realization and compression argument above applies for sufficiently small $\lambda$.

All named vectors are actual words of this same step. Indeed positive even offsets can be shifted back one into $X$ or $x$, and positive odd offsets back one into $D^+$. The required insertions of 0 are available on the original $G$ and $D^+$. Induction on the last offset gives the assertion. An event of at most eight readings fits the product of two such words about 9. Assign a specified center to the half with fewer positive offsets, which then has at most three positive offsets. An event without the center allows a four-by-four split. The unused five-by-five product is never needed. The function `split_at_nine` verifies these choices for all 1,981 subsets through size eight including the empty set, giving 778 classes including the constant. Thus all required probabilities agree. The grid law changes because some $W_0$ word has a nonzero auxiliary component, whereas equality of the full law would preserve its linear dependence on $G$ by equality of Gram matrices.

### A common small eigenvalue

Require

$$
     Y|_{W_0}\succ0,\qquad
     Y(w,d-\delta v)=0\quad(w\in W_0),\qquad 0<\delta<\rho. \qquad\text{(2)}
$$

For small $\lambda$, realize $`Y_\lambda|_{W_0}`$ by a basis and prescribe $`n_{h_5}`$ by its inner products with that basis. The 15 vectors $n_{Eu}$ and the 15 vectors $n_u-n_{Eu}$, for nonempty $u\subset D_*$, span orthogonal subspaces. Use the projection onto the former, assigning any leftover directions to B. Equation (2) gives $n_d-\delta n_v=O(\lambda^2)$ by testing against the whole basis. Indeed all tested inner products are $O(\lambda^2)$ and the least eigenvalue of the Gram matrix stays bounded away from zero. Take $D_H=\delta I$.

For solving the equalities at $\delta=0$, note the following rank bounds valid for every $\delta$.

- The original six relations split into three per color. Each color has 26 spanning words for a 23-dimensional space by replacing each unrestricted word and its A version by the A and B versions. Against the 15 words per color in $D^+$ this gives at most 90 conditions. Against the remaining $6-s$ words it gives at most $6(6-s)$ more. The additional $s$ relations give at most $s(36-s)$ conditions since $1,f$ are already fixed.
- Thus $A$ has rank at most $126+30s-s^2$. With the $35-s$ equations in (2) the bound is $161+29s-s^2$. Adding four specified zero coordinates raises this bound by at most four.

If the bound is attained at zero, the independent rows stay independent for small positive $\delta$ and still span all equations. Correct the residual of the solution at zero using a continuous right inverse of these rows. The correction tends to zero, preserving strict positivity. This is the only continuation in $\delta$ used here.

### Separate memory in each color

For the remaining choices set $s=0$. We need more freedom than in (2). In $W_0$ change basis to the following three lists.

- $R_A$ consists of $[Eu]$ for nonempty $u\subset D_*$.
- $R_B$ consists of $[u]-[Eu]$ for the same $u$.
- $F$ consists of the five $[h_i]$, $i<5$.

The $R_A,R_B$ cross block is zero. Split the symmetric $F,F$ block of $Y$ into two summands and the $F$ entries of $z=Y(\cdot,d)$ into two summands. This uses 20 free scalars. On each list $R_c,F$ use its assigned summands and the original remaining entries to obtain $Y_c,z_c$. Let $v_c$ be the coefficients of $v$ on that list in the changed basis. It suffices to have

```math
 \begin{pmatrix}Y_c& z_c\\ z_c^*&r v_c z_c\end{pmatrix}\succ0
 \quad (c=A,B),\qquad r=4095/4096<\rho. \qquad\text{(3)}
```

Make the $Y_\lambda$ correction in both $Y$ and $z$, assigning the changes to the shared entries to one color. Cross-color orthogonality survives, and both inequalities remain strict for small $\lambda$. For each color realize its corrected $Y_c$ by an independent basis, then its corrected $z_c$ by a vector $d_c$ with those inner products. Realize an $F$ symbol by the direct sum of its two vectors. Set $n_{h_5}$ so $n_d=d_A\oplus d_B$ using the coefficient $-1$ of $[h_5]$ in $d$. This reproduces all required inner products, and the principal block on $W_0$ is positive definite. The Schur complement gives $`\|d_c\|^2< r\langle H_c,d_c\rangle`$ for $H_c$ the component of $n_v$ in color $c$.

For each such $\lambda$, this inequality permits $0< D_c<\rho I$ with $D_c H_c=d_c$. Write $`e=H_c/\|H_c\|`$ and $`d_c/\|H_c\|=a e+b`$ with $b\perp e$. Then $0< a<\rho$ and $`\|b\|^2< a(\rho-a)`$. Prescribe the first column $(a,b)$ with respect to $e$ and use the midpoint of $`bb^*/a`$ and $`\rho I-bb^*/(\rho-a)`$ for the remaining diagonal block. Both required Schur complements are positive. The strict inequalities at zero persist with a uniform margin for small $\lambda$. The norms of $H_c$ stay bounded and $\langle H_c,d_c\rangle$ stays bounded away from zero, so $a$ does as well. The lower Schur complement exceeds $(\rho-r)I/2$. Thus $D_H=D_A\oplus D_B$ has uniformly positive least eigenvalue and gives $n_d=D_H n_v$ exactly. This proves the second sufficient condition.

### From a strict certificate to a chain

For (2), the continuation to $\delta>0$ uses the right inverse obtained from the independent rows, for instance their transpose times the inverse of their row Gram matrix. Choose a positive $\delta$ small enough that these rows remain independent, $Y|_{W_0}$ stays positive definite and $\delta<\rho$. Each construction uses at most 20 auxiliary directions per color, so we can fix the grid points to split in advance. Choose $\lambda$ small enough to keep the corrected Gram blocks strictly positive and the extension within the [perturbation limit](#room-for-a-perturbation). This is possible since the evaluation bound is independent of the chosen eigenvectors of $D_H$ and the least eigenvalue of $D_H$ stays bounded away from zero. The [explicit bounds below](#common-bounds-for-all-counterexamples) give choices of both parameters for all the witnesses.

## Exhausting all choices below nine

Among the $\binom{11}{8}$ eight-site subsets, identifying each successive-gap tuple with its reverse gives 81 translation-and-reversal classes. The four indispensable classes leave 77. Smaller choices containing the four can be extended to eight, so it suffices to check $`\binom{77}{4}=1\,353\,275`$ choices. Define $\mathcal X$ to consist of the 16 classes which cannot be written as $(h_i,h_j)$ or $(h_i,c_j)$ for $0\le i,j<5$ in the former and $0\le i<5,\ 0\le j<10$ in the latter. Call the remaining 61 optional classes ordinary.

1. First keep all of $\mathcal X$ in addition to the four indispensable classes. For each $i=1,\ldots,4$ moving $h_i$ to the known family keeps all ten $(h_i,c_j)$. The four systems each have 426 variables and attain rank 189 at $\delta=0$ in (2). The four groups of ten are disjoint, as checked by forming the products of the enlarged known families. Their solutions cover $4\binom{10}{4}=840$ ordinary choices.
2. Without moving any $h_i$, there are 436 variables and 161 independent equations at zero in (2). Strictly positive solutions of this system yield a set of points on 61 coordinates. For 519,996 other four-subsets, a convex combination has the selected four coordinates zero with the four projection rows independent on the kernel. Thus the rank increases by four, allowing continuation in (2). The certificate verifies the convex combinations by minor signs below.
3. There remain $`521\,855-840-519\,996=1\,019`$ ordinary four-subsets. For a set $T$ of $q$ ordinary coordinates, the same argument covers $T$ plus any $4-q$ members of $\mathcal X$ if even one of its $\binom{61-q}{4-q}$ ordinary extensions passed. Count all subsets of the remaining 1,019. Only nine triples have all extensions unaccounted for and no smaller set does. Hence the remaining number of choices is $`1\,019+9\cdot16=1\,163`$.
4. For these choices release the extra agreements on $\mathcal X$, retaining the four actually selected. Use (3), with 452 pattern variables and 20 allocations before imposing those four constraints. There are 126 independent equalities. For 1,162 choices correct a vector on the four coordinates. For one choice remove the four coordinates in advance and solve the resulting 468-variable system. The latter choice adds $(h_1,c_7),(h_2,c_0),(h_3,c_9),(h_4,c_6)$. Both procedures produce strictly positive matrices in (3).

These constructive certificates along with the four separate omissions cover all choices. No step uses an unsuccessful numerical separation as evidence of impossibility.

### Removing one of the nine

There is a useful way to read the signs of the [score weights](PROOF-2.md#a-coefficient-file-for-direct-evaluation). Keep every lower order and **eight of our chosen nine** at the target values. For any sampled candidate with a different grid law, the remaining all-A probability must

- **increase** if the pattern is one of the five symmetric pairs $(h_i,h_i)$,
- **decrease** if it is one of the other four.

Indeed write $\Delta$ for that one change. The exact score is then $\beta_i\Delta>0$ for the corresponding coefficient $\beta_i$, by subtracting its zero target value. All nine coefficient signs are determined by the published integers. Their magnitudes after division by $2^{208}$ exceed $2^{-50}$, whereas the entire coefficient error is below $2^{-185}$. The positive ones are exactly the symmetric five. This argument constrains all candidates, including those outside the finite constructions.

Each strict direction occurs. The four [indispensable patterns](#four-indispensable-patterns) can each change by $\lambda^2$ even with all other eight-site probabilities supplied. To find the remaining five certificates, number the optional patterns of our design in this order,

$$
 (h_0,h_0),\quad(h_1,c_1),\quad(h_1,c_7),\quad(h_2,c_8),\quad(h_3,c_6).
$$

Remove each in turn, retaining the other four along with the indispensable four. The [hull file](hulls.json.xz) has records $504266,355723,355720,355741,358631$ in this order, counting from zero in `sets`. The last three use eight, five and eight points respectively. For the first two use [split records](split.json.xz) $762,1065$ respectively, counting from zero in `cases`. The verifier derives these positions from the four retained gap tuples. The common bound gives a strict change in each case since eight of the nine probabilities are fixed. This is necessity **within the chosen nine**. Necessity with all 80 alternatives available is established here for the four indispensable patterns.

### Reading one lower-bound witness

The case with its own system in step 4 can be checked separately. Take the four indispensable patterns. For the other four, omit $(4,16,18)$, $(8,10,18)$, $(6,10,12)$ and $(2,10,16)$ from the eleven sites, respectively. Among the 77 optional classes these have zero-based indices $3,39,57,76$ in lexicographic gap order. In the study directory run

    python -B -c "from verify import certify_example; certify_example()"

This uses the single `separate` record of [split.json.xz](split.json.xz). The system fixes eight of the 456 pattern coordinates and adds the 20 color allocations. Its vector has 468 entries. The [direct check](PROOF-2.md#checking-kernel-directions) makes the 126 independent equalities exact while keeping the two blocks in (3) positive definite. The all-A event on $2,4,6,8,10,12,14,16$ has seven equal gaps of length two. This is the class $(h_0,h_0)$, coordinate 250 of the unknowns in this system. Its stored numerator $b$ satisfies

$$
         2^{247}+2^{95}< b<2^{248}-2^{95}.
$$

Divide by $2^{280}$ and allow the correction of less than $2^{-185}$. The resulting coordinate lies between $2^{-33}$ and $2^{-32}$. Hence the [chain construction](#from-a-strict-certificate-to-a-chain) gives, for all sufficiently small positive $\lambda$, a finite reversible step preserving every lower-order probability and all eight specified patterns, while increasing this other probability by strictly between $\lambda^2 2^{-33}$ and $\lambda^2 2^{-32}$. The bound is relative to the perturbation parameter. It gives no fixed positive resolution at which all such alternatives can be distinguished.

#### A fixed perturbation for this example

Use $\lambda=2^{-2000}$. The probability increase just proved is then between $2^{-4033}$ and $2^{-4032}$. This example uses [4,142 states](#common-bounds-for-all-counterexamples). The construction specifies the matrix by its action on an invariant space and its complement. There is no need to store its entries.

The increase is much smaller than the rounding interval used to compute a target word. Its sign comes from the exact identity $\lambda^2 M$ for the change of each prescribed product. We enclose the coefficient of $\lambda^2$ before multiplying by that known positive number. Subtracting two rounded word probabilities would give no sign information at this scale.

### Common bounds for all counterexamples

The same $\lambda=2^{-2000}$ works for every choice in the lower bound. For the witnesses using (2), take $\delta=2^{-600}$. We give the estimates so that the passage from a strict matrix inequality to a Markov step needs no search for small parameters. The [arithmetic checks](PROOF-2.md#certified-arithmetic) establish the finite input bounds used here.

**Margins from the files.** Correct the stored direct vectors and kernel columns by Euclidean projection onto the exact kernels, as justified by the [inverse bounds](PROOF-2.md#ranks-and-coefficients). For the direct witnesses the corrected entries have magnitude below two and the positive matrices exceed $2^{-120}I$. Indeed the direct check subtracts $2^{-115}I$ and the correction costs less than $42\cdot 2^{-137}$ in operator norm.

For the other cases, after the [positive matrix checks](PROOF-2.md#checking-positive-matrices-in-batches) and [four-coordinate tests](PROOF-2.md#four-coordinate-tests), the transformed matrices exceed $2^{-46}I$ since

$$
  2^{-42}-42(2^{-50}+2^{-51}+513\cdot2^{-57})>2^{-46}.
$$

The congruence matrix has maximum absolute row sum below $2^8$, hence Euclidean norm below $`\sqrt{42}\,2^8<2^{11}`$. Before congruence these matrices exceed $2^{-68}I$. The bound persists under convex combinations. There are at most 350 corrected kernel columns with entries below $2^{60}+1$ in magnitude. Their multipliers have magnitude at most $1/8$ in the common system and below $1/4$ after correction in the split system. Thus vectors of pattern coordinates, with allocations if present, have maximum entries in magnitude below $2^{66}$ in (2) and $2^{67}$ in (3).

**Continuing (2).** Use the maximum absolute row sum norm in this step. At $\delta=0$ there is a right inverse below $2^{34}$ for the selected independent equalities. On a face this suffices. For a four-coordinate test we must also preserve the selected coordinate zeros. Choose four of its exact kernel vectors $x_i$ with a nonzero projected determinant as certified by the sign test. Put $X=(x_1,\ldots,x_4)$, let $P_4$ select the four coordinates and let $D_4$ carry the positive row scalings, at most one. The entries of $D_4P_4X$ have magnitude below five and the absolute determinant exceeds $2^{-76}$ after allowing for the rounding error. Its inverse has norm below $4\cdot6\cdot5^3\cdot2^{76}<2^{88}$ by cofactors. Hence

```math
       B_4=X(D_4P_4X)^{-1}D_4,\qquad \|B_4\|<2^{156}
```

is a right inverse for $P_4$ with image in the original kernel. If $B$ is the earlier right inverse, use $By+B_4(z-P_4By)$ on right sides $y,z$. This gives a right inverse of norm below $2^{200}$ for all the selected rows together.

Each row of the exact matrix map has absolute sum below $2^{48}$ by the computed bound $2^{47}$ and the coefficient errors. Changing $\delta$ from zero changes the equations by less than $2^{73}\delta$ in norm since $`\|v\|_1<2^{25}`$. Multiplying by the right inverse costs less than $2^{273}\delta<1/2$. Thus the equations retain their full allowed rank, with a right inverse below $2^{201}$ by geometric series. Correcting the vector at zero to satisfy the new equations costs less than $2^{201+73+66}\delta=2^{-260}$ per entry. The matrix change in Euclidean norm is below $35\cdot 2^{48-260}<2^{-206}$. Consequently the matrix in (2) exceeds $2^{-121}I$ at the chosen positive $\delta$.

**Correcting the Gram matrices.** From here use Euclidean operator norms, with the stationary norm on $V$. All entries of the chosen vectors have magnitude below $2^{70}$. Thus the positive matrices in (2) and (3) have norm below $42\cdot2^{48+70}<2^{130}$. Each whole place or copy has stationary mass above $2^{-22}$ by the target formula. In the coordinate basis the stationary inner product therefore has diagonal matrix $D_\pi\succ 2^{-23}I$. The entries of $G D_\pi a_w$ have magnitude below $2^{70}$. With the left inverse of $G$ having row norm below $2^{80}$ we obtain
$`\|a_w\|_V\le\sqrt{46}\,2^{150}2^{23/2}<2^{170}`$.

Apply the correction $Y_\lambda=Y-\lambda^2(\langle a_u,a_w\rangle)_{u,w}$. In the split system assign all changes of shared entries to A. A change of color basis uses at most two symbols per vector, so the norm bound on a combination of the $a_w$ for one such symbol is $2^{171}$. For the combination using $d$ the bound is $2^{195}$ from $`\|d\|_1<2^{25}`$. Consequently the principal entries change by at most $2^{342}\lambda^2$ and the last column above the diagonal in (3) by at most $2^{366}\lambda^2$. Since $`\|v_c\|_1<2^{26}`$, the last diagonal changes by at most $2^{392}\lambda^2$. The operator norm changes in (2) and (3) are below $2^{400}\lambda^2$. Each corrected matrix is between $2^{-122}I$ and $2^{131}I$.

**Auxiliary operator.** In either case the vectors for $W_0$ have norms below $2^{67}$, allowing for two color components. Their combination $n_v$ therefore has norm below $2^{92}$.

- In (2) the coefficient of $[Ez]$ in $v$ is $-1$, so $`\|n_v\|>2^{-61}`$. Use $D_H=\delta I$. The inner products of $n_d-\delta n_v$ with the basis are bounded by $2^{366}\lambda^2$ in magnitude, from the corrections to $Y(w,d-\delta v)$ using $`\|a_w\|_V<2^{170}`$ and $`\|a_{d-\delta v}\|_V<2^{196}`$. Here $a$ acts linearly on formal combinations. The inverse basis norm is below $2^{61}$, giving $`\|n_d-D_H n_v\|<2^{430}\lambda^2`$.
- In (3) apply the midpoint formula directly to the corrected blocks. We have $`2^{-122}< r\langle H_c,d_c\rangle<\|H_c\|^2`$, so $`\|n_v\|>2^{-61}`$ and $`a=\langle H_c,d_c\rangle/\|H_c\|^2>2^{-320}`$. The lower Schur complement exceeds $(\rho-r)I/2>2^{-27}I$ since $\exp(-\tau)>1-\tau+\tau^2/3$. The unit lower triangular factor in the block factorization of $D_c$ has inverse of norm at most $`1+\|b\|/a<2^{161}`$. This gives $D_c\succ2^{-642}I$. Here $n_d=D_Hn_v$.

Thus $D_H\succ2^{-700}I$. Also $K|_V\succ2^{-32}I$ since $Q/2^{16}$ has maximum absolute row sum below one.

**Extension of the step.** Let $I_\lambda,O_\lambda$ be the input and output matrices of 47 columns after [rescaling the extra pair](#unknown-differences-and-a-common-step). Compare with $`I_*`$ having the 46 basis vectors in $`V`$ followed by $`(0,n_v)`$ in the auxiliary space, using the current $`n_v`$. Its inverse on its span has norm below $`2^{120}`$ by the basis inverse bound $`2^{100}`$ in maximum row norm, the factor $`\sqrt{46}\,2^{23/2}`$ for coordinate conversion and the lower bound on $`\|n_v\|`$. Put $`O_*=(K|_V\oplus D_H)I_*`$. We have

```math
 \max(\|I_\lambda-I_*\|,\|O_\lambda-O_*\|)<2^{205}\lambda .
```

Indeed the ordinary columns avoid $h_5$ and change by at most $2^{170}\lambda^2+2^{67}\lambda$. The rescaled last pair changes by at most $2^{195}\lambda+2^{430}\lambda^2$ per column. Sum the squared bounds over the 47 columns. The inverse on the actual input span has norm below $2^{121}$. Hence the prescribed difference on that span has norm below $`2^{206}\lambda\,2^{121}`$. Its self-adjoint extension costs at most a factor three, giving $`\|\Delta K\|<2^{330}\lambda`$.

For a missing indispensable pattern the one extra direction suffices. Take its eigenvalue to be $1/2$. The dual vector $w$ has norm below $2^{120}$ by the same basis inverse bound, so this perturbation also satisfies the displayed norm bound.

**State counts.** The [finite construction](#preserving-every-word-under-finite-compression) uses 4,102 states before adding auxiliary directions. For a missing indispensable pattern it uses 4,103. In (2) there are $35-s$ extra states, 15 of color A and the rest of color B, giving 4,136 for $s=1$ or 4,137 for $s=0$. In (3) there are 20 in each color, giving 4,142. The [perturbation limit](#room-for-a-perturbation) is at least $2^{-700}$ since $c/(2B_*^2)=2^{-206}$. This exceeds $2^{330}\lambda$. These are sizes of explicit realizations.

**Where a probability changes.** For every construction one of the nine specified eight-site probabilities differs by more than $2^{-4203}$. For a missing indispensable pattern we already know the change is $\lambda^2$. For (2) or (3) take the word $`\{0,2\}`$ in $W_0$. Its auxiliary component has squared norm greater than $\lambda^2 2^{-122}$, by the diagonal bound in (2) or the A block of (3). The same is true of its residual in $Z_0$ since the original $G$ has no auxiliary part. The [score matrix](PROOF-2.md#a-coefficient-file-for-direct-evaluation) satisfies $C\succ 2^{-66} I$ and the nonconstant absolute weight sum is below $`20\,871+2^{-185}<2^{15}`$ by (5) and the [rounded norm](PROOF-2.md#resolution-after-retaining-only-the-rounded-score). Thus the score exceeds $\lambda^2 2^{-188}$. Since all lower orders agree, the largest discrepancy among the nine must exceed $\lambda^2 2^{-203}=2^{-4203}$. This guarantee concerns the particular witnesses chosen here. Taking yet smaller perturbations can make changes arbitrarily small.

## Why the four omission examples cannot run in continuous time

There are two different extension questions. A particular step may have no generator on its state space. Its **color law** might still come from a different continuous-time process. For the [four indispensable patterns](#four-indispensable-patterns) we can rule out even this second possibility in equilibrium. Use the choices $s=1/2$, $\lambda=2^{-2000}$ above. None of the four resulting grid laws has a continuous-time equilibrium realization on any hidden state space in our class. This says nothing about other candidates matching only the measured probabilities.

### What an extension would have to preserve

Work on $V\oplus\mathbb R b$ with the perturbed step $K_\lambda$ and A projection $E\oplus0$, still written $E$. The grid words span this space. Indeed the 46 words of $\mathcal T$ are unchanged and $h_i$ acquires exactly $\lambda b$ in example $i$. The finite compression preserves their inner products and all subsequent words. If the entire color law on the grid extended to continuous-time equilibrium, all word inner products would transfer to the extension by reversibility. This gives an isometry intertwining the step, the color projections and the constant. By repeated positive square roots it intertwines the full semigroup with the exponential of

$$
          Q_\lambda=\tau^{-1}\log K_\lambda
$$

on this 47-dimensional space. Write $L_\lambda=E Q_\lambda E+(I-E)Q_\lambda(I-E)$ and $F_\lambda=Q_\lambda-L_\lambda$. Under the isometry the operators $\exp(tL_\lambda)$ and $F_\lambda$ preserve nonnegative functions in the image for $t\ge0$, by the same products and short-time limits as in [locating the regions](#locating-the-regions).

The idea is to select two different A waiting places using these positive operations, then require A throughout a long intervening time. We will get a strictly negative inner product. The original waiting indicators themselves need not be nonnegative under the isometry, so we will approximate them by actual positive operations.

### Which waiting places to use

Use $p_v=h_v^w$ for the waiting indicator at leaf $v$. For $r\ge0$ put $T_r=(1+r)(K|_V+rI)^{-1}$. Let $w_i$ be the four dual vectors $w$ above, in order $i=1,2,3,4$. For each $i$ choose the following pair $(j,k)$ of leaf indices in the same order,

$$
                  (4,6),\quad(5,6),\quad(5,6),\quad(5,6).
$$

For every $r\ge0$ the two numbers $\langle p_j,T_r w_i\rangle$ and $\langle p_k,T_r w_i\rangle$ both have magnitude greater than one and have the same sign. The common signs are $+,-,+,+$ respectively.

Here is the sign certificate. The command

    python -B -c "from verify import certify_waiting; certify_waiting()"

uses just the Python files. Let $M$ contain the coordinate rows of $\mathcal T$ in program order. Write $Y$ for columns $27,28,29,45$ of $M^{-1}$, starting at zero. These are the dual coordinates, so $x^*Y_{\cdot i}=\langle x,w_i\rangle$ for coordinate columns $x$. In these coordinates $K|_V$ acts on the dual side by its ordinary transpose. With $R=I-(K|_V)^{\mathsf T}$ the desired four dual columns are

$$
          \sum_{n=0}^\infty (1+r)^{-n} Z_n,\qquad Z_n=R^nY .
$$

Use maximum absolute row sums and the [word and inverse bounds](PROOF-2.md#ranks-and-coefficients). The dyadic proposal $\widehat Y$ has norm below $2^{90}$ and residual below $2^{-380}$ against the computed matrix. Thus the error is below $2^{100}(2^{-380}+46\cdot 2^{120}/S_0)<2^{-270}$. The computed $R$ has error below $2^{12}/S_0$ and both norms are below $63/64$. Round each multiplication down at $1/S_0$. Every computed matrix through index 64 has norm below $2^{90}$, so all errors through that index are below $2^{-270}+64(2^{102}+4)/S_0<2^{-260}$. The computed $Z_{64}$ has norm below one, bounding the entire true tail from index 64 by 128. In each indicated row and column the signed initial entry exceeds the sum of the absolute computed entries at indices 1 through 63 by more than $2^{16}$. This proves the signs and magnitudes uniformly.

### The long interval

Fix $i$ and use $w=w_i$. Put $L_{\lambda,A}=L_\lambda|_A$. This color contains no auxiliary direction. The logarithm integral for a positive matrix $D$ is
$`\log D=\int_0^\infty((1+r)^{-1}I-(D+rI)^{-1})\,dr`$, by the scalar identity and diagonalization. Taking the Schur complement of the one-dimensional part in the resolvent gives exactly

```math
 L_{\lambda,A}=L_{0,A}-\lambda^2 G_\lambda,\qquad
 G_\lambda=\frac1{\tau}\int_0^\infty
 \frac{(E y_r)\otimes(E y_r)}
 {1/2+r-\lambda^2\langle w,y_r\rangle}\,dr,\qquad
 y_r=(K|_V+rI)^{-1}w .
```

Use stationary Hilbert norms from here on. Since $`\|w\|<2^{120}`$ and $`K|_V\succ 2^{-32}I`$, the denominator is greater than $`1/4+r`$. In particular $`G_\lambda\succeq0`$ and
$`\|G_\lambda\|<2^{12}\cdot4\cdot2^{240}\int_0^\infty(2^{-32}+r)^{-2}dr=2^{286}`$.
The sign certificate makes the integrand for $\langle p_j,G_\lambda p_k\rangle$ positive for every $r$. On $[0,1]$ each factor in the numerator has magnitude greater than $1/2$ and the denominator is below two. Hence $\langle p_j,G_\lambda p_k\rangle>1$.

Let $U_\lambda(t)=\exp(t(L_{\lambda,A}+I))$. This is a contraction, since $L_{0,A}\le-I$. At zero perturbation it fixes both indicators. Apply the integral formula for the difference of exponentials twice. With $t=2^{1000}$,

```math
 \left|\langle p_j,U_\lambda(t)p_k\rangle
       +t\lambda^2\langle p_j,G_\lambda p_k\rangle\right|
 \le (t\lambda^2\|G_\lambda\|)^2/2 <2^{-5400}.
```

Indeed the zeroth term vanishes by disjoint support, the term with one insertion is constant in the integration variable and both semigroups in the remainder are contractions. The inner product is therefore below $-2^{-3000}+2^{-5400}$.

### Replacing the indicators by positive operations

For $v=j,k$ put $m_v=D_v e^{-1}>1$, $N=2^{14}$ and use a variable perturbation $z$ in place of $\lambda$. Take

$$
 \Omega_z=\exp(4096(L_z+I)),\qquad
 A_v(z)=m_v^{-1} E \Omega_z F_z\exp(L_z/d_v)F_z \Omega_z E,\qquad
 q_v(z)=A_v(z)^N f.
$$

For the putative extension, each $q_v(\lambda)$ maps to a nonnegative function by the operations at the start of this section. We claim $`\|q_v(\lambda)-p_v\|<2^{-3300}`$.

Let $P_w$ be the projection onto the waiting modes of $V$. On the auxiliary line $Q_0$ acts by $-\log(2)/\tau$. Thus $`\|\Omega_0-P_w\|\le e^{-3\cdot4096}<2^{-12000}`$. Replace both $\Omega_0$ factors in $A_v(0)$ by $P_w$ to obtain $B_v$. On an A waiting mode of index $\ell$ and frequency $\kappa$ this acts by

$$
      \frac{D_\ell}{D_v}
      \exp\big(1-(d_\ell+a_\ell\kappa^2)/d_v\big).
$$

It is zero off the A waiting modes. Its norm is one and the only direction with eigenvalue one is $p_v$, since $v$ is a point leaf. The other eigenvalues are at most $2/3$ by $x e^{1-x}$ at $x\le1/4$ or $x\ge4$. Consequently $`\|B_v^N f-p_v\|\le(2/3)^N<2^{-8000}`$. Also $`\|F_0\|<2^{16}`$ by the bound on $Q$ and the block formula. Replacing the two projections by $\Omega_0$ costs below $2^{-11960}$ in operator norm, hence below $2^{-11940}$ after $N$ powers by telescoping.

To quantify the change of the powers, extend the same logarithm integral to $|z|\le2^{-300}$. Its resolvent series converges there because $`|z|\|w\|2^{32}<1/2`$. Subtraction at zero gives the analytic estimate

```math
 \|Q_z-Q_0\|\le \tau^{-1}2|z|\|w\|\int_0^\infty(2^{-32}+r)^{-2}dr
                \le 2^{165}|z|\le 2^{-135}.
```

The diagonal and off-diagonal parts each satisfy the same bound. The exponentials in $A_v(z)$ differ from their values at zero by less than $2^{-122}$, using $e^{4096\cdot 2^{-135}}-1$ by expansion around a contraction semigroup. Each exponential has norm below two and $`\|F_z\|<2^{17}`$. Subtracting one factor at a time gives $`\|A_v(z)-B_v\|<2^{-70}`$, so $`\|q_v(z)\|\le(1+2^{-70})^N<2`$. Reflection of $b$ conjugates the operators at $z$ to those at $-z$ and acts trivially on A. Thus $q_v$ is even. The Cauchy coefficient bound gives

```math
      \|q_v(\lambda)-q_v(0)\|\le
       2\sum_{a\ge1}(2^{300}\lambda)^{2a}<2^{-3397}.
```

Together these estimates prove the claim. Replacing both indicators in the long-interval inner product costs below $3\cdot2^{-3300}$ by contraction, so

$$
                \langle q_j(\lambda),U_\lambda(t)q_k(\lambda)\rangle<0 .
$$

This contradicts positivity under the hypothesized isometry. The four examples defeat identification on the grid in the sampled class, yet their full grid laws are excluded in continuous-time equilibrium. The argument makes no extension claim about the witnesses using (2) or (3).

[Continue to Finite precision, longer schedules and prior work](PROOF-2.md)
