# Identification from low-order marginals of a binary equilibrium process

[Overview](README.md)

## Statements

A particle carries a phase. The observer sees only its color. How much of the joint law of the colors forces the phase dynamics in every equilibrium realization?

Call the number of readings in a marginal its **order**. Fix the [target process](#the-target) below. Its law is identified by a set of probabilities if every candidate agreeing on those probabilities has the target color law. This definition compares a candidate to the specified target. It does not require identification of arbitrary pairs of candidates or of the entire hidden state.

All models are stationary Markov processes on standard Borel spaces with the color a measurable function of the current state. Use the stationary $L^2$ inner product. There is no rank bound on candidates.

- **Sampled equilibrium** uses a reversible one-step Markov operator $P$ with $0\le P\le I$ in quadratic-form order. The conclusion concerns the entire color law on the grid.
- **Continuous-time equilibrium** uses a strongly continuous self-adjoint Markov semigroup $P_t$. Its samples satisfy the preceding assumptions since $P_\tau=P_{\tau/2}^2$. The conclusion concerns all real times. Agreement then [forces a circle heat coordinate](#what-the-continuous-time-law-forces) in each of four regions.

The main results distinguish order, number of patterns and accuracy.

1. **Free timing.** One irreducible reversible [110-state continuous-time chain](#a-single-finite-model-for-every-triple) matches every marginal at up to three arbitrary real times. For every positive spacing, [all marginals of order at most four on 67 consecutive sites](#four-readings-with-a-longer-schedule) identify the law in continuous-time equilibrium. Thus four is the minimum order with free timing. The site count is sufficient.
2. **Eleven prescribed times.** Put $\tau=2^{-12}$ and $S=\tau\{0,2,4,6,8,9,10,12,14,16,18\}$. All marginals through order seven on $S$, together with [nine specified eight-site probabilities](#words-and-patterns), [identify the law](#why-the-nine-patterns-suffice) in both classes with their respective conclusions. One linear combination of those probabilities and a constant, nonnegative on the sampled class, suffices by its vanishing.
3. **Minimum pattern count.** With all lower orders on $S$ supplied, [every choice of eight or fewer eight-site patterns fails](#exhausting-all-choices-below-nine) in the sampled class. The [counterexamples](#turning-word-vectors-into-genuine-finite-chains) use at most 4,142 states, with positive definite reversible steps and strictly positive transition entries. Even the full sampled target has a 4,102-state realization in this class. Hence nine is the minimum in this class. The counterexamples need not admit a continuous-time equilibrium realization.
4. **Precision.** In continuous-time equilibrium, errors of size $\epsilon$ in the probabilities of part 2 give [prediction errors of order at most $\epsilon$](#prediction-from-the-measured-marginals) at fixed order on a bounded interval. Retaining only the exact statistic allows errors of order $\sqrt{\epsilon}$. [Finite equilibrium chains](#a-reproducible-finite-substitute) approximate the signal arbitrarily well.

The [direct weight certificate](#a-coefficient-file-for-direct-evaluation) proves the finite assertion for part 2 independently of the compressed files. Part 3 also needs the [matrix certificates](#checking-positive-matrices-in-batches). The [worked example](#reading-one-lower-bound-witness) uses one record. For part 4, the [gap of eleven steps](#a-numerical-prediction-bound-at-an-unobserved-gap) gives a numerical bound, and the [two reporting rules](#resolution-after-retaining-only-the-rounded-score) give different resolution thresholds for a known pair. The [prior-work comparison](#relation-to-earlier-results) treats rank, positivity and extension.

### Why the candidate classes differ

For a concrete instance of the distinction in [Jia's reversible embedding criterion, Theorem 5](https://arxiv.org/pdf/1605.03502#page=7), consider

$$
 P=\frac1{24}\begin{pmatrix}17&6&1\\6&12&6\\1&6&17\end{pmatrix}.
$$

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

$$
 X_1\in\{-3/4,2/3\},\qquad X_2\in\{-1/3,3/2\}.
$$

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

$$
  \frac{1}{(1+t^2)^3}\sum_{j=0}^6(1+t_j^2)^3g_j
     \prod_{\substack{0\le m\le6\\m\ne j}}
               \frac{t-t_m}{t_j-t_m} .
$$

This is polynomial interpolation after clearing the denominator of degree six. The larger set of 15 nodes checks the higher-degree identities. The [direct numerical calculation](#repeating-the-four-site-calculation-on-all-110-states) uses a separate rational approximation to $t$ with an explicit error bound.

## Words and patterns

Set $O=\{1,3,5,7,9\}$ and $D_*=\{2,4,6,8\}$. For a finite set $u$ of nonnegative integers, its word is the function giving the conditional probability of A at all the offsets in $u$ given the starting state. The empty word is 1. In formulas we identify a set with its word. Thus $Eu$ adds 0 and $Ku$ adds 1 to every offset. For example, $\{1,3\}$ gives $K E K^2 f$. The candidate versions use primes and $P$ in place of $K$.

By the Markov property and reversibility the inner product of two words $u,v$ is the all-A probability on $(-u)\cup v$. An overlapping zero gives a single reading. Call the pattern of that pair $(u,v)$. Translation drops out by stationarity, reversal by self-adjointness. For positive order we can therefore label a pattern by the smaller in lexicographic order of its gap tuple and the reversed tuple. The empty word has constant probability one. Every mixed assignment follows by expanding the B indicators as $1-f$.

List the four-subsets of $O$ in lexicographic order as $h_0,\ldots,h_4$, and the three-subsets with 0 adjoined as $c_0,\ldots,c_9$. Define $h_5=O$. For a pattern of two such words shift the origin to site 9. Our nine measurements in addition to all orders through seven are

$$
 (h_i,h_i)\quad(0\le i\le4),\qquad
 (h_1,c_1),\ (h_1,c_7),\ (h_2,c_8),\ (h_3,c_6).
$$

In site units, $(h_i,h_i)$ omits $2i,9,18-2i$. For the other four pairs the omissions, in order, are $(2,14,18),(2,10,16),(4,10,14),(6,10,18)$. The four indispensable patterns will be those with $1\le i\le4$ in the symmetric list.

### Two families of words

Use the following lists, treating repeated words across lists as identical.

- $G$ consists of the subsets of $O$ of size at most three, with or without 0 adjoined. These 52 words are closed under $E$. Every $G$–$G$ inner product uses at most seven sites since two four-letter specifications share the center.
- $D^+$ comprises all 32 subsets of $\{0\}\cup D_*$. Put $z=D_*$ and $x=h_0$. Let $D=D^+\setminus\{z,Ez\}$.
- $W$ consists of $D^+$, then $h_0,\ldots,h_5$. Delete $1,f,h_5$ to get $W_0$ of length 35.
- $X$ consists of all nonempty subsets of $\{1,3,5,7\}$ of size at most three. The list $\mathcal T=(D,X,x,z)$ has 46 words.

The [integer checks](#certified-arithmetic) show that $G$ spans $V$ and $\mathcal T$ is a basis. Adding 1 to the offsets of any member of $\mathcal T$ gives a word in $G$ or $W$ distinct from $h_5$. The extra input $Ez$ maps to $h_5$.

The measured products do not include every pair of word lists, even at low order. For example, $u=\{3\}$ in $G$ and $v=\{8\}$ in $W$ give $\langle K^3 f,K^8 f\rangle=\langle f,K^{11}f\rangle$. No two sites of $S$ are separated by $11\tau$. The absent pair gaps within the span, in site units, are $11,13,15,17$.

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

Form a symmetric matrix $\mathcal B$ from the Gram matrix of $Z|_{W_0},H_\tau$ by replacing its last diagonal by $\langle H,H_\tau\rangle$. This adds $\langle H,(P-P^2)H\rangle\ge0$. It also removes the only use of $(h_5,h_5)$. All entries are linear combinations of probabilities.

Treat the unmeasured probabilities among $G$–$W$ and $W$–$W$ products, omitting $(h_5,h_5)$, as formal variables $u$. Give equal patterns the same variable, put zero on measured entries and denote the resulting matrices by $M_{GW},M_{WW}$. Write

$$
 A(u)=N M_{GW},\qquad
 Y(u)=M_{WW}-L M_{GW}-M_{GW}^* L^* .
$$

Thus $A(u)$ records the unmeasured coefficients in $TZ^*$ and $Y(u)$ those in $ZZ^*$, apart from the unused diagonal. On $\ker A$ the unmeasured contribution $B(u)$ to $\mathcal B$ has blocks

$$
 \begin{pmatrix}
 Y|_{W_0,W_0} & (Yd^*)|_{W_0}\\
 (dY)|_{W_0} & vYd^*
 \end{pmatrix}.
$$

The coefficient of $[h_5]$ in $v$ is zero. Changes of $L$ or the extra $T$ terms in $H,H_\tau$ change the displayed map only by terms through $A$. The central finite assertion, verified below, is

$$
             A(u)=0,\quad B(u)\succeq0\quad\Longrightarrow\quad u=0.       \tag{1}
$$

If all measured probabilities agree, take $u$ to be the actual unmeasured differences from the target. Then $T=0$ since the $G$ Gram matrix agrees, and $A(u)=0$. Also $B(u)=\mathcal B$ since every target residual vanishes. Equation (1) forces every difference in the displayed products to vanish. In particular $Z|_{W_0}=0$ and $H_\tau=0$, so $Z=0$.

### Compression to one nonnegative number

The subspace $B(\ker A)$ misses the compact convex set of trace-one positive semidefinite matrices by (1). Strict separation gives $F\succ0$ orthogonal to this subspace. Indeed the separating functional must vanish on the subspace and is strictly positive on every rank-one orthogonal projection. Since the unmeasured part of $\langle F,\mathcal B\rangle$ vanishes on $\ker A$, it factors through $A$. Take a matrix $J_0$ representing this functional on the range of $A$, extended linearly to the whole space. With Frobenius inner products put

$$
 \Phi=\langle F,\mathcal B\rangle-\langle J_0,TZ^*\rangle+b\|T\|_{\rm HS}^2 .
$$

The coefficients of all unmeasured terms are zero. A constant term, if present, is the coefficient of the empty event of probability one.

For clarity we give a prescription for the weights. Take orthonormal relation rows $N$ and the minimum Euclidean norm rows of $L$ solving $LG=W$, except for using the identical words for $1,f$. These choices do not affect (1). Use the exact $F\succeq m I$, $m=2^{-63}$, constructed by [projection below](#separation-for-the-nine-patterns). Expand $\langle F,\mathcal B\rangle$ in the formal unknowns using the **actual** formulas for $H,H_\tau$ including their relation terms. For its vector of unmeasured coefficients $g$, take the minimum Frobenius norm solution of $A^*J_0=g$. This equation is consistent since $g$ annihilates $\ker A$.

Put $Z_0=Z|_{W_0}$ and $d_{\rm rest}=d|_{W_0}$. Write $H_\tau=d_{\rm rest}Z_0-Z_{h_5}+\gamma T$ by collecting the coefficients on $G'$ in the relation basis $N$. Put

$$
 r^2=\|Z_0\|_{\rm HS}^2+\|H_\tau\|^2,\quad t=\|T\|_{\rm HS},\quad
 p=2+\|d_{\rm rest}\|_2,\quad l=\|\gamma\|_2,\quad q=\|J_0\|_F.
$$

Then $\|Z\|_{\rm HS}\le pr+lt$. The first term in $\Phi$ is at least $mr^2$ and the absolute value of the cross term is at most $qt(pr+lt)$. Taking $b=1+ql+(qp)^2/(2m)$ yields

$$
               \Phi\ge mr^2/2+t^2\ge c(\|T\|_{\rm HS}^2+\|Z\|_{\rm HS}^2),\qquad c>0.
$$

All operations here are on finite matrices over the exact reals. A different orthonormal relation basis rotates $T,\gamma$ and $J_0$ compatibly and leaves the statistic unchanged. The rounded dual matrix in the file is only an input to the projection. Substituting it directly for the exact weights would lose the cancellation. For a set of usable rounded coefficients with a rigorous error bound, see [the supplied weight file](#a-coefficient-file-for-direct-evaluation).

### Extending the agreement

If $\Phi=0$, every relation on $G$ holds on $G'$ and the map $J:G\to G'$ extends linearly to $V$ and sends $W$ to $W'$. It preserves 1, intertwines color projections by closure of $G$, and satisfies $PJ=JK$ by the basis $\mathcal T$. Thus $J^*1$ is fixed by $K$ and has mean one. Simplicity of the stationary mode gives $J^*1=1$. Applying the intertwining along each observation word proves equality of the whole grid law. Conversely, equality gives $\Phi=0$ as for the target.

In particular all $G$ inner products agree, so $J$ is isometric. If $P=P_\tau$, positive self-adjoint square roots are unique. Repeated halving gives $P_t J=J K_t$ at dyadic multiples of $\tau$. For an eigenvector $f$ of the target, $\langle Jf,P_tJf\rangle=\|P_{t/2}Jf\|^2$ is nonincreasing in $t$, so its exponential form extends from this dense set to every $t>0$. Expanding $\|P_tJf-JK_tf\|^2$ then gives $P_t J=J K_t$ for all $t\ge0$. This proves full continuous-time agreement without a logarithm on the entire candidate space.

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

For a mode $g$ at a main place $v$, $F_c R_w F_c$ acts by $D_v$. Apply its powers to $-C\le Jg\le C$. Since its powers on 1 have value $D_u^n$ at $O_u$ and vanish on the copies, the image $Jg$ vanishes on waiting places and at every $O_u$ with $d_u<d_v$. Applying $\exp(tL_c)$ to the same bounds removes larger $d_u$ as well, because $d_v+a_vk^2\le2d_v<4d_v$. Applying $R_w F_c$ to bounds by a multiple of the place indicator locates each waiting mode. Thus restriction to any place in $V$ corresponds under $J$ to actual restriction of functions.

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

All 36 systems have positive solutions by the [arithmetic check below](#checking-the-angular-rules). Use probabilities $z_s$ at increments $k_s$ modulo 512. For $i<j$ use the opposite increments for $j$ to $i$, multiplying probabilities by the ratio of place masses $p_i/p_j$. For $i=j$ average with the reflected rule. These choices reproduce the reverse moments because the killed kernel is reversible, so reversal reflects increments with exactly this mass ratio. Restore the set-aside no-exit masses. The addition formulas give the required action at **every** starting phase from the moments at zero.

**Paths visiting points.** Extend $H$ by zero on the other coordinates, giving $\tilde H$. The residual $U=K_h|_V-\tilde H$ represents the point-visiting part. Its kernel has density relative to $\pi$ given by

$$
                  B(x)^t U D_\pi^{-1}B(y)
$$

where $B$ lists the 46 basis functions and $D_\pi$ is their diagonal Gram matrix. To justify the formula on all functions, condition on successive places and jump times. Total rates depend only on place. For a circle start, the rate at the first visit to a point contributes a polynomial $b_j$ times a constant, transported backwards through rotations, heat flow and waiting. For a circle end, the last departure from a point supplies a density of the same degree transported forwards. A point erases the incoming phase, so the dependence on the two ends factors for each such history. At a point endpoint only a constant is needed. Thus the density has degree at most two separately at each circle endpoint. The sum over histories is still in this finite-dimensional space, by convergence in $L^1$ since the terms are nonnegative and the total mass is finite. Its continuous representative is nonnegative everywhere by full support. Its action on the basis determines all coefficients and gives the formula.

Use this density at grid points times the **destination** mass under $\pi_g$. Quadrature through degree four gives exactly the required action on $JV$. Symmetry of the density gives detailed balance. Adding the two parts gives $L$. It fixes 1 by the intertwining relation and has nonnegative entries. Consequently $L^2$ acts as $K$ on $JV$ and has nonnegative spectrum.

### Room for a perturbation

We need strictly positive entries, including after reserving mass on waiting states. The point leaf 6, denoted by $q$, provides a route between any two states. We first bound $K_h(x,\{q\})$ below.

1. In time $h/2$ reach original circle 0 using at most three jumps. From any waiting copy first return, then use a shortest route along the square or return from a leaf. The rates used are phase independent and at least $1/2$, while all total rates are at most $2^{14}$. Integrating over the ordered jump times and requiring no other jumps gives a lower bound $e^{-1}(h/4)^3/6>2^{-50}$, including starts already at 0.
2. In the remaining $h/2$ take just the jump to $q$, at elapsed time $s\in[h/4,h/2]$ in this part. Since $b_3=(1+\cos x)(4-\cos x)$, its expected rate along phase diffusion from any starting angle is at least
   $a_0(1-e^{-a_0 h/4})/2\ge h/36>2^{-19}$
   by the first heat mode, $a_0=2/3$ and $1-e^{-u}\ge u/2$ on $[0,1]$. Integrating over the interval of length $h/4$ with survival factors at least $e^{-1}>1/4$ gives probability greater than $2^{-36}$.

Thus $K_h(x,\{q\})>2^{-86}$ and the same holds for $L$ since the leaf indicator belongs to $V$. Reversibility shows that the contribution through $q$ at the midpoint satisfies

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

Now take auxiliary spaces $H_A,H_B$ of at most 20 dimensions each and a self-adjoint operator $0<D_H<\rho I$ preserving the two color blocks. Choose an orthonormal eigenbasis within each block. For each eigenvector use a separate grid point on the waiting copy of circle 1 for A or 0 for B. Split that point into two states of equal stationary mass. Of its reserved diagonal mass, retain the sign with mass equal to the eigenvalue, independently redrawing the sign with equal probabilities on every other arrival at the split point. The new step acts as $P_0$ on sign-independent functions. Each normalized sign difference is an eigenvector with the prescribed eigenvalue. The new step is reversible and still has density at least $c$ relative to its split stationary measure.

Identify $V\oplus H_A\oplus H_B$ with the resulting invariant space. Its orthonormal evaluation vector has norm bounded by $B_*=2^{16}$. A sign difference adds $512/p$ to the squared norm at its own two states only, and $(5+512)2^{22}<B_*^2$. Extend any self-adjoint perturbation $\Delta K$ of this block by zero on the orthogonal complement. Its density has magnitude at most $B_*^2\|\Delta K\|$ by Cauchy–Schwarz. It suffices to have $\Delta K\mathbf1=0$ and

$$
       \|\Delta K\|<\min\{\lambda_{\min}(K|_V\oplus D_H),\ c/(2B_*^2)\}.
$$

The resulting finite step has density at least $c/2$, fixes 1 and has strictly positive eigenvalues. Its word vectors are obtained inside the perturbed block because both color projections preserve it. Each auxiliary dimension has cost just one extra state.

## Four indispensable patterns

For $i=1,\ldots,4$ let $u_i$ be the word obtained from $h_i$ by subtracting one from every offset. The list consisting of

- all 16 subsets of $\{1,3,5,7\}$,
- the subsets of $\{0,2,4,6,8\}$ of size at most three and the set $\{0,2,4,6\}$,

with the empty word counted once, has 42 members. Adjoining $u_1,\ldots,u_4$ gives the basis $\mathcal T$ in another order. To change only pattern $(h_i,h_i)$ among the eight-site data, take $w\in V$ dual to $u_i$ in this basis. It is orthogonal to 1. With an extra unit direction $b$ of color B and any fixed $0<s<\rho$, use

$$
        K_\lambda=K|_V\oplus s I+\lambda(w\otimes b+b\otimes w)
$$

for small positive $\lambda$. The preceding construction applies with any $\lambda$ for which $\lambda\|w\|$ is below the stated perturbation limit, since $w$ and $b$ are orthogonal.

All subsets of $\{0,2,4,6\}$ and their one-step translates are orthogonal to $w$. Hence every word on $\{0,2,4,6,8\}$ is unchanged, by working backward in steps of two and imposing any required color at each step. For an odd-offset word a final step can add only a multiple of $b$. That multiple vanishes for three or fewer positive offsets and for all four-subsets except $h_i$. Adding the central A specification kills $b$.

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

1. The Gram matrix of the $n_w$ for $w\in W_0$ stays bounded and uniformly positive definite. Vectors for $1,f$ are zero. Color projection on the auxiliary space sends $n_w$ to $n_{Ew}$ on $D^+$. In particular $\|n_v\|$ stays bounded away from zero since $[Ez]$ has coefficient $-1$.
2. There is a color-preserving $0<D_H<\rho I$ with least eigenvalue bounded away from zero and $n_d-D_H n_v=O(\lambda^2)$. The operator can be chosen after correcting the Gram matrix for the given $\lambda$.

Prescribe the step $t'\mapsto(Kt)'$ on the 46 inputs in $\mathcal T$ and the extra input $(Ez)'$. Its matrix of input-output inner products is symmetric. Shifting either word by one produces the same pattern up to translation, and no input is $h_5$. Replace the extra input by $(\sum_t\alpha_t t'-(Ez)')/\lambda$ and perform the identical operation on the outputs. The last pair now has main components $O(\lambda)$ and auxiliary components $n_v,n_d$. The inputs thus have uniformly bounded inverse on their span. The prescribed action differs from $K|_V\oplus D_H$ by $O(\lambda)$ there. If $C$ denotes the difference on this span extended by zero on its orthogonal complement and $\Pi$ the orthogonal projection onto the span, then $C\Pi=C$ and $\Pi C$ is self-adjoint. Adding $C+C^*-\Pi C$ to the baseline gives a self-adjoint extension agreeing on all inputs. It fixes 1. The realization and compression argument above applies for sufficiently small $\lambda$.

All named vectors are actual words of this same step. Indeed positive even offsets can be shifted back one into $X$ or $x$, and positive odd offsets back one into $D^+$. The required insertions of 0 are available on the original $G$ and $D^+$. Induction on the last offset gives the assertion. An event of at most eight readings fits the product of two such words about 9. Assign a specified center to the half with fewer positive offsets, which then has at most three positive offsets. An event without the center allows a four-by-four split. The unused five-by-five product is never needed. The function `split_at_nine` verifies these choices for all 1,981 subsets through size eight including the empty set, giving 778 classes including the constant. Thus all required probabilities agree. The grid law changes because some $W_0$ word has a nonzero auxiliary component, whereas equality of the full law would preserve its linear dependence on $G$ by equality of Gram matrices.

### A common small eigenvalue

Require

$$
     Y|_{W_0}\succ0,\qquad
     Y(w,d-\delta v)=0\quad(w\in W_0),\qquad 0<\delta<\rho.          \tag{2}
$$

For small $\lambda$, realize $Y_\lambda|_{W_0}$ by a basis and prescribe $n_{h_5}$ by its inner products with that basis. The 15 vectors $n_{Eu}$ and the 15 vectors $n_u-n_{Eu}$, for nonempty $u\subset D_*$, span orthogonal subspaces. Use the projection onto the former, assigning any leftover directions to B. Equation (2) gives $n_d-\delta n_v=O(\lambda^2)$ by testing against the whole basis. Indeed all tested inner products are $O(\lambda^2)$ and the least eigenvalue of the Gram matrix stays bounded away from zero. Take $D_H=\delta I$.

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

$$
 \begin{pmatrix}Y_c& z_c\\ z_c^*&r v_c z_c\end{pmatrix}\succ0
 \quad (c=A,B),\qquad r=4095/4096<\rho.                           \tag{3}
$$

Make the $Y_\lambda$ correction in both $Y$ and $z$, assigning the changes to the shared entries to one color. Cross-color orthogonality survives, and both inequalities remain strict for small $\lambda$. For each color realize its corrected $Y_c$ by an independent basis, then its corrected $z_c$ by a vector $d_c$ with those inner products. Realize an $F$ symbol by the direct sum of its two vectors. Set $n_{h_5}$ so $n_d=d_A\oplus d_B$ using the coefficient $-1$ of $[h_5]$ in $d$. This reproduces all required inner products, and the principal block on $W_0$ is positive definite. The Schur complement gives $\|d_c\|^2<r\langle H_c,d_c\rangle$ for $H_c$ the component of $n_v$ in color $c$.

For each such $\lambda$, this inequality permits $0<D_c<\rho I$ with $D_c H_c=d_c$. Write $e=H_c/\|H_c\|$ and $d_c/\|H_c\|=a e+b$ with $b\perp e$. Then $0<a<\rho$ and $\|b\|^2<a(\rho-a)$. Prescribe the first column $(a,b)$ with respect to $e$ and use the midpoint of $bb^*/a$ and $\rho I-bb^*/(\rho-a)$ for the remaining diagonal block. Both required Schur complements are positive. The strict inequalities at zero persist with a uniform margin for small $\lambda$. The norms of $H_c$ stay bounded and $\langle H_c,d_c\rangle$ stays bounded away from zero, so $a$ does as well. The lower Schur complement exceeds $(\rho-r)I/2$. Thus $D_H=D_A\oplus D_B$ has uniformly positive least eigenvalue and gives $n_d=D_H n_v$ exactly. This proves the second sufficient condition.

### From a strict certificate to a chain

For (2), the continuation to $\delta>0$ uses the right inverse obtained from the independent rows, for instance their transpose times the inverse of their row Gram matrix. Choose a positive $\delta$ small enough that these rows remain independent, $Y|_{W_0}$ stays positive definite and $\delta<\rho$. Each construction uses at most 20 auxiliary directions per color, so we can fix the grid points to split in advance. Choose $\lambda$ small enough to keep the corrected Gram blocks strictly positive and the extension within the [perturbation limit](#room-for-a-perturbation). This is possible since the evaluation bound is independent of the chosen eigenvectors of $D_H$ and the least eigenvalue of $D_H$ stays bounded away from zero. The [explicit bounds below](#common-bounds-for-all-counterexamples) give choices of both parameters for all the witnesses.

## Exhausting all choices below nine

Among the $\binom{11}{8}$ eight-site subsets, identifying each successive-gap tuple with its reverse gives 81 translation-and-reversal classes. The four indispensable classes leave 77. Smaller choices containing the four can be extended to eight, so it suffices to check $\binom{77}{4}=1\,353\,275$ choices. Define $\mathcal X$ to consist of the 16 classes which cannot be written as $(h_i,h_j)$ or $(h_i,c_j)$ for $0\le i,j<5$ in the former and $0\le i<5,\ 0\le j<10$ in the latter. Call the remaining 61 optional classes ordinary.

1. First keep all of $\mathcal X$ in addition to the four indispensable classes. For each $i=1,\ldots,4$ moving $h_i$ to the known family keeps all ten $(h_i,c_j)$. The four systems each have 426 variables and attain rank 189 at $\delta=0$ in (2). The four groups of ten are disjoint, as checked by forming the products of the enlarged known families. Their solutions cover $4\binom{10}{4}=840$ ordinary choices.
2. Without moving any $h_i$, there are 436 variables and 161 independent equations at zero in (2). Strictly positive solutions of this system yield a set of points on 61 coordinates. For 519,996 other four-subsets, a convex combination has the selected four coordinates zero with the four projection rows independent on the kernel. Thus the rank increases by four, allowing continuation in (2). The certificate verifies the convex combinations by minor signs below.
3. There remain $521\,855-840-519\,996=1\,019$ ordinary four-subsets. For a set $T$ of $q$ ordinary coordinates, the same argument covers $T$ plus any $4-q$ members of $\mathcal X$ if even one of its $\binom{61-q}{4-q}$ ordinary extensions passed. Count all subsets of the remaining 1,019. Only nine triples have all extensions unaccounted for and no smaller set does. Hence the remaining number of choices is $1\,019+9\cdot16=1\,163$.
4. For these choices release the extra agreements on $\mathcal X$, retaining the four actually selected. Use (3), with 452 pattern variables and 20 allocations before imposing those four constraints. There are 126 independent equalities. For 1,162 choices correct a vector on the four coordinates. For one choice remove the four coordinates in advance and solve the resulting 468-variable system. The latter choice adds $(h_1,c_7),(h_2,c_0),(h_3,c_9),(h_4,c_6)$. Both procedures produce strictly positive matrices in (3).

These constructive certificates along with the four separate omissions cover all choices. No step uses an unsuccessful numerical separation as evidence of impossibility.

### Removing one of the nine

There is a useful way to read the signs of the [score weights](#a-coefficient-file-for-direct-evaluation). Keep every lower order and **eight of our chosen nine** at the target values. For any sampled candidate with a different grid law, the remaining all-A probability must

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

This uses the single `separate` record of [split.json.xz](split.json.xz). The system fixes eight of the 456 pattern coordinates and adds the 20 color allocations. Its vector has 468 entries. The [direct check](#checking-kernel-directions) makes the 126 independent equalities exact while keeping the two blocks in (3) positive definite. The all-A event on $2,4,6,8,10,12,14,16$ has seven equal gaps of length two. This is the class $(h_0,h_0)$, coordinate 250 of the unknowns in this system. Its stored numerator $b$ satisfies

$$
         2^{247}+2^{95}<b<2^{248}-2^{95}.
$$

Divide by $2^{280}$ and allow the correction of less than $2^{-185}$. The resulting coordinate lies between $2^{-33}$ and $2^{-32}$. Hence the [chain construction](#from-a-strict-certificate-to-a-chain) gives, for all sufficiently small positive $\lambda$, a finite reversible step preserving every lower-order probability and all eight specified patterns, while increasing this other probability by strictly between $\lambda^2 2^{-33}$ and $\lambda^2 2^{-32}$. The bound is relative to the perturbation parameter. It gives no fixed positive resolution at which all such alternatives can be distinguished.

#### A fixed perturbation for this example

Use $\lambda=2^{-2000}$. The probability increase just proved is then between $2^{-4033}$ and $2^{-4032}$. This example uses [4,142 states](#common-bounds-for-all-counterexamples). The construction specifies the matrix by its action on an invariant space and its complement. There is no need to store its entries.

The increase is much smaller than the rounding interval used to compute a target word. Its sign comes from the exact identity $\lambda^2 M$ for the change of each prescribed product. We enclose the coefficient of $\lambda^2$ before multiplying by that known positive number. Subtracting two rounded word probabilities would give no sign information at this scale.

### Common bounds for all counterexamples

The same $\lambda=2^{-2000}$ works for every choice in the lower bound. For the witnesses using (2), take $\delta=2^{-600}$. We give the estimates so that the passage from a strict matrix inequality to a Markov step needs no search for small parameters. The [arithmetic checks](#certified-arithmetic) establish the finite input bounds used here.

**Margins from the files.** Correct the stored direct vectors and kernel columns by Euclidean projection onto the exact kernels, as justified by the [inverse bounds](#ranks-and-coefficients). For the direct witnesses the corrected entries have magnitude below two and the positive matrices exceed $2^{-120}I$. Indeed the direct check subtracts $2^{-115}I$ and the correction costs less than $42\cdot 2^{-137}$ in operator norm.

For the other cases, after the [positive matrix checks](#checking-positive-matrices-in-batches) and [four-coordinate tests](#four-coordinate-tests), the transformed matrices exceed $2^{-46}I$ since

$$
  2^{-42}-42(2^{-50}+2^{-51}+513\cdot2^{-57})>2^{-46}.
$$

The congruence matrix has maximum absolute row sum below $2^8$, hence Euclidean norm below $\sqrt{42}\,2^8<2^{11}$. Before congruence these matrices exceed $2^{-68}I$. The bound persists under convex combinations. There are at most 350 corrected kernel columns with entries below $2^{60}+1$ in magnitude. Their multipliers have magnitude at most $1/8$ in the common system and below $1/4$ after correction in the split system. Thus vectors of pattern coordinates, with allocations if present, have maximum entries in magnitude below $2^{66}$ in (2) and $2^{67}$ in (3).

**Continuing (2).** Use the maximum absolute row sum norm in this step. At $\delta=0$ there is a right inverse below $2^{34}$ for the selected independent equalities. On a face this suffices. For a four-coordinate test we must also preserve the selected coordinate zeros. Choose four of its exact kernel vectors $x_i$ with a nonzero projected determinant as certified by the sign test. Put $X=(x_1,\ldots,x_4)$, let $P_4$ select the four coordinates and let $D_4$ carry the positive row scalings, at most one. The entries of $D_4P_4X$ have magnitude below five and the absolute determinant exceeds $2^{-76}$ after allowing for the rounding error. Its inverse has norm below $4\cdot6\cdot5^3\cdot2^{76}<2^{88}$ by cofactors. Hence

$$
       B_4=X(D_4P_4X)^{-1}D_4,\qquad \|B_4\|<2^{156}
$$

is a right inverse for $P_4$ with image in the original kernel. If $B$ is the earlier right inverse, use $By+B_4(z-P_4By)$ on right sides $y,z$. This gives a right inverse of norm below $2^{200}$ for all the selected rows together.

Each row of the exact matrix map has absolute sum below $2^{48}$ by the computed bound $2^{47}$ and the coefficient errors. Changing $\delta$ from zero changes the equations by less than $2^{73}\delta$ in norm since $\|v\|_1<2^{25}$. Multiplying by the right inverse costs less than $2^{273}\delta<1/2$. Thus the equations retain their full allowed rank, with a right inverse below $2^{201}$ by geometric series. Correcting the vector at zero to satisfy the new equations costs less than $2^{201+73+66}\delta=2^{-260}$ per entry. The matrix change in Euclidean norm is below $35\cdot 2^{48-260}<2^{-206}$. Consequently the matrix in (2) exceeds $2^{-121}I$ at the chosen positive $\delta$.

**Correcting the Gram matrices.** From here use Euclidean operator norms, with the stationary norm on $V$. All entries of the chosen vectors have magnitude below $2^{70}$. Thus the positive matrices in (2) and (3) have norm below $42\cdot2^{48+70}<2^{130}$. Each whole place or copy has stationary mass above $2^{-22}$ by the target formula. In the coordinate basis the stationary inner product therefore has diagonal matrix $D_\pi\succ 2^{-23}I$. The entries of $G D_\pi a_w$ have magnitude below $2^{70}$. With the left inverse of $G$ having row norm below $2^{80}$ we obtain
$\|a_w\|_V\le\sqrt{46}\,2^{150}2^{23/2}<2^{170}$.

Apply the correction $Y_\lambda=Y-\lambda^2(\langle a_u,a_w\rangle)_{u,w}$. In the split system assign all changes of shared entries to A. A change of color basis uses at most two symbols per vector, so the norm bound on a combination of the $a_w$ for one such symbol is $2^{171}$. For the combination using $d$ the bound is $2^{195}$ from $\|d\|_1<2^{25}$. Consequently the principal entries change by at most $2^{342}\lambda^2$ and the last column above the diagonal in (3) by at most $2^{366}\lambda^2$. Since $\|v_c\|_1<2^{26}$, the last diagonal changes by at most $2^{392}\lambda^2$. The operator norm changes in (2) and (3) are below $2^{400}\lambda^2$. Each corrected matrix is between $2^{-122}I$ and $2^{131}I$.

**Auxiliary operator.** In either case the vectors for $W_0$ have norms below $2^{67}$, allowing for two color components. Their combination $n_v$ therefore has norm below $2^{92}$.

- In (2) the coefficient of $[Ez]$ in $v$ is $-1$, so $\|n_v\|>2^{-61}$. Use $D_H=\delta I$. The inner products of $n_d-\delta n_v$ with the basis are bounded by $2^{366}\lambda^2$ in magnitude, from the corrections to $Y(w,d-\delta v)$ using $\|a_w\|_V<2^{170}$ and $\|a_{d-\delta v}\|_V<2^{196}$. Here $a$ acts linearly on formal combinations. The inverse basis norm is below $2^{61}$, giving $\|n_d-D_H n_v\|<2^{430}\lambda^2$.
- In (3) apply the midpoint formula directly to the corrected blocks. We have $2^{-122}<r\langle H_c,d_c\rangle<\|H_c\|^2$, so $\|n_v\|>2^{-61}$ and $a=\langle H_c,d_c\rangle/\|H_c\|^2>2^{-320}$. The lower Schur complement exceeds $(\rho-r)I/2>2^{-27}I$ since $\exp(-\tau)>1-\tau+\tau^2/3$. The unit lower triangular factor in the block factorization of $D_c$ has inverse of norm at most $1+\|b\|/a<2^{161}$. This gives $D_c\succ2^{-642}I$. Here $n_d=D_Hn_v$.

Thus $D_H\succ2^{-700}I$. Also $K|_V\succ2^{-32}I$ since $Q/2^{16}$ has maximum absolute row sum below one.

**Extension of the step.** Let $I_\lambda,O_\lambda$ be the input and output matrices of 47 columns after [rescaling the extra pair](#unknown-differences-and-a-common-step). Compare with $I_*$ having the 46 basis vectors in $V$ followed by $(0,n_v)$ in the auxiliary space, using the current $n_v$. Its inverse on its span has norm below $2^{120}$ by the basis inverse bound $2^{100}$ in maximum row norm, the factor $\sqrt{46}\,2^{23/2}$ for coordinate conversion and the lower bound on $\|n_v\|$. Put $O_*=(K|_V\oplus D_H)I_*$. We have

$$
 \max(\|I_\lambda-I_*\|,\|O_\lambda-O_*\|)<2^{205}\lambda .
$$

Indeed the ordinary columns avoid $h_5$ and change by at most $2^{170}\lambda^2+2^{67}\lambda$. The rescaled last pair changes by at most $2^{195}\lambda+2^{430}\lambda^2$ per column. Sum the squared bounds over the 47 columns. The inverse on the actual input span has norm below $2^{121}$. Hence the prescribed difference on that span has norm below $2^{206}\lambda\,2^{121}$. Its self-adjoint extension costs at most a factor three, giving $\|\Delta K\|<2^{330}\lambda$.

For a missing indispensable pattern the one extra direction suffices. Take its eigenvalue to be $1/2$. The dual vector $w$ has norm below $2^{120}$ by the same basis inverse bound, so this perturbation also satisfies the displayed norm bound.

**State counts.** The [finite construction](#preserving-every-word-under-finite-compression) uses 4,102 states before adding auxiliary directions. For a missing indispensable pattern it uses 4,103. In (2) there are $35-s$ extra states, 15 of color A and the rest of color B, giving 4,136 for $s=1$ or 4,137 for $s=0$. In (3) there are 20 in each color, giving 4,142. The [perturbation limit](#room-for-a-perturbation) is at least $2^{-700}$ since $c/(2B_*^2)=2^{-206}$. This exceeds $2^{330}\lambda$. These are sizes of explicit realizations. No optimality of state counts is claimed.

**Where a probability changes.** For every construction one of the nine specified eight-site probabilities differs by more than $2^{-4203}$. For a missing indispensable pattern we already know the change is $\lambda^2$. For (2) or (3) take the word $\{0,2\}$ in $W_0$. Its auxiliary component has squared norm greater than $\lambda^2 2^{-122}$, by the diagonal bound in (2) or the A block of (3). The same is true of its residual in $Z_0$ since the original $G$ has no auxiliary part. The [score matrix](#a-coefficient-file-for-direct-evaluation) satisfies $C\succ 2^{-66} I$ and the nonconstant absolute weight sum is below $20\,871+2^{-185}<2^{15}$ by (5) and the [rounded norm](#resolution-after-retaining-only-the-rounded-score). Thus the score exceeds $\lambda^2 2^{-188}$. Since all lower orders agree, the largest discrepancy among the nine must exceed $\lambda^2 2^{-203}=2^{-4203}$. This guarantee concerns the particular witnesses chosen here. Taking yet smaller perturbations can make changes arbitrarily small.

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

Use maximum absolute row sums and the [word and inverse bounds](#ranks-and-coefficients). The dyadic proposal $\widehat Y$ has norm below $2^{90}$ and residual below $2^{-380}$ against the computed matrix. Thus the error is below $2^{100}(2^{-380}+46\cdot 2^{120}/S_0)<2^{-270}$. The computed $R$ has error below $2^{12}/S_0$ and both norms are below $63/64$. Round each multiplication down at $1/S_0$. Every computed matrix through index 64 has norm below $2^{90}$, so all errors through that index are below $2^{-270}+64(2^{102}+4)/S_0<2^{-260}$. The computed $Z_{64}$ has norm below one, bounding the entire true tail from index 64 by 128. In each indicated row and column the signed initial entry exceeds the sum of the absolute computed entries at indices 1 through 63 by more than $2^{16}$. This proves the signs and magnitudes uniformly.

### The long interval

Fix $i$ and use $w=w_i$. Put $L_{\lambda,A}=L_\lambda|_A$. This color contains no auxiliary direction. The logarithm integral for a positive matrix $D$ is
$\log D=\int_0^\infty((1+r)^{-1}I-(D+rI)^{-1})\,dr$, by the scalar identity and diagonalization. Taking the Schur complement of the one-dimensional part in the resolvent gives exactly

$$
 L_{\lambda,A}=L_{0,A}-\lambda^2 G_\lambda,\qquad
 G_\lambda=\frac1{\tau}\int_0^\infty
 \frac{(E y_r)\otimes(E y_r)}
 {1/2+r-\lambda^2\langle w,y_r\rangle}\,dr,\qquad
 y_r=(K|_V+rI)^{-1}w .
$$

Use stationary Hilbert norms from here on. Since $\|w\|<2^{120}$ and $K|_V\succ 2^{-32}I$, the denominator is greater than $1/4+r$. In particular $G_\lambda\succeq0$ and
$\|G_\lambda\|<2^{12}\cdot4\cdot2^{240}\int_0^\infty(2^{-32}+r)^{-2}dr=2^{286}$.
The sign certificate makes the integrand for $\langle p_j,G_\lambda p_k\rangle$ positive for every $r$. On $[0,1]$ each factor in the numerator has magnitude greater than $1/2$ and the denominator is below two. Hence $\langle p_j,G_\lambda p_k\rangle>1$.

Let $U_\lambda(t)=\exp(t(L_{\lambda,A}+I))$. This is a contraction, since $L_{0,A}\le-I$. At zero perturbation it fixes both indicators. Apply the integral formula for the difference of exponentials twice. With $t=2^{1000}$,

$$
 \left|\langle p_j,U_\lambda(t)p_k\rangle
       +t\lambda^2\langle p_j,G_\lambda p_k\rangle\right|
 \le (t\lambda^2\|G_\lambda\|)^2/2 <2^{-5400}.
$$

Indeed the zeroth term vanishes by disjoint support, the term with one insertion is constant in the integration variable and both semigroups in the remainder are contractions. The inner product is therefore below $-2^{-3000}+2^{-5400}$.

### Replacing the indicators by positive operations

For $v=j,k$ put $m_v=D_v e^{-1}>1$, $N=2^{14}$ and use a variable perturbation $z$ in place of $\lambda$. Take

$$
 \Omega_z=\exp(4096(L_z+I)),\qquad
 A_v(z)=m_v^{-1} E \Omega_z F_z\exp(L_z/d_v)F_z \Omega_z E,\qquad
 q_v(z)=A_v(z)^N f.
$$

For the putative extension, each $q_v(\lambda)$ maps to a nonnegative function by the operations at the start of this section. We claim $\|q_v(\lambda)-p_v\|<2^{-3300}$.

Let $P_w$ be the projection onto the waiting modes of $V$. On the auxiliary line $Q_0$ acts by $-\log(2)/\tau$. Thus $\|\Omega_0-P_w\|\le e^{-3\cdot4096}<2^{-12000}$. Replace both $\Omega_0$ factors in $A_v(0)$ by $P_w$ to obtain $B_v$. On an A waiting mode of index $\ell$ and frequency $\kappa$ this acts by

$$
      \frac{D_\ell}{D_v}
      \exp\big(1-(d_\ell+a_\ell\kappa^2)/d_v\big).
$$

It is zero off the A waiting modes. Its norm is one and the only direction with eigenvalue one is $p_v$, since $v$ is a point leaf. The other eigenvalues are at most $2/3$ by $x e^{1-x}$ at $x\le1/4$ or $x\ge4$. Consequently $\|B_v^N f-p_v\|\le(2/3)^N<2^{-8000}$. Also $\|F_0\|<2^{16}$ by the bound on $Q$ and the block formula. Replacing the two projections by $\Omega_0$ costs below $2^{-11960}$ in operator norm, hence below $2^{-11940}$ after $N$ powers by telescoping.

To quantify the change of the powers, extend the same logarithm integral to $|z|\le2^{-300}$. Its resolvent series converges there because $|z|\|w\|2^{32}<1/2$. Subtraction at zero gives the analytic estimate

$$
 \|Q_z-Q_0\|\le \tau^{-1}2|z|\|w\|\int_0^\infty(2^{-32}+r)^{-2}dr
                \le 2^{165}|z|\le 2^{-135}.
$$

The diagonal and off-diagonal parts each satisfy the same bound. The exponentials in $A_v(z)$ differ from their values at zero by less than $2^{-122}$, using $e^{4096\cdot 2^{-135}}-1$ by expansion around a contraction semigroup. Each exponential has norm below two and $\|F_z\|<2^{17}$. Subtracting one factor at a time gives $\|A_v(z)-B_v\|<2^{-70}$, so $\|q_v(z)\|\le(1+2^{-70})^N<2$. Reflection of $b$ conjugates the operators at $z$ to those at $-z$ and acts trivially on A. Thus $q_v$ is even. The Cauchy coefficient bound gives

$$
      \|q_v(\lambda)-q_v(0)\|\le
       2\sum_{a\ge1}(2^{300}\lambda)^{2a}<2^{-3397}.
$$

Together these estimates prove the claim. Replacing both indicators in the long-interval inner product costs below $3\cdot2^{-3300}$ by contraction, so

$$
                \langle q_j(\lambda),U_\lambda(t)q_k(\lambda)\rangle<0 .
$$

This contradicts positivity under the hypothesized isometry. The four examples defeat identification on the grid in the sampled class, yet their full grid laws are excluded in continuous-time equilibrium. The argument makes no extension claim about the witnesses using (2) or (3).

## Finite precision

### Prediction from the measured marginals

Fix the schedule, a maximum number of readings $k$ and a time span $U<\infty$. In this section candidates are continuous-time equilibrium processes as in the statements. Let $\epsilon$ be the largest absolute error in the 705 all-A probabilities and $\xi$ the corresponding maximum through order seven only. Write $e=\Phi$ for the candidate, using a fixed exact choice of the separating weights. One can also take $e=\Psi$ from the [coefficient certificate](#a-coefficient-file-for-direct-evaluation). Both choices control the squared residuals. Then $0\le e\le C\epsilon$. For the total variation distance of the two distributions at any $k$ specified times in $[0,U]$ we have

$$
                {\rm TV}\ \le\ C_{k,U}\min(\xi+e,\sqrt e).             \tag{4}
$$

In particular, $\xi+e=O(\epsilon)$. To obtain the linear bound it is enough to retain the 696 lower-order entries and the statistic. There is no need to bound each of the nine higher-order errors separately if the statistic has its own guarantee. Constants may depend on the target, design and weights. The bound is uniform in candidate dimension, exit rates and the smallest time gap. It is a local stability statement with no asserted small numerical condition number.

Take a basis of $V$ from linear combinations of the original $G$, each basis element supported on one color, including $f,1-f$. Send those combinations to the candidate by $J$. This gives exact color intertwining and $J1=1$ with uniformly bounded operator and supremum norms. Each $G$ or $W$ word in the candidate differs from its image under $J$ by a fixed combination of $T,Z$, hence in $L^2$ by $O(\sqrt e)$. Applying the input basis $\mathcal T$ gives

$$
               \|PJ-JK\|=O(\sqrt e).
$$

For each eigenvalue $\lambda>0$ of $K$, the ratio $|x^{t/\tau}-\lambda^{t/\tau}|/|x-\lambda|$ is bounded uniformly for $0\le x\le1$, $0\le t\le U$. Use a derivative near $\lambda$ and a bounded numerator away from it, with $x^0=1$. Spectral calculus thus gives the same $O(\sqrt e)$ bound for $R_t=P_tJ-JK_t$. Also $J^*1=1+O(\sqrt e)$ by applying the adjoint at $\tau$ to 1 and inverting $I-K$ on mean-zero vectors. Moving $J$ through the factors of a word proves the square-root bound.

For the linear bound set $\eta=\xi+e$. Write $M$ for the differences of all products except the unused diagonal. Treat the nine higher-order differences as unknowns along with the 447 original ones, calling this vector $u_+$. Every other entry of $M$ is $O(\xi)$, including $M_{GG}$. Use the rows of $N,-L$ in the [coefficient calculation](#a-coefficient-file-for-direct-evaluation). Changes of relation basis and additions of relations to $L$ are fixed linear transformations on the residuals, so $T,Z,H,H_\tau=O(\sqrt e)$ still holds.

Stack the rows $Z|_{W_0},H_\tau$ as $V_0$. Both $\mathcal B$ and $T V_0^*$ are $O(e)$ entrywise and vanish for the target. The linear map taking $u_+$ to its contributions in these two matrices is injective. In fact its coordinates, with off-diagonal entries doubled in the symmetric block and the rectangular block negated, are $\mathcal M_+^* u_+$ for the [456-row map certified below](#a-coefficient-file-for-direct-evaluation). The other contributions are $O(\xi)$. A bounded left inverse gives $u_+=O(\eta)$, hence all of $M$ is $O(\eta)$.

It follows that $J^*J=I+O(\eta)$ and the residual $r_w=w'-Jw$ of any named word satisfies $J^*r_w=O(\eta)$. These estimates use only pairings against rows of $G$. For inputs $w\in\mathcal T$ we have $Pw'=(Kw)'$ and

$$
 J^* P r_w=K J^*r_w+(PJ-JK)^* r_w=O(\eta).
$$

Thus $J^*P J=K+O(\eta)$. To pass to $P_t$, take two orthonormal eigenvectors of $K$ with eigenvalues $\lambda,\nu$. Subtract from $x^{t/\tau}$ its linear interpolant at $\lambda,\nu$, using the tangent for repeated nodes. The remainder is bounded by $C |x-\lambda||x-\nu|$ uniformly on $[0,1]$. This uses bounded derivatives in neighborhoods of the finitely many positive nodes, and bounded values elsewhere. The linear part contributes $O(\eta)$ to the error of the compressed matrix entry by the two estimates at times 0 and $\tau$. The remainder contributes $O(e)$ by spectral calculus and Cauchy–Schwarz applied to $(P-\lambda)J$ and $(P-\nu)J$ on the corresponding eigenvectors. Consequently $J^*R_t=O(\eta)$ uniformly.

In the telescoping expansion through a word each remaining error is a pairing with $R_t$. Move the preceding factors in reverse order through $J$ from the left. This costs $O(\sqrt e)$ in norm paired with $O(\sqrt e)$, and the remaining pairing uses $J^*R_t=O(\eta)$. The endpoint discrepancy uses $J^*J-I$. This proves the linear estimate for each assignment and hence (4) by summing over finitely many assignments.

The square root cannot be improved if only the exact statistic $e$ is given. Speed up all target clocks by $1+h$, allowing either sign of small $h$. Every measured probability is analytic in $h$ on $V$. Nonnegativity on both sides and equality at zero force $e=O(h^2)$. But the derivative of $\langle f,\exp((1+h)\tau Q)f\rangle$ at zero is strictly negative by the spectral theorem and nonconstancy of $f$. Equation (4) therefore forces $e$ to be of order $h^2$ and the two-time discrepancy of order $\sqrt e$.

### How close is the triple model on this schedule?

Let $P_0$ zero the four missing sine coordinates in $V$. The identity on the retained columns in the triple check proves that the finite process has the same color law as the representation using $P_0 Q P_0$, starting from 1. The retained columns are closed under color and the substituted generator. This also follows directly from the conditional means at 0. Leave the missing directions as zero rows and columns of this generator.

Take A at the four equally spaced sites $0,6,12,18$ spanning the design. Its probability in the finite chain exceeds the target's by an amount strictly between $2.9654\cdot10^{-32}$ and $2.9655\cdot10^{-32}$. This separates this particular pair of models. It gives no sufficiency claim for a single four-site pattern against arbitrary competitors.

The same integration applied to $(0,11)$ gives $0.5521479454<\langle f,K^{11}f\rangle<0.5521479455$. This is an example of an unmeasured probability pinned down by exact agreement on the design. A [numerical stability bound](#a-numerical-prediction-bound-at-an-unobserved-gap) also applies to this pair.

Count all 696 nonempty classes through seven and the nine chosen eight-site classes. For each of the 705 patterns, compute the difference of all-A probabilities and recover the full color distribution difference by inclusion-exclusion. Over this complete set,

- the largest absolute all-A error, on $0,2,4,14,16,18$, lies strictly between $1.9411\cdot10^{-31}$ and $1.9412\cdot10^{-31}$,
- the largest total variation for one pattern, on $0,4,6,8,10,12,14,18$, lies strictly between $2.5675\cdot10^{-30}$ and $2.5676\cdot10^{-30}$.

Each indicated maximizer is unique up to translation and reversal. These maxima refer to one fixed alternative.

They have a direct interpretation under bounded errors. Suppose the signal is known to be one of these two. Write $\Delta$ for the applicable maximum, using either maximum absolute error on the all-A probabilities or maximum total variation on pattern distributions. An observation lying within distance $\eta$ of the true data permits uniformly correct identification of the pair exactly when $2\eta<\Delta$. Indeed in that case the two closed balls are disjoint. At equality, or above it, the midpoint of the two exact data vectors belongs to both balls. Even if the reported marginals must be consistent with a single stationary equilibrium law, the midpoint is realized by choosing the component once with equal weights and keeping it fixed. This is a deterministic error criterion for a **known pair**, with no sampling assumptions.

Use the integer exponential calculation below also for the compressed generator. Both satisfy the same norm checks. With at most 18 steps, the word error per entry in each model is below

$$
 (18\cdot4^{17}\cdot47+\sum_{j=0}^{17}4^j)/S_0<2^{44}/S_0.
$$

Taking the mean uses positive normalized weights on the constant entries only. For a pattern on $k$ sites, inclusion-exclusion for all assignments uses at most $3^k$ terms in total. In the total variation, the factor one half cancels the two models' error factor. Both comparisons therefore have error below $2^{-360}$. The checker verifies strict rational brackets and separates each leading value from the runner-up with this allowance.

**Number of records.** Take independent records of all eleven readings, every one from the target or every one from the 110-state chain. A record spans $18\cdot2^{-12}$ time units. The laws $P,R$ of one record on the $2^{11}$ color strings satisfy

$$
 3.6087\cdot10^{-30}<\operatorname{TV}(P,R)<3.6088\cdot10^{-30},\qquad
 5.936\cdot10^{-48}<h<5.938\cdot10^{-48},
$$

where $h=1-\sum_w\sqrt{P(w)R(w)}$. For $n$ records the least sum of the two error probabilities lies between $1-\sqrt{1-(1-h)^{2n}}$ and $(1-h)^n$. A sum of at most $1/10$ needs $(1-h)^{2n}\le19/100$, which fails for $n\le1.39\cdot10^{47}$. The likelihood ratio test attains it with $4\cdot10^{47}$ records.

The checker obtains all strings from the all-A probabilities by inclusion-exclusion. Each string has error below $2^{11}\cdot2^{44}/S_0$, and the total for each law is below $2^{-432}$. On each string it uses

$$
 \frac{(p-r)^2}{2(p+r)}\le(\sqrt p-\sqrt r)^2\le\frac{(p-r)^2}{p+r+2\min(p,r)} .
$$

Replacing both laws by their approximations changes $\sqrt{2h}$ by less than $2^{-214}$.

### Repeating the four-site calculation on all 110 states

The preceding calculation uses the compression to the retained Fourier coordinates. Here is a second way to evaluate the finite chain on $0,6,12,18$. It uses the same construction and angle bounds but propagates a vector on all 110 states by [uniformization, as in Whitt's Theorem 3.4](https://www.columbia.edu/~ww2040/3106F12/CTMCchapter121906.pdf#page=15). The computation uses rational numbers throughout.

In [examples.py](examples.py), `rational_chain()` returns the integer generator numerator $R$, its denominator $d$, positive integer masses $p_i$ and the A indicators. The finite generator is $R/d$ and its stationary distribution is $p/\sum_i p_i$. To specify the angle, take the [dyadic approximations](#representing-the-target) $\hat c,\hat s$ to $\cos\theta,\sin\theta$. Round $(1-\hat c)/\hat s$ down at $2^{-256}$ to obtain the half-angle tangent $t_0$ for this rational chain. For $u=(1-t_0^2)/(1+t_0^2)$ define

$$
 \delta=|u-\hat c|+2^{17}/T_0+
       |2u^2-1-(\hat c^2-\hat s^2)|+2^{21}/T_0 .
$$

This bounds the sum of the changes of the two $\rho_k$. The checker verifies $73\delta<2^{-240}$. A conditional draw of $Y_k$ given $X_k$ changes in total variation by at most $|\Delta\rho_k|$, since the difference is $\Delta\rho_k$ times a difference of probabilities. The same applies in reverse by exchangeability, and for a joint pair since the marginal of $X_k$ is fixed. Products of both draws therefore change by at most $\delta$. The full initial stationary distribution has this error bound as well.

Use a Poisson clock of rate $b=2^{14}$. At each tick use the step $I+R/(bd)$. Including resamplings that may return the same state, the event rates total $d_v+5a_v\le576$ on main circles, $d_v\le b$ at leaves and one at waiting places. The remaining probability is a hold. The event probabilities at each state are the same for either angle because the leaf numerators depend only on $X$. Changes enter through the conditional draws or joint resamplings. Each step thus changes by at most $\delta$ in row total variation. Coupling on the common clock gives error at most $(1+18\tau b)\delta=73\delta$ for any specified colors in this span. Equivalently, condition on the number of ticks, telescope the step probabilities, and average.

On each of the three intervals the Poisson mean is $6\tau b=24$. The Poisson expansion follows by exponentiating $6\tau b((I+R/(bd))-I)$. Keep $j=0,\ldots,199$ ticks with integer weights $24^j 200!/j!$ divided by their sum. The discarded tail is below $2\cdot24^{200}/200!$ by the ratio of successive terms. Renormalizing the retained terms changes expectations of functions in $[0,1]$ by at most the discarded probability. Start with the final A indicator. For each interval propagate the indicator or current prediction by successive steps, take the weighted average and impose A again. Round down to the $2^{-256}$ grid after each step and average. By supremum contraction the total additional error is at most

$$
  3\left(2\cdot24^{200}/200!+200\cdot2^{-256}\right)<2^{-240}.
$$

Take the stationary mean using the integer masses. The resulting probability differs from that of the exact 110-state chain by less than $2^{-239}$. Subtracting the target with its own rounding allowance gives the same strict four-site bracket as the compressed calculation. The two evaluations share the formula for the chain. The second uses neither the compressed generator for time evolution nor a floating-point matrix exponential.

### A reproducible finite substitute

Replace each circle and its copy by $n\ge5$ equispaced points, $\Delta=2\pi/n$. Use the centered second difference for $\partial_x^2$ and linearly interpolate a rotation between the two neighboring grid rotations. Use its transpose in reverse. Evaluate the same leaf functions and use the uniform discrete law for their averages. All flows balance. The count is $8n+6$. Discrete uniform averages are exact for frequencies through four, so on $V$ the inner product, constants, color projections and leaf terms are unchanged.

At mode $j=1,2$ the unscaled decay rate becomes $4\sin^2(j\Delta/2)/\Delta^2$ with error at most $j^4\Delta^2/12$. Rotation interpolation has error at most $j^2\Delta^2/8$ by the second derivative bound. In the stationary norm the off-diagonal pair of rotation blocks contributes at most $\sqrt{a_0 a_3}\,j^2\Delta^2/8$ because reciprocal speeds determine the place masses. With $\max_{i<4}a_i=64$ and $\sqrt{a_0a_3}<7$, the generator discrepancy on $V$ is less than

$$
            (64\cdot16/12+7\cdot4/8)\Delta^2 < 89\Delta^2.
$$

The integral identity for the difference of the two contraction semigroups bounds the discrepancy at time $t$ by $89t\Delta^2$. Telescope a word, using orthogonal color projections. The error of **any single assignment** in a span of $18\tau$ is below $89\cdot18\tau(2\pi/n)^2<16/n^2$. For $n=4096$ this gives 32,774 states and error below $2^{-20}$. It applies simultaneously to every chosen set of times in that span. A bound per assignment must be summed, with the factor one half, to bound total variation.

Thus every positive error tolerance on the design permits a finite equilibrium pure-jump alternative. Accurate prediction and exact exclusion of one type of hidden motion are different inferences.

## Certified arithmetic

Run `python -B check.py` in this folder with NumPy and assertions enabled. The calculation uses no optimization solver or network access. Integer data serve as witnesses. The program regenerates words, equations, unknown pattern labels, the measured coefficients and the full case partition. It does not trust a list of declared successes.

The following routes use different parts of the calculation.

- For the [triple substitution](#a-single-finite-model-for-every-triple) and the [three ranks on the longer schedule](#what-is-already-determined-by-the-gram-matrix), see [examples.py](examples.py) and the Fourier basis in [model.py](model.py).
- For sufficiency on eleven sites, [systems.py](systems.py) forms the linear relations. The [direct score calculation](#a-coefficient-file-for-direct-evaluation) uses [score.json](score.json). The [prediction at gap 11](#a-numerical-prediction-bound-at-an-unobserved-gap) also uses [gap11.json](gap11.json). Together with the Python files these suffice for `python -B -c "import check; check.identification()"`. This command includes the preceding triple and rank checks and the finite-precision comparisons.
- The full run also uses the [projected separator](#separation-for-the-nine-patterns) from the upper witness and the four other compressed files for the [lower bound](#exhausting-all-choices-below-nine). The [worked example](#reading-one-lower-bound-witness) can be checked separately with the Python files and just the split witness. The [format description](#witness-format) identifies the fields for each part.

The two proofs of sufficiency share the word calculations and the definitions of all pattern coordinates. They use different certificates for the separating inequality.

### Representing the target

Use the maximum absolute row sum for a matrix norm in this section, maximum absolute entry for a vector, and state explicitly when bounding entries of a matrix. Arrays of general integers use Python integers. Let $S_0=2^{500}$ and $T_0=2^{632}$. A hat means a dyadic approximation interpreted after division by its scale.

1. Compute $\pi$ by $16\arctan(1/5)-4\arctan(1/239)$, the tangent addition identity. Each alternating series uses 160 terms rounded down in magnitude to multiples of $1/T_0$. The tails are below $1/T_0$. Thus the error is below $2^{12}/T_0$. Use integer square root for $\sqrt2$. The error in $\theta$ is below $2^{15}/T_0$.
2. On the computed argument in $(0,3)$ use the Taylor series through degree 256 for sine and cosine. Each term-generation rounding costs at most $e^3/T_0$ including later terms, and $2\cdot3^{257}/257!<1/T_0$. Including the argument error gives $2^{17}/T_0$ for each mode-one value and $2^{21}/T_0$ by the double-angle formulas for mode two.
3. Build the generator in the displayed Fourier basis. At a neighbor reached with shift $\varphi$, the two coefficients $(c,s)$ return as $(c\cos j\varphi+s\sin j\varphi,-c\sin j\varphi+s\cos j\varphi)$ in degree $j$. The doubled constant and cosine coefficients of the leaf numerators are $(2,-2,0),(3,-4,1),(7,6,-1)$. At the return integrate using cosine square mean $1/2$. Round $Q/2^{21}$ down to the $1/T_0$ grid. The norm error is below $2^{35}/T_0$ using 46 columns and multipliers below $2^{14}$. The rounded norm is at most $1/32$.
4. The exponential through degree 128 has tail at most $2\cdot32^{-129}<1/T_0$. Each recursive matrix rounding contributes at most $46e^{1/32}/T_0$ with propagation. The exponential error due to the argument is bounded by the argument error times the exponential of the larger norm, by telescoping powers. Together these give error below $2^{38}/T_0$. Square nine times, with each computed norm at most 3. An error $e\le1$ becomes at most $7e+46/T_0$, giving final error below $2^{68}/T_0$. Rounding to $1/S_0$ gives norm error at most $47/S_0$ for $K$.
5. Each word uses at most nine steps and exact masks. Using $4^j$ as a norm bound for $j$ steps, the entry error is at most
   $\left(9\cdot4^8\cdot47+\sum_{j=0}^8 4^j\right)/S_0<2^{30}/S_0$.

### Checking the angular rules

The five indices for each pair were proposed by linear programming on the 512 phases, seeking a basic feasible solution for the five moment equations. Centering on the first moment's argument $a$ improves the small-angle calculation. For $y=x-a$ use $1,\sin y,d,d\sin y,d^2$ with $d=2(1-\cos y)$. These functions span the original five. Rescaling rows and columns and trying four linear objectives gave candidate supports. This search supplies only the integer offsets. It plays no role in certifying positivity.

The function `grid_factors` computes the full and killed exponentials by the preceding bounds with eight squarings. For the killed exponential it adjoins a scalar generator $-1$ to obtain the waiting atom in the same calculation. Thus the entry error for $m_{ij}$ is below $128/S_0$, allowing for subtraction.

For $F$, start at cosine zero and halve the angle seven times by $c\mapsto\sqrt{(1+c)/2}$ using integer square roots and rounding down to $1/S_0$. On $[0,1]$ the derivative is at most $1/2$, so the final cosine at $\pi/256$ has error below $2/S_0$. The positive sine computed from $1-c^2$ has error below $513/S_0$, since the exact sine is at least $1/128$ by concavity. This gives complex error below $2^{10}/S_0$ and modulus at most one for the computed multiplier. Starting at 1, multiply and round each coordinate down. The error in 512 such rotations is below $512(2^{10}+2)/S_0<2^{20}/S_0$. The second frequency uses the same list at doubled indices modulo 512.

For every pair the [inverse test](#ranks-and-coefficients) proves $\|F^{-1}\|_\infty<2^{40}$. Applying the computed inverse gives a dyadic $\hat z$ with all entries between $2^{-100}$ and 1. The computed residual has maximum absolute entry below $2^{100}/S_0$. Thus the exact solution has

$$
           \|z-\hat z\|_\infty
           <2^{40}(2^{100}+5\cdot2^{20}+128)/S_0<2^{-350}.
$$

In particular **all exact weights are positive**. The stored offsets determine these weights uniquely using the exact target.

To inspect $L$ use `examples.grid_half_row(i)`. The returned integers divided by $S_0$ give entry errors below $2^{-320}$. For the point-visiting term, multiplication by the destination mass cancels the place factor in $D_\pi$. Only factors 1 or 2 remain, divided by 512 at a circular destination. There are at most 25 products of two basis entries and a matrix entry. Each basis error is below $2^{20}/S_0$, the entries of $U$ have magnitude below 8 and their errors are at most $94/S_0$. Thus the sum, with final rounding, has error below $2^{34}/S_0$ by telescoping each product. For the angular rule allow a mass ratio below $2^{22}$, at most ten weights per destination, integer roundings and the no-exit term. The total error is below $10\cdot2^{22}2^{-350}+2^{36}/S_0<2^{-320}$.

The order is 512 phases for each circle in the order above, then points 4, 5, 6 and their copies. For instance, index 4098 is leaf 6. The checker inspects one row per place for normalization and the path through that leaf. The argument applying to every row uses the moment identities, quadrature and path bounds. The rounded rows are for inspection. The exact construction uses $P_0=L^2+2^{-240}(I-JJ^*)$, followed in the counterexamples by the indicated sign splits and perturbation.

### Ranks and coefficients

For an $m$ by $n$ matrix $M$ with entry error at most $\delta$, a proposed left inverse $U$ is certified by

$$
           \|U\widehat M-I\|+\|U\| n\delta<1/2.
$$

The geometric series gives a true left inverse of norm at most $2\|U\|$. The program uses elimination to propose it for the word matrices and scaled QR to propose it for the independent equation rows transposed. Acceptance always uses integer residuals. The inverse bounds are $2^{100}$ for the input basis, $2^{80}$ for the known family and $2^{25}$ for the selected equations transposed. After transposition the last gives a right inverse with maximum absolute column sum below $2^{25}$. Its maximum absolute row sum is below $2^{34}$ since there are at most 472 variables. For the direct and kernel witnesses one may always use Euclidean nearest-point correction. If a residual has maximum entry $\delta$, the displayed right inverse gives a correction of absolute sum at most $472\cdot 2^{25}\delta<2^{34}\delta$. The nearest correction in Euclidean norm is therefore bounded by $2^{34}\delta$ in maximum norm as well.

For the coefficients $\alpha$ the checked absolute sum is below $2^{24}$ and the row residual against computed words is below $2^{40}/S_0$. Multiplication by the true inverse gives error in absolute sum below

$$
          2^{100}\big(2^{40}+46\cdot 2^{30}(1+2^{24})\big)/S_0
            < 2^{161}/S_0 .
$$

For the stacked rows $(N,-L)$ the computed norm is below $2^{10}$ and their defining residual, including word errors, is below $2^{50}/S_0$. Correct by the left inverse of the known words, changing them by at most $2^{130}/S_0$ in norm. We need only that the corrected top rows are relations. Since the certified independent rows attain the bounds for **all** relations, their equations span those from any full choice of $N$. Changing $L$ does not change $Y$ on that kernel.

Each coefficient of $Y$ is bounded by $2^{12}$ with error below $2^{132}/S_0$ by its two products with pattern matrices. The sums of absolute coefficients of $v,d$ are below $2^{25}$ with errors below $2^{161}/S_0$. Thus a single further product, including the terms in (2) at zero, has coefficient error below $2^{190}/S_0$. Use this last bound for all equality constraints. For all matrix inequalities use $2^{220}/S_0$. Indeed even allowing the change of color basis, a second product and rounding, a numerator bound is

$$
           16(2^{50}2^{132}+2\cdot2^{25}2^{161}2^{12})+2^{40}<2^{220}.
$$

For the kernel and matrix tests below we may round these bounds up to $2^{-230}$ and $2^{-200}$ respectively. The free allocation terms in (3) enter before the final product with exactly known coefficients. Each computed matrix map, flattened with variables as columns, has row norm below $2^{47}$.

### Checking kernel directions

Write $A_0$ for the selected independent equalities, $B_0$ for the matrix map under consideration. In (2) these include the $d$-column equations on the equality side and the $W_0$ block on the matrix side. In (3) use the direct sum of both blocks. No search tolerance is used in the following comparisons.

For a direct witness $u$ with maximum entry at most one we verify $\|\widehat A_0u\|_\infty<2^{-232}$. Its distance to the exact kernel is below

$$
             2^{34}(2^{-232}+472\cdot2^{-230})<2^{-185}.
$$

Round $\widehat B_0u$ down to multiples of $2^{-185}$. Each entry differs from the corrected one by at most $2^{-185}+2^{47}2^{-185}+944\cdot2^{-200}<2^{-137}$. The code subtracts $2^{-115}I$ and uses positive leading principal minors. Since the dimension is at most 42 this proves strict positivity after correction. The minor calculation uses fraction-free elimination, verifying every division has zero remainder.

For a family of directions the stored matrix $U$ has entries below $2^{60}$ in absolute value. The exact integers give $\max|\widehat A_0U|<2^{-168}$. Correcting each column to a true kernel column $U'$ costs at most

$$
              2^{34}(2^{-168}+472\cdot2^{60}2^{-230})<2^{-126}
$$

per entry. The stored square $R$ has row norm below $2^8$. Round $\widehat B_0U$ down at $2^{-112}$, with each column regarded as a symmetric matrix. The difference from $B_0 U'$ is below $2^{-112}+2^{47}2^{-126}+472(2^{60}+1)2^{-200}<2^{-78}$ per entry. Transform each matrix by $R(\cdot)R^*$, which increases this error by less than $2^{16}$. Final rounding at $2^{-100}$ gives error below $2^{-61}$ for the upper bound. Rounding at $2^{-57}$ gives error below $2^{-56}$ for the lower bound. A positive definite transformed matrix implies positive definiteness before the square congruence. For the upper bound we need only preservation of semidefiniteness.

### Separation for the nine patterns

The system has 447 variables and 126 independent equalities. In order from two through ten readings, the numbers of variables are $4,16,64,92,97,56,97,20,1$. These count unmeasured products that enter the system. For example, the four pair gaps above all enter, whereas the omitted diagonal $(h_5,h_5)$ contributes nothing. Flattening each transformed matrix gives 321 rows of length 1,296. Denote the rounded array by $X$ and the exact one by $X'$. The entries of $X$ have absolute value at most one. Round down further at $2^{-22}$ to $Y_0$. The checker obtains $\|Y_0Y_0^*-I\|<1/8$ and

$$
 \|X'-Y_0\|_F\le\sqrt{1296\cdot321}\,(2^{-22}+2^{-61})<2^{-12}.
$$

This calculation fits signed 64-bit integers since $321\cdot1296\cdot2^{44}+2^{44}<2^{63}$. Hence $\|a^*X'\|_2>1/2$ for each unit $a$. This proves independence of all 321 columns of $U'$ and thus that they span the kernel.

The supplied symmetric $D_0$ has entries of magnitude below 3 and satisfies $D_0\succ2^{-40}I$, $\|X\,{\rm vec}(D_0)\|_\infty<2^{-80}$ by integer tests. Pairing $D_0$ with the matrix corresponding to $a^*X'$ gives absolute value bounded by

$$
        \sqrt{321}\,(2^{-80}+3\cdot1296\cdot2^{-61})<2^{-44}.
$$

If that matrix were positive semidefinite, its trace would dominate its Frobenius norm, giving a pairing above $2^{-41}$. This contradiction proves (1).

To recover exact separating weights, let $\mathcal L$ be the space of matrices $R B(u)R^*$ for $u\in\ker A$. Here $R$ is the stored congruence interpreted exactly at its dyadic scale. In vectorized coordinates the orthogonal projection onto $\mathcal L$ is

$$
              \Pi_{\mathcal L}=X'^*(X'X'^*)^{-1}X'.
$$

One can use **any** basis of $\ker A$ in forming these rows. Their span is independent of the choice of correction to the stored directions. For the particular basis bounded above, $\|X'\operatorname{vec}(D_0)\|_2<2^{-44}$ and the least singular value of $X'$ exceeds $1/2$. Thus $\|\Pi_{\mathcal L}D_0\|_F<2^{-43}$. The integer test also gives $RR^*\succ 2^{-22}I$. Pulling back after projection gives

$$
              F=R^*(D_0-\Pi_{\mathcal L}D_0)R\succ 2^{-63}I,\qquad
              \langle F,B(u)\rangle=0\quad (u\in\ker A).
$$

This supplies the margin used in the [single-statistic construction](#compression-to-one-nonnegative-number). It concerns a matrix inequality in these coordinates and gives no small condition number for the observed probabilities.

### A coefficient file for direct evaluation

The [weight file](score.json) supplies a dyadic approximation to **one particular exact statistic**. The construction here certifies this choice directly. The separator projected in the preceding section gives a separate way to establish existence. Neither the score nor its scale is unique.

Use the six corrected relation rows $N$ and the corrected $L$ from [the coefficient calculation](#ranks-and-coefficients). More explicitly, let $U_g$ be the dyadic left inverse proposal for $G$ in Fourier coordinates. Use $(U_gG)^{-1}U_g$ as the true left inverse and subtract each defining residual times this left inverse from its proposed row of $(N,-L)$. The proposed six relation rows contain an identity minor in columns $6,33,48,7,27,10$ in program order, starting at zero. Its correction has row norm below $2^{130}/S_0$, so the corrected $N$ has full row rank. As before, use identical words for $1,f$.

Stack $V_0=(Z_0,H_\tau)$ as 36 rows, where $Z_0=Z|_{W_0}$ and $H_\tau=PH$ uses the actual word formula. For a symmetric $36\times36$ matrix $F$ and a $6\times36$ matrix $J_1$ define

$$
 \Psi=\langle F,\mathcal B\rangle-\langle J_1,T V_0^*\rangle
        +64\|T\|_{\rm HS}^2,\qquad
 C=\begin{pmatrix} F&-J_1^*/2\\-J_1/2&64I\end{pmatrix}.
$$

Write $x$ for the 882 entries comprising the upper triangle of $F$ and all of $J_1$, in row-major order within each. Let $\mathcal M x$ be the 447 coefficients of unmeasured probabilities in $\Psi$. This is linear because $T T^*$ has only measured terms. If $\mathcal M x=0$ and $C\succ0$, this is an exact statistic of the kind used in (4). Indeed $\Psi$ is the pairing of $C$ with the Gram matrix of $V_0,T$ plus $F_{36,36}\langle H,(P-P^2)H\rangle$ with indices starting at one. Hence it controls $\|Z\|_{\rm HS}^2+\|T\|_{\rm HS}^2$ by the same recovery of $Z_{h_5}$. All arguments using $\Phi$ apply to this $\Psi$.

**Building the equations.** Use coefficient rows on the concatenation of $G,W$. For $T$ use $N$ on $G$, for $Z_0$ subtract the corresponding rows of $LG$ from the named words of $W$, and build $H_\tau,H$ by their defining sums with $\alpha$. Products are outer products of coefficient rows followed by summation over equal patterns. The last diagonal uses $H,H_\tau$ in that order. Off-diagonal entries of $F$ contribute twice. For the stronger error estimate (4), append to $\mathcal M$ the rows for the nine selected patterns in lexicographic gap order. Call this $456\times882$ matrix $\mathcal M_+$. Each row describes the coefficient from $F,J_1$ alone, since $\|T\|_{\rm HS}^2$ uses only orders through seven. The [verifier](verify.py) rounds the maps down at $1/S_0$ to give $\widehat{\mathcal M},\widehat{\mathcal M}_+$.

Each row entering a product has absolute sum below $2^{25}$, for both exact and computed rows, with error in absolute sum below $2^{161}/S_0$. Each column of the coefficient map uses at most two products. Even after summing absolute errors over all its patterns and allowing for the final rounding of 456 entries, its error is below

$$
 (4\cdot2^{25}2^{161}+456)/S_0 < 2^{-310}.
$$

The exact column has absolute sum below $2^{51}$. The same bounds apply to each individual row square contributing to $\|T\|_{\rm HS}^2$. Aggregating pairs into patterns cannot increase these absolute sums.

**Exact correction.** The file's `form` integers divided by $2^{360}$ give $\hat x$ with $\|\hat x\|_\infty<2$ and $\|\widehat{\mathcal M}\hat x\|_\infty<2^{-300}$. Scaled QR proposes a matrix $W_*$ rounded at $2^{-160}$. Put $R_{\rm inv}=I-\widehat{\mathcal M}_+W_*$ and $r_j=\sum_k|(R_{\rm inv})_{jk}|$ in this calculation. The integer checks give

$$
 \max_i\sum_j |(W_*)_{ij}|(1+r_j)<2^{44},\qquad
 \max_i\sum_j |(R_{\rm inv})_{ij}|r_j < 1/4 .
$$

Then $U_+=W_*(I+R_{\rm inv})$ has norm below $2^{44}$ and $\|I-\widehat{\mathcal M}_+ U_+\|=\|R_{\rm inv}^2\|<1/4$. With $U$ the first 447 columns of $U_+$ the same bounds hold for $\widehat{\mathcal M},U$. Thus

$$
 \|I-\mathcal M U\|<1/4+882\cdot2^{-310}2^{44}<1/2,\qquad
 \|\mathcal M\hat x\|_\infty<2^{-300}+1764\cdot2^{-310}<2^{-298}.
$$

The same first inequality holds with $\mathcal M_+,U_+$, giving a right inverse $U_+(\mathcal M_+U_+)^{-1}$ of norm below $2^{45}$ and the injectivity used in (4). For $\mathcal M$ an exact kernel vector lies within $2^{-253}$ of $\hat x$ in maximum norm, using $U(\mathcal M U)^{-1}$. Define $x$ to be the orthogonal projection of $\hat x$ onto the exact kernel in the 882 coordinates. Its Euclidean distance from $\hat x$ is less than $\sqrt{882}\,2^{-253}<2^{-248}$. The checker verifies $2\hat C\succ 2^{-64}I$ by integer minors. The spectral norm change in $C$ is below $42\cdot2^{-248}$, so $C$ is positive definite.

This also verifies (1) without the transformed 321 directions. Indeed for $A(u)=0$ all unmeasured contributions to $T V_0^*$ vanish and the contribution to $\mathcal B$ equals $B(u)$. Then $\mathcal M x=0$ implies $\langle F,B(u)\rangle=0$. If $B(u)\succeq0$, positive definiteness of $F$ forces $B(u)=0$. Now $\mathcal M^*u=0$ because every coefficient for either block vanishes. The right inverse just certified makes $\mathcal M^*$ injective. This second check uses the same target words and pattern labels as the preceding one.

**Weights in probability coordinates.** Write $\beta$ for the measured coefficients from the exact $x$ including the constant. The file's `weights` are pairs of a list of site indices and a signed integer. Divide each integer by $2^{208}$ to get the corresponding entry of $\hat\beta$. The empty list means the constant. The checker recomputes every integer by expanding the score with computed rows and $\hat x$, then rounding down. Therefore

$$
 \|\hat\beta-\beta\|_1
 \le 882\cdot2^{51}2^{-248}+(1764+6\cdot64)2^{-310}
       +706\cdot2^{-208}<2^{-185}.
$$

The checker also gives $\|\hat\beta\|_1<2^{15}$. Let $p$ list the true all-A probabilities with $p_\varnothing=1$. If reported values $y$ have maximum error at most $\eta$, then

$$
             |\hat\beta\cdot y-\Psi(p)|<2^{-185}+2^{15}\eta .             \tag{5}
$$

The two terms account for different uncertainties. This assumes exact evaluation of the dyadic dot product, which `score.evaluate` provides for integer, rational or decimal-string inputs. Any input quantization belongs in $\eta$. A positive lower endpoint excludes the target. A negative upper endpoint contradicts the sampled model assumptions together with the reported error bound, since every such model has nonnegative score. An interval containing zero leaves equality undecided.

For the 110-state chain the exact statistic $\Psi$ lies strictly between $1.30836\cdot10^{-40}$ and $1.30837\cdot10^{-40}$. For this comparison the program uses the actual representatives listed in the file, each with probability error below $2^{44}/S_0$ by the [word calculation](#how-close-is-the-triple-model-on-this-schedule). It applies (5) with this bound to both models. The target has exact value zero by construction. Its score using the dyadic weights is negative even after allowing for the probability calculation error alone. Its absolute value is below the combined error bound. The magnitude of the statistic depends on its normalization.

### A numerical prediction bound at an unobserved gap

There is an explicit bound for the [pair separated by eleven steps](#two-families-of-words). It uses only the sampled assumptions. Let $\delta$ be the vector of differences, candidate minus target, on the 705 measured probabilities and put $\epsilon=\|\delta\|_\infty$. Then

$$
 \left|\Pr_{\rm candidate}(A_0\cap A_{11\tau})-
        \Pr_{\rm target}(A_0\cap A_{11\tau})\right|\le 7\,000\,000\,\epsilon . \tag{6}
$$

Here $A_t$ means that the signal is red at time $t$. The constant is a certified upper bound. There is no claim of sharpness. The premise concerns actual probabilities. With data known only to given tolerances one must include these tolerances when bounding $\epsilon$.

We will use only $\xi$, the maximum error through order seven, and the exact score $\Psi$. Use the augmented map $\mathcal M_+$ above. For an 882-vector $s$ let $D(s)$ be formed just like $C$ except that the bottom-right block is zero. The [gap witness](gap11.json) supplies $\hat s$ in the same coordinate order as the score's form but at scale $2^{256}$. Write $e_{11}$ for the unit vector at the unknown pattern with gap tuple $(11)$, the first in the scan defining $\mathcal M_+$. Integer checks give

$$
 \|\hat s\|_\infty<2^{10},\qquad
 \|\widehat{\mathcal M}_+\hat s-e_{11}\|_\infty<2^{-180},\qquad
 2(320\hat C\pm D(\hat s))\succ2^{-64}I .
$$

For the exact map, the residual is below $2^{-180}+882\cdot2^{10}2^{-310}<2^{-179}$. The same right inverse of norm below $2^{45}$ gives an exact solution $\mathcal M_+s=e_{11}$ within $2^{-134}$ in maximum norm. Taking the nearest solution in Euclidean norm thus gives error below $2^{-129}$. Since $84(320\cdot 2^{-248}+2^{-129})<2^{-64}$, both $320 C\pm D(s)$ are positive definite.

Let $\mathcal H$ be the Gram matrix of $V_0,T$ with the same nonnegative addition to diagonal 36 as in $\mathcal B$. Then $\Psi=\langle C,\mathcal H\rangle$ and $|\langle D(s),\mathcal H\rangle|\le320\Psi$. The latter pairing before taking its absolute value has coefficient vector $e_{11}$ outside the lower orders. In particular its coefficients on the nine additional patterns are zero. Let $\gamma$ be its coefficients through order seven including the constant. The checker expands the pairing with computed rows and $\hat s$, rounds down at $2^{-208}$ and obtains an absolute coefficient sum below 6,099. The total coefficient error is at most

$$
 882\cdot2^{51}2^{-129}+882\cdot 2^{10}2^{-310}+706\cdot2^{-208}<1.
$$

Thus $\|\gamma\|_1<6100$. The nonconstant weights of the exact score have absolute sum below 21,000 by the same test on the score file and (5). Both pairings vanish on the target. Subtracting the target therefore bounds the gap error by

$$
        320\Psi+6100\xi\le(320\cdot21000+6100)\epsilon ,
$$

proving (6). With only the 696 lower-order probabilities and a reported score, the left-hand expression still applies. Substitute an upper bound on $\Psi$ from (5) and include measurement error when bounding $\xi$.

### Using the interval functions

Suppose $y$ is a report with error at most $\eta$ in each of the 705 probabilities. Keep the unrounded result $v$ of `score.evaluate(y)` and the 696 entries $y_i$ through order seven. The interval from `score.interval(v, eta)` has center $v$ and radius $2^{-185}+2^{15}\eta$ by (5). Call its upper endpoint $e_+$. The function `gap11_interval` in [examples.py](examples.py) needs only these retained data and $\eta$. If $e_+<0$ the assumptions contradict each other and the function raises an error. Otherwise, let $\tilde p_i$ denote the rational target values and $\tilde p_{11}$ the target calculation at gap 11. They all have error below $a=2^{44}/S_0=2^{-456}$. The function returns the interval centered at $\tilde p_{11}$ with radius

$$
             R=320e_++6100\left(\max_{1\le |i|\le 7}
                         |y_i-\tilde p_i|+\eta+a\right)+a
$$

intersected with $[0,1]$. Here $|i|$ counts sites. The triangle inequality and the preceding estimate give coverage for any consistent candidate. The function does not test existence of such a candidate.

For the example in the overview let $y$ be the rational reference probabilities of the 110-state chain and $\eta=10^{-40}$. These reports are compatible with that chain since $a<\eta$. The interval for $\Psi$ contains zero. The difference on the six-site maximizer exceeds $\eta+a$, excluding the target. The checker obtains $R+a<1.2\cdot10^{-27}$, although the finite chain agrees with the target exactly at this gap. The interval is a worst-case prediction for all compatible candidates.

### Why the measured pairs alone cannot predict this gap

Could the prediction at gap 11 follow just by interpolating a reversible autocorrelation? Even knowing **all** the other integer gaps through 18 would leave the answer undetermined. We show this by applying two classical spectral facts to this target.

Write $p=\langle 1,f\rangle$. The [orbit rank of 30](#what-is-already-determined-by-the-gram-matrix) counts the distinct eigenvalues of $Q$ seen by $f$, including zero. With $x_j=\exp(\tau\lambda_j)$ for the 29 distinct negative eigenvalues and $w_j$ the squared lengths of the corresponding projections of $f$ divided by $p(1-p)$, we have

$$
 m_k=\langle f,K^kf\rangle
   =p^2+p(1-p)\sum_{j=1}^{29}w_j x_j^k,\qquad
 0<x_j<1,\quad w_j>0,\quad\sum_j w_j=1 .
$$

This is the finite spectral expansion of a reversible correlation, as in [Aldous and Fill, equations (3.50)–(3.52)](https://www.stat.berkeley.edu/~aldous/RWG/Book_Ralph/Ch3.S5.html), here on the invariant space.

Define the $19\times19$ matrix $D$ by $D_{ab}=m_{a+b}-p^2$ for $0\le a,b\le18$. It is the Gram matrix of $1,x,\ldots,x^{18}$ on the 29 nodes with masses $p(1-p)w_j$, so it is positive definite. Use the column $z=D^{-1}e_{11}$, with indices starting at zero, and let $q(x)=\sum_{a=0}^{18} z_a x^a$. Then

$$
           p(1-p)\sum_j w_j q(x_j)x_j^b=1_{\{b=11\}}
           \qquad(0\le b\le18).
$$

In particular $q$ is orthogonal to the other powers. The verifier gives $\|D^{-1}\|_\infty<2^{309}$ in maximum absolute row sum. By symmetry $\|z\|_1<2^{309}$, which bounds $|q|$ on $[0,1]$. Thus the two choices

$$
               w_j^\pm=w_j(1\pm 2^{-310}q(x_j))
$$

give strictly positive weights, with the same sum by the equation for $b=0$. Every $m_k$ for $0\le k\le18$ is preserved except $m_{11}$, which changes by exactly $\pm 2^{-310}$. Both changed values are still inside the decimal bracket above. The chosen size makes positivity easy to check. It need not be the largest possible change.

For the inverse bound, the moments up to 36 serve only to construct the alternatives from the target. They are not supplied as observations. In the study directory run

    python -B -c "from examples import certify_pair_substitutes; certify_pair_substitutes()"

The marginal $p$ uses only the stationary masses and is exact. Apply the [word error bound](#representing-the-target) with 36 steps and round $D$ down at $1/S_0$. Each entry error is below

$$
       (36\cdot4^{35}\cdot47+\sum_{i=0}^{35}4^i+1)/S_0<2^{82}/S_0 .
$$

The [left inverse test](#ranks-and-coefficients) at this precision verifies the claimed bound. The exact change is obtained from the Gram equations, without estimating 29 individual eigenvalues or subtracting rounded probabilities.

Both choices give genuine irreducible continuous-time chains. Use the [finite Jacobi inverse spectral construction of Gesztesy and Simon, Theorem 3.5](https://citeseerx.ist.psu.edu/document?doi=2e011a08a7b6070dbcdbb7f36a2c0014cabf6597&repid=rep1&type=pdf#page=12) with masses $p$ at 0 and $(1-p)w_j^\pm$ at $\lambda_j$. For completeness, orthonormalize $1,\lambda,\ldots,\lambda^{29}$ with positive leading coefficients in this measure. Multiplication by $\lambda$ is represented by a symmetric tridiagonal matrix $B$ because multiplication raises degree by one and is self-adjoint. The adjacent entries are positive by the ratios of leading coefficients. Its top eigenvalue is zero with a positive unit eigenvector $v$, by adding a sufficiently large scalar matrix and applying Perron–Frobenius. Since the first polynomial is 1, $v_1^2=p$. The matrix $\operatorname{diag}(v)^{-1}B\operatorname{diag}(v)$ has zero row sums, nonnegative off-diagonals and stationary reversible weights $v_i^2$. Color only its first state A. The probability of two A readings separated by $k\tau$ is $p(\exp(k\tau B))_{11}$, exactly the prescribed moment. A fixed marginal and this joint probability determine the whole two-color pair.

With the unmodified weights this construction even matches all real-time pairs. The 30 states are necessary for matching every pair in finite equilibrium. Indeed $(m_{i+j})_{0\le i,j\le29}$ has rank 30 by the Vandermonde matrix of the 29 nodes and the constant node 1. In a competing chain this same matrix is the Gram matrix of the 30 predictions of red from the current state. It cannot have rank larger than the number of states.

This 30-state chain still fails on triples. In a chain with one red state, the all-red probability at $0,t,2t$ is $\langle f,K_t f\rangle^2/p$ when its pairs agree. For the target it is larger by $p$ times the conditional variance of $K_t f$ within A. This variance is positive for small positive $t$ because $Qf$ on the two red main circles takes distinct values $-4,-64$. This explains why a spectral substitution for pairs alone does not establish the triple result.

### Resolution after retaining only the rounded score

For the same **known pair** compare two ways of retaining the reported all-A probabilities. In this comparison each of the 705 entries may have an arbitrary additive error in $[-\eta,\eta]$. The reports need not satisfy joint consistency constraints. The constant has no error. This is a worst-case statement, with no distribution of the errors assumed.

Write $p_0,p_1$ for the two probability vectors, augmented by the constant. If the whole vector is retained, the first overlap of the possible reports is at

$$
 \eta_{\rm vector}=\|p_1-p_0\|_\infty/2
           \in(9.7058,9.7059)\cdot10^{-32}.
$$

Now retain only the value computed by `score.evaluate`. Put $L=\sum_{i\ne\varnothing}|\hat\beta_i|$, which lies between 20,870 and 20,871. For each model the possible outputs fill a closed interval of radius $L\eta$ around $\hat\beta\cdot p_j$. Choose errors with the signs of the weights to attain the upper end, reverse them for the lower end, and interpolate to obtain the rest. Thus the first overlap is at

$$
 \eta_{\rm score}=\frac{|\hat\beta\cdot(p_1-p_0)|}{2L}
           \in(3.1345,3.1346)\cdot10^{-45}.
$$

For either rule every report can be classified correctly below the corresponding threshold and the guarantee is lost at equality. All nonconstant input probabilities lie between $1/2$ and $3/4$, so these endpoints are attainable even if individual reports must be in $[0,1]$. Restricting the reports to jointly consistent marginals need not permit the sign choices for the score. The coefficient error in (5) is irrelevant here, since the same **published dyadic** weights are used on both sides. Each threshold computed from the reference probabilities has absolute error at most $2^{44}/S_0$ by the triangle inequality. This compares two fixed rules for a single pair of models. No optimality among all scores is inferred.

In this pairwise test, keeping only the 696 lower-order entries has **the same threshold as keeping all 705**. The maximizing pattern of six sites lies among those entries, and the same midpoint still works at equality. Retaining the score computed from the full vector in addition to the 696 entries gives that same threshold. This fact for two fixed alternatives is compatible with needing nine more patterns for exact identification against the full sampled class.

The checker also constructs two distinct rational reports giving exactly the same published score. Let $\tilde p_0,\tilde p_1$ be the rational reference probabilities from the program. Give the constant sign zero and put $v_i=\operatorname{sign}\hat\beta_i$ on the rest. Take

$$
 t=\frac{\hat\beta\cdot(\tilde p_1-\tilde p_0)}{2L},\qquad
 y_0=\tilde p_0+t v,\qquad y_1=\tilde p_1-t v.
$$

The scores coincide at the arithmetic mean of the reference scores. All nonconstant entries of both reports are in $(0,1)$, and $|t|+2^{44}/S_0<10^{-40}$. This proves the claimed overlap using reports that can be evaluated exactly. The allowed error may be chosen separately for each entry. Neither report is required to be the law of a process.

### If every report must be a law

The preceding box of possible errors makes the threshold computable, but its extremal reports need not be consistent. The loss at tolerance $10^{-40}$ persists even if each report must itself come from **one continuous-time equilibrium process**. There is no need to coordinate errors of opposite signs across the entries.

Take a two-state chain which redraws its state at Poisson rate $\log(16)/\tau$, choosing A with probability $p=1/4$ and B otherwise. The two off-diagonal rates are proportional to the destination probabilities, so the chain is reversible. Its probability of A at every site in $t_1<\cdots<t_k$ in grid units is

$$
       p\prod_{j=2}^k \big(p+(1-p)16^{-(t_j-t_{j-1})}\big)
$$

since a gap either contains a redraw or preserves the previous state. All these numbers are rational.

Use one set of weights throughout, either the published weights or the exact statistic $\Psi$. Write $s_0,s_1,s_2$ for the values on the exact probability vectors of the target, the 110-state model and the two-state model. The computation gives $s_0<s_1<s_2$, $4<s_2<5$, and

$$
             2.975\cdot10^{-41}<\alpha=
             \frac{s_1-s_0}{s_2-s_0}<2.976\cdot10^{-41}.
$$

The [interval check](examples.py) encloses $s_0,s_1$ by (5) with the reference error $2^{-456}$. For $s_2$ only the coefficient error is needed. These intervals also cover the arithmetic with the published weights on true probabilities. For a lower bound divide the smallest possible numerator by the largest possible denominator and for an upper bound reverse the choices. The two choices of weights may give different $\alpha$.

Use the exact 110-state law as its own report. For the target's report, select the two-state process with probability $\alpha$ and the target otherwise, making the choice only once. The disjoint union with this stationary mixture is again an equilibrium process. Every event probability changes from the target's by at most $\alpha$, including every color assignment. Its score is exactly $(1-\alpha)s_0+\alpha s_2=s_1$. The reports remain distinct by the six-site discrepancy. Thus requiring consistency alone does not restore guaranteed separation at this tolerance. This argument gives a witness for that tolerance, leaving the precise threshold under consistency constraints unspecified.

### Checking positive matrices in batches

Let $J_0$ denote the transformed map to upper triangles here, rounded at $2^{-57}$. For each pattern coordinate take its row of $U$, divide by a nonnegative power of two to bound the absolute sum and round down at $2^{-96}$. Denote the resulting coordinate map by $C$. The exact map $C'$ applies the same positive scalings to $U'$. Each coefficient differs by less than $2^{-95}$. The two computed maps have row norm below 32, and $J_0$ has entries of magnitude at most one. Each pool coefficient vector $a$ is dyadic at scale $2^{57}$ with maximum entry at most $1/8$ in absolute value.

Round $J_0a$ down at $2^{-57}$ and reflect to a symmetric matrix $M$. The exact transformed matrix differs per entry by less than $350\cdot2^{-56}/8+2^{-57}<2^{-50}$. Propose a dyadic triangular factor $L$ of $M-2^{-42}I$ at the same scale. The difference between this shifted matrix and the rounded $LL^*$ is below $512\cdot2^{-57}$ per entry by integer checks. Even allowing an additional $2^{-51}$ per entry for the correction below,

$$
         42\left(2^{-50}+2^{-51}+513\cdot2^{-57}\right)<2^{-42}.
$$

Thus the exact matrix is positive definite.

For efficiency, the function `scaled` splits each signed integer factor into three base-$2^{19}$ digits with only the top digit signed. It computes the floor of the matrix product divided by $2^{57}$ by carrying from the bottom digits. Every digit product and sum uses signed 64-bit **integer** arithmetic. For $J_0a$ there are at most 350 terms with digit magnitudes at most $2^{19}$. For $LL^*$ there are at most 42 with digit magnitudes at most $2^{21}$. Even three such sums have absolute sum below $2^{50}$. A carry divides by $2^{19}$ and rounds down, including for negative inputs. If the full product is $\sum_{j=0}^4 b_j 2^{19j}$, carrying from $b_0$ to $b_3$ and adding $2^{19}b_4$ therefore gives the required floor.

In the first case the absolute sum of the high digits in a row of $J_0$ is at most $32\cdot 2^{19}+350$ and the high digits of $a$ have magnitude at most $2^{16}$. Thus the absolute sum in $2^{19}b_4$ is below $2^{60}$. In the second case the checker verifies the squared high digits in every row sum to less than $5\cdot2^{38}$. Cauchy–Schwarz again gives $|2^{19}b_4|<2^{60}$. These bounds leave room for the carries and final subtraction. Floating-point factorizations propose witnesses only.

### Four-coordinate tests

In the common system the stored pool gives $Ca$ rounded down at $2^{-96}$. The entry error relative to $C'a$ is below $350\cdot2^{-95}/8+2^{-96}<2^{-89}$. The computed coordinates have magnitude at most 4. For a four-by-four determinant the error is below

$$
             24((4+2^{-89})^4-4^4)<2^{-76}.
$$

The three-by-three error is smaller. Every sign used has magnitude exceeding $2^{-75}$ before taking the sign.

- For five points in four coordinates, alternate the signs of the determinants obtained by deleting each row in turn. Equal strict signs give a positive linear combination equal to zero by cofactor expansion.
- For two groups of four points, compute the first-column cofactors within each group. A common strict sign gives a positive combination with last three coordinates zero. The four-by-four determinant gives the sign of the resulting first coordinate after choosing positive weights. Check that the two groups give opposite signs.

Either criterion gives a convex combination vanishing on all four coordinates. A nonzero four-by-four minor also proves projection rank four on the exact kernel. This supplies both properties needed to continue (2) to a positive eigenvalue.

In the split system restrict $C$ to the four selected coordinates. The checker verifies for a proposed matrix $H$ and stored vector $x$ at scale $2^{96}$ that

$$
 \|H\|<2^{25},\quad \|I-CH\|<2^{-6},\quad \|x\|_\infty<1/8,\quad
 \|Cx\|_\infty<2^{-85}.
$$

Then $\|I-C'H\|<1/2$ and $\|C'x\|_\infty<2^{-84}$. Subtract $H(C'H)^{-1}C'x$ from $x$, a correction of size less than $2^{-58}$. The positive matrix test uses $x$ rounded down at $2^{-57}$. Replacing it by the corrected vector thus costs less than $33(2^{-57}+2^{-58})<2^{-51}$ in each entry of the exact transformed matrix, already allowed above. The selected coordinates now vanish exactly.

### Witness format

The `*.json.xz` files are compressed ASCII JSON arrays of integers in named fields. They contain numerical witnesses and no executable objects. All indices start at zero. Word and variable order is generated in [model.py](model.py) and [systems.py](systems.py). In particular unknowns are numbered on first occurrence in the row-major scan of $(G,W)$ against $W$. The free color allocations follow in upper-triangular order with the last diagonal omitted.

- [upper](upper.json.xz), [section](section.json.xz) and [split](split.json.xz) store independent equality row indices in `rows`, the integer matrix `basis` divided by two to the power `precision`, and the congruence `R` divided by $2^{110}$. The upper witness also supplies `dual` divided by $2^{100}$.
- [faces](faces.json.xz) has four direct witnesses in order $1,2,3,4$, each with its selected rows and vector `u` at scale $2^{280}$.
- [hulls](hulls.json.xz) gives the common coefficient vectors `a` at scale $2^{57}$. The lists in `sets` correspond to all four-subsets of the 61 ordinary indices in lexicographic order. Each contains five or eight vector indices or is empty. Empty entries must be covered by one of the four faces or by the separate checks.
- The split witness gives `cases` as pairs of four indices among the 77 optional patterns and integer vectors at scale $2^{96}$. The `separate` entry gives indices, independent rows and a direct vector at scale $2^{280}$. The verifier derives the required set of indices and removes them one at a time, so omissions and repetitions both fail.

For pattern indexing, first take the minimum of the forward and reversed gap tuples, then sort the distinct tuples lexicographically. The program checks integer certificates for the finite calculations. The arguments making a common Markov step, obtaining all real times and interpreting the limiting coordinate are analytic.

## Four readings with a longer schedule

This section concerns continuous-time equilibrium and a **different** supply of observations. Fix any $h>0$ and take all marginals of order at most four from the 67 consecutive sites $0,h,\ldots,66h$. These data determine the entire real-time color law. Thus with free timing the minimum order is four, by the 110-state example. No single four-site configuration is asserted to suffice. The eleven-site result and its lower bound above do not use this section.

### What is already determined by the Gram matrix

Here use $M=K_h$, $M'=P_h$ and let $Q'$ generate $P_t$. Define

$$
 \mathcal C=\operatorname{span}\{Q^j f:j\ge0\},\qquad
 \mathcal W=\mathcal C+E\mathcal C.
$$

We use three ranks. The span of the orbit of $f$ has dimension 30, its color split $\mathcal W$ has dimension 38, and the $Q$-invariant span of $\mathcal W$ is $V$ of dimension 46. The lower bounds follow from the following finite check. Use $q=2^{-16}Q$ and the three lists

- $q^j f$ for $0\le j\le29$,
- $E q^j f$ for $0\le j\le18$ and $(I-E)q^j f$ for $1\le j\le19$,
- the second list acted on by $q^b$ for $0\le b\le4$.

For the first two take the listed vectors as columns, for the last take them as rows. The [left inverse test](#ranks-and-coefficients) succeeds on each with norm bound $2^{350}$. Indeed rounding $q$ down on the $1/S_0$ grid has row-norm error below $47/S_0$ by the same trigonometric bounds as for the target. The computed norm is at most $3/4$, so both true and computed norms are below one. Starting with $f$, each step adds at most $48/S_0$ to the error, and the masks are exact. The entry error used in these tests is $2^{12}/S_0$, more than $33\cdot48/S_0$.

For the upper bounds use the [cyclic spaces](#why-two-sine-contributions-cancel) $C_k$ for $k=1,2$. Write $I_k$ for the quarter turn called $J$ there. Each $C_k$ has dimension at most eight by orthogonality to $I_k C_k$ in dimension 16. Hence the bound $14+8+8=30$ is attained. In particular $\mathcal C$ contains the individual place constants and each $C_k$ in full.

Fix $k$ for the moment. Write $c_0,s_0$ for the cosine and sine of $kx$ at 0. At $i=1,3$ use $c_i,s_i$ in the frame pulled back from 0 along its direct edge, so the angles are $kx$ at 1 and $k(x+\theta)$ at 3. Use the unrotated frame at 2. A superscript $w$ denotes the waiting copy. The four vectors

$$
 c_0,\quad c_0^w,\quad b=a_1c_1+a_3c_3,\quad
 b_*=(a_1/D_1)c_1^w+(a_3/D_3)c_3^w
$$

belong to $C_k$. In this section $D_i=d_i/2$ denotes the rate into a waiting copy. Apply $B_k$ to $c_0$ and subtract the terms at 0 and its copy to obtain $b$. Apply $(B_k+I)^{-1}$ to $c_0$ and $b$ to get $c_0^w/D_0$ and $b_*$. Each vector lies in a single color. Its quarter turn is therefore orthogonal to $\mathcal W$. This gives $14+12+12=38$ as the upper bound, also attained. Since main masses are proportional to $1/a_i$ on the circles and waiting masses to $D_i/a_i$, the resulting list of independent directions in each frequency of $\mathcal W$ is

$$
 c_0,\quad c_1,\quad c_3,\quad s_1-s_3,\quad c_2,\quad s_2
$$

and their waiting copies. In particular the listed functions can be used individually.

The spaces $I_k C_k$ are $Q$-invariant, since their coupling to place constants vanishes. In each of these eight-dimensional spaces $\mathcal W$ supplies four directions. The full invariant span is $V$ also for $M$, since distinct real eigenvalues have distinct exponentials. In each space the dimension must grow by at least one at every step until it reaches eight, or the span would already be invariant. Thus $\sum_{b=0}^4 M^b\mathcal W=V$. Also $1,M^a f$ for $0\le a\le28$ span $\mathcal C$. There are 30 distinct eigenvalues seen by $f$, one the simple constant mode, and interpolation on the other 29 suffices.

Consequently the constant and the words $M^b E M^a f$ with $a+b\le32$ span $V$. Pair these words across gaps of zero, one and two steps. Each pairing uses at most four readings in a span of $66h$. Equality for zero gap supplies an isometry $J$ taking the words to their candidate versions. The other two gaps give $\|M'Jv-JMv\|^2=0$ by expansion. Hence $P_tJ=JK_t$ by positive square roots and continuity, and $Q'J=JQ$. The images under $J$ are bounded. We also have $E'J=JE$ on $\mathcal W$, first on $\mathcal C$ by the words with $b=0$, then on $E\mathcal C$ by idempotence. The remaining issue is the color on the eight missing directions. Simply inserting another projection into the Gram matrix would require a fifth reading.

This also locates the obstruction for triples. If $\mathcal C$ had been all of $V$, the two-time products of $M^a f$ would already supply the isometry and step intertwining from all lags. All triples would supply $J^*E'J=E$ on $V$. A compression of an orthogonal projection that is itself a projection implies $E'J=JE$, by expanding $\|E'Jv-JEv\|^2$. Here $\mathcal C$ has only 30 dimensions. The triples determine the compression to that smaller space. It cannot be a projection, since otherwise $E\mathcal C\subseteq\mathcal C$ and $\mathcal W$ would also have dimension 30. The 110-state construction exhibits actual ambiguity.

### The candidate's opposite-color rates

We need the generator on functions restricted to one color. For $t>0$ let

$$
 F'_t=t^{-1}(E'P_t(I-E')+(I-E')P_t E').
$$

These maps are self-adjoint, preserve nonnegative functions and are uniformly bounded on $L^2$ near zero. In fact $F'_t1$ is uniformly bounded in supremum norm by the finite-dimensional Taylor expansion on $Jf,J(1-f)$. The Cauchy–Schwarz inequality $|F'_tu|^2\le (F'_t1)F'_t|u|^2$ and symmetry give the assertion first on bounded functions. The commutator $[P_t,E']/t$ has the same bound by changing one output sign. For $u\in\operatorname{Dom}Q'$ the semigroup difference quotients of $E'u$ are therefore bounded in $L^2$. The spectral theorem and Fatou's lemma give $E'u\in\operatorname{Dom}Q'$. Thus $F'_t$ has a strong limit on this dense domain and, by uniform boundedness, everywhere. Write it as $F'$.

Then $L'=Q'-F'$ is self-adjoint, nonpositive and diagonal in the two colors on $\operatorname{Dom}Q'$. Its semigroup preserves nonnegative functions. Indeed for $B(t)=\sum_a E'_aP_t E'_a$ the products $B(t/n)^n$ converge strongly to $\exp(tL')$. To see this on a domain vector $u$, telescope along $\exp(sL')u$ for $0\le s\le t$. On each vector of that orbit the one-step difference divided by the step length tends to zero. This holds uniformly since the orbit is compact in the graph norm and both difference quotients are bounded from the graph norm to $L^2$, by the spectral theorem and the bound on $F'_t$. Both steps are contractions, so the telescoping sum tends to zero, and density gives strong convergence.

On the place indicators and on $c_0$ in both frequencies we have $L'J=JL_c$ and $F'J=JF_c$, since these vectors have a single color and their $Q$ images are in $\mathcal C$. The [waiting-place selection](#locating-the-regions) therefore works on this small span. In detail, the large-time limit of $e^t\exp(tL')$ is used only on the span of the images of the place constants and these two cosines. This includes everything produced by $F'$ acting on the place constants. The limit keeps just the waiting indicators. The two passes through $F'$ with $\exp(tL')$ in between give $D_v e^{-td_v}$ there. Selecting the unique maximum as before shows that all place indicators map to an actual partition. Call its main and waiting regions $O_v,H_v$.

The semigroup of $L'$ preserves each region, by positivity and its diagonal action on their indicators. On each region it becomes a self-adjoint Markov semigroup after multiplying by $e^{d_vt}$ on $O_v$ or $e^t$ on $H_v$. Thus the quadratic form of $-L'$ on that region is bounded below by the corresponding rate times the squared norm.

For two regions $U,V_1$ write $F'_{U,V_1}=1_U F'1_{V_1}$ with the indicators acting by multiplication. All edges around the square and to the waiting copies have the same total rates as in the target in both directions. Indeed the column for each indicator follows from $F'J=JF_c$. A leaf column can involve the two cosines at 0, but its image is nonnegative and has zero integral off $O_0$ and its own waiting copy. On that copy its value is one, since $F'1$ has value one there and the other columns vanish there. This also places the images of both cosines at $O_0$ by subtraction in the first two leaf columns. Dividing each square or waiting block by its rate gives a Markov contraction between the conditional $L^2$ spaces. The reverse normalized block is its adjoint by detailed balance. In the global norm the block from functions on $H_v$ to functions on $O_v$ has norm at most $\sqrt{D_v}$.

### Separating the two sides of the square

For any of the listed waiting modes $g^w\in\mathcal W$, including the difference of sines, the image has a single color. Hence

$$
 \langle Jg^w,-L'Jg^w\rangle
   =\langle g^w,-Qg^w\rangle=\|g^w\|^2.
$$

Since all $d_v\ge4$, equality forces support on waiting regions and $L'Jg^w=-Jg^w$. Thus $F'Jg^w=JF_cg^w$ is on main regions with the opposite color. Applying this to $s_1^w-s_3^w$ determines the color of $J(D_1s_1-D_3s_3)$. The color of $J(s_1-s_3)$ is known, and $D_1\ne D_3$, so both $Js_i$ for $i=1,3$ have their correct color.

Take $u$ equal to $c_0,c_1,c_3$ or any direction at 2, supported at $v$. In $Qu$ every term now has its correct color after applying $J$. In particular from $c_1,c_3$ the component at 0 is purely cosine. Thus

$$
 L'Ju=-(d_v+a_vk^2)Ju,\qquad F'Ju=JF_cu,\qquad F'Ju^w=D_v Ju .
$$

The last identity puts $Ju$ on main regions, and the first rules out $O_j$ with $d_j>d_v$, since $d_v+a_vk^2\le2d_v$. In the global norm,

$$
 D_v^2\|Ju\|^2\le
 \sum_{d_j\le d_v} D_j\|1_{H_j}Ju^w\|^2
 \le D_v\|Ju^w\|^2=D_v^2\|Ju\|^2.
$$

Equality puts $Ju^w$ on $H_v$ and $Ju$ on $O_v$. The reverse normalized block is exact on this direction as well, since equality of norms for a contraction $T$ implies $T^*Tz=z$ on the vector $z$ attaining it.

At place 2 write $v_i,\tilde v_i$ for $c_i,s_i$ pulled back along the edge from 2 to $i=1,3$, and $T_i=F'_{O_i,O_2}/a_i$. The formula for $F'Jc_i$ gives $T_i^*Jc_i=Jv_i$ in conditional norms, so $T_i Jv_i=Jc_i$. For an arbitrary degree-$k$ direction $v$ at 2 write $v=\alpha_i v_i+\beta_i\tilde v_i$ in each frame. Compare $F'Jv$ with $JF_cv$ and remove the already identified waiting and cosine parts. The remaining identity is

$$
 \sum_{i=1,3} a_i\beta_i(T_iJ\tilde v_i-Js_i)=0 .
$$

The two linear forms $\beta_i$ are independent because $\sin(k\theta)\ne0$. Thus $Js_i$ are separately supported on $O_i$ and the reverse blocks are again exact by equality of conditional norms.

### Separating the sine at 0 from the waiting copies

In $Q(s_1-s_3)$ the sine at 0 cancels. The waiting difference and every other term have known colors. Hence $L'J(s_1-s_3)=JL_c(s_1-s_3)$. Restricting to $O_i$ gives the correct $L'$ and therefore $F'$ action on each $Js_i$. Remove the already identified term at 2 from $F'Js_i$ to get

$$
 a_0 Js_0+Js_i^w=a_0 x_i+u_i,\qquad
 x_i=F'_{O_0,O_i}Js_i/a_0,\quad u_i=F'_{H_i,O_i}Js_i .
$$

By the contractions, $\|x_i\|\le\|s_0\|$ and $\|u_i\|\le\|s_i^w\|$. Both are equalities by orthogonality on each side. Taking the inner product of the identities for 1 and 3 gives $\langle x_1,x_3\rangle=\|s_0\|^2$, so $x_1=x_3=x$. Then $u_1-u_3=J(s_1^w-s_3^w)$ has $L'$ eigenvalue $-1$. Restriction to the two waiting regions gives that eigenvalue for each $u_i$. Using the reverse contraction at equality,

$$
 (Q'+I)u_i=D_i Js_i=(Q'+I)Js_i^w .
$$

Consequently $Js_0-x$ lies in the kernel of $Q'+I$. The operator $Q+I$ on $V$ is invertible, by solving the waiting rows and then the main rows. Thus $Js_0$ is in the range of $Q'+I$ and is orthogonal to that kernel. Since $\|x\|=\|Js_0\|$, this forces $Js_0=x$ and $Js_i^w=u_i$.

Both harmonics can now be transported in both directions around the square. For the cosines at 0 this uses the formula for $F'Jc_0$ restricted to the two neighbors. For the sines it uses the last equality and the reverse contractions.

### The last waiting color

The [two leaf inequalities](#a-phase-then-its-heat-law) on $O_0$ and transport around the loop give $|Z|=1$ and $W_2=Z^2$ on each main circle as before. The loop is a Markov map on $O_0$ preserving conditional probability and sending $Z$ to $e^{i\theta}Z$ in one orientation. It sends $Z^j$ to $e^{ij\theta}Z^j$ for every integer $j$. Indeed the conditional variance of $Z$ after the map is zero, or equivalently one can use equality in the pointwise Schwarz inequality for a unital positive map. Irrationality makes the nonconstant stationary Fourier coefficients vanish. In particular $\Im Z\ne0$ almost everywhere.

On $O_0$ let $S_t$ have generator $A=L'+d_0I$ on the region. Set $a=a_0$, $U=\Re Z$, $V_1=\Im Z$. We know $AU=-aU$ and $A(2U^2-1)=-4a(2U^2-1)$ from the two cosines. Both $Z$ and $Z^2$ are in the domain. In the conditional stationary inner product

$$
 \Re\langle Z,AZ\rangle=-a,\qquad
 \Re\langle Z^2,AZ^2\rangle=-4a
$$

by the $Q'$ intertwining, since each mode is now supported in this single color and the opposite-color part has zero inner product with it.

For a stationary step of $S_t$ write $\Delta Z=Z_t-Z_0$, $r=|\Delta Z|$. Then

$$
 \mathbb E r^4=6-8\Re\langle Z,S_t Z\rangle
                  +2\Re\langle Z^2,S_t Z^2\rangle=o(t).
$$

Also $\mathbb E r^2=O(t)$, hence $\mathbb E r^3=o(t)$. Write $\mathbb E_0$ for expectation given the full starting state. In $L^2$ we have

$$
 t^{-1}\mathbb E_0 r^2\longrightarrow -2(U AU+V_1 A V_1),\qquad
 t^{-1}\mathbb E_0[(\Delta U)^2]\longrightarrow A(U^2)-2U AU=2aV_1^2.
$$

For points on the unit circle $(\Delta U)^2=V_1^2 r^2+O(r^3)$ and $(\Delta Z)^2=-Z_0^2 r^2+O(r^3)$. To see both, write $\bar Z_0\Delta Z=-r^2/2+iy$, where $y^2=r^2-r^4/4$. The errors vanish in $L^1$ after conditional expectation and division by $t$. Since $V_1^2>0$ almost everywhere, the first limit equals $2a$. It follows that $AV_1=-aV_1$. The second circle identity then gives $A(Z^2)-2Z AZ=-2aZ^2$ and so $A(Z^2)=-4a Z^2$.

We have obtained $L'Js_0=JL_cs_0$ in both frequencies. Thus $F'Js_0=JF_cs_0$ has the opposite color. Subtract the already located terms at 1 and 3 to obtain that color for $Js_0^w$. This proves $E'J=JE$ on all of $V$. The word calculation now gives every color law, and the heat-law conclusion follows. The use of four readings was in the paired words that recover the full semigroup action. Recovering the missing color action uses the specific rates, transports and leaf functions.

## Relation to earlier results

**Order and state count.** [Rydén's abstract](https://www.cambridge.org/core/journals/journal-of-applied-probability/article/abs/on-identifiability-and-order-of-continuoustime-aggregated-markov-chains-markovmodulated-poisson-processes-and-phasetype-distributions/FE3D6254299BA201DF0943B2817B4A74) defines the order of an aggregated chain by the least number of states needed to represent its law. Our order counts specified times within an event. Thus 110 is a sufficient state count for the simultaneous triple substitution. The minimum of four concerns the number of readings in the largest marginal when the schedule can vary.

**Three observations and aliasing.** [Gassiat, Cleynen and Robin, Theorem 2.1](https://arxiv.org/pdf/1306.4657#page=3) recover parameters up to state labels from three consecutive observations for known finite state count, full-rank transition matrix and linearly independent emission laws. Here the 110 emission laws are repetitions of just two point masses. The rank hypothesis on emissions fails even though the transition matrix at positive time has full rank. [Weiss and Nadler](https://proceedings.mlr.press/v37/weiss15.html) treat parametric models with exactly two aliased states. The counterexample above has two large classes of indistinguishable instantaneous outputs. Its comparison involves every real time triple and the entire output law.

**Independent emissions at the reading times.** The exact tests above specify deterministic labels. To compare with hidden Markov models with stochastic emissions, suppose that, conditionally on the hidden trajectory, distinct readings are independent and report A with probability $p(x)$ at hidden state $x$. Exact agreement on either sufficient schedule already forces $p\in\{0,1\}$ almost surely.

Indeed, on the sampled grid enlarge the state to the pair $(x,y)$ of hidden state and current report. With the stationary joint law, let $I_x$ embed functions of $x$ and write $P$ for the original sampled step. The enlarged step is $\widetilde P=I_x P I_x^*$ since $I_x^*$ averages over the new report. It is a reversible positive semidefinite contraction. The color indicator $g(x,y)=1_{\{y=A\}}$ is deterministic on this space.

The [eleven-site proof](#extending-the-agreement) gives $\widetilde P J=JK$ and $Jf=g$. For the [longer schedule](#what-is-already-determined-by-the-gram-matrix) the same identities follow with $K_h$ in place of $K$ from the three Gram pairings, before passing to real times. Since the target step is invertible on $V$, $g$ lies in the range of $\widetilde P$ and depends only on $x$. Thus

$$
      \int p(x)(1-p(x))\,d\pi'(x)=\|g-I_x I_x^*g\|^2=0
$$

for the hidden stationary law $\pi'$. One can now apply the deterministic proof on the original hidden space. No continuous-time extension of the enlarged step is needed. This reduction assumes independent draws at distinct times and addresses a different uncertainty from bounded errors in reported probabilities.

**Prediction from estimated probabilities.** In the one-symbol formulation of [Hsu, Kakade and Zhang, Condition 1 and Theorem 6](https://arxiv.org/pdf/0811.4413#page=4), the emission and transition matrices both have full column rank. For the finite comparison chain the emission matrix has rank two with 110 columns. Their sample bound for joint probabilities uses singular values of the observation model and of a two-reading matrix. Our estimate (4) starts with a deterministic bound on the supplied probabilities. It puts no confidence level on obtaining such a bound from trajectories.

**Durations versus readings.** [Fredkin and Rice, Theorem B](https://nvlpubs.nist.gov/nistpubs/jres/090/jresv90n6p517_A1b.pdf#page=3) give conditions for joint densities of successive pairs of dwell times in finite aggregated chains to determine higher dwell-time densities. They use distinct within-aggregate eigenvalues and nonvanishing coefficients. A dwell time requires knowing that there was no intervening exit. Three fixed-time colors can include arbitrarily many intervening switches. Moreover the same-color generator here has a repeated waiting eigenvalue $-1$.

**Four-point correlations.** [Phelps and coauthors, Figure 3](https://pubmed.ncbi.nlm.nih.gov/27992233/) illustrate the decomposition of two- and four-point time correlations by transition pathways. Their [analysis of fourth-order correlations](https://www.academia.edu/86183460/Using_Multiorder_Time_Correlation_Functions_TCFs_To_Elucidate_Biomolecular_Reaction_Pathways_from_Microsecond_Single_Molecule_Fluorescence_Experiments) passes over order three. For an indicator signal the uncentered product expectation is precisely the probability of A at every specified time. Lower products give the centering terms as well. The question here is how equality of such products over a prescribed schedule constrains every equilibrium realization, even one of unrestricted dimension.

**Lengths and ranks.** For process functions of rank at most $d$, [Schönhuth, equations (6.11)–(6.12)](https://arxiv.org/pdf/1101.3712#page=17) gives determination by strings of length $2d-1$. For this signal the rank on the $\tau$-grid is exactly 46. The Hankel matrix has rows for past strings, columns for future strings and entries equal to the probability of their concatenation. It factors through $V$, so has rank at most 46. Sum over unspecified letters on either side of a one-step cut, reversing the past. The matrix so obtained on $G$ is $(\langle g,K\tilde g\rangle)_{g,\tilde g\in G}$, of rank 46 by spanning and positive definiteness. These row and column combinations cannot increase rank. For the triple substitute the compressed representation has rank at most 42, giving another reason the laws must differ.

Substituting $d=46$ gives a guarantee from all strings of length 91 when both ranks obey the bound. An equilibrium argument can yield the same number without bounding the candidate rank. Start with the span of the two color indicators. Prepending a reading gives the span of $E_aK$ applied to the current space for both colors $a$. These spaces are nested by summing out the last reading. If growth stops it never resumes. Since $G$ spans, at most $46-2=44$ steps suffice to span $V$. These words include a color at the start, so their images automatically intertwine color. Pairing them across gaps of zero, one and two steps as in the longer-schedule proof then uses at most $2\cdot44+3=91$ sites. This explains the coincidence of the two counts.

The eleven-site design supplies only selected marginals. On the longer 67-site schedule, limiting the paired words to two readings per side leaves eight color directions to settle. The waiting rates and the two transports resolve those directions.

**Symmetric Markov extensions.** [Mitter, pp. 104–105](https://mitter.lids.mit.edu/publications/61_markov_random_AIM.pdf#page=4) asks when a stationary reflection-positive process is a function of a stationary symmetric Markov process. The question goes back to Klein. [Arveson, Theorem 2.3.13](https://www.isibang.ac.in/~soumyashant/misc/collected-works-of-arveson/1980s/1986_Markov_operators_and_OS-positive_processes.pdf#page=60) constructs discrete-time processes with no such extension. The [foundations study](../foundations/PROOF.md#the-realization-problem-and-symmetric-extensions) compares this existence question with ours. Each of our four [omission examples](#why-the-four-omission-examples-cannot-run-in-continuous-time) already has a finite reversible realization in discrete time. In particular every matrix of probabilities of matching past and future event lists read outwards from a midpoint is a Gram matrix of nonnegative vectors, by conditioning on that midpoint. The extra requirement that fails here is continuous-time equilibrium interpolation of the whole grid law, even on a larger space. A test of one matrix logarithm as in [Jia's criterion](#why-the-candidate-classes-differ) would only address the specified transition matrix.

[Petkov's manuscript, Theorem 3.3 and Corollary 3.4](https://hexagonmath.org/pdf/2611.00658v1#page=4), gives a six-label continuous-time example with nonnegative Gram factorizations for all mirrored partitions and no symmetric Markov realization on the same clock. Its [Theorem 3.5](https://hexagonmath.org/pdf/2611.00658v1#page=4) separates that example by a statistic of seven readings with a positive gap against all finite equilibrium chains. Our two-color target has a continuous-time equilibrium realization. For any fixed finite list of readings, its [finite approximations](#a-reproducible-finite-substitute) converge on every color assignment, using the bound $89t(2\pi/n)^2$ with $t$ equal to the span. If $H$ is any real statistic of $k$ readings, its expectation differs by at most $2^k\|H\|_\infty 89t(2\pi/n)^2$ on these approximations. Hence there is no positive gap from all finite equilibrium laws for that expectation. Vanishing of our exact score singles out the target law within a class that includes it.

**Positive extensions.** [Laurent and Varvitsiotis, Theorem 3.2](https://arxiv.org/pdf/1301.6616#page=9) use a positive semidefinite stress matrix and an injectivity condition to prove unique completion. The positive separator in (1) plays a related role. Here different entries can represent the same probability, and the modified diagonal uses the common-step constraint $P^2\le P$. [Mourrain and Schmüdgen, Theorem 3.1](https://arxiv.org/pdf/1406.4975#page=4) extend flat functionals under algebraic hypotheses. The counterexamples deliberately enlarge the Gram rank, then impose the color projections and a common step. A positive inner product alone does not give nonnegative transition entries.

A useful comparison of quantifiers is [Baldwin, Deutsch and Kalev, Definition 2](https://arxiv.org/pdf/1605.02109#page=3). Their strict completeness in matrix tomography distinguishes a bounded-rank state from positive semidefinite alternatives of arbitrary rank, subject to their stated exceptional set. Here the positive matrices encode word products of a common Markov step. The certificate singles out one specified target, with no exceptional case for that target. It gives no assertion over an entire rank class. Their [Corollary 2](https://arxiv.org/pdf/1605.02109#page=4) gives a linear error guarantee for matrix estimates under noisy strictly complete measurements. Here the particular map $\mathcal M_+^*$ yields a linear estimate on unmeasured products, followed by the semigroup argument in (4) for predictions at other times. The numerical constant in (6) comes from two explicit positive matrices for this one gap.

**Finite realization.** Existence of some finite Markov realization of the sampled target also follows directly from [Heller's criterion as stated by Boyle and Petersen, Theorem 4.38](https://petersen.web.unc.edu/wp-content/uploads/sites/17054/2018/04/06Jan2010.pdf#page=38). In their notation take $\ell v=\int v\,d\pi$, $r=1$ and $M_a=KE_a$ on $V$. The product formula follows from $\ell K=\ell$, and this representation is reduced by the rank calculation above.

Here is the required invariant polyhedral cone. The base $B=\{v\in V:v\ge0,\ \ell v=1\}$ is compact because $\|v\|_1=1$ there and $V$ is finite-dimensional. The [uniform kernel component](#room-for-a-perturbation) gives $Kv\ge 2^{-172}$ for all $v\in B$. Thus $KB$ is compact in the relative interior of $B$ since the supremum norm on $V$ is bounded by a constant times its Hilbert norm. Enclose $KB$ in a finite polytope $P\subset B$ by covering it with interiors of finitely many small cubes in the affine hyperplane and taking the convex hull of their vertices. Then $1=K1\in P$. For $v\in P$, either $E_av=0$ or $E_av/\ell(E_av)\in B$. Thus $M_a v$ lies in the cone on $P$. This cone contains $r$, has nonnegative $\ell$, is invariant, and contains no line because every nonzero member has positive mean. These are exactly the hypotheses in the criterion.

The counterexamples require control of the realizing step. The [finite compression](#preserving-every-word-under-finite-compression) preserves the observed space isometrically, keeps detailed balance, and produces both strictly positive entries and strictly positive eigenvalues. Heller's criterion alone makes no such assertions about the realizing transition matrix.

The specific results compared here are the explicit substitution for triples, the four-reading identification argument on the longer schedule, and the certified sufficient and necessary pattern count on eleven sites. The general tools of finite-rank reconstruction, separation and extension are established methods.
