# What a stationary record costs to generate

## Abstract

Fix a law of observations, allow arbitrary hidden states, and ask for the least mean number of hidden jumps per unit time. For a finite-dimensional symmetric representation we identify this cost in four ways. An exact reversible jump process on a standard Borel space, a limit of finite machines fitting a single fixed observation grid with vanishing dissipation, a symmetric flow on a compact set, and polynomial lower bounds give the same infimum. Finite cost is attained on a standard Borel space. A separate quantization argument controls the number of states needed to approximate the entire observed path. A four-state counterexample explains why such control for a *chosen* approximant gives no guarantee for an arbitrary machine fitting the grid. For a nonconstant reading of a finite irreducible equilibrium chain, fix a positive sampling interval and a positive path horizon. Among continuous-time machines matching every sampled word exactly at dissipation at most $s$, impose a fixed lower bound in $(0,1)$ on the path total variation (TV) gap. The minimum state count is of order $(\log(1/s))^2$ as $s\downarrow0$.

For a separate, explicitly defined rotation family we compare the number of occupied states, their stationary entropy, full-time dissipation, observation accuracy and testing time. For a badly approximable angle the best equilibrium error at state cap $m$ is of order $m^{-6}$ on a fixed spanning grid and on a fixed path interval. Distinguishing every such competitor with fixed small error takes a record of duration of order $m^{12}$. A positive stationary dissipation budget produces an additional risk term independent of duration. With several independent starts, allocating the time in response to observations can increase the state cap one can exclude by an unbounded factor at high confidence. In a second experiment discrete candidates need only match the samples. Two partitions of the same process with equal letter counts, group sizes and rank at the cut yield different exponents in the sampling interval. If the machine takes several steps between readings and pays dissipation on each, the state count can also depend on which intermediate outputs must agree.

With no state cap and simultaneous bounds on activity and dissipation, compactness of output laws for finite observations and an explicit approximation by rational chains give enclosures of optimal fixed-duration path errors and test risks. For an ergodic target the long-duration risks are determined by the largest stationary weight on which exact reproduction can occur.

### Reading guide

[Section 1](#1-experiments-and-conventions) defines the resources, the observations and the symmetric representation (1). The following questions use different assumptions.

- **How many hidden jumps are necessary?** [Section 2](#2-what-a-finite-grid-supplies) transfers a grid law to other times. [Section 3](#3-how-many-states-suffice-for-a-chosen-approximation) constructs a finite approximation. [Theorem 3](#4-the-least-mean-number-of-hidden-jumps) identifies the activity optimum. [Appendix N](#appendix-n-hidden-jump-counts-without-a-mean-bound) treats tightness and positive moments without a mean bound. [Appendix O](#appendix-o-binary-laws-forcing-heavy-tails-of-hidden-motion) forces power-law lower bounds using two colours.
- **Can snapshots miss rapid switches?** [Appendix B](#appendix-b-controlling-every-switch-time) treats small positive errors, rate bounds, intervals of constant colour and a budget for visible switches. [Appendix K](#appendix-k-finite-path-bounds-from-one-extra-observation) gives finite-error estimates from one more observation and explains the loss of precision for colours with memory. [Appendix C](#appendix-c-exact-samples-and-hidden-switches) bounds the path error for exact samples at a given state count. [Appendix D](#appendix-d-the-cost-of-hiding-fast-returns) attains the resulting order for two colours. [Appendix E](#appendix-e-exact-samples-of-an-arbitrary-finite-equilibrium-chain) extends the construction and gives a separate optimization for independent exponential stopping.
- **Does choosing irregular gaps reduce the number of readings?** [Appendix L](#appendix-l-how-many-freely-spaced-readings-constrain-path-error) distinguishes exact equilibrium identification from control of paths at small positive dissipation. [Appendix M](#appendix-m-weighting-a-constant-interval-by-the-colours-on-either-side) replaces very short gaps with a single weighted observation of a constant interval.
- **How much memory is needed to generate a given law?** [Section 5](#5-a-rotation-with-occasional-loss-of-phase) fixes the rotation family. [Sections 6–7](#6-recovering-positive-operators-without-a-rate-cutoff) bound the number and masses of occupied states. [Section 8](#8-a-finite-driven-generator-and-its-reversible-companion) constructs matching machines.
- **How long must one observe this rotation?** [Section 9](#9-how-long-must-one-watch) treats one stationary start and [Appendix A](#appendix-a-independent-starts-and-the-allocation-of-time) allows several independent starts with a common time budget.
- **Which steps must the rotation machine reproduce?** [Section 10](#10-a-different-experiment-at-the-same-observation-times) uses one discrete step per reading. [Appendix F](#appendix-f-a-discrete-clock-finer-than-the-observations) charges for extra steps between readings. [Appendix G](#appendix-g-a-construction-for-the-52-names-at-fixed-spacing) constructs the 52-name machine at fixed spacing. [Appendix H](#appendix-h-short-observation-intervals-for-the-52-names) permits shrinking spacing. [Appendix I](#appendix-i-keeping-a-separate-waiting-site-for-every-position) handles the 104 names and the 72 names with no fixed centre. [Appendix J](#appendix-j-total-state-count-and-the-mass-on-frequently-used-states) gives an irrational angle for which the total count and the number of frequently used states have different orders.
- **What changes without a state cap?** [Section 11](#11-two-budgets-without-a-cap-on-state-count) imposes bounds on activity and dissipation and encloses the optimal finite-duration errors. [Section 12](#12-the-exact-obstruction-to-reliable-testing-with-two-budgets) gives the limiting risks in terms of exact component weights.

[Section 13](#13-relation-to-prior-results) compares the statements and methods with earlier results.

## 1. Experiments and conventions

A machine is stationary and time homogeneous. The output at each time is a deterministic function of the current state, in an alphabet of size $d\ge 2$. Equilibrium means reversibility with no permutation of states under reversal. In continuous time we use strongly continuous Markov semigroups on $L^2(\pi)$ with stationary probability $\pi$. An equilibrium semigroup is self-adjoint. State spaces are standard Borel. When a jump process is specified, it has finite exit rate almost everywhere and no explosion from stationarity. We count only actual changes of state.

For a finite continuous-time chain write $q_{xy}$ for its rates, $q_x$ for its total exit rate and $F_{xy}=\pi_x q_{xy}$ for the stationary flow for $x\ne y$. Drop states of zero stationary mass. Its resources are

$$
 m=|\operatorname{supp}\pi|,\qquad
 H(\pi)=\sum_x\pi_x\log(1/\pi_x),\qquad
 A=\sum_x \pi_x q_x,\qquad
 \sigma=\sum_{x\ne y} F_{xy}\log(F_{xy}/F_{yx}).
$$

All sums over edges count both directions. All logarithms are natural. A zero numerator contributes zero and a positive numerator over zero gives infinity. $H$ measures the information in one stationary state. $A$ includes jumps preserving the output. $\sigma$ is the relative entropy rate of hidden paths against their reversals. Indeed the reversed rates $q^\dagger_{xy}=F_{yx}/\pi_x$ have the same exits. For a trajectory of length $u$ the waiting factors cancel and the expected sum of log rate ratios is $u\sigma$. Detailed balance is equivalent to $\sigma=0$. No identification with physical heat is assumed. On a general jump space use $F(dx,dy)=\pi(dx)q(x,dy)$ off the diagonal, its total mass for $A$ and $D(F\|F^\top)$ for dissipation when the mass is finite. A sampled *discrete* machine has instead $F_{xy}=\pi_x P_{xy}$ and pays $D(F\|F^\top)/t$ for step length $t$. Its dynamics need only be defined at the sampling times.

Total variation (TV) is the supremum over events. On a finite set it is half the sum of absolute differences. A grid error is the TV of joint laws, with all words included. A path error is the TV of the output laws on a fixed interval, including all switching times. A test from one random record of duration $T$ is a different experiment. In the asymptotic comparisons the target and the unit of time stay fixed.

### Symmetric targets

Let $V$ be a real Euclidean space, $e$ a unit vector, $Q=Q^*\le 0$ with $Qe=0$, and $E_i$ mutually orthogonal projections summing to $I$. Put $B(u)=\exp(uQ)$. We assume the following numbers are probabilities for every choice of symbols and nonnegative gaps,

$$
 p(i_0,\ldots,i_k)=
 \langle e,E_{i_0} B(u_1) E_{i_1}\cdots B(u_k)E_{i_k}e\rangle .
 \tag{1}
$$

They are consistent by the semigroup law and the projection identities and are time symmetric by transposition. The matrices in this representation need have no entrywise positivity. Restrict $V$ to the span of the word vectors on the right, including the empty word $e$. This space is invariant under all factors. Write $r=\dim V$ and omit null symbols. Fix $\tau>0$. The words with gaps $\tau$ still span $V$, since $Q$ is a polynomial in $B(\tau)$ by interpolation on its positive spectrum. If $V_j$ is the span using at most $j$ steps, $V_0$ has dimension $d$ and $V_{j+1}=\sum_i E_iB(\tau)V_j$ contains $V_j$ by summing the last symbol. Equality once implies equality from then on. Thus the least spanning depth $\ell$ is at most $r-d$.

Use a grid of $n=2\ell+3$ successive readings, or any longer grid, always with fixed spacing $\tau$. From words up to depth $\ell$ choose a basis $v_1,\ldots,v_r$, grouped by starting letter and containing all $E_i e$. The compact set of potential prediction vectors is

$$
 K=\{x\in V:\ \langle x,e\rangle=1,\ E_i x=x\text{ for some }i,\
               0\le\langle x,v_j\rangle\le1\text{ for all }j\}.
 \tag{2}
$$

On the block $E_i V$, the coordinates given by its basis words form an invertible linear map. The coordinate of $E_i e$ must be one, the remaining coordinates in that block vary in $[0,1]$, and all coordinates from other blocks vanish. Thus $K$ is a disjoint union of nonempty compact sets, one for each letter, affinely equivalent to cubes of dimensions $\dim E_i V-1$. The letter of $x$ is unique.

### A path law from (1)

Set $L=\sum_i E_iQE_i$ and $F_{ij}^0=E_iQE_j$ for distinct letters. For consecutive distinct letters $i_0,\ldots,i_k$ and holding times $u_0,\ldots,u_k$ summing to $U$, the density in the first $k$ holding times is

$$
 \langle e,E_{i_0} e^{u_0 L} F_{i_0 i_1}^0 e^{u_1 L}
          \cdots F_{i_{k-1}i_k}^0 e^{u_k L} E_{i_k} e\rangle .
 \tag{3}
$$

For $k=0$ this is the no-switch probability for that letter. Nonnegativity follows by taking a fine mesh, specifying exactly the indicated letters on the mesh with one mesh step at each switch, and dividing by the mesh width to the power $k$. On each letter block the one-step matrix is $I+hL+O(h^2)$ on its range. A change contributes $hF_{ij}^0+O(h^2)$. For interior switch times these products converge to (3), and boundary values follow by continuity. The exponential series with insertions of $\sum_{i\ne j}F_{ij}^0$ between the $L$ evolutions sums the integrated densities to $\langle e,e^{UQ}e\rangle=1$. Absolute convergence follows from bounded matrices and simplex volume $U^k/k!$. Splitting at designated observation times gives (1). This constructs a right-continuous output version with finitely many switches on bounded intervals. In particular a perturbation $O(h)$ of $Q$ in fixed dimension, preserving (1) as probabilities, changes this path law by $O_U(h)$ in TV. Telescope in (3), bound each change by $(k+1)C_U^{k+1}h$, then sum with the same simplex volumes and at most $d^{k+1}$ words.

## 2. What a finite grid supplies

Let a finite jump machine fit this grid within $\xi$ and satisfy $\sigma\le s$. Put $\epsilon=\xi+s$. Constants may depend on the target, basis, spacing and fixed observation horizon. They are uniform in the candidate, including its rates, masses and state count.

**Lemma 1.** On the same states there is an equilibrium chain with the same $\pi$, labels and exits. Its semigroup $P_u$ admits a map $J:V\to L^2(\pi)$ with

$$
 Je=1,\quad JE_i=\mathcal E_iJ,\quad
 J^*J=I+O(\epsilon),\qquad
 \|P_uJ-J B(u)\|_{2}\le C_U\sqrt{\epsilon}\quad(0\le u\le U).
 \tag{4}
$$

Here $\mathcal E_i$ is multiplication by the observed letter indicator and the norm is from $V$ to $L^2(\pi)$. The functions $Jv(x)=\langle z(x),v\rangle$ have $z(x)\in K$.

*Proof.* Take the rates $R=(q+q^\dagger)/2$. Write $\mathsf P,\mathsf P^-,\mathsf R$ for the original, reversed and averaged-rate stationary path laws of length $u$. The geometric mean measure $G=\sqrt{d\mathsf P\,d\mathsf P^-}$ is dominated both by $(\mathsf P+\mathsf P^-)/2$ and by $\mathsf R$. For the latter inequality use equal holding factors and the arithmetic-geometric mean inequality at each jump. Jensen gives
$\|G\|\ge \exp[-D(\mathsf P\|\mathsf P^-)/2]\ge \exp(-us/2)$.
Thus

$$
 \operatorname{TV}\big((\mathsf P+\mathsf P^-)/2,\mathsf R\big)
 \le 1-e^{-us/2}\le us/2 .
 \tag{5}
$$

The observation grid is invariant under reversal and its target law is symmetric. Its error for $R$ is at most $\xi+(n-1)\tau s/2$. Equation (5) compares the **mixture** of the two path laws with a single equilibrium process. It does not give a linear bound for the distance from a general oriented path law.

Map each basis word to its conditional probability under $R$ given the present hidden state. Extend linearly. The choice of basis gives the two exact identities in (4) and the constraints (2). By reversibility, the inner product of two such functions with $j$ steps between their starting points is a word probability with the left word read backwards. For $j=0$ a common starting letter is used once, and incompatible letters give zero. Unspecified positions are marginalized. At most $2\ell+j+1$ readings are needed. Thus for $j=0,1,2$,

$$
 J^*P_{j\tau}J=B(\tau)^j+O(\epsilon).
$$

Expanding the squared norm gives $\|P_\tau J-JB(\tau)\|_2=O(\sqrt\epsilon)$. For each eigenvalue $b>0$ of $B(\tau)$ one has $|x^{u/\tau}-b^{u/\tau}|\le C_U|x-b|$ on $[0,1]$, uniformly for $0\le u\le U$. Differentiate near $b$ and use boundedness away from it, with the zeroth power interpreted as one. Apply spectral calculus for $P_\tau$ to the image of each eigenvector. This gives (4). $\square$

For an exact equilibrium realization on a standard Borel space the same construction gives an isometry with $P_uJ=JB(u)$ for all $u$. Indeed these are the zero-error identities above, using the spectral theorem for a strongly continuous self-adjoint contraction semigroup. Conversely such an isometry preserving the unit and letters gives (1) by multiplication. This observation does not require the hidden process to be a jump process.

### 2.1. The law at times between readings

**Proposition 1a (interpolation).** Under the assumptions of Lemma 1, at any fixed number $k$ of times in $[0,U]$, the original machine's output has joint TV error at most $C_{k,U}(\xi+s)$. These constants can depend on the target, basis and grid spacing, with no dependence on the minimum gap among the $k$ chosen times. The result and Lemma 1 also hold for stationary countable nonexplosive jump chains with finite exits and $D(\mathsf P\|\mathsf P^-)\le us$ on every interval of length $u$. No bound on the number of states, stationary masses or mean jump rate enters. The assertion is about the oriented law of the **observations**. The number of queried times is held fixed.

*The companion in the countable case.* The stationary reversal is nonexplosive and has the same exits. Consider the minimal process at rates $R$ stopped at explosion. Reversing paths with finitely many jumps shows its surviving marginal from $\pi$ is dominated by $\pi$ at each time. Mark a portion of each rate so that its unmarked part is $\sqrt{q_{xy}q^\dagger_{xy}}$. Write
$a_x=q_x-\sum_{y\ne x}\sqrt{q_{xy}q^\dagger_{xy}}$ for the total marked rate. The mass surviving up to $u$ with no mark is precisely the mass of $G$ in Lemma 1. Thus the probability of a marked first jump before $u$ is at most $1-e^{-us/2}$. Its contribution from $x$ is $\pi_x a_x\int_0^u e^{-v q_x}\,dv$. Dividing by $u$ and using Fatou gives $\sum_x\pi_x a_x\le s/2$. The bound on the surviving marginal now bounds the expected number of marks before explosion and time $U$ by $Us/2$.

From any state of positive stationary mass the probability of at least $j$ jumps by $U$ with the first $j$ unmarked is at most the geometric mean of the corresponding forward and backward probabilities of at least $j$ jumps. This follows from Cauchy–Schwarz on the densities through the $j$th jump. Both probabilities tend to zero. Applying this after any specified mark as well as initially excludes explosion with finitely many marks. Almost surely there are only finitely many marks on the interval, so $R$ is nonexplosive. It preserves $\pi$ by symmetry. Lemma 1 now applies verbatim.

*Controlling the oriented law.* Write $C_u$ for the forward semigroup, $C_u^*$ for its stationary reverse and $J_+,J_-$ for the two basis-word maps made in the corresponding orientations. Like $J$ they intertwine the letter projections exactly and send $e$ to $1$. All three maps are uniformly bounded from $V$ to $L^\infty(\pi)$ since their basis functions are probabilities. Domination of $G$ by $\mathsf R$ gives
$D(\mathsf P\|\mathsf R)\le D(\mathsf P\|\mathsf P^-)/2\le us/2$
by integrating the log density ratio. The same holds in reverse. Conditioning on the common start and applying Pinsker pointwise bounds the $L^2(\pi)$ difference of conditional means of any path function bounded by one by $\sqrt{us}$. In particular $J_\pm-J=O_2(\sqrt\epsilon)$, and (4) yields

$$
 C_uJ_+-J_+B(u)=O_2(\sqrt\epsilon),\qquad
 C_u^*J_--J_-B(u)=O_2(\sqrt\epsilon)
 \tag{5a}
$$

uniformly for $u\le U+2\tau$. Here $O_2$ refers to the norm in (4). For instance replace $J_+$ with $J$, compare $C_u J$ to $P_u J$ by the conditional bound and use (4). Define $D_u=J_-^* C_u J_+-B(u)$. Gluing a past word to a future word directly on the original grid gives $D_0,D_\tau=O(\xi)$. For bounded $u,v$ in the preceding range with sum also in the range, expand the product of the two remainders in (5a), taking the adjoint of the reverse one. This gives

$$
 D_{u+v}=B(u)D_v+D_u B(v)-B(u)D_0 B(v)+O(\epsilon).
 \tag{5b}
$$

In an eigenbasis of $Q$, compare $(u,\tau)$ and $(\tau,u)$. Each entry of $D_u$ between distinct eigenvalues $\lambda,\mu$ is $O(\epsilon)$ since $|e^{\tau\lambda}-e^{\tau\mu}|>0$. For the block at one eigenvalue $\lambda$, let $f(u)$ be that block multiplied by $e^{-\lambda u}$. It satisfies $f(u+v)=f(u)+f(v)+O(\epsilon)$ and $f(\tau)=O(\xi)$. Hence $f(2u\bmod\tau)=2f(u)+O(\epsilon)$ for $0\le u<\tau$. The supremum $M$ of its norm on that interval is finite and satisfies $2M\le M+C\epsilon$. Adding $\tau$ a bounded number of times proves $D_u=O(\epsilon)$ up to $U$, also with repeated eigenvalues.

Finally telescope any word product from the right using $J_+$. Each letter projection contributes zero residual and each time factor contributes the first residual in (5a). Pair that residual on the left with the preceding factors applied in reverse to $1=J_-e$. Moving them across $J_-$ by (5a) costs $O_k(\sqrt\epsilon)$ in $L^2$, multiplied by another $O(\sqrt\epsilon)$ from the right. The main term uses $J_-^*(C_uJ_+-J_+B(u))=D_u-D_0B(u)=O(\epsilon)$. The final Gram error is $D_0$. Summing over the fixed $d^k$ words proves the assertion. $\square$

### 2.2. Losing one reading or one order in the error

**The length of the universal consecutive grid.** For every $r\ge d\ge2$ and $\tau>0$, put $a=r-d+1$. There exists a target of dimension $r$ for which $2a$ consecutive readings at spacing $\tau$ are insufficient even with zero error and exact equilibrium. The competitor can have dimension $r+1$. This is a worst-case statement for a single equally spaced grid. A chosen target or a different schedule may require fewer observations.

Choose $0<x_0<\cdots<x_{2a}<1$ and
$c_j=1/\prod_{i\ne j}(x_j-x_i)$. Taking leading coefficients in Lagrange interpolation gives
$\sum_j c_j x_j^k=0$ for $0\le k<2a$, and $1$ for $k=2a$. The signs are positive at even $j$ and negative at odd $j$. Normalize the negative and positive parts separately to probability measures, then multiply both by $1-p$ and add $p$ at $1$, where $0<p<1$. Call the resulting measures $\mu$ and $\nu$ in that order. They have $a+1$ and $a+2$ points. Their moments agree through order $2a-1$ and differ at order $2a$.

For each measure, map $x$ to $\lambda=\log(x)/\tau$ and form orthonormal polynomials in $\lambda$ of consecutive degrees with positive leading coefficients. Multiplication by $\lambda$ in that basis is a symmetric tridiagonal matrix $H$. Entries at distance at least two vanish by orthogonality, and consecutive off-diagonal entries are positive ratios of leading coefficients. Its largest eigenvalue is zero. Adding a large scalar to the diagonal and applying Perron–Frobenius gives a strictly positive unit vector $h$ for the zero eigenvalue of $H$. Thus $\operatorname{diag}(h)^{-1}H\operatorname{diag}(h)$ is an irreducible reversible generator with masses $h_i^2$.

Mark only state zero with letter one. The first polynomial is the constant one. Its squared projection on the zero eigenspace is $p$, so $h_0^2=p$. The return probability to state zero after $k\tau$ is $\int x^k\,d\mu$ or $\int x^k\,d\nu$. The probability of letter one at specified positions is $p$ times the product of these return probabilities at the intervening gaps. Inclusion-exclusion now gives agreement of all binary words on $2a$ consecutive readings. On $2a+1$ readings the event of letter one at both endpoints separates the laws. The powers of the step applied to the state-zero indicator span all coordinates by the Vandermonde determinant, since the spectral masses are positive at distinct points. These powers lie in the word span by marginalization.

For $d>2$ add $d-2$ isolated states with distinct new letters and the same positive masses on both sides, rescaling the old masses equally. This gives dimensions $r,r+1$. To make both machines irreducible add a common rate $c>0$ of redrawing the state independently from its own stationary distribution. The semigroup becomes $e^{-cu}P_u+(1-e^{-cu})\Pi$ where $\Pi$ is projection onto constants. Since $\Pi$ preserves every subspace containing $1$, the word spaces are unchanged in either direction. Conditioning on which gaps contain redraws splits the word into independent shorter pieces. Agreement up to length $2a$ persists and the endpoint difference at length $2a+1$ is multiplied by $e^{-2ac\tau}>0$.

For an explicit binary instance take $a=2$, $p=1/2$, $x_j=(j+1)/6$. Before adding the atom at one, the two sets of weights are proportional to the odd and even parts of $(1,4,6,4,1)$. The four-reading laws agree. The endpoint probability difference at five readings is
$p(1-p)4!/(8\cdot6^4)=1/1728$.

**The dissipation term.** Let a stationary three-cycle have positive rates $a_+,a_-$ in the two directions chosen so that
$\omega=\sqrt3(a_+-a_-)/2=2\pi/\tau$. Put $\lambda=3(a_++a_-)/2$. The two nonconstant Fourier modes have eigenvalues $-\lambda\pm\mathrm i\omega$. Mark just state zero. At spacing $\tau$ the transition is $e^{-\lambda\tau}I+(1-e^{-\lambda\tau})\Pi$, with $\Pi$ the uniform redraw. Thus all sampled words coincide with those of a two-state equilibrium target redrawing a Bernoulli letter of mean $p=1/3$ at rate $\lambda$. At $u=\tau/2$ the two powers on the nonconstant space give opposite signs. The probability of both endpoints marked is $p^2-p(1-p)e^{-\lambda u}$ on the cycle and $p^2+p(1-p)e^{-\lambda u}$ on the target. Mix a stationary weight $\gamma$ on the cycle with weight $1-\gamma$ on the target as disjoint components. The grid remains exact, while the gap is $2\gamma p(1-p)e^{-\lambda u}$ and dissipation is $\gamma(a_+-a_-)\log(a_+/a_-)$. Both are linear in $\gamma$. The same global redraw on both machines makes the example irreducible if desired. It multiplies the gap by the probability of no redraw and adds symmetric flow of order $\gamma^2$ per internal cycle edge, leaving dissipation of order $\gamma$.

**The observation error term.** For a two-state equilibrium redraw chain change the mean $p$ to $p+\delta$. A single reading differs by $|\delta|$ in TV. On $n$ readings use common redraw times and common uniform marks to couple the two processes. The probability of at least one different reading is at most $n|\delta|$. Thus the linear order in $\xi$ cannot be reduced uniformly either.

## 3. How many states suffice for a chosen approximation?

**Theorem 2 (path approximation).** Assume (1) has some equilibrium realization. Set $b=\max_i(\dim E_i V-1)\le r-d$. For fixed $U>0$, the path law on $[0,U]$ is within TV $\xi$ of that of a finite equilibrium continuous-time chain with

- $O_U(\xi^{-b})$ states, exits $O_U(1/\xi)$ and uniformly bounded rates of changing the output, or
- $O_U(\xi^{-b/2})$ states and unchanged exit bound $\Lambda$ if a reversible jump realization with exits bounded by $\Lambda$ is available.

If the essential prediction set within each letter can be covered by $O(\delta^{-a})$ balls of radius $\delta$, one can replace $b$ by $a$ in the corresponding construction. These are sufficient counts. The theorem makes no assertion of optimal exponents for a given law.

*Proof.* Take an exact isometry $J$ as in Section 2. Within each letter the prediction vector lies in an affine space of dimension $\dim E_i V-1$. Partition by prediction vectors into positive-mass cells of diameter at most $\delta$, using $O(\delta^{-b})$ cells by boundedness. For the cover variant use a cover of radius $\delta/2$ and assign points successively. Write $\Pi$ for conditional expectation onto these cells. It is an orthogonal projection, preserves constants, commutes with letters, and satisfies $\|(I-\Pi)J\|_2\le\delta$ by the bound on each conditional range.

**Projection estimate.** For contractions $T_j$ with $T_j J=J B_j$ and $T_j^*J=JB_j^*$,

$$
 \left\|J^*\Pi T_n\Pi\cdots\Pi T_1\Pi J-B_n\cdots B_1\right\|
 \le (2n+1)\delta^2 . \tag{6}
$$

For $\|v\|\le1$ define $v_0=v,\ v_j=B_jv_{j-1},\ y_0=\Pi Jv,\ y_j=\Pi T_jy_{j-1}$. Put $w_j=(I-\Pi)Jv_j$ and $d_j=y_j-\Pi Jv_j$. If $u_j=T_j(d_{j-1}-w_{j-1})$, its projections are $d_j$ and $l_j=(I-\Pi)u_j$. Orthogonality gives

$$
 \|d_j\|^2+\|l_j\|^2\le \|d_{j-1}\|^2+\delta^2,\qquad
 \sum_{j=1}^n\|l_j\|^2\le n\delta^2.
$$

By the adjoint relation, $J^*d_j=B_jJ^*d_{j-1}-B_jJ^*w_{j-1}-J^*l_j$.
Here $\|J^*w_j\|\le\delta^2$ and $\sum_j\|J^*l_j\|\le\delta\sum_j\|l_j\|\le n\delta^2$. Use $d_0=0$ and include the last $J^*w_n$ to obtain (6).

**Summing over words.** For $0<h\le1$ take the reversible step $S=P_h$ and its compression $S'=\Pi S\Pi$ on the cells, with stationary masses given by cell probabilities. For $i\ne j$ the nonnegative block $\mathcal E_i S\mathcal E_j$ has row sums $J E_i B(h) E_j e=O_\infty(h)$ by bounded prediction vectors. The adjoint satisfies the same bound. By Cauchy–Schwarz on the kernel, the $L^2$ operator norm is at most $Ch$. Same-letter blocks are contractions. Divide the change blocks by $Ch$. The intertwining and adjoint identities of (6) hold for every resulting factor. Sandwich between constant vectors and restore the scale. A fixed $n$-step word with $k$ changes has probability error at most $(2n+1)\delta^2(Ch)^k$. The number of such words is $d\binom nk(d-1)^k$. Summing gives an absolute error bound $C(n+1)\delta^2(1+C'h)^n$.

**Restoring continuous time.** Run both steps on clocks of rate $1/h$. Conditional on $N$ clock rings the ring times have the same law for the two machines and are independent of the steps. Dropping rings with no change only decreases TV. For $N$ Poisson with mean $U/h$,

$$
 \mathbb E[(N+1)(1+C'h)^N]=(1+(1+C'h)U/h)\exp(C'U).
$$

Hence compression costs $O_U(\delta^2/h)$ in path TV. The uncompressed clock changes the generator on $V$ to $(B(h)-I)/h=Q+O(h)$, costing $O_U(h)$ by (3). The finite generator is $(S'-I)/h$. Its exits are at most $1/h$, and the rate of changing letters is bounded by the row estimate. Use $h=\delta=c_U\xi$ with $c_U$ sufficiently small.

For the second assertion take a jump realization with generator $G$ and bounded exits. Then $GJ=JQ$ by differentiation, and $S=I+hG$ is a reversible Markov step for fixed $h=1/(1+\Lambda)$. It acts by $I+hQ$ on $JV$. Poissonization now gives the exact original generator. The only cost is $O_U(\delta^2/h)$, so use $\delta=c_U\sqrt\xi$. Each cell's exit is at most the conditional mean of the old exits. $\square$

A further bound used below holds for the construction with $S=P_h$ whenever the original jump realization has finite mean activity, even with unbounded exits. The compressed activity is
$\Pr\{\text{different cells at }0,h\}/h\le A$, since a cell change needs a jump. The choices $h=\delta\downarrow0$ give one sequence converging on every fixed interval.

## 4. The least mean number of hidden jumps

Let $\mu$ be a probability on $K$ and $w$ a finite nonnegative symmetric measure on $K^2$. Require

$$
 \int xx^*\,d\mu=I,\qquad
 \int f(x)\cdot Qx\,d\mu
   =\int f(x)\cdot(y-x)\,dw(x,y)
 \quad\text{for every continuous }f:K\to V . \tag{7}
$$

No absolute continuity of the marginal of $w$ with respect to $\mu$ is imposed here. For a symmetric matrix $H$ and a polynomial vector field $f$ define

$$
 B(H,f)=\min_{x\in K}\{x^*Hx-\operatorname{tr}H+f(x)\cdot Qx\},\quad
 L(f)=\max_{x,y\in K}\tfrac12(f(x)-f(y))\cdot(y-x).
 \tag{8}
$$

**Theorem 3 (activity).** The following extended nonnegative numbers coincide. The infimum of the empty set is infinite.

1. The infimum of activity over exact equilibrium jump realizations on standard Borel spaces.
2. The infimum of $\liminf_j A_j$ over finite jump machines with grid error and hidden dissipation rate both tending to zero.
3. The infimum of $w(K^2)$ under (7).
4. The supremum of $B(H,f)$ over $L(f)\le1$.

In item 2 one can instead require equilibrium throughout and convergence in output path TV on every fixed interval. If the common value $A_*$ is finite, items 1 and 3 attain it. Any fixed feasible pair in (8) gives the finite-error bound

$$
 A\ \ge\ B(H,f)-C_{H,f}(\xi+s)^{1/4} . \tag{9}
$$

The constant also depends on the fixed target and grid. No optimality of this error exponent is needed.

*Proof, from an exact process to (7).* The exact isometry in Section 2 gives $\mu$ as the law of $z$. Push the stationary jump flow to $(z(x),z(y))$ to obtain $w$. Differentiating the identity $P_tJ=JB(t)$ gives the second constraint. In detail, for a bounded coordinate function the first-jump decomposition gives the pointwise derivative $\int (Jv(y)-Jv(x))q(x,dy)$ almost everywhere. The difference quotient is bounded in absolute value by $2\|Jv\|_\infty q_x$, integrable at finite activity. Multiply by bounded functions of $z$ and pass to the limit. The first constraint is isometry. Diagonal mass of $w$ may be removed.

*From finite candidates to (7).* Pass to a subsequence with activities tending to a finite liminf $A_0$. Replace the machines by the reversible companions of Section 2, preserving activity. By compactness of $K$, take a weak limit $\mu$ of the laws of their prediction vectors. The moment condition follows from (4). For each $u>0$ take a further subsequential limit $\gamma_u$ of the stationary joint laws of the two prediction vectors at times $0,u$. These symmetric couplings have marginals $\mu$ and

$$
 \mathbb E_{\gamma_u}[y\mid x]=B(u)x,\qquad
 \gamma_u\{x\ne y\}\le u A_0 . \tag{10}
$$

Test (4) against any continuous function of the initial vector to get the conditional mean. For the mass bound use the expected number of jumps and lower semicontinuity of the mass of the open set off the diagonal. The subsequence for the coupling may depend on $u$. Along $u\downarrow0$ take a weak limit of $u^{-1}\mathbf1_{x\ne y}\gamma_u$, of total mass at most $A_0$. The integrand on the right of (7) vanishes on the diagonal. Equation (10) and $(B(u)-I)/u\to Q$ give (7).

*Removing mass carried by states of zero occupancy.* Write $w(dx,dy)=m(dx)P(x,dy)$ for its marginal $m$ and a reversible discrete kernel $P$. The zero flow needs no change. Let $D$ support the part of $m$ singular to $\mu$, with $\mu(D)=0$, and put $C=K\setminus D$. Equation (7) is an identity of vector measures. Thus $\int yP(x,dy)=x$ for $m$-almost every $x$ in $D$. Start the discrete chain in normalized $m$. From almost every point of $C$ the first positive return time $\rho$ to $C$ is finite almost surely. Indeed the events of a last visit at each nonnegative integer are disjoint with equal probability. If $m(C)=0$ then (7) has zero drift and one can take zero flow. Otherwise use

$$
 w'(dx,dy)=\mathbf1_C(x)m(dx)\Pr_x\{X_\rho\in dy\}.
$$

Reversing every finite returning path proves symmetry. Its marginal is $m|_C\ll\mu$. From step one up to the return the stopped position is a bounded martingale, so $\mathbb E_x X_\rho=\mathbb E_x X_1$ for $m$-almost every $x\in C$. Exceptional null sets are avoided by stationarity at the countably many steps. Thus (7) remains valid on $C$, and both sides vanish on $D$. Total mass has not increased.

*Realizing the flow.* Drop the diagonal, disintegrate the reduced flow as $\mu(dx)q(x,dy)$ and run the minimal jump process. Its exits are integrable. Before explosion the surviving marginal at each time is dominated by $\mu$, by reversing finite-jump paths and using symmetry. Hence the expected number of jumps up to time $t$ before explosion is at most $t\int q(x,K)\,d\mu(x)$, by integrating the exit intensity up to successive jump times and taking the limit. Explosion has probability zero. Domination now gives stationarity and reversal gives equilibrium. Strong continuity follows on bounded functions from the small probability of a jump and extends by density.

Define $Jv(x)=\langle x,v\rangle$. Equation (7) identifies its jump drift as $JQv$. Summing its increments, integrating their compensators and conditioning on the initial state gives

$$
 P_tJ=J+\int_0^t P_uJQ\,du=J B(t).
$$

The integrable jump count justifies the sum and boundedness gives uniqueness of the integral equation. The first constraint of (7) and (2) give the isometry, unit and label identities. Thus we have an exact realization with activity at most the flow mass. Section 3 gives finite reversible approximations of its path law at no higher activity. This proves equality of the first three infima in both versions. A bounded-mass minimizing sequence of pairs in (7) has a convergent subsequence by compactness. The constraints pass to its weak limit, giving the two attainment statements.

*Polynomial certificates.* Averaging (8) against a feasible $\mu$ and symmetrizing (7) gives $B(H,f)\le L(f)w(K^2)$. Conversely fix $0\le M<A_*$. Probabilities $\mu$ and symmetric measures $w$ of mass at most $M$ form a compact convex set. No point satisfies all constraints. By compactness finitely many continuous tests already suffice to exclude simultaneous satisfaction. Strictly separate their joint residuals and the moment residual from zero in finite dimension. Combining coefficients gives a symmetric $H$ and continuous $f$ with $B(H,f)>M L(f)$. In fact minimizing over $\mu$ uses a point mass, and maximizing the flow term uses equal masses on a maximizing edge and its reverse. The diagonal ensures $L(f)\ge0$. Uniform polynomial approximation on $K$ preserves strict separation. Divide both $H$ and $f$ by the new $L(f)$ if positive, or scale up if zero, obtaining a feasible certificate above $M$. This also proves the infinite case. For $A_*=0$ use the zero pair.

*Finite errors.* Use the companion's two-time law of prediction vectors. The moment error is $O(\epsilon)$ and replacing $B(u)x$ in the conditional mean by the actual conditional expectation costs $O(\sqrt\epsilon)$ in $L^2$, by (4) and conditional contraction. The averaged edge expression in (8) is zero on equal vectors and at most one elsewhere. Its expectation divided by $u$ is at most $A$. Replacing $(B(u)-I)/u$ by $Q$ adds $O(u)$. The total loss is $C_{H,f}(\epsilon+u+\sqrt\epsilon/u)$. Choose $u=\epsilon^{1/4}$ for small positive $\epsilon$ and take $u\downarrow0$ for zero. This proves (9). $\square$

### 4.1. A sharp certificate and a path counterexample

Let $Y$ flip between $-1$ and $+1$ at rate one in equilibrium. For (1) take $e=(1,1)/\sqrt2$, $E_i$ the coordinate projections and

$$
 Q=\begin{pmatrix}-1&1\\1&-1\end{pmatrix}.
$$

Here $\ell=0$, so three readings suffice for Theorem 3. The set $K$ consists of $\sqrt2$ times the coordinate vectors. Use $H=0$ and $f(x)=-x/2$ in (8). The edge expression is $\|x-y\|^2/4\le1$, and $-x^*Qx/2=1$ on both points. The two-state chain attains this lower bound. Thus $A_*=1$. Its stationary entropy $\log 2$ is also minimal, since the output is a deterministic function of the state and is uniform.

Independently let $Z$ jump from zero to one at rate one and back at rate $(1-p)/p$, with $0<p<1/2$. Start both chains in stationarity. Read $Y(-1)^Z$. All four states have positive mass and the product chain is irreducible and reversible. It has

$$
 A=1+2(1-p)<3,\qquad H=\log 2-p\log p-(1-p)\log(1-p).
$$

At any $n$ specified times the output law is within $np$ of the original by coupling to the same $Y$. Since no simultaneous jumps occur and either jump flips the output, the probability of no observed switch in time $U>0$ is

$$
 e^{-U}\left[(1-p)e^{-U}+p e^{-(1-p)U/p}\right]
 \ \longrightarrow\ e^{-2U}.
 \tag{11}
$$

The target probability is $e^{-U}$. Thus even uniform bounds on state count and mean activity, zero dissipation and near-minimal stationary entropy allow a nonvanishing path error. The short returns have unbounded individual rates. Theorem 2 constructs a good approximation and Theorem 3 minimizes a cost. Neither assertion says that every grid fit approximates paths. For a fixed finite number of readings the discrepancy tends to zero even when their spacings vary with $p$. [Theorem B](#b1-the-two-rate-bounds) gives sharp estimates under two rate caps. [Theorem C](#b7-one-probability-without-rate-bounds) shows that convergence of the no-switch probability in (11) to its target value for just one fixed length, together with vanishing grid error and dissipation, would suffice to restore path TV convergence.

### 4.2. A bound on every exit

In (7), adding $w(\cdot,K)\le\Lambda\mu$ characterizes exact equilibrium jump realizability with exits at most $\Lambda$. Exact realizations give this constraint directly. The marginal is already absolutely continuous, so disintegration after dropping diagonal mass suffices for the converse. It is also equivalent to the existence of grid approximants with this exit bound and vanishing $\xi+s$. In (10) multiply the event of a changed vector by any nonnegative continuous function of the initial vector. The chance to leave any starting state in time $u$ is at most $\Lambda u$. The resulting bound passes to both limits, using lower semicontinuity at the diagonal. Conversely use the bounded-exit construction of Theorem 2.

## 5. A rotation with occasional loss of phase

Sections 5–10 specialize to a family of records. Their state, entropy and testing rates below depend on this construction. The activity theorem had no rotation assumption.

### 5.1. Fifty-two sites

Fix an irrational number $\alpha$ and put $\theta=2\pi\alpha$. Four centres $0,1,2,3$ lie on a square in that cyclic order. Attach twelve separate leaves to each centre. At a centre the conditional stationary law $\mu$ of the internal coordinates $(p,z)\in\mathbb R^3\times\mathbb C$ gives each of three types probability $1/3$. Type one has $p=e_1$ and uniform $z$ on the unit circle. Types two and three have $p=e_j,z=0$ for the respective coordinate vector $e_j$. A leaf is a single state.

- From a centre jump to either specified neighbour at rate one. Choose the new type uniformly. Between two type-one positions rotate by $\theta_{30}=\theta$, $\theta_{03}=-\theta$ and zero on the other edges. Upon entering type one from another type draw a fresh uniform phase.
- Index a centre's leaves by the permutations $g$ of $(0,1,3)$ and signs $a=\pm1$. Set $u_g=0,1,\mathrm i$ when $g_1=0,1,3$ respectively. For that leaf put

$$
 b_{g,a}(p,z)=g\cdot p+\tfrac a2\operatorname{Re}(\overline{u_g} z).
$$

The outgoing rate is $b_{g,a}/16$. The return rate is one and the return law has density $3b_{g,a}/4$ relative to $\mu$. The functions are nonnegative, their sum is 16 and each has mean $4/3$. The centre has total exit rate three. Give each centre mass $1/8$ and each leaf mass $1/96$. The two directions of a leaf edge then have identical flow. Type selection and the opposite rotations give detailed balance between centres.

Initially read the full site name. There are 52 letters. The real functions spanned by $p_1,p_2,p_3,\operatorname{Re}z,\operatorname{Im}z$ on each centre and constants on each leaf form an invariant space of dimension $4\cdot5+48=68$. In fact the mean on moving to a neighbour is $(\mathbf1/3,e^{\mathrm i\theta_{ij}}z/3)$ and the mean on returning from a leaf is $(g/4,a u_g/16)$. These follow from circle moments $\mathbb Ez=\mathbb Ez^2=0,\ \mathbb E|z|^2=1$ conditional on type one. A leaf's instantaneous rate is obtained by differentiating a two-letter probability vector at zero gap. Sums and differences over its signs span all five coordinates as the leaf varies. Thus the word span is the full displayed space, carrying (1) with the stationary inner product and $e=1$.

### 5.2. One physical process and several ways to read it

Number original sites $v=0,\ldots,51$ in centre order, each centre followed by its twelve leaves, in lexicographic order of $g$ and then sign $-,+$. Write $R_v=3$ at a centre and $R_v=1$ at a leaf. Put $d_v=2+v,\ a_v=d_v/(2R_v)$. Multiply all original rates out of $v$ by $a_v$. Give each hidden state a dedicated waiting copy, enter it at rate $d_v/2$ and return to the same state at rate one. Total exits are now $d_v$ and one respectively. For each original mass element $\pi_0$ use weights $\pi_0/a_v$ on the original and $\pi_0 R_v$ on its copy, all divided by the same normalizer. This proves balance of the added edges and rescales all original flows by one common factor. The construction also works for stationary driven machines, rescaling their dissipation by that factor.

The following observations use this same stationary dynamics.

- **104 letters.** Keep each original site and each waiting site separate.
- **Two letters.** Colour the square alternately, each leaf opposite its parent, and each waiting site opposite its original. Every jump changes colour.
- **72 letters.** Choose $\omega$ from the identity, either single swap of opposite centres, or both swaps together. Merge the leaf $(j,0,k)$ at $i$ with $(j,k,0)$ at $\omega(i)$ for $\{j,k\}=\{1,3\}$ and the same sign. Apply the same rule to their waiting copies separately. This gives 16 leaf pairs, 16 waiting pairs and 40 singletons. The two colours remain readable.

The stationary probability of centres together with their own waiting copies is denoted by $B_c$. Without waiting copies it is $1/2$. With copies let $I_c=\{2,15,28,41\}$. Directly from the weights,

$$
 C_0=\sum_{d\in I_c}(6/d+3)/8,\qquad
 L_0=\sum_{d\in\{2,\ldots,53\}\setminus I_c}(2/d+1)/96,\qquad
 B_c=C_0/(C_0+L_0).
 \tag{12}
$$

All three observations with copies have the same word dimension 136. To see this it suffices to treat the two colours. On the doubled space write $Q=F_0-D_0$, with $D_0$ the exit multiplier and $F_0$ the off-colour blocks. The word span is invariant under $Q$ by differentiation, hence under $F_0$ and $D_0$ by colour projections. The distinct eigenvalues $1,d_v$ give the projection onto all copies and every individual original site by interpolation. Acting on the unit gives the original indicators. Applying the jump operator and restricting to copies gives every copy indicator. The leaf rates recover the centre coordinates as before, and the return edge transfers them to the copies. This exhausts the doubled space. Intermediate observations preserve it and refine the two colours. For any positive reading interval the logarithm argument of Section 1 gives the same span. Gluing past and future gives its Gram matrix, so the rank at a cut is also 136. A gap of one reading step at the cut inserts the positive definite $B(\tau)$ and preserves rank.

**Short grid.** Except for the two-colour reading, depth one suffices at every sufficiently small fixed $\tau>0$. The coefficient of $\tau$ in a centre-to-leaf word gives the rate to the accessible member of a pair, or the sum if both are at the same centre. The leaves with $g_1=0$ are singletons. Together with the centre indicator they recover the three $p_j$ through $p_2+3p_3$ and $3p_2+p_3$. Sign differences recover both components of $z$, as a pair has common $g_1$ and sign. At a waiting centre the same argument uses the coefficient of $\tau^2$ for returning then visiting the leaf. On a pair of original leaves, remaining in the pair has linear coefficients $-d_v$ that differ. On a pair of waiting leaves, the linear terms agree but the quadratic coefficients $(1+d_v/2)/2$ differ. In each case the other paired site is unreachable in these leading terms. Subtracting constants and scaling yields vectors with linearly independent limits within every letter. Thus five readings suffice at fixed short spacing. For the binary reading the general bound is 271. These are sufficient lengths for a grid **law**. No assertion of minimal length is needed.

### 5.3. Precision and stationary memory

Write $\|x\|_{\mathbb Z}$ for distance to an integer and define

$$
 \mathcal A_\alpha(u)=\min\{n\ge3:\ \|n\alpha\|_{\mathbb Z}\le u n^2\},\qquad u>0.
 \tag{13}
$$

This tends to infinity as $u\downarrow0$. Multiplying $u$ by a fixed positive constant changes $\mathcal A_\alpha$ by at most a constant factor. Indeed $\|kn\alpha\|_{\mathbb Z}\le k\|n\alpha\|_{\mathbb Z}$, so an integer multiple relaxes the left-to-right ratio by at least that multiple. For a badly approximable $\alpha$, meaning $\|n\alpha\|_{\mathbb Z}\ge b_0/n$ for some $b_0>0$, (13) is comparable to $u^{-1/3}$. The lower bound is direct. Pigeonholing supplies $1\le q\le L$ with $\|q\alpha\|_{\mathbb Z}\le1/L$, hence $q\ge b_0 L$. Take $L$ a large constant times $u^{-1/3}$. The example $\alpha=\sqrt2-1$ qualifies by $|2n^2-k^2|\ge1$ for integers $n>0,k$, applied to the nearest $k$ to $n\sqrt2$.

**Theorem 4 (continuous-time candidates).** Fix any one of the readings in Sections 5.1–5.2 and a grid as in Section 1, including the short-grid option just proved. Finite stationary jump machines must match its joint law to TV $\xi$ with dissipation rate at most $s$ throughout continuous time. The same result holds if the requirement is path TV $\xi$ over a fixed positive interval, using a grid contained in it for the lower bound. As $0<\xi+s\to0$, put $N=\mathcal A_\alpha(\sqrt{\xi+s})$. Then

$$
 m_{\min}\asymp N,\qquad
 \inf H(\pi)=\frac{B_c}{12}\log N+O(1),\qquad
 \pi(S^c)\ge\frac{B_c}{12}-C\left(N^{-1/2}+|S|/N\right)
 \tag{14}
$$

for every set $S$ of states in a qualifying model. Here $\asymp$ means uniform upper and lower positive constant factors. A construction with $O(N)$ states attains the entropy upper bound and leaves mass $B_c/12$ outside a bounded number of states. The lower bounds extend to countable nonexplosive candidates with stationary hidden path relative entropy at most $us$ on every interval of length $u$. At $\xi=s=0$ even a countable candidate is impossible. At $\xi=0$, $s>0$ the upper construction agrees at **all** observation times. In particular a positive fixed gap between readings does not reduce the order when the candidate runs continuously and pays for the whole interval.

For $\sqrt2-1$ the state scale is $(\xi+s)^{-1/6}$. Equivalently, at equilibrium the best error with at most $m$ states is of order $m^{-6}$ on the fixed grid and on the fixed path interval. Each bound follows by inversion with a sufficiently small or large constant. Their leading constants need not agree.

## 6. Recovering positive operators without a rate cutoff

This section and Section 7 prove the lower bounds in (14). Directly dividing (4) by a small time would amplify the errors. We instead smooth the vectors and adjust a positive operator to control only its transitions between letters.

### 6.1. A fine step used only in the proof

Sample the continuous candidate on a hidden mesh $h=\tau/(2n)$, with $n$ any large integer. Its transition matrix $P$ has stationary reversal $P^\dagger$. By data processing of the hidden path, the relative entropy of the one-step flow against its transpose is at most $hs$. This is valid on a countable state space. Put

$$
 G_{xy}=\sqrt{P_{xy}P^\dagger_{xy}},\quad W=G^2,\quad
 S=(W-I)/(2h),\qquad \eta=h+\sqrt{\xi+s}.
$$

$G$ is symmetric in the stationary inner product with nonnegative entries and row sums at most one. Its path weights are the geometric means of the two oriented weights. Over $k$ steps their total deficit from the arithmetic mixture is at most $khs/2$ by the proof of (5). On any set of the specified grid positions, the orientation mixture has error at most $\xi$ from the target. Indeed reversing the full grid, marginalizing and translating uses stationarity and target symmetry.

Map the chosen word basis to the corresponding words with step $W^n$ in place of $B(\tau)$, using just the steps of each word. Denote this map by $J$. Even if the kernel loses mass it takes the one-letter basis words to the actual indicators, so $Je=1$, $J$ commutes with letter projections and $\|J\|_{V\to L^\infty}\le C$. Both halves in the glued word calculation use this self-adjoint kernel. For $j=0,1,2$, their inner products with $j$ intermediate grid steps have error $O(\xi+s)$ by the deficit bound. Consequently

$$
 J^*J=I+O(\xi+s),\qquad \|W^nJ-JB(\tau)\|_2=O(\sqrt{\xi+s}).
 \tag{15}
$$

The operator $W$ has spectrum in $[0,1]$. For $1\le u\le 2$, $x\in[0,1]$ and any fixed eigenvalue $\lambda$ of $Q$,

$$
 |e^{u(x-1)/(2h)}-e^{u\lambda}|\le C(|x^n-e^{\tau\lambda}|+h).
$$

If $y=x^n<e^{\tau\lambda}/2$ this is immediate from boundedness. Otherwise the derivative of $\exp(un(y^{1/n}-1)/\tau)$ with respect to $y$ is bounded and its value at $e^{\tau\lambda}$ differs from $e^{u\lambda}$ by $O(h)$. Spectral calculus in (15) gives $e^{uS}J=JB(u)+O_2(\eta)$ on this interval. Here and below $O_p(\eta)$ for a map means an operator bound from $V$ to $L^p(\pi)$. Put

$$
 X=\int_1^2 e^{uS}J e^{-uQ}\,du .
$$

Then $X-J=O_2(\eta)$ and $SX-XQ=O_2(\eta)$, the latter by differentiating under the integral and subtracting the two endpoints. Both $X$ and $SX$ have uniformly bounded images of the unit ball in $L^\infty$ by the same endpoint identity and the sub-Markov property. $X$ need not commute with the letter projections.

### 6.2. Keeping only a bounded rate of changing letters

Let $c$ be the vector of actual letter indicators, and $v$ their smoothed version with components $X E_i e$. Thus $\mathbb E_\pi|v-c|\le C\eta$ and $|Sv|\le C_0$ pointwise, using the Euclidean norm of the letter vector. Choose a fixed $M>C_0$. Minimize over vector-valued $y$ the functional

$$
 \tfrac12\langle y,-Sy\rangle_\pi+M\mathbb E_\pi|y-c|.
$$

A minimizer $u$ may be taken in the pointwise convex hull of zero and the unit vectors. Projection onto this hull reduces distances to $c$, to zero and between any two values. This suffices since the energy is a sum of nonnegative weighted squared differences plus killing terms. That restricted set is weakly compact in $L^2$ and the functional is weakly lower semicontinuous by convexity and norm continuity for each fixed $h$. So an unrestricted minimizer with this bound exists also for countable state spaces. The supporting plane of the quadratic part at $v$ gives

$$
 (M-C_0)\mathbb E_\pi|u-c|\le(M+C_0)\mathbb E_\pi|v-c|.
$$

Taking a variation at each positive-mass state gives $|Su|\le M$ and $Su=M(u-c)/|u-c|$ wherever $u\ne c$. Thus with diagonal $D(x)=|u(x)-c(x)|/M$,

$$
 (I-DS)u=c,\qquad 0\le D\le 2/M,\qquad \mathbb E_\pi D=O(\eta).
$$

Let $Y=(I-DS)^{-1}$ and $A'=SY$. The inverse is entrywise nonnegative and substochastic. Indeed in $I-DS=I+D/(2h)-DW/(2h)$ divide each row by the positive diagonal $1+D/(2h)$ and use a geometric series with row norm strictly below one. The inverse on $L^2$ exists as well, by the identity $(I-UV)^{-1}=I+U(I-VU)^{-1}V$ with $U=\sqrt D,V=\sqrt D S$, since $I-\sqrt D S\sqrt D\ge I$. The bounded-function solutions coincide by uniqueness in $L^2$.

$A'=S(I-DS)^{-1}=(I-SD)^{-1}S$ is self-adjoint with nonnegative off-diagonal entries and nonpositive row sums. Where $D>0$ this follows from the row $(Y-I)/D$. Where $D=0$ the row of $Y$ is the identity row and the same claims follow from $SY$. Split $A'=L+F$ into its same-letter and different-letter blocks. From $A'c=Su$, the component for the starting letter bounds all outgoing rates to different letters plus any killing by $M$. Consequently $F$ is uniformly bounded in $L^\infty$ and $L^1$. There is no such requirement on $L$.

### 6.3. Resolvents

On the target let $Q=-D_0+F_0$ be its same-letter and different-letter blocks. Here $D_0$ is diagonal in the site decomposition since every jump changes letter. For fixed $a>0$ put

$$
 R_a=(aI-L)^{-1},\qquad T_a=R_a F R_a,\qquad R_a^0=(aI+D_0)^{-1}.
$$

These candidate operators are self-adjoint and entrywise nonnegative. $R_a$ is the integral of the killed semigroup against $e^{-au}$ and has both $L^1$ and $L^\infty$ norms at most $1/a$. In particular all displayed candidate operators $R_a,T_a$ have uniform bounds in those spaces. They satisfy

$$
 R_aJ=J R_a^0+O_1(\eta),\qquad
 T_aJ=J R_a^0 F_0 R_a^0+O_1(\eta).
 \tag{16}
$$

To see this, $X'=(I-DS)X$ satisfies $X'-J=O_1(\eta)$ and $A'X'=SX=JQ+O_1(\eta)$. For a target vector supported on one letter, restrict the last relation to that same letter. Contributions from other letters through $F$ are $O_1(\eta)$ by its uniform norm. Thus $L\mathcal E_i X' E_i= -J D_0 E_i+O_1(\eta)$. Subtract from $a\mathcal E_i X'E_i$ and apply $R_a$ to obtain the first formula. Next

$$
 R_a F X'=R_a A' X'-(aR_a-I)X'
          =J R_a^0 F_0+O_1(\eta).
$$

Replace $X'$ by $J$ using the bounded factors and compose with the first relation on the right to prove (16). The operators serve to compare prediction coordinates. They need not be the original hidden transition rates.

## 7. Why a fixed part of the stationary mass has to spread

### 7.1. Locating the hidden sites

With 52 letters solve for the required centre and leaf rate blocks by multiplying the $i,j$ block of $T_1$ by $(1+d_i)(1+d_j)$, using $d_i=3$ or $1$ for this paragraph. Equation (16) gives the correct target block on $JV$ up to $O_1(\eta)$. The observed letters are already the sites.

For every version with waiting copies we can coarsen to the two colours without increasing TV. When using a five-reading or other shorter grid for a finer alphabet, retain the map $J$ already obtained for that alphabet. Its full target space is the same, and it commutes with the binary projections. We can split $A'$ by **binary** colour in Section 6, as its cross-colour rates are bounded by its cross-letter rates. Equation (16) still holds. No additional binary readings are assumed.

Write $h_v,o_v$ for the target waiting and original site indicators and $h_*=\sum h_v$, $o_*=\sum o_v$. All errors below use $L^1(\pi)$ unless specified. A fixed number of factors uniformly bounded in $L^1$ propagates $O(\eta)$ errors by telescoping.

We use the following elementary observation. If $U$ is a self-adjoint order-preserving operator bounded uniformly in $L^1,L^\infty$, $f$ is uniformly bounded, $Uf=f+O_1(\eta)$ and for some fixed $k$,
$U^k1=f+r+O_1(\eta)$ with $\|r\|_\infty\le1/2$, then $\|f^-\|_1=O(\eta)$. Indeed $Uf^-\ge f^--|Uf-f|$, so
$\|f^-\|_1-O(\eta)\le\langle f^-,U^k1\rangle_\pi\le\|f^-\|_1/2+O(\eta)$.

Apply this to $U=2R_1$, $f=Jh_*$. On the target the multipliers are one on copies and $\beta_v=2/(1+d_v)<1$ on originals. The remainder $\sum_v\beta_v^k Jo_v$ has sup norm at most $1/2$ for a fixed large $k$. Hence $Jh_*$ is nonnegative up to $O_1(\eta)$. The target $T_1^0=R_1^0F_0R_1^0$ maps $h_*$ to $\sum_v d_v o_v/[4(1+d_v)]$. There is a polynomial $P$ with nonnegative coefficients agreeing with $1/(1-x)$ at all $x=1/(1+d_v)$. Truncate its geometric series far out and correct the first 52 coefficients by interpolating the residual at these distinct points. The corrections tend to zero by the fixed inverse Vandermonde matrix, and the original coefficients are one. Thus $4P(R_1)T_1Jh_*=Jo_*+O_1(\eta)$ gives the same lower sign bound for $Jo_*$. The two functions sum to one and have inner product $O(\eta)$ by (15). Their distances to the indicators of $S_*=\{Jh_*\ge1/2\}$ and $O_*=S_*^c$ are $O_1(\eta)$. On $[0,1]$ use $\min(x,1-x)\le2x(1-x)$ and outside it use boundedness and the negative parts.

We need the corresponding support property for **all** local vectors. For $y$ supported on the copies, write $b=|Jy|$ and $c_v=\langle b,Jo_v\rangle_\pi$. Since $Ub\ge b-|UJy-Jy|$, for every fixed $k$,

$$
 l_k=\langle b,U^k1_{O_*}\rangle_\pi\ge0,\quad
 l_{k+1}\ge l_k-O_k(\eta),\quad
 l_k=\sum_v\beta_v^k c_v+O_k(\eta).
$$

It follows that every $c_v=O(\eta)$. Otherwise divide by $\|c\|$ along a subsequence with $\|c\|/\eta\to\infty$ and take a limit of unit coefficient vectors. The resulting exponential sum is nonnegative and nondecreasing for all integer $k$, yet tends to zero. Its first 52 values force zero coefficients by invertibility of the Vandermonde matrix, a contradiction. In particular $l_0=O(\eta)$. Every vector $x$ supported on originals is $T_1^0 y$ for a vector on copies, since all the copy-to-original multipliers are positive. Hence

$$
 \|1_{S_*}Jx\|_1\le\langle T_1 1_{S_*}, |Jy|\rangle_\pi+O(\eta)
   =\sum_v\frac{d_v}{4(1+d_v)}c_v+O(\eta)=O(\eta).
$$

Multiplication by $1_{S_*}$, denoted by $P_*$, therefore transfers the target projection onto copies with error $O_1(\eta)$.

The operator $P_* T_a^2 P_*$ now transfers zero on originals and the multiplier $d_v/[2(a+1)^2(a+d_v)^2]$ on the waiting copy of $v$. For $a=d_u$ its maximum occurs only at $u$ since $d/(a+d)^2$ increases up to $a$ and decreases thereafter. Normalize by the maximum and apply the elementary observation to $Jh_u$. It is nonnegative up to $O_1(\eta)$. Apply $T_1$ and divide by the positive target multiplier to obtain the same property for $Jo_u$. These 104 functions are bounded, sum to one and have pairwise inner products $O(\eta)$. Assign each candidate state to a largest function. It is at least $1/104$. For every pair the integral of the product of positive parts is $O(\eta)$ by the negative-part bounds. Thus the sum of the nonwinning positive parts has integral $O(\eta)$, giving a partition whose indicators equal the 104 images up to $O_1(\eta)$.

### 7.2. From sites to types

Use $C_i$ for the candidate set assigned to a centre. A target coordinate at a site is extended by zero elsewhere. The images $Jb_{g,a}$ are nonnegative up to $O_1(\eta)$. Indeed apply $T_1$ to the corresponding original leaf indicator and retain the original side, then divide by the fixed positive rate and resolvent factors. The other output, on that leaf's waiting copy, is discarded by the projection just proved. In the 52-site model use the observed centre and leaf blocks directly. Inner products with every other site's indicator are $O(\eta)$, so the $L^1$ mass outside $C_i$ is $O(\eta)$. The same support statement for $Jp,Jz$ follows by taking linear combinations. For a waiting centre use $T_1$ on each such centre function and keep only the waiting side. This produces the identical local functions there up to a known positive scalar, so the same sign and support conclusions apply.

On one such set let $P=Jp,\ Z=Jz$ and define

$$
 r_0=\left|\sum_j P_j-1\right|+\sum_{g,a}(Jb_{g,a})^-,\qquad
 P'=\frac{P+r_0\mathbf1}{\sum_j P_j+3r_0}.
$$

Here $\int_{C_i}r_0\,d\pi=O(\eta)$, the denominator is at least one, $\sum P'_j=1$, $|P'-P|\le Cr_0$, and $g\cdot P'\ge0$ for all six permutations by averaging opposite signs. Every vector satisfying these restrictions obeys

$$
 1-\|P'\|^2\ge\tfrac16\min_j\|P'-e_j\|_1. \tag{17}
$$

For nonnegative coordinates use $\sum(P'_j)^2\le\max P'_j$. Two strictly negative components are impossible by choosing the zero of $g$ at the third. If one is $-l<0$, write the others as $v\le w$. Then $v\ge3l$, $w\ge(1+l)/2$ and $w=1+l-v\le1$. The left side is $2(vw-l(1+l))\ge v/3$, and the distance to the vertex of the largest component is $2v$.

By (15), the support bound and boundedness, the integral of the left side of (17) on $C_i$ is $O(\eta)$, since the target types have squared norm one. Round to a nearest vertex and denote the type-one set by $D_i$. On type two or three choose the two permutations vanishing on that type. Their opposite signs control the real and imaginary parts of $Z$. On type one the pair with $g_1=1$ bounds the excess over two of $|\operatorname{Re} Z|$. More explicitly, on a rounded vertex $e_j$, each $|\operatorname{Re}(\overline{u_g}Z)|/2$ is bounded by $g\cdot e_j+C\|P-e_j\|_1+\sum_a(Jb_{g,a})^-$. Therefore, writing $\nu_i=\pi(\,\cdot\,|D_i)$ and $Z_i=Z|_{D_i}$,

$$
 Jp_1=1_{D_i}+O_1(\eta),\quad Jz=1_{D_i}Z_i+O_1(\eta),\quad
 \mathbb E_{\nu_i}|Z_i|^2=1+O(\eta),\quad
 \mathbb E_{\nu_i}(|\operatorname{Re}Z_i|-2)_+=O(\eta). \tag{18}
$$

Here and in (18) the $L^1$ bounds extend over all states. The masses $\pi(D_i)$ equal one third of the corresponding target site masses up to $O(\eta)$, by averaging the recovered $Jp_1$. Each stays bounded away from zero. Their sum over centres and their copies is $B_c/3+O(\eta)$.

### 7.3. A transition that nearly rotates a coordinate

For adjacent centres take the $D_i,D_j$ block of $T_1$ and multiply by $(1+d_i)(1+d_j)$ using the total exits at their sites. Write $T_{ij}$ for this block. Put $a_i=1$ in the original model and $a_i=d_i/6$ in the model with waiting copies. Equations (16)–(18) imply, on $D_i$,

$$
 T_{ij}1=a_i/3+O_1(\eta),\qquad
 T_{ij}Z_j=(a_i/3)e^{\mathrm i\theta_{ij}} Z_i+O_1(\eta).
$$

Indeed $F_0$ applied to $p_1$ or $z$ at $j$ has on $i$ precisely those components. Its remaining local coordinates have negligible images on $D_i$ by the support estimates. The reverse block is the adjoint in the unconditioned stationary inner product. Thus $\pi(D_i)a_i=\pi(D_j)a_j+O(\eta)$, and the nonnegative measure $3\nu_i(x)T_{ij}(x,y)/a_i$ has both marginals within $O(\eta)$ in absolute sum of $\nu_i,\nu_j$. Scale down excessive rows, then excessive columns, then fill the deficits by their product divided by the common missing mass if positive. The mass moved is $O(\eta)$ since each deletion is bounded by the original excess. The transpose approximates the reverse measure to the same order. Bounded $Z_i$ therefore retain both forward and backward normalized identities in $L^1$ for the corrected conditional transition kernels.

Going once around the square from any $D_i$ yields a Markov kernel $P$ preserving $\nu_i$. Its reversal uses the transposed corrected couplings. For a waiting copy begin by returning to its parent and end by going back. The two additional blocks obey the same argument with multipliers one for the return and $d_i/2$ for entry, and angle zero. Composing a fixed number of conditional expectations, each an $L^1$ contraction between its two marginals, gives for $f=Z_i$, $\nu=\nu_i$,

$$
 \|Pf-e^{\mathrm i\theta}f\|_1+
 \|P^\dagger f-e^{-\mathrm i\theta}f\|_1\le C\eta. \tag{19}
$$

### 7.4. A bound on the stationary mass of one state

Let $N'=\mathcal A_\alpha(\eta)$. Pick $1\le q\le\lfloor N'/2\rfloor$ with $\phi=2\pi\|q\alpha\|_{\mathbb Z}\le C/N'$ by pigeonholing. A multiple $m$ of $q$ lies in $[N'/2,N')$. For large $N'$ its minimality test in (13) fails, giving

$$
 \eta m^2<\|m\alpha\|_{\mathbb Z}\le(m/q)\|q\alpha\|_{\mathbb Z},
 \qquad q\eta\le C\phi/N'.
$$

Also $\eta\le C/(N')^2$ by using $N'-1$. Even an extremely small $\phi$ is allowed. For convex 1-Lipschitz $\psi$ on the plane put $g(\beta)=\mathbb E_\nu\psi(e^{-\mathrm i\beta}f)$. Telescope (19) for $q$ steps in each direction. Conditional Jensen and stationarity then give

$$
 g(\beta\pm\phi)\le g(\beta)+C\phi/N'. \tag{20}
$$

Take $\psi(z)=|\operatorname{Im} z|$ and $\beta=\arg f(x)$ at a point with $f(x)\ne0$. The sum of the two rotated absolute projections is at least $2\cos\phi$ times the old one, with an excess of $2\sin\phi\,|f(x)|$ at $x$. Thus

$$
 2\sin\phi\,\nu_x|f(x)|
 \le g(\beta+\phi)+g(\beta-\phi)-2\cos\phi\,g(\beta)
 \le C(\phi/N'+\phi^2).
$$

Hence $\nu_x |f(x)|\le C/N'$ pointwise. Now take $\psi(z)=(|\operatorname{Re}z|-2)_+$. By (18) $g(0)=O(\eta)$. Iterate (20) at most $2\pi/\phi+1$ times and use boundedness of $f$ to cover the last angle of size at most $\phi$. This gives $g(\beta)=O(1/N')$ in all directions. Among $\lceil\sqrt{N'}\rceil$ equally spaced directions the largest absolute projection is within $O(1/N')$ of $|f|$. Bound the largest positive excess by their sum to obtain
$\mathbb E_\nu(|f|-2)_+=O((N')^{-1/2})$.

On the disjoint $D_i$ put $w(x)=\min(1,|Z_i(x)|^2/4)$, zero elsewhere. Uniform boundedness and (18) now imply

$$
 \sum_x\pi_xw(x)\ge B_c/12-C(N')^{-1/2},\qquad
 \pi_x w(x)\le C/N'.
$$

Removing any $|S|$ terms gives the mass bound. For $Z_i(x)\ne0$ we also have $\log(1/\pi_x)\ge\log N'+\log|Z_i(x)|-C$. Multiply by $\pi_x w(x)$ and sum, using that $w\log|Z_i|$ is bounded below with value zero at zero. Since $(N')^{-1/2}\log N'$ is bounded, this gives the entropy lower bound with additive constant. For positive $\xi+s$ take $h\le\sqrt{\xi+s}$ and use the constant-factor stability of (13). For $\xi=s=0$ send $h$ to zero. The mass outside every fixed finite set would be at least $B_c/12$, impossible for a countable probability law. This proves all lower assertions of (14).

## 8. A finite driven generator and its reversible companion

We give the matching upper bounds by a finite machine with the **exact** output law. The construction uses the finite driven realization in [Hidden dissipation](https://github.com/rykwfcyd-spec/terra-incognita-open/tree/main/studies/hidden-dissipation). A change in the mass carrying phase yields the sharper entropy coefficient in (14). We give the details to make the argument independent of that example.

### 8.1. Splitting a type

Take $n\ge21$, $c=1/3$, $d=\|n\alpha\|_{\mathbb Z}$ and $\delta=8d/n^2<1/100$. At every centre use these conditional masses.

- Type one has a plus and a minus group of mass $1/6$ each. Half the plus group has $n$ equally weighted phases $z=2\exp(2\pi\mathrm i k/n)$, $0\le k<n$. The rest of the plus group has a single zero coordinate, as does the minus group.
- Type two has plus and minus states of mass $1/6$ each. Type three is a single state of mass $1/3$. All have $z=0$.

Let $\nu$ be this distribution. Write $p_j$ for the type indicators, $D_j$ for the signed indicator of type $j=1,2$ and $A_0=D_1+2D_2$. First and second moments of $p$ and both parts of $z$ agree with the original $\mu$, since the circle carries a quarter of type one and has squared radius four. $A_0$ is orthogonal to the constant and all these coordinates. Use the old leaf rates with return density relative to $\nu$. All are nonnegative even at radius two, and all edge flows to leaves balance. The mean of $A_0$ on a return from any leaf is zero.

### 8.2. Passing to a neighbour

Use rate one to either neighbour. For its destination type probabilities $t_j$ and signed means $s_j$ given the current state prescribe

$$
 \begin{aligned}
 t_1&=c+\delta A_0,& t_2&=c-\delta A_0,& t_3&=c,\\
 s_1&=c(D_1-D_2/2)+\delta(p_1-p_2),&s_2&=-s_1/2 .
 \end{aligned}
$$

For $j=1,2$ the two group probabilities are $(t_j\pm s_j)/2$. Type one to type one preserves its sign. On type two, $|s_1|\le c/2+\delta$ and $t_1\ge c-2\delta$. On all types $|s_2|\le(c+\delta)/2$ and $t_2\ge c-2\delta$. Thus all allowed group transitions have a uniform positive lower bound. A plus-to-plus move within type one also preserves the split into a circle and a zero. Entries from other types choose the split in its stationary proportions and draw a uniform phase on the circle.

For a circle-to-circle step use a circulant transition whose first Fourier multiplier is $e^{\mathrm i\theta_{ij}}/(1+3\delta)$, with the transpose for the reverse edge. On edges with angle zero mix identity and uniform refresh. For the nonzero angle the radial boundary of the regular $n$-gon of unit phases in the desired direction is
$\rho=\cos(\pi/n)/\cos((1-2d)\pi/n)$. The chord through the two bracketing vertices intersects that ray at this radius. Moreover

$$
 \rho^{-1}-1=\frac{2\sin(d\pi/n)\sin((1-d)\pi/n)}{\cos(\pi/n)}
 \le \frac{2\pi^2d}{n^2\cos(\pi/n)}<3\delta .
$$

Therefore mix the two endpoints to reach the boundary and then mix with a uniform draw to shrink the mean to the desired radius. Translating the shift distribution cyclically gives a doubly stochastic matrix.

### 8.3. Exact agreement and cost

Call this neighbour kernel $T$. Averaging the formulas for $t_j,s_j$ against $\nu$ gives $c,0$ respectively. The preserved split on plus-to-plus steps retains its proportions because their group probability is constant on the source group. The circulant and reset decisions preserve uniformity. Hence $T$ preserves $\nu$ and the old site masses are stationary. The coordinate identities are

$$
 Tp_1=c+\delta A_0,\quad Tp_2=c-\delta A_0,\quad
 Tp_3=c,\quad Tz=c e^{\mathrm i\theta_{ij}}z,\quad TA_0=0.
 \tag{21}
$$

The phase identity uses $(c+\delta)/(1+3\delta)=c$. The last identity uses $s_1+2s_2=0$. Local copies of $A_0$ span an invariant subspace for the full generator and all site projections, since they transfer as zero to neighbours and leaves and the centre diagonal is scalar. With waits include their waiting copies as well. On the span of the original coordinates and these extra functions, quotienting by that subspace gives precisely the target generator and projections. The initial constant lies in this span and stationary expectation annihilates the extra subspace. Matrix exponentiation and multiplication thus give (1) for every word at every choice of times. This is exact despite the nonzero $\delta$.

The only unbalanced flows are between groups with positive reference flows in both directions. At $\delta=0$ the group flows balance. For example, between signs $r,t$ of types one and two, both directions have probability $c(1-rt/2)/2$ and the groups have equal mass. Within a type with two signs the group transition matrix is symmetric at zero, and the unsplit third type obeys balance by its mass. The circle-to-circle flows balance for all $\delta$ by transposition. The uniform splitting fractions cancel in all other flow ratios. Hence each remaining positive flow ratio is $1+O(\delta)$ uniformly, and paired terms $(F_{xy}-F_{yx})\log(F_{xy}/F_{yx})$ sum to $O(\delta^2)$ by bounded total activity. The time change and waiting copies preserve that order. The machine is irreducible because other centres allow transitions through type three, and each leaf communicates with its parent.

There are $4(n+5)+48$ states before waiting copies, twice that many after adding them. The only groups with size growing in $n$ have total stationary mass $B_c/12$, uniform separately within each phase grid. Thus the entropy is exactly $(B_c/12)\log n$ plus the entropy of the fixed distribution obtained by lumping each circle into one point. All exits are at most 53. For any imposed small dissipation budget $v>0$, take $n$ a sufficiently large fixed integer multiple of $\mathcal A_\alpha(\sqrt v)$ to achieve $\sigma\le v$ by (13).

If $s\ge\xi$ and $s>0$ take $v=s$ and keep the driven chain. If $\xi>s$, take $v=2\xi/U$ for a fixed interval covering the grid or path in question, then replace the generator by its reversible companion. Since the exact output law is symmetric, (5) bounds even the full output path error by $\xi$. The companion preserves masses and exits. Both regimes use $n\asymp N$ and give (14). $\square$

## 9. How long must one watch?

Here the target of Section 5 is specified to the statistician. The competing class consists of **all** stationary time-homogeneous continuous-time chains with at most $m$ occupied states, deterministic outputs, and hidden dissipation rate at most $s$. They may be reducible and need satisfy no uniform mixing or exit bound. From a single stationary record of duration $T$, define $R(m,T,s)$ as the infimum over tests of the larger of the target rejection probability and the worst competitor acceptance probability. A test may use either fixed-spacing observations with any fixed $\tau>0$ or all switch times.

**Theorem 5 (single record).** For the badly approximable angles of Section 5.3, both experiments satisfy, for sufficiently large $m,T$,

$$
 c\min\{1,sm^6+e^{-CT/m^{12}}\}
 \le R(m,T,s)\le C\min\{1,sm^6+e^{-cT/m^{12}}\}.
 \tag{22}
$$

The positive constants may change between inequalities. In particular, when $s=0$ the time needed to make both errors at most $1/4$ is of order $m^{12}$. For any irrational $\alpha$, as $T\to\infty$ and $s\downarrow0$, the largest state cap one can exclude with both errors at most $1/4$ has order

$$
 \mathcal A_\alpha\left(\sqrt{s+T^{-1/2}}\right).
 \tag{23}
$$

These are minimax testing statements. They do not estimate the number of states of the machine that actually emitted the record.

### 9.1. An event of substantial probability gives a small equilibrium fit

Take $N+1$ readings at spacing $\tau$ and fix a window of $k+1$ letters with $k\ge1$ and $N\ge 2k$. Average the word frequencies over all $N-k+1$ consecutive windows, and average this distribution with its reversal. Call the resulting random law $\widehat p$. For a competitor, let $E$ be an event of probability $p>0$. Then there is a stationary equilibrium continuous-time machine on at most the same states with the same labels and window law within

$$
 C_{k,\tau} a,\qquad a=\sqrt{(1+\log(1/p))/N}+s/p \tag{24}
$$

of $\mathbb E[\widehat p\mid E]$ in TV. The stationary weights may change. We prove the estimate for small $a$, since for larger $a$ the unit TV bound suffices.

Let $K$ be the hidden transition for one reading step and $K^\dagger$ its stationary reversal. Condition the hidden grid law on $E$. Its relative entropy from the original law is at most $\log(1/p)$ by data processing. Reversing both laws preserves this. Write $\rho_i$ for the conditional marginal at time $i$, $\rho,\rho'$ for the averages over the first and last $N$ positions respectively, and $L$ for the average law of an adjacent pair. Set $g=\sqrt{\rho/\pi}$, so $\|g\|_2=1$ and $g^2\le1/p$. The chain rule and convexity yield

$$
 D(L\|\rho_x K_{xy})\le\log(1/p)/N,\quad
 D(L\|\rho'_y K^\dagger_{yx})\le\log(1/p)/N.
$$

The squared Euclidean distance between square roots of probabilities is bounded by relative entropy, by Jensen and $-\log x\ge1-x$. Using the triangle inequality, $\|\rho'-\rho\|_1\le2/N$ and $\pi_y K^\dagger_{yx}=\pi_x K_{xy}$ gives

$$
 \sum_{x,y}\pi_x K_{xy}(g(x)-g(y))^2\le C(1+\log(1/p))/N. \tag{25}
$$

The conditional windows before reversal averaging differ in TV by $O_k(a)$ from a window begun at $\rho$ and evolved by $K$. Indeed the entropy of each conditional window against the original transitions started at its own marginal is bounded by the sum of the full-history conditional entropy increments on those steps, by convexity. Each increment occurs in at most $k$ windows. Apply Pinsker and average by Cauchy–Schwarz, paying $O(k/N)$ for endpoint weights.

On an unconditioned stationary path of length $k\tau$, (25), Cauchy–Schwarz and telescoping give $\mathbb E|g(X_0)^2-g(X_{k\tau})^2|\le C_k a$, also for the reverse. The conditional symmetrized law is thus within $O_k(a)$ after projection of the measure
$(g(X_0)^2\mathsf P+g(X_{k\tau})^2\mathsf P^-)/2$ in the notation of (5). Replace the second weight by $g(X_0)^2$. Equation (5) and $g^2\le1/p$ now give an error $O_{k,\tau}(s/p)$ in replacing the orientation mixture by its reversible companion $\mathsf R$. The conditional window law is within $O(a)$ of the projection of $g(X_0)^2\mathsf R$. The same bounds on the endpoint difference imply

$$
 \mathbb E^{\mathsf R}|g(X_0)^2-g(X_u)^2|\le C a \quad(0\le u\le k\tau).
 \tag{26}
$$

For the endpoint $k\tau$ compare the two path laws using (5) and the bound $1/p$ on the integrand. For shorter times write the absolute difference as the integral over levels of squared differences of threshold indicators. For every such indicator $b$ the expected squared difference is $2\langle b,(I-e^{uR})b\rangle_\pi$, nondecreasing in $u$ by the spectral theorem, where $R$ is the companion generator.

We make the weighted start stationary without increasing state count. Put
$f_0=\tau^{-1}\int_0^\tau e^{uR}g\,du$ and $f=(f_0+a)/\|f_0+a\|_2$.
For $z,w\ge0$ both $(z-w)^2$ and $z|z-w|$ are bounded by $|z^2-w^2|$. Jensen, (26) and $Rf_0=(e^{\tau R}g-g)/\tau$ imply

$$
 \|f_0-g\|_2^2+\langle g,|f_0-g|\rangle_\pi+
 \|Rf_0\|_2^2+\langle g,|Rf_0|\rangle_\pi\le C a .
$$

In particular $\|f_0^2-g^2\|_1\le Ca$ and the normalizing factor is $1+O(a)$. We have $\|f^2-g^2\|_1=O(a)$, $\|f-g\|_2=O(\sqrt a)$ and $\langle f,|Rf|\rangle_\pi=O(a)$ by Cauchy–Schwarz. These estimates avoid a factor $1/p$ on the statistical error in (24).

Apply the conservative Doob transform with function $f$. Change each off-diagonal rate to $R_{xy}f(y)/f(x)$ and restore zero row sums. This chain is reversible for $f^2\pi$ and $f>0$. Its stationary path measure $\mathsf P^f$ has density with respect to $\mathsf R$

$$
 f(X_0)f(X_{k\tau})
 \exp\!\left[-\int_0^{k\tau}(Rf/f)(X_u)\,du\right],
$$

by telescoping the jump rate ratios and subtracting the exits. The measure $\mathsf M=f(X_0)f(X_{k\tau})\mathsf R$ differs from $g(X_0)^2\mathsf R$ in integrated absolute mass by $O(a)$ using (26) transferred to $f^2$. On the side where $\mathsf P^f$ exceeds $\mathsf M$, use $(1-e^z)_+\le |z|$ to get

$$
 \int(d\mathsf P^f-d\mathsf M)_+
 \le\mathbb E^f\int_0^{k\tau}|Rf/f|(X_u)\,du
 = k\tau\langle f,|Rf|\rangle_\pi\le C a.
$$

Their total masses differ by $O(a)$, so this also bounds the opposite discrepancy up to a constant. Observing just the letters proves (24).

### 9.2. A test using only the grid

Use the fixed window from Section 1 and denote its target distribution by $p_*$. On the target, for constants depending only on the target and spacing,

$$
 \Pr\{\operatorname{TV}(\widehat p,p_*)>b\}\le C\exp(-cN b^2).
 \tag{27}
$$

For completeness, fix one of the finite irreducible exact generators in Section 8. Its transition after time $\tau$ has strictly positive entries because every finite connecting path can be followed within that time. Every row dominates the same positive measure of mass $\beta>0$, obtained from column minima. Given two initial states, couple succeeding steps using the common part with probability $\beta$, keeping equal states together thereafter. The expected number of unequal positions is bounded by $1/\beta$ including the initial position. In the Doob martingale exposing the states one by one, two choices at the exposed position change the conditional expected count of a fixed word by at most $(k+1)/\beta$, by this coupling. The bounded-difference martingale inequality gives an exponential tail on the scale $\sqrt N$ for counts. Stationarity gives their means. Union over the fixed finite alphabet of windows, normalize and use that reversal averaging contracts TV to obtain (27). This mixing estimate applies only to the known target.

For badly approximable angles, Section 5 gives a gap $D_m=c_0m^{-6}$ in equilibrium window TV, uniformly over all competitors at equilibrium for large $m$. Accept the target when $\operatorname{TV}(\widehat p,p_*)\le D_m/2$. Equation (27) bounds the target error. If a competitor passes with probability $p>0$, the conditional mean in (24) also lies in this TV ball by convexity. Hence $D_m\le 2C a$, so either $p\le C s m^6$ or $p\le\exp(1-cN/m^{12})$. Since $N=\lfloor T/\tau\rfloor$, this proves the upper side of (22). No mixing property of the competitor was used. For (23) use the threshold $C_0/\sqrt N$ in (27) making target error at most $1/4$. A passage probability at least $1/4$ gives an equilibrium fit to error $O(s+1/\sqrt N)$ by (24). Equation (14) excludes this for $m$ below a sufficiently small constant times (23).

### 9.3. An equilibrium competitor that hides even from continuous observation

We bound the output relative entropy from the target to a finite reversible competitor by

$$
 C(1+T)\delta^4 . \tag{28}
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

For badly approximable $\alpha$ choose $n$ by pigeonholing up to a small fixed multiple of $m$, so $n\asymp m$ and $\|n\alpha\|_{\mathbb Z}\le C/m$. The Section 8 machines use at most $m-1$ states and have $\delta=O(m^{-3})$. By (28) the equilibrium competitor has divergence $D\le C(1+T)m^{-12}$ from the target in the indicated direction. The sum of the two errors is at least $1-\operatorname{TV}\ge1-\sqrt{1-e^{-D}}\ge e^{-D}/2$, by the affinity bound used in (5) and Cauchy–Schwarz. This gives the exponential term in (22).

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
 \tag{28a}
$$

The score is invariant under reversal. Computing it uses at most $4r$ word indicators and $O(r^2)$ arithmetic operations after fixing the coefficients. The binary example uses at most 544 indicators per window. This count concerns pattern matches, without a guarantee on the precision required to determine the basis coefficients.

For an equilibrium candidate let $P$ be its step and $J$ its basis-word map. Conditional on the central hidden state, the past and future are independent, and each of $L_a,R_a$ has conditional mean $PJv_a-JB(\tau)v_a$. Consequently

$$
 D=\mathbb E f=\sum_a\|PJv_a-JB(\tau)v_a\|_2^2\ge0 .
 \tag{28b}
$$

Individual scores may be negative. The mean vanishes on the target. Conversely $D$ small gives $\|PJ-JB(\tau)\|\le C_1\sqrt D$. Since $P1=1$, self-adjointness implies $\|(I-B(\tau))J^*1\|\le C_1\sqrt D$. Also $\langle J^*1,e\rangle=1$, so simplicity of the unit eigenvalue gives $J^*1=e+O(\sqrt D)$. Write $v_a=W_a e$ and $Jv_a=W'_a1$ for the respective word operators. Then
$\langle Jv_a,Jv_b\rangle=\langle 1,(W'_a)^*Jv_b\rangle=\langle J^*1,W_a^*v_b\rangle+O(\sqrt D)$
by moving each factor through $J$ and using the exact projection identities. Thus $J^*J=I+O(\sqrt D)$. Section 2's spectral estimate now transfers the evolution at every bounded time to error $O_2(\sqrt D)$. In particular $D=0$ forces the full target law in equilibrium. The simple-eigenvalue assumption is essential to this inference. With two static letters and a mixture at the start, (28a) vanishes for every choice of mixture weights.

For the rotation the smoothing argument of Section 6 applies directly to a finite equilibrium generator $S$ because $e^{uS}J=JB(u)+O_2(\sqrt D)$. The inverse $Y$ there is nonnegative by writing $S=c(P'-I)$ for a finite constant $c$ at least the largest exit of this candidate and a stochastic $P'$. No uniform bound on $c$ enters. Section 7 only uses the Gram error at order $O(\eta)$, so take $\eta=\sqrt D$ when $D>0$. At $D=0$ use the exact conclusion above and Theorem 4. This gives $m\ge c_1\mathcal A_\alpha(\sqrt D)$ for small positive $D$. For the specified badly approximable angle the least equilibrium mean at state cap $m$ is therefore of order $m^{-6}$. The upper estimate follows from boundedness of $f$ and the window construction in Theorem 4.

On the target the conditional expectation of each $R_a$ given the entire observed past through index zero is zero. Testing against a specified past word gives the vector $B(\tau)v_a-\sum_b C_{ba}v_b=0$, and past cylinders generate the sigma-field. Thus $f$ has conditional mean zero given that same past, since $L_a$ has already been observed. Put $b_0=\ell+1$ and $M_f=\sum_a(1+\sum_b|C_{ba}|)^2$, so $|f|\le M_f$. Group window centres by their residue modulo $b_0$. In each group the preceding window ends by the next centre, giving martingale differences. The conditional exponential moment bound for each bounded centred score is $\exp(\lambda^2 M_f^2/2)$. Apply this to each group and then Hölder with exponent $b_0$ to their product. For $n=N-2\ell-1$ windows in $N+1$ readings,

$$
 \Pr_{*}\{\overline f>u\}\le
 \exp[-nu^2/(2b_0 M_f^2)]\quad(u>0).
 \tag{28c}
$$

An acceptance threshold $M_f\sqrt{2b_0\log 4/n}$ thus controls target rejection at $1/4$. If a competitor passes with probability at least $1/4$, (24) and the reversal symmetry of $f$ give an equilibrium machine of at most the same size with $D\le C(N^{-1/2}+s)$. Hence the single-score test achieves (23). Using instead half the equilibrium mean gap in the argument of Section 9.2 gives the upper side of (22). For a direct arithmetic illustration, on the unit-rate flip take $\tau=(\log2)/2$. A symmetric flip of rate $q$ then has correlation $2^{-q}$ at one step, and (28b) gives $D=(2^{-q}-1/2)^2/2$. For $q=1,2$ this is zero and $1/32$ respectively.

## 10. A different experiment at the same observation times

In this section the candidate is a discrete stationary chain required to match the sampled output **exactly at every word length**. It takes one step of duration $t$ per reading and pays $D(\pi_x P_{xy}\|\pi_yP_{yx})/t\le s$. This leaves the dynamics between observations unspecified. The underlying continuous target is still that of Section 5.

**Theorem 6 (choice of labels).** For each fixed irrational $\alpha$, the state count, entropy and tail estimates (14) hold with

$$
 N=\mathcal A_\alpha(t^p+\sqrt{s})\qquad (t^p+\sqrt{s}\longrightarrow0)
 \tag{29}
$$

and the following values of $p$.

- $p=2$ for 52 and 104 letters, and for 72 letters with no fixed centre of $\omega$.
- $p=1$ for the two colours, and for 72 letters when $\omega$ has a fixed centre.

In this statement the matching constructions leave outside a bounded set mass $B_c/12+o(1)$. At every fixed $t>0$ at least one finite reversible discrete chain works. For $\alpha=\sqrt2-1$ the two 72-letter regimes at equilibrium have orders $t^{-2/3}$ and $t^{-1/3}$ despite having the same number of pairs and singletons and the same rank at a cut. Equating $t^p$ and $\sqrt{s}$ gives crossover scales $s\asymp t^4$ and $s\asymp t^2$. No precise location of a jump in a finite optimum is implied.

For either $p=1$ reading one can impose a finer clock. Let the same matrix run $k\ge1$ steps per reading with step duration $h=t/k$, charge entropy production for **each** step, and require exact output only at readings. Uniformly for $0<t\le T_0$ with $T_0$ fixed, the same conclusions hold with $N=\mathcal A_\alpha(h+\sqrt s)$ as $h+\sqrt s\to0$. Appendix F analyzes the $p=2$ readings under a finer clock.

### 10.1. Lower bounds for one or many hidden steps

For a $p=1$ reading first retain only the binary colouring. Take grid spacing $\tau=2\lceil1/(2t)\rceil t$ in Section 6, so $1\le\tau\le1+2T_0$ and $\tau/(2h)$ is an integer. Exact agreement at every length gives (15) with $\xi=0$ using the actual internal step for $P$. The words in Section 1 may be chosen uniformly from finitely many bases. At each spacing the selected basis stays independent on a neighbourhood by continuity, and a finite subcover gives bounded inverse norms and bounded word length. All constants in Section 6 are uniform on this compact interval. Section 7 now gives (14) with $N=\mathcal A_\alpha(h+\sqrt s)$, including the one-step case.

For $p=2$ we need to retain the first-order correction to the rate of a rare step. Use the full observed alphabet. Put $G_{xy}=\sqrt{P_{xy}P^\dagger_{xy}}$ for the discrete candidate. Let $F$ be its different-letter blocks divided by $t$ and $F_t^0$ the corresponding blocks of $B(t)$ divided by $t$. The latter operator is uniformly bounded on $V$. Form a basis at a fixed positive spacing and round the gaps to multiples of $t$, using the **rounded target basis** to define $J$ by substituting $G$ for each step. The change of basis is uniformly conditioned for small $t$. The unit and projection identities hold and $J^*J=I+O(s)$ with $\|J\|_{V\to L^\infty}\le C$, by the path comparison of Section 6.

We claim

$$
 \|FJ-JF_t^0\|_2\le C\sqrt s . \tag{30}
$$

For every event on $k$ steps the geometric-mean mass is at most the exact target mass, since both orientations have the same target output. Their total deficit is at most $kts/2$. Take two basis words of lengths $j,l$ on either side of a designated change step. In the bilinear form $\langle Ju,FJv\rangle_\pi$ the deficit from $\langle u,F_t^0 v\rangle$ is nonnegative for these words. Dropping their letter conditions can only enlarge it, by additivity over complementary events. With $x=\|F1-JF_t^0 e\|_2$, this bounds the deficit by

$$
 \langle e,F_t^0 e\rangle-\langle G^j1,F G^l1\rangle_\pi
 \le s/2+\langle 2-G^j1-G^l1,F1\rangle_\pi
 \le C(s+\sqrt{s}\,x).
$$

Indeed $jt,lt$ are bounded, each $1-G^j1$ is in $[0,1]$ with mean $O(s)$ and norm $O(\sqrt s)$, and $JF_t^0 e$ is uniformly bounded. The first $s/2$ comes from the single change step after division by $t$. Expand signed vectors in the well-conditioned basis to obtain the same bound on absolute errors of arbitrary bounded bilinear forms. For a basis word $v$, or for $v=e$, positivity of the deficit for **two successive changes** gives $\|FJv\|_2^2\le\|F_t^0 v\|^2$ by gluing. Expanding the square for $v=e$ gives $x^2\le C(s+\sqrt{s}\,x)$, hence $x=O(\sqrt s)$. Repeating the expansion for each basis word proves (30).

Choose a fixed cutoff $M>2\|JF_t^0e\|_\infty+1$ uniformly and delete rows with $F1>M$ and their corresponding columns. On the removed rows $F1\le 2|F1-JF_t^0 e|$, so the removed stationary flow is $O(s)$ by (30) and self-adjointness. The remaining operator has bounded $L^1,L^\infty$ norms and gives $F_t^0$ on $JV$ to error $O_1(\sqrt s)$. These operations, including the square expansion, hold for countably many states since for each $t>0$ the original $F$ has row bound $1/t$.

Adjacent sites in the full graph have no two-jump path between them by bipartiteness. For the total exits $d_i,d_j$ of their sites,

$$
 E_i B(t)E_j/t=
 \left(1-(d_i+d_j)t/2\right) E_i F_0 E_j+O(t^2).
 \tag{31}
$$

This follows by expanding $(F_0-D_0)^2$ in the exponential. Divide the corresponding candidate blocks by the positive prefactor, the same in either direction. This gives the needed rates to error $O_1(t^2+\sqrt s)$. For the 72-letter case with no fixed centre, the two leaves in each pair have different parents opposite on the square. From one parent the other leaf is at distance at least three. Acting on the pair indicator in (31) therefore recovers the desired local $b_{g,a}$ to the same order using the exit of the accessible leaf. All centres and their copies are individually named. For the copy coordinates apply the corrected direct centre-copy blocks to the local $b$ functions. Thus the support, rounding, coupling and atom arguments of Sections 7.2–7.4 apply with $\eta=t^2+\sqrt s$, proving the sharper lower bound.

### 10.2. Lifting the exact small subspace to a polygon

If $\sqrt s\ge t^p$, sample the exact finite driven machine of Section 8. Data processing at the two endpoints bounds entropy per step by $ts$, and all mass and entropy upper bounds follow. For the finer-clock version use the same argument with $h$ replacing $t$ throughout the construction and read only every $k$th step. In the remaining regime we construct a reversible discrete chain.

Temporarily give the type-one phase circle radius $a=2-\sqrt t$ and conditional weight $\gamma=1/a^2$ within that type. Give the rest of type one one point with $z=0$. Preserve this split on type-one to type-one moves and use its proportions on fresh entries to type one. On the circle use the true rotations. The first and second moments match, all leaf rates are nonnegative and the same linear action on $p,z$ gives the exact target law. The reversible model's larger invariant space now includes separate constants on the circle and on the zero point. Use this **larger space** $V'$ below. For small $t$ both $\gamma$ and $1-\gamma$ stay bounded away from zero.

Use reference measure $\rho$ of mass one on each type at each centre, split as above on type one and uniform on its circle. Each leaf has reference mass one. Use identical reference masses on the waiting copies when present. Let $v$ be the square root of stationary density relative to $\rho$. Multiplication by $v$ converts the generator to a symmetric operator $H$ in $L^2(\rho)$ with $Hv=0$. Use $V'$ also for its image under this multiplication. Put $a_i=1$ without copies and $a_i=d_i/(2R_i)$ otherwise. The elementary symmetric blocks are as follows.

- On each neighbouring pair of centres the block from one type to another has factor $\sqrt{a_i a_j}/3$ times averaging, except that type one to itself preserves the split and rotates on the circle. On the split components this last kernel is interpreted as a conditional transition, with the appropriate reference weights in its density.
- A centre and leaf $u$ have density $\sqrt{a_i a_u}\, b_u/8$, by taking the geometric mean of the two rate densities. The two measures within the centre type already incorporate the split.
- Each original site and its copy preserve the internal coordinate with multiplier $H_i=\sqrt{d_i/2}$. The diagonal of $H$ is minus the exit rate.

Replace the circle by $n\ge3$ equally weighted phases, keep its mass, and interpolate each rotation linearly between the bracketing grid shifts, reversing by transposition. Call the resulting symmetric generator in these coordinates $H_n$. The evaluation $J:V'\to L^2(\rho_n)$ is an isometry since averages through frequency two agree. The restrictions to constants are exact for each rotation. The error in the first harmonic is at most

$$
 \Delta_n=2\pi^2\|n\alpha\|_{\mathbb Z}/n^2
$$

by the linear interpolation remainder on an interval of length $2\pi/n$. Both operators preserve the enlarged subspaces. Set

$$
 B_n=e^{tH_n}+J\left(e^{tH}|_{V'}-J^*e^{tH_n}J\right)J^* .
 \tag{32}
$$

This symmetric operator satisfies $B_nJ=Je^{tH}|_{V'}$ and fixes $Jv$. The issue is nonnegativity on individual states.

Expand both exponentials as $e^{-53t}\sum_j t^j(H+53I)^j/j!$ with $H_n$ in the finite version. Resolve every product by the sequence of circles, individual points and waits. A term touching a point has, at each circle endpoint, just constant and first harmonics. On the enlarged subspace (32) restores exactly its original nonnegative kernel evaluated at the grid, by the isometry. For paths entirely on circles the interpolated nonnegative product remains, together with a signed correction only on the first harmonic. A product of $j$ shifts differs in that harmonic by at most $j\Delta_n$ by telescoping. Its density correction relative to circle reference mass is bounded by $2j\Delta_n/\gamma$ times the scalar path weight. The total weights at length $j$ are bounded by $C^j$ uniformly. Thus if the earliest potentially corrected path has length $q$, the correction is $O(\Delta_n t^q)$ in density. A path avoiding the rotated edge has no such correction. All density estimates below are relative to $\rho_n$, so a uniform lower bound refers to the density before multiplication by an individual grid weight.

For the untransformed construction let $r$ count how many endpoints are copies and let $l$ be the square distance between the parents. A correction between distinct centres needs at least $r+l$ steps. Between copies or states of the same centre it needs at least $r+2$. For $l=1$, a three-step detour goes to the neighbouring centre in type two, back in type two and on to the desired type one. With the copy edges this supplies a strictly positive density of order $t^{r+3}$ uniformly over all phases. For $l=2$ and for the same centre, going through an intermediate type two supplies order $t^{r+2}$. Hence $\Delta_n\le c_1 t^2$ suffices for nonnegativity for a small fixed $c_1$. This proves the construction for the full site names. Coarsening also covers the 72-letter case with no fixed centre.

### 10.3. Rotating coordinates inside an observed letter

For two colours one may change coordinates within a colour. For 72 letters with a fixed centre, at least one of centres 0 and 3 is fixed because the permitted swaps are of opposite pairs. Choose **one** such endpoint of the rotated edge, also in the binary case. Transform only this centre, its leaves and their waiting copies. The permitted pairs there are internal to single letters.

Define a skew-adjoint operator $A$ as follows. On the three type constants, orthonormal in the reference measure, use the matrix

$$
 \begin{pmatrix}0&1&0\\-1&0&-L\\0&L&0\end{pmatrix},\qquad L=200.
$$

Use zero on their orthogonal complement within the centre, including the contrast between the circle and the zero point. For each paired set of leaves $u=(j,0,k)$ and $v_1=(j,k,0)$ of the same sign put $A_{u v_1}=L,\ A_{v_1 u}=-L$. The numbering gives $d_{v_1}-d_u=2$. Copy the operator to waits. Leave all other coordinates unchanged by the exponential $U=\exp(\lambda t A)$ for a sufficiently small fixed $\lambda>0$. It commutes with the observation projections. Use $B'=U B_n U^*$ and $v'=U Jv$ for the matrix and density vector, respectively.

The density vector stays uniformly positive for sufficiently small $t$ because it is constant on finitely many groups before rotation and the reference density is bounded away from zero. We verify nonnegativity when $\Delta_n\le c_2 t$ for a small fixed $c_2$. A circle-only interpolation kernel may grow with $n$, but $U$ acts only on constants inside circles. Its action leaves the mean-zero part, including every signed harmonic correction, unchanged. In estimating the effect of conjugation, keep the original nonnegative interpolated kernels and add the changes of their constant parts as bounded densities. Terms through single points have uniformly bounded densities at each order, with bounds at most exponential in path length before the factorial. Consequently for a block whose shortest paths have length $q$, the change in its leading coefficient is the action of $\lambda t A$ at the two endpoints, with remainder $O(t^{q+2})$ in density for the full change. At the right endpoint the sign is the same when its index is viewed as a row, since the right factor is $U^*$. Paths staying within a centre-copy pair or within the leaf-copy groups are treated separately below.

**Adjacent centres.** Put $q=1+r$ with $r$ counting copy endpoints as above. The shortest path restricted to type constants has a positive factor times the all-ones matrix, with the wait multipliers constant across types. This is because each input type gives the same mass to each output type. Thus on the type-one to type-one block the transformed endpoint contributes its first-row sum, one, as a positive density on the entire type, including its zero point. More explicitly, acting from type one on the left uses the old row of type two, which is a constant density to type one. If the transformed centre is on the right, use the transpose. This gives a positive addition of order $\lambda t^{q+1}$ for an edge touching the transformed centre. All other type combinations already have uniformly positive leading densities. The correction $O(\Delta_n t^q)$ is absorbed by choosing $c_2$ small after fixing $\lambda$. For adjacent centres neither of which is transformed, a corrected path must cross the rotated edge and needs at least three centre moves. The type-two detour then absorbs the correction.

**The transformed centre and its own leaves.** The shortest coefficient for a given leaf $u$, after averaging over each type, is $w_u g_u$ with a common positive factor suppressed. Here $w_u$ is proportional to $\sqrt{d_u}$ for an original leaf or $d_u$ for a waiting leaf. The type averages of the phase terms vanish. An originally allowed entry is bounded below by a positive constant times $\sqrt t$ in this coefficient, since $1-a/2=\sqrt t/2$. This dominates changes of order $t$. At a forbidden entry with $g_1=0$, the new contribution from the centre's first row is $g_2>0$. For a pair $u=(j,0,k),v_1=(j,k,0)$, the first variations on the forbidden types, divided by their own $w$ and by $\lambda t$, are

$$
 -j+L k(w_{v_1}/w_u-1)\quad\text{on type two of }u,\qquad
 L k(1-w_u/w_{v_1})\quad\text{on type three of }v_1 .
 \tag{33}
$$

For instance the type-two centre row gives $-j-Lk$ for $u$ and the leaf rotation adds $Lk w_{v_1}/w_u$. Both parentheses in (33) are at least $1/53$ by the exit gap of two and $d_{v_1}\le53$, for the square root and the linear weights. Since $j\le3,k\ge1$, both coefficients are strictly positive. This is why the leaves must be transformed too. Untransformed centres with their own leaves undergo no such change and need no correction between these endpoints.

**Remaining blocks.** We list the short paths to check the signs that a norm estimate alone would miss.

- For opposite centres a shortest route through type two has uniformly positive density. For a centre and a different centre's leaf use type two or three at that leaf's parent, one of which is always allowed. Between leaves at different centres the same choice can be made at both ends. Copy steps preserve these bounds. Changes of relative order $O(t)$ cannot eliminate the positive leading coefficients.
- Within the same centre and its waits, paths that stay within that site and its waiting copy act as scalar multiples of identity in the internal coordinate. They commute with $U$. Paths leaving the site pair need at least $2+r$ steps and a route through a neighbour of type two has strictly positive density at that order.
- Between leaves of the same centre or their copies, paths through the parent start at order $2+r$ with uniformly positive coefficients. Each leaf forbids one type, so two leaves share at least one allowed type. If the shared type is one, its zero point has mass bounded below, which suffices even when a phase yields a very small rate.
- Paths between leaves that avoid the parent are the exponentials for the individual blocks with diagonals $-d_u,-1$ and off-diagonal $H_u=\sqrt{d_u/2}$. Diagonal blocks after the rotation are positive mixtures of these kernels. Off-diagonal contributions occur only in a rotated pair. They equal the second kernel minus the first, times $\sin(\lambda Lt)\cos(\lambda Lt)$. For two original leaves this gives $-\lambda L(d_{v_1}-d_u)t^2+O(t^3)$. Choose $\lambda$ small enough that the leading loss is less than half the positive coefficient through the parent for every pair. For an original and a wait it gives $\lambda L(H_{v_1}-H_u)t^2+O(t^3)$, and for two waits $\lambda L(H_{v_1}^2-H_u^2)t^3/2+O(t^4)$. Both leading terms are positive.

These estimates use finitely many site groups with uniform bounds on $\gamma$ and $1-\gamma$. Choose $\lambda$ first and then $c_2$ and the maximum small $t$. This proves the required entrywise signs.

### 10.4. Returning to a Markov chain

Take $U=I$ for the full site names or the no-fixed-centre case. In both constructions $B'v'=v'$ and $\|v'\|_2=1$. Thus $Kf=(v')^{-1}B'(v'f)$ is a stochastic matrix reversible for $(v')^2\rho_n$. The map $UJ$ respects the observation projections, so (32) gives every sampled word probability exactly after this transform. Choose $n$ a sufficiently large fixed integer multiple of $\mathcal A_\alpha(t^p)$ to achieve the required $\Delta_n$. Only a bounded number of points lie outside the phase grids. On each such grid the stationary law is uniform, and their combined mass is
$B_c\gamma/3+O(t)=B_c/12+O(\sqrt t)$. Hence the entropy is $(B_c/12)\log n+O(1)$ since $\mathcal A_\alpha(t^p)\le C/t$ for $p=1,2$ and $\sqrt t\log(1/t)$ is bounded. The same proof at step $h$ yields the finer-clock upper bound for $p=1$. Finally, for any fixed large sampling gap subdivide it into sufficiently many equal small steps, construct a finite reversible matrix, and take its corresponding power. This proves Theorem 6. $\square$

### 10.5. Evaluating a complete example

There is a convenient way to evaluate (32) without separately exponentiating a restriction. Retain $H_n$ on the orthogonal complement of the enlarged subspace and use $JHJ^*$ on the subspace itself. Since both summands act on orthogonal invariant spaces, the exponential of this signed generator is exactly (32). In ordinary rate coordinates the only change from the interpolated generator is in the two opposite circle transitions along the twisted edge. If the interpolated shift weights are $p_j$, write $\zeta_j=e^{2\pi\mathrm i j/n}$, $z=e^{\mathrm i\theta}-\sum_jp_j\zeta_j$. Replace the weights by

$$
 \widetilde p_j=p_j+\frac2n\operatorname{Re}(z\overline{\zeta_j}).
$$

Use the transpose on the reverse edge. The roots of unity sum to zero, as do their squares for $n\ge3$. The correction fixes the first harmonic and its conjugate while leaving all other modes unchanged. Some corrected rates can be negative. The exponential and, when required, the within-letter rotation have to be taken before interpreting the result as transition probabilities.

The offline calculation uses $n=29$, the smallest denominator from the continuous examples, and $t=1/8$ as a fixed dyadic interval. The split type adds one zero point and two other types to each $n$-point circle. With twelve leaves at each centre this gives $4(n+15)=176$ states and 352 with waits. Evaluate the matrices for the full names and then for each possible transformed endpoint $0,3$ in the doubled model using $\lambda=1/100000$. This is one positive setting of the rotation strength for a finite example. It is not a bound on $\lambda$ or $t$ in the asymptotic proof.

**Enclosing the entries.** In ordinary rate coordinates let $G$ be the signed generator above, $c=\max_x(-G_{xx})$ and $v$ the vector of square roots of individual stationary probabilities. Work in Euclidean coordinates. With $D=\operatorname{diag}v$ put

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

The degree is the smallest with $b<d+2$ for which the factor after the parentheses is at most $2^{-88}$. This is the geometric majorant starting with the first omitted term. Apply the recursion to the identity, then as needed to the result, its rotated transpose and the stationary vector. Transposition preserves the entry error. For $e^{-ct}$ use the two alternating sums of degrees 17 and 18 at $ct/16\le1$, each raised to the sixteenth power. The rotation on the right is implemented by transposition and application on the left.

For every entry, check that the lower endpoints for both the matrix element and the stationary vector are positive. Bound the quotient using opposite endpoints in numerator and denominator. Taking minima separately over all lower and all upper bounds encloses the true minimum. In units of $10^{-15}$ the four resulting intervals are

- $[1293196435,1293196436]$ without waits,
- $[3491496,3491497]$ with waits and no rotation,
- $[3493069,3493070]$ after rotating endpoint zero,
- $[3491496,3491497]$ after rotating endpoint three.

This covers $176^2+3\cdot352^2=402688$ entries. These bounds concern the four specified matrices. The uniform small-time argument uses the estimates of Sections 10.2–10.4.

**Separate numerical comparisons.** For row sums, detailed balance and the projected coordinates the script also compares floating-point values. On type constants the skew matrix satisfies $A^3=-(1+L^2)A$, so the exponential uses just $I,A,A^2$ and sine and cosine. On the leaf pairs it is a planar rotation. For each transformed endpoint the script applies this closed form to the five sets of letter projections (two colours and the four 72-letter rules). For each letter $i$ it compares $U E_i v$ with $E_i Uv$. With the two colours and each of the two rules fixing this endpoint it also checks $B'E_i Uv=U B_n E_i v$. These commutations follow algebraically because the transformed groups in each plane belong to a single letter. Each of the other two rules places the mixed leaves in distinct letters. In that case the projected stationary vector has a nonzero component transferred to the other letter by the sine term. This witnesses failure of this particular commutation argument. The lower bound for arbitrary realizations comes from Section 10.1.

## 11. Two budgets without a cap on state count

The following results use a different competitor class. Fix finite bounds $A,S\ge0$ on stationary mean jump count per time and stationary hidden relative entropy rate. Write $\mathcal C(A,S)$ for the output laws of stationary pure-jump processes as in Section 1, allowing all standard Borel state spaces, with
$F(\text{all edges})\le A,\ D(F\|F^\top)\le S$.
There is **no** fixed $m$. States may have arbitrarily large finite exits. The number of letters $d$ is fixed. We include stationary mixtures.

### 11.1. Compactness for finite observations

**Proposition 7.** Suppose the two bounds $A_j,S_j$ converge to $A,S$. From any sequence of laws in $\mathcal C(A_j,S_j)$ one can extract a subsequence converging to a law in $\mathcal C(A,S)$ in finite-dimensional distributions. Convergence is uniform in TV for at most $k$ readings in $[0,U]$, for every fixed $k,U$. A minimum of path TV to a given output law on a fixed compact interval is attained in $\mathcal C(A,S)$. Compactness in path TV itself is not asserted.

*Proof.* A finite stationary flow has equal marginals by equality of expected entries and exits for each measurable set. Consequently the reversed kernel obtained by disintegrating $F^\top$ over the stationary law has the same exits. The stationary reversed trajectory has that jump kernel by reversing each finite-jump path. The holding factors cancel. The log likelihood ratio increments are the log densities of $F$ against $F^\top$ at the jumps. Their negative part is integrable since $x\log x$ is bounded below on $[0,1]$ and the reference flow is finite. Thus the stationary hidden path divergence on $[0,u]$ is $uD(F\|F^\top)$, using the expected jump measure. This extends the formula in Section 1.

**A common state space.** Starting from the constant one and the letter indicators, form a countable family of formal expressions closed under multiplication and action of the hidden semigroup at each positive rational time. Their values belong to $[0,1]$. Send a state to the sequence of all values in the compact metric space $K_0=[0,1]^{\mathcal I}$ indexed by these expressions. Map the two-sided stationary paths at all rational times into $K_0^\mathbb Q$. Pass to a weak limit there and denote its coordinate process by $Y$, with one-time law $\mu$. The letter coordinates form a unit vector and the product identities hold almost surely by closedness.

For every coordinate monomial $f$ and rational $u>0$ there is a coordinate $f_u$ representing its conditional expectation after time $u$. For a continuous function $g$ of finitely many values at rational times up to $r$,

$$
 \mathbb E[g f(Y_{r+u})]=\mathbb E[g f_u(Y_r)] .
$$

This passes to the limit as an equality for bounded continuous functions. Approximation by polynomials and a monotone-class argument for the past and the future give the time-homogeneous Markov property at rational times. Regular conditional kernels exist on the common standard Borel space. Keeping just the current letter would generally lose these identities.

**Jump paths in the limit.** On any rational partition of $[a,b]$ count unequal successive states. The expectation in the limit is at most $A(b-a)$ since inequality is an open condition and the count in each original process is bounded by its jump count. Refine through all rationals in this interval. The counts increase and the supremum is finite almost surely by monotone convergence. Between two adjacent points of a partition attaining the maximum there can be at most one change on the rationals, or a refinement would increase the count. Right limits define a piecewise constant path. At every fixed rational time it agrees almost surely with the old value because the probability of disagreement over a gap $u$ is at most $Au$. This holds simultaneously on the rationals. Stationarity extends to real times by right limits. There are no jumps at fixed times by the same bound. All visited states belong to the image constraints almost surely because each value persists on an interval containing rational times.

**Recovering a rate kernel.** Let $T$ be the next change after zero. Its conditional survival $h_x(t)$ given $Y_0=x$ satisfies $h_x(t+u)=h_x(t)h_x(u)$ simultaneously for rational $t,u\ge0$ almost everywhere by the rational Markov property. Here no change is an event specified by the rational trajectory. Since $T>0$ almost surely, the survival is right-continuous at zero and thus exponential, with finite rate $\lambda(x)=-\log h_x(1)$, possibly zero. For $\lambda(x)>0$ let $\kappa(x,\cdot)$ be the law of the destination $Y_T$ given $Y_0=x$. The same Markov property on $\{T>t\}$ gives
$\Pr_x(T>t,Y_T\in D)=e^{-\lambda(x)t}\kappa(x,D)$
for rational $t$ and a countable determining class of $D$, hence for all $t,D$. The zero-rate points have zero jump kernel.

After each finite jump time $\rho$ this rule starts again. Round $\rho$ upwards to a dyadic grid. For $l\ge1$ put $\rho_l=2^{-l}\lceil 2^l\rho\rceil$. At each grid point $r$, the event $\{\rho_l\le r\}$ is measurable in the rational past through $r$, since the number of jumps by $r$ is the supremum of the counts on rational partitions up to $r$. Any event $D$ in the stopped past at $\rho$ is known by $\rho_l$. For a bounded function $f$ of a finite list of future rational lags, denote its conditional mean from the current state by $g_f$. Sum the rational Markov identities over possible rounded times. With a positive integer cutoff $R$ the result is

$$
 \mathbb E[\mathbf1_D\mathbf1_{\rho\le R} f((Y_{\rho_l+u})_u)]
 =\mathbb E[\mathbf1_D\mathbf1_{\rho\le R} g_f(Y_{\rho_l})].
$$

Here the integrands are set to zero for $\rho>R$. On bounded intervals there are finitely many jumps, so the rounded state and each fixed finite list of states at rational lags eventually equal the right-continuous values at the true times. The conditional function of the starting state itself is then eventually unchanged. Bounded convergence, localizing to finite $\rho$, proves restarting. Null exceptional sets for $\mu$ cannot be visited since a visited state occurs at a rational time. This yields a stationary nonexplosive jump realization with kernel $q(x,dy)=\lambda(x)\kappa(x,dy)$.

**Preserving both budgets.** We have
$\int(1-e^{-u\lambda})\,d\mu\le Au$,
so $\int\lambda\,d\mu\le A$ by monotone convergence. Denote the resulting flow by $F$. For rational $u>0$, let $M_u$ be the law of $(Y_0,Y_u)$. By data processing and lower semicontinuity of relative entropy under weak convergence on a compact metric space, $D(M_u\|M_u^\top)\le uS$. Lower semicontinuity follows, for instance, from the variational supremum over continuous functions. Restrict to unequal endpoints and divide the measure by $u$. Its divergence from its transpose is then at most $S$, as the diagonal agrees. These rescaled measures converge in TV to $F$ as $u\downarrow0$. The corresponding first-jump measure is $\mu(dx)(1-e^{-u\lambda(x)})\kappa(x,dy)/u$ and converges by integrability. The probability of at least two jumps divided by $u$ is bounded by
$\int F(dx,dy)(1-e^{-u\lambda(y)})\to0$,
by conditioning on the first jump and equality of flow marginals. The divergence bound passes to $F$ by lower semicontinuity, using the finite-measure formula with the linear mass correction, which vanishes for equal masses.

The letter coordinates are continuous in $K_0$ and products give the rational-time probabilities. Coupling a reading to a nearby rational time changes it with probability at most the time difference times the activity. The bounds $A_j$ are uniformly bounded, so a finite rational grid proves the claimed uniform convergence for bounded $k,U$. Finally path TV is the supremum of discrepancies for finite cylinder events on the right-continuous path space. Indeed their algebra generates the path sigma-field and approximates events in measure for the sum of the two probabilities. This supremum is lower semicontinuous for finite-dimensional convergence. Compactness therefore gives the path minimum. $\square$

### 11.2. A finite list for discrete competitors

The next construction approximates distributions, without observing the hidden states of any particular competitor. For a stationary discrete kernel $K$ write $M(dx,dy)=\pi(dx)K(x,dy)$. Impose bounds
$M\{x\ne y\}\le a,\ D(M\|M^\top)\le b$.
Assume $a,b$ are nonnegative rationals. For any integer $n\ge1$ and rational $\epsilon>0$ we can enumerate a finite list of rational finite-state chains satisfying both bounds exactly, whose $(n+1)$-reading distributions cover the class to TV $\epsilon$. Here “satisfying” permits spending less than the bound.

**Quantizing future words.** For each state record the current letter and the conditional probabilities of the next $j$ letters, $1\le j\le n$, omitting the current one. Bin the probabilities into $B$ equal intervals, with the endpoint one in the last interval. The number of positive-mass cells is at most

$$
 N_0=d B^{d+d^2+\cdots+d^n}.
$$

Conditional expectation $H$ onto the cells preserves the current letter. Aggregate the two-time law between cells to get a stationary transition $\bar K$ with masses $p$ and off-diagonal flow $F$. Mismatch cannot increase and the log-sum inequality bounds the new divergence by the old. If $v_j$ is the conditional vector just binned, then each fibre has $\|v_j-Hv_j\|_1\le d^j/B$ pointwise. To form $v_{j+1}$ prepend the next state's letter to its $v_j$ and apply $K$. Replacing $v_j$ by $Hv_j$ incurs this error, and prepending a letter, $K$ and $H$ all contract the stationary average of the sum of absolute component errors. On cell functions $HKH$ is the aggregate transition. Iteration and the factor $1/2$ for TV bound the observation error by $n d^n/(2B)$.

**Making space for rounding.** For $m\le N_0$ cells, replace $p$ by $p'=(1-\lambda)p+\lambda\mathbf1/m$ and $F$ by $F'=(1-\lambda)F$, with rational $0<\lambda<1$. Fill the diagonal to the prescribed row sums. Each diagonal mass is at least $\lambda/N_0$. Both off-diagonal budgets are reduced by the factor $1-\lambda$. Each row is the old row used with probability $(1-\lambda)p_i/p'_i$ and a hold otherwise. The average hold substitution probability under $p'$ is $\lambda$, so telescoping transitions and changing the initial law costs at most $(n+1)\lambda$ in TV.

**A rational entropy test.** For an unordered pair of opposite flows $x,y$, put $w=x+y$ and $z=(x-y)/w$ when $w>0$. Its divergence contribution is

$$
 \Psi(x,y)=2w\sum_{j\ge1}\frac{z^{2j}}{2j-1}.
$$

Use value zero at $w=0$ and infinity at $|z|=1$ when $w>0$. The partial sum $\Psi_H$ through $H$ terms is rational on rational inputs and $10H$-Lipschitz in the sum norm. For either partial derivative of each term use the bound $2(1+4j)/(2j-1)\le10$, then continuity at the origin. Fix rational $0<\rho<1$ and choose $H$ with

$$
 \rho^{2H+2}\le(2H+1)(1-\rho^2)^2.
 \tag{34}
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
 +n\left(\frac{N_0^3}{M}+(1-\rho)a+\frac{N_0 a}{\lambda M}\right). \tag{35}
$$

Choose $B$ large, $\lambda$ small, $\rho$ close to one, then $H$ and finally $M$ large enough to meet (34) and the requested error. These are finite arithmetic choices, even at zero budget. No practical running time for the enumeration follows from this bound.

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

Use the change $p',F'$ of Section 11.2. Here it multiplies row $i$ of $\bar Q$ by $b_i=(1-\lambda)p_i/p'_i$. For $v=\bar R_\alpha f$ the new resolvent satisfies
$R'_\alpha f-v=R'_\alpha[(1-b)(f-v)]$.
The average sum norm is at most $2\lambda$ for probability vectors $f,v$. The TV change for the randomized words, including the start, is at most $(1+(k-1)n)\lambda$. Reverse the randomization and time rounding for the resulting candidate. Finally apply the same rational circulation rounding and entropy test with $a=A,b=S$ and no row cap on the off-diagonal flow. Use $F''_{ij}/p''_i$ as rates. Couple the two finite processes at equal states with the minimum of their two rates on each edge. The chance to split before $U$ is bounded by the initial TV plus $U$ times the stationary average absolute off-diagonal rate discrepancy, since the still-coupled mass at $i$ is at most $p''_i$. This is the same algebra as for (35). The full error bound is

$$
 \frac{2kAU}{L}+\frac{2AU}{\sqrt n}+\frac{AU d^k}{B}
 +(1+(k-1)n)\lambda+\frac{N_0}{2M}
 +U\left(\frac{N_0^3}{M}+(1-\rho)A+\frac{N_0 A}{\lambda M}\right).
 \tag{36}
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
 \end{aligned} \tag{37}
$$

The three optimal values are unchanged if competitors are restricted to finite chains. For $A>0$ even finite irreducible chains suffice for the same infima and risks. With rational budgets and horizon, computable target probabilities and known computable finite bounds $a_0,M_0$, all three values can be enclosed in rational intervals of any positive prescribed width. Finite tests on a grid can achieve the stated upper enclosures.

*Proof.* Sampling a continuous competitor yields a feasible discrete one, by its mean jump count and data processing of path divergence. This gives $d_n\le D_U$ and the two upper bounds on risks. In the other direction run a discrete transition $K$ at independent Poisson rings of rate $1/h$. Its generator $(K-I)/h$ pays exactly the off-diagonal two-time mass divided by $h$ and the two-time divergence divided by $h$. This constructs a feasible continuous competitor with no logarithm of $K$.

Given just the $n+1$ colours, output them successively at those rings and hold the last colour for any surplus rings. This is a common randomized kernel on observations. With $N$ Poisson of mean $n$, the cost of the surplus in TV under a discrete candidate is at most $h A\mathbb E(N-n)_+=A U p_n$. Indeed each step can change the output with probability at most $h A$, independently of how many rings were drawn. Shifting the Poisson sum by one gives $\mathbb E(N-n)_+=np_n$. It is also half the mean absolute deviation, hence $p_n\le1/(2\sqrt n)$. The target has the corresponding surplus bound $a_0 U p_n$.

For the target, write $Q$ for the generator on its invariant space. The unstopped Poisson construction uses $\widetilde Q=(\exp(hQ)-I)/h$. Both semigroups are sup-norm contractions there. Integrating the second derivative gives $\|\widetilde Q-Q\|\le h M_0^2/2$, and the semigroup difference at time $u$ is at most $u h M_0^2/2$ by the integral perturbation formula. For an arbitrary cylinder event telescope across its gaps. Conditional on each already specified prefix, the remaining event is represented by a function in the invariant space with values in $[0,1]$, by adjoining the successive letter projections and summing disjoint suffix probabilities. Thus the cost sums over the gaps to at most $Uh M_0^2/2$, independently of the number of words. The event-algebra argument in Proposition 7 passes this bound to path TV. Consequently the common kernel differs from the target by at most $\gamma_0$, and from each corresponding continuous competitor by at most $\gamma_1$.

Apply TV contraction and the triangle inequality to obtain the upper bound for $D_U$. Pull any continuous test back by averaging it over this kernel to obtain the lower risk bounds. In the discrete problem the output laws form a convex set by stationary disjoint mixtures. In the finite word simplex its closure is compact, and taking closure changes neither the infimum distance nor the supremum of a linear test. Finite-dimensional minimax interchanges the test and competitor, giving $b_n=1-d_n$ by the characterization of TV. Taking $n\to\infty$ proves (37).

By Section 11.2 the discrete infima and risks can be approached by finite chains. The converse constructions using these finite chains and the sampling bounds thus prove equality for finite continuous competitors too. For $A>0$ scale down the rates of any finite candidate slightly to create activity slack, then add strictly positive small symmetric stationary flows on every unordered pair of occupied states. The stationary masses stay fixed. The paired differences of opposite flows are unchanged by the addition, and the absolute log ratios decrease. Dissipation cannot increase. This gives irreducibility within both budgets and changes any fixed bounded path interval by arbitrarily little under the minimum-rate coupling of Section 11.3.

For the computational assertion use a finite list to TV $\epsilon$ in the discrete experiment and approximate the target by a rational probability vector $p$ to TV $\epsilon$. The distance to this finite list is within $2\epsilon$ of $d_n$. For each word $z$ use a variable $f_z\in[0,1]$. For the maximum risk minimize $r$ subject to $1-\sum_z p_z f_z\le r$ and $\sum_z q_z f_z\le r$ for each listed distribution $q$. For the sum impose $1-\sum_z p_z f_z+\sum_z q_z f_z\le r$ instead. These rational linear programs have rational optima. The error for any fixed test is bounded by $\epsilon$ for the maximum and $2\epsilon$ for the sum. Use these tolerances with (37) and choose $n$ sufficiently large. This encloses each optimum and supplies tests with the upper guarantees. At $U=0$ a static stationary mixture can reproduce the initial letter law, giving $D_0=0,\ R_0=1/2,\ B_0=1$. $\square$

Theorem 8 concerns optimization over a class. Poissonization replaces a candidate with another one in the class. It provides no uniform recovery of a particular hidden trajectory or its observed switch times from samples, as (11) demonstrates.

## 12. The exact obstruction to reliable testing with two budgets

Suppose the target output law $P$ is stationary and ergodic under shift by one time unit, and has the path regularity of Section 11. Define $w$ as the supremum of zero and all $0<\beta\le1$ for which there exists a stationary standard Borel pure-jump realization of the full target law with finite activity $a$ and finite dissipation rate $\sigma$ satisfying

$$
 \beta a\le A,\qquad \beta\sigma\le S. \tag{38}
$$

Whenever $w>0$ the supremum is attained by Proposition 7 with bounds $A/\beta,S/\beta$ along a sequence approaching $w$. This use of exact realizability allows arbitrary standard Borel jump spaces.

**Theorem 9 (one start, unbounded duration).** In the experiment with all switch times,

$$
 \lim_{U\to\infty} B_U=w,\qquad
 \lim_{U\to\infty} R_U=\frac{w}{1+w}. \tag{39}
$$

If only readings at spacing $\tau>0$ are available, assume ergodicity under that shift and use $w_\tau$ defined by requiring agreement on all sampled words in (38). The same two formulas hold for the risks of these readings with $w_\tau$ in place of $w$. In general $w_\tau\ge w$. When the hypotheses of Theorem 8 also hold, the limits for all switch times are the same even for finite competitors, or for finite irreducible competitors when $A>0$. In the fixed-spacing experiment the corresponding assertion follows from Section 11.3. These limits optimize separately at each duration.

*Proof.* For an allowed $\beta$, mix its realization with a static state in proportions $\beta,1-\beta$ at the stationary start. If a test accepts the target with probability $u$ under $P$, then the two errors are at least $1-u$ and $\beta u$. The sum is at least $\beta$ and the maximum at least $\beta/(1+\beta)$. Take the supremum.

Enumerate the finite letter cylinders with nonnegative rational observation times. Let $E$ be the event that for each such cylinder the average of its indicator over shifts $0,1,\ldots,n-1$ tends to the target probability. Ergodicity gives $P(E)=1$. For any stationary competitor, on its two-sided hidden path the forward and backward ergodic averages have the same almost sure limit, the conditional expectation given the shift-invariant sigma-field. The finitely many backward shifts using a future time can be dropped for each cylinder. Thus $E$ is measurable modulo null sets from either past or future alone. Conditional independence given the current hidden state implies $\Pr(E\mid X_0)^2=\Pr(E\mid X_0)$. Hence $E$ equals $\{X_0\in C\}$ almost surely for a measurable set of states $C$.

Invariance under the unit shift gives matching membership in $C$ at times zero and one. At any $0<t<1$ a positive probability of different membership at zero and $t$ would give positive probability of a difference at one by requiring no jump from $t$ to one, since exit rates are finite. Membership therefore agrees simultaneously at all rational times and hence, by piecewise constancy, along the trajectory. There is no stationary flow across the boundary of $C$. Restricting to $C$ and renormalizing gives a stationary Markov jump process with unchanged rates on its component. Both budgets decompose as weighted averages of nonnegative within-component costs. For $\beta=\Pr(E)>0$ this component satisfies (38), and the expectation of each time average under the restriction is its cylinder probability by stationarity. Bounded convergence gives exact agreement on all rational cylinders and thus all observation times. Consequently $\Pr(E)\le w$ for every competitor.

For a uniform finite-time test fix $\varepsilon>0$. For each cylinder and each integer precision index $l\ge1$ choose a starting sample size after which the error of all averages is at most $1/l$, except on a target event of probability at most a prescribed share of $\varepsilon$. Sum these shares over cylinders and precision indices to at most $\varepsilon$. Enumerate the resulting countable set of individual finite inequalities, and take $E_j$ to require the first $j$. Then $P(E_j)\ge1-\varepsilon$, the events decrease, and their intersection lies in $E$. For some finite $j$ every competitor has probability at most $w+\varepsilon$ of $E_j$. Otherwise take a violating sequence and use Proposition 7. Each fixed earlier $E_i$ depends on finitely many readings and its probability passes to the limit. The limit would give $E$ probability at least $w+\varepsilon$, a contradiction.

For the sum of errors accept on $E_j$. For the maximum accept with probability $1/(1+w)$ on $E_j$ and zero otherwise. Letting $\varepsilon$ go to zero proves (39). For a sampled record enumerate grid cylinders, shift by $\tau$ and use the no-jump argument for times between zero and $\tau$. This proves the fixed-spacing version. $\square$

**When the two weights agree.** For a target with representation (1) and $S=0$, one has $w_\tau=w$ for every $\tau>0$. In fact, on any positive-weight component in the definition of $w_\tau$ the dissipation vanishes. Its jump realization is reversible. Equality on the sampled words gives the isometry of Section 2, which intertwines every $P_u$ by self-adjoint spectral calculus. Thus the same component already realizes the entire target path, with the same activity. This argument concerns the exact component weights. It gives no fixed-time path error bound for a particular approximate grid fit.

**Calibration with the first example.** For the rate-one flip of Section 4.1, all jumps of its two-state realization are visible. Any jump realization must have activity at least one by counting switches, and the target is mixing by its two-state transition probabilities. Thus $w=\min(1,A)$ for all $S\ge0$. With $A=1/2$ the two limiting risks are $1/2$ and $1/3$. The larger-error optimum cannot in general be obtained by halving the sum optimum. For $S=0$ and a target satisfying Sections 1 and 12, (38) also gives the direct substitution $w=\min(1,A/A_*)$ when $0<A_*<\infty$. If $A_*=0$ then $w=1$ by attainment. If $A_*=\infty$ then $w=0$ at every finite $A$ for $S=0$. The latter assertion requires exclusion of all exact reversible jump realizations of finite activity, including those on uncountable spaces.

## 13. Relation to prior results

The comparisons below specify the objects being optimized. The proofs above do not rely on the novelty of any of the methods.

**Finite words and intermediate times.** [Schönhuth, equations (6.11)–(6.12)](https://arxiv.org/pdf/1101.3712#page=17) gives the determining length $2r-1$ for process functions of rank at most $r$. For two letters the length $2(r-d)+3$ coincides numerically. Here the rank of a competitor is unrestricted, and Proposition 1a controls off-grid probabilities in physical time with error. The return probability in Section 2.2 is the classical [Karlin–McGregor formula as given by van Doorn](https://link.springer.com/article/10.1007/s10959-015-0659-z), $P_{00}(t)=\int e^{-yt}\psi(dy)$, with $y=-\log(x)/\tau$. The pairing of two such return laws uses truncated moment matching.

The separate length $m+r-1$ in Appendix C uses **both** dimensions. This is the weighted-automaton equivalence argument in [Kiefer, Murawski, Ouaknine, Wachter and Worrell, Proposition 3.1](https://lmcs.episciences.org/908/pdf#page=5), attributed there to Tzeng. Take their dimension $n=m+r$ over $\mathbb R$ and use the direct sum in C.1, with the stationary expectations subtracted. A nonzero difference of the word laws then has a witness of length at most $n-1$. This step of Theorem E decides agreement of samples. The estimate for switches between samples additionally uses the hidden generators.

**Prediction points and conductances.** [Petkov, Lemma D.2](https://hexagonmath.org/pdf/2611.00658v1#page=18) gives a finite reversible reduction when every function of an invariant observation space is constant on a common finite partition. In orthonormal coordinates his class values $v_i$, masses $\mu_i$ and limiting conductances $c_{ij}$ give precisely the atomic substitutions $x_i=v_i$, $\mu=\sum_i\mu_i\delta_{x_i}$, $w=\sum_{i\ne j}c_{ij}\delta_{(x_i,x_j)}$ in (7). In particular $\sum_j c_{ij}(x_j-x_i)=\mu_i Qx_i$, and orthonormality gives the first identity in (7). The lemma obtains bounded conductances using positive separation of distinct class values. Theorem 3 allows a continuum of prediction points and minimizes total flow, including a reduction when its marginal is singular. [Petkov, Theorem 3.3 and Corollary 3.4](https://hexagonmath.org/pdf/2611.00658v1#page=4) give a reversible observation law with completely positive mirrored matrices but no equilibrium extension, using a polygon and saturation of a second moment. Section 7 also exploits saturation, with quantitative error and a rotation constraint to bound mass per state.

**Hidden flows and reversal.** [Skinner and Dunkel, equations (2)–(3)](https://math.mit.edu/~dunkel/Papers/2021SkDu_PNAS.pdf#page=3) minimize entropy production among mechanisms fitting all or selected observables. Taking those observables to be word probabilities gives the same principle of varying the hidden mechanism. Theorem 3 instead minimizes mean jump count in the reversible limit and specifies its compact flow constraints and dual bounds. [Ehrich, Section 4](https://arxiv.org/pdf/2105.08803#page=13) discusses optimizing hidden entropy production with the number of hidden states assumed known. Section 11 allows the hidden state space to vary without a size bound and fixes two simultaneous flow budgets.

**Fluctuation bounds.** These inequalities hold for one given chain, whereas Theorem 3 takes an infimum over all chains with a given output. The thermodynamic uncertainty relation, proposed by [Barato and Seifert](https://arxiv.org/pdf/1502.05944#page=1) and proved by [Gingrich, Horowitz, Perunov and England](https://arxiv.org/pdf/1512.02212#page=1), bounds the relative variance of a steady current from below by the dissipation. For a target (1) every current read from the output has mean zero by time symmetry, so the relation forces no dissipation. The kinetic uncertainty relation of [Di Terlizzi and Baiesi, equation (8)](https://arxiv.org/pdf/1809.06410#page=4) uses the mean number of jumps. Let $X$ count the visible switches in $[0,t]$, with $\mathbb E X=\nu t$. Every finite chain with this output then has

$$
 A\ge \frac{\nu^2t}{\operatorname{Var}X} .
$$

The right side depends only on the output law, so it is a lower bound of the kind that Theorem 3 makes exact. The speed limit of [Shiraishi, Funo and Saito](https://arxiv.org/pdf/1802.06554#page=1) bounds the time needed to change the distribution of the state through dissipation and activity. Our machines are stationary, so that distance is zero.

The arithmetic rates in Section 2 are exactly those of [Aznagulov, Lemma D.0, version 2](https://arxiv.org/html/2609.14623v2#S7). Substitution of $F_{xy}=\pi_xq_{xy}$ into the averaged flow gives $\bar F_{xy}/\pi_x=(q_{xy}+q^\dagger_{xy})/2$. That lemma gives the oriented relative entropy inequality $D(\mathsf P\|\mathsf R)\le u\sigma/4$. [Petkov, equations (90)–(92)](https://hexagonmath.org/pdf/2611.00658v1#page=24) uses the same rates and constant to transfer a finite-observation separation. In (5) the estimate linear in $\sigma$ is in TV **after averaging orientations**.

For the geometric kernel the analogous continuous-time formula is [Lebowitz and Spohn, equation (2.14)](https://arxiv.org/pdf/cond-mat/9811220#page=6) at tilt $1/2$. Its off-diagonal entries are $\sqrt{q_{xy}q_{yx}}$ and its diagonal is $-q_x$. Conjugating by $\operatorname{diag}(\sqrt\pi)$ with the inverse on the left gives $\sqrt{q_{xy}q^\dagger_{xy}}$. [Diaconis and Miclo, Theorem 1.4](https://alea.impa.br/articles/v6/06-09.pdf#page=4) give these same off-diagonal rates for the equilibrium generator minimizing relative entropy rate toward a reference generator at fixed $\pi$. They restore zero row sums. In the geometric mean of path measures, retaining the original diagonal accounts for the mass lost between jumps.

For a finite irreducible step $P$ with strongly connected common support of $P$ and $P^\dagger$, [Wolfer and Watanabe, Theorem 6.1](https://arxiv.org/pdf/2106.05669#page=23) give both the arithmetic projection $(P+P^\dagger)/2$ and the reverse-divergence projection obtained by stochastic rescaling of $P_{ee}(x,y)=\sqrt{P_{xy}P^\dagger_{xy}}$. The matrix $G$ in Section 6 is exactly their $P_{ee}$ before rescaling. We keep its row deficits to compare the weights of entire words, also on countable spaces. The applications here use the resulting positive kernels to control finite-window errors and the rare change event in (30). [Aznagulov's discussion in Section 10](https://arxiv.org/html/2609.14623v2#S10) describes a geometric-mean TV argument in the separate manuscript listed there as reference 10. This comparison is limited to that description. The particular memory and testing bounds here are stated for the rotation target of Section 5.

**Missed switches.** [Colquhoun, Hawkes and Srodzinski, Section 2](https://www.onemol.org.uk/Colquhoun-Hawkes-Srodzinski%201996-ocr.pdf#page=3) write the density for an open interval followed by a transition to a closed state in an aggregated finite chain. For the ideal recording case their block is $e^{tQ_{AA}}Q_{AF}$, the factor $P(t)$ of Appendix B with $A,F$ the two letter classes. Their finite-resolution mechanism omits short stays according to a specified dead time. In Appendix B the input is a law of snapshots. The estimates bound TV for the original continuous record, with the hidden rates allowed to vary across candidates.

**Deleting time and comparing laws.** The trace generator in K.5 is the restriction in [Beltrán and Landim, Corollary 6.2 and Proposition 6.3](https://arxiv.org/pdf/0910.4088#page=37) with time weight $\mathbf1_G$. For $x\ne y$ in $G$, their formula gives $P^G_{xy}=P_{xy}+\sum_{z\notin G}P_{xz}\Pr_z(X_{\tau_G}=y)$, with $\tau_G$ the first hit of $G$. Their invariant measure restricts to $\pi$ on $G$ and normalizes to $\pi_G$. This applies separately on recurrent components. For one omitted state $a$ of positive exit rate, put $J_{ij}=\pi_iP_{ij}$ including $J_{aa}<0$. Then $\pi(G)\pi_G(i)P^G_{ij}=J_{ij}-J_{ia}J_{aj}/J_{aa}$. This is the stationary algebra of [Jia, Section 5, equations (14)–(16) and the subsequent log-sum estimate](https://arxiv.org/pdf/1605.03499#page=9). Jia studies elimination of transient states of a fast process in a two-time-scale approximation. The trace here uses a changed clock exactly, accounting for the factor $\pi(G)$ in (K16). The link to path TV needs control of the probability of ever entering the omitted set as well as its stationary mass.

[Hilder and Sharma, Theorem 3.1](https://arxiv.org/pdf/2201.10256#page=9) bound relative entropy between a coarse marginal and the corresponding effective distribution at time $t$, under a conditional logarithmic Sobolev inequality. When both are initialized at the corresponding stationary distributions these marginals already agree. In (K1) the entire stationary record can differ, including the distribution of its first change. The argument uses finite word probabilities and a visible rate or probability of a constant interval, with no uniform conditional relaxation assumption.

**A trace of correlations.** [McGibbon and Pande, equations (13)–(15)](https://arxiv.org/pdf/1407.8083#page=4) give a generalized matrix Rayleigh quotient taking the trace of a projected time correlation against an inverse overlap matrix. With the coefficient matrix equal to identity the expression is $\operatorname{tr}(CS^{-1})$ in their notation. In (M1) the analogous correlation matrix has entries $\mathbb E[\mathbf1_{\{\text{constant}\}}W_\ell^-(0) W_k^+(a)]$ and the overlap matrix is fixed at the target $G$. The propagation is killed at a switch. For nonequilibrium candidates the exterior words have opposite orientations and the observed correlation matrix may be nonsymmetric. The conclusion in (M2) is a bound on the complete path law from observable errors and dissipation. Its proof uses a separate energy projection and the scalar bound in (M6).

**Three observations.** [Gassiat, Cleynen and Robin, Theorem 2.1](https://arxiv.org/pdf/1306.4657#page=3) identify the parameters up to permutation from three consecutive observations of a stationary hidden Markov model of known size with a full-rank transition and linearly independent emission distributions. Two states showing the same fixed colour have identical emission distributions. In Appendix L the hidden size of the candidate is unrestricted and we seek the output law. We allow any gaps. The [indexed abstract](https://portal.mardi4nfdi.de/wiki/Correlation_functions_of_a_function_of_a_finite-state_Markov_process_with_application_to_channel_kinetics) of [Fredkin and Rice (1987)](https://doi.org/10.1016/0025-5564(87)90072-1) describes recovery of lagged moments of all orders from the first three. We could not check the hypotheses in the full text. For binary colours, all three-time probabilities are equivalent to all moments up to order three at arbitrary lags, by inclusion and exclusion. Within the present symmetric class $H_1=V$ suffices for equilibrium identification by triples. The pair in L.6 has a direction absent from $H_1$ even at $\theta=0$, where the four generator eigenvalues are distinct. This gives an explicit limit on unconditional use of a three-moment rule. We make no inference about whether that pair satisfies the hypotheses of the 1987 result.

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

## Appendix A. Independent starts and the allocation of time

How much is gained by watching several independent runs of the *same* unknown machine? This question changes one assumption of Section 9. At most $K\ge1$ independent stationary starts are available, including the first. A start costs no observation time. It draws the hidden state from stationarity and uses fresh randomness. The observer cannot choose that state. Each run is observed from the beginning and discarded when the next one starts. The total elapsed time of the runs is at most $T$ on **every** outcome. There is no free skipping of unobserved time.

In a preset allocation, choose the caps on the individual durations before observing data. They may be unequal and randomized independently of the data. Their sum must be at most $T$. In a sequential allocation, the observer can use the record so far to decide whether to continue or to start again. Fix either full observation of switch times or readings at a fixed spacing $\tau>0$ in each run. The competing class and the specified target are those of Section 9.

**Theorem A (independent starts).** Let $0<\varepsilon\le1/4$, $U=\log(1/\varepsilon)$, and write $M$ for the largest state cap for which some test makes both worst errors at most $\varepsilon$. Put

$$
 \begin{aligned}
 d_{\rm seq}&=\max\{\sqrt{U/T},\,s e^{U/K}\},\\
 d_{\rm pre}&=\min_{a\in\{1,\ldots,K\}}
    \max\left\{\sqrt{\frac{U}{T}\frac{K}{K-a+1}},\,s e^{U/a}\right\}.
 \end{aligned} \tag{A1}
$$

For each allocation, as its own $d$ tends to zero,

$$
 M\asymp\mathcal A_\alpha(\sqrt d).
 \tag{A2}
$$

Constants may depend on the fixed reading rule, the target and $\tau$, uniformly over $K,T,s,\varepsilon$. The lower bound on $M$ uses fixed-spacing observations. The upper bound allows full paths and randomized tests. Both hold with irreducibility imposed on the competitors, provided there is no uniform mixing requirement. The sequential procedure below does not need $s$ or $m$.

For $\alpha=\sqrt2-1$, (A2) reads $M\asymp d^{-1/6}$. In the sequential experiment, excluding all machines of size at most $m$ thus requires both $T\gtrsim m^{12}\log(1/\varepsilon)$ and $s\lesssim m^{-6}\varepsilon^{1/K}$. With adjusted constant factors these conditions suffice. At $K=1$ or $s=0$ the two scales coincide. At fixed $\varepsilon$ they are comparable, as is seen by setting $a=1$. The possible divergence for decreasing $\varepsilon$ is quantified below.

### A.1. Controlling a run

Use the score in (28a). Let $Z(L)$ be its mean in $L+1$ readings and $n(L)=L-2\ell-1$. Suppose every equilibrium competitor with at most $m$ states has mean score at least $D$, where $0<D\le1$. For $0<u\le D/2$ and sufficiently large $L$, (28c) and (24) give

$$
 \Pr_*\{Z(L)>u\}\le e^{-n(L)u^2/(2b_0 M_f^2)},\qquad
 \Pr_{\rm comp}\{Z(L)\le u\}\le C s/D+C e^{-c L D^2}.
 \tag{A3}
$$

Indeed if the second event has probability $p>0$, reversal symmetry of the score gives
$D\le u+C(\sqrt{(1+\log(1/p))/L}+s/p)$ by applying (24) to that event. One of the two error terms must account for at least $D/4$. This proves (A3) even if the unknown chain is reducible.

Fix a sufficiently large constant $B$. For either choice of $d$, take $D=Bd$. For small enough $d$ the hypothesized equilibrium gap holds whenever $m\le c_B\mathcal A_\alpha(\sqrt d)$. Otherwise Section 9.5 would give $m\ge c\mathcal A_\alpha(\sqrt{Bd})$, contradicting sufficiently small $c_B$ by the scaling inequality after (13). This use of the score gap works for every irrational angle.

### A.2. Spending the time after seeing data

Take $k=\min\{K,\lfloor U\rfloor\}$, $L=\lfloor T/(2k\tau)\rfloor$, and allow $2k$ blocks of $L$ reading steps in total. Within a run, after $j$ blocks, pass the run as soon as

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

Imagine independent infinite runs drawn in advance, and let $J_i$ be the first passing block on run $i$, possibly infinite. On the target, $n(jL)\ge jn(L)$ and (A3) give $\Pr_*(J_i>j)\le e^{-8jU/k}$ for $j\ge1$. The bound holds at zero as well. If $\sum_i J_i>2k$, there are nonnegative integers $q_i<J_i$ with sum $k$, since $\sum_i(J_i-1)>k$. There are $\binom{2k-1}{k-1}\le4^k$ such possible vectors. Independence and the union bound give target rejection probability at most $4^k e^{-8U}\le\varepsilon$.

On a competitor, (A3) bounds $\Pr(J_i=j)$ by $\Pr(Z(jL)\le u)\le e^{-U/k}/8$ uniformly in $j\ge1$ after choosing $B$ large enough. This uses $U/k\ge1$. The number of vectors of $k$ positive integers with sum at most $2k$ is $\binom{2k}{k}\le4^k$. Multiplying probabilities along each vector and adding gives an acceptance probability at most $4^k(e^{-U/k}/8)^k\le\varepsilon$. No independence of windows inside a run was used.

### A.3. Spending the time according to a preset plan

Use $d=d_{\rm pre}$ and take a minimizing $a$ in (A1). Put
$r=\min\{a,\lceil U\rceil\}$, $l=\min\{K,2r-1\}$ and $v=l-r+1$. Use $l$ independent runs of $L=\lfloor T/(l\tau)\rfloor$ steps each. Accept when at least $r$ runs pass at the threshold

$$
 u=M_f\sqrt{\frac{16b_0U}{v n(L)}} .
$$

Here $l\le2r$, $l\le4U$ and $1\le v\le r$. We have
$l/v\le2K/(K-a+1)$ since either $v=r$ or $l=K$ and $v\ge K-a+1$. Also $e^{-U/a}\le e\,e^{-U/r}$ since $r=a$ or $r\ge U$. Hence $L$ grows uniformly, $LD^2\ge cB^2 U/v$, $s/D\le e\,e^{-U/r}/B$ and $u\le D/2$ for large fixed $B$. The choice of $a$ uses the budget $s$.

To reject on the target at least $v$ runs must fail, at probability at most $2^l e^{-8U}\le\varepsilon$ by (A3). For a competitor the single-run probability of passing is at most $e^{-U/r}/8$. Indeed $v\le r$ and $U/r\ge1/2$ suffice to absorb the constants in (A3). Selecting $r$ passing runs gives probability at most $2^l(e^{-U/r}/8)^r\le\varepsilon$. This proves the attainable side of (A2).

### A.4. A divergence bound with no charge per start

For any small $d>0$ and any small fixed $c_0>0$, Section 8 gives two machines $Q_d,R$ with combined size at most $C_{c_0}\mathcal A_\alpha(\sqrt d)$. Here the subscript on $Q_d$ denotes the driven machine. It agrees exactly with the target and costs at most $c_0 d$. The equilibrium companion $R$ satisfies, for the law of **all observations and decisions** under any sequential strategy,

$$
 D(\mathsf{Law}_R\|\mathsf{Law}_*)\le c_0 T d^2 .
 \tag{A4}
$$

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

Fix $0<c_0<1/12$ in A.4. Assume the target rejection probability is at most $\varepsilon$. Under any law of divergence at most $c_0 U$ from the target, the rejection probability $q$ satisfies

$$
 qU-\log2\le c_0U
$$

by projecting to the decision and bounding the binary entropy. Since $U\ge\log4$, the acceptance probability is at least $1/3$. We will use a single stationary machine with two closed components, choosing $Q_d$ with probability $\gamma$ and $R$ otherwise at each start. Its mean dissipation is at most $\gamma c_0 d$. Both the machine and $\gamma$ are fixed across the experiment.

For $d=d_{\rm seq}$, if $\sqrt{U/T}$ attains the maximum, take $R$ alone. Equation (A4) gives the required divergence bound. Otherwise take $\gamma=(4\varepsilon)^{1/K}$. Then $\gamma c_0d\le4c_0s\le s$. Pre-generate all $K$ component choices, including unused runs. With probability $4\varepsilon$ they all select $Q_d$. Conditional on this, every observation and decision has the target law. The competitor thus passes with probability at least $4\varepsilon(1-\varepsilon)>\varepsilon$.

For $d=d_{\rm pre}$ take $\gamma=\min(1,s/(c_0d))$. If $\gamma=1$ the output agrees exactly. Otherwise choose the largest $j\in\{0,\ldots,K\}$ with $\gamma^j\ge4\varepsilon$, taking $\gamma^0=1$ also at zero. If $j=K$ the preceding argument applies. Order the preset durations from longest to shortest with fixed tie breaking, padding unused runs with zero. Condition on all of the longest $j$ choosing $Q_d$. The event has probability $\gamma^j$ given **every** randomization of the allocation, so its conditioning leaves that randomization unchanged. The remaining component choices retain their original law. We may expose the full preset data to bound the information in any decision using their prefixes.

The remaining $K-j$ runs have total length at most $T(K-j)/K$. By maximality of $j$,

$$
 s e^{U/(j+1)}<4c_0 d<d.
$$

Use $a=j+1$ in (A1). Its first term must therefore be at least $d$, giving $d^2 T(K-j)/K\le U$. The long runs match exactly. On the others apply (A4) for the specified durations and use convexity of divergence in its first argument for the mixture. Thus the conditional divergence from the target is at most $c_0U$. The unconditional probability of passing is at least $\gamma^j/3\ge4\varepsilon/3$. This proves the impossibility side even for randomized, unequal preset allocations.

For irreducible alternatives remove zero-mass states and add a clock of rate $\lambda$ that redraws the hidden state from stationarity. This adds equal flow $\lambda\pi_x\pi_y$ on each pair of opposite edges, preserving stationarity and decreasing or preserving each paired entropy cost. Coupling up to the first redraw changes decision probabilities by at most $\lambda T$ for either allocation. Taking $\lambda T<\varepsilon/20$ leaves the strict margins just proved. This choice is specific to the budgets and imposes no uniform lower bound on mixing speed. $\square$

### A.6. The largest gain from sequential allocation

The choice $a=K$ and the separate minima of the two terms give $d_{\rm seq}\le d_{\rm pre}\le\sqrt K\,d_{\rm seq}$. For badly approximable angles this bounds the gain $M_{\rm seq}/M_{\rm pre}$ by $C K^{1/12}$ in the small-$d$ regime. Take

$$
 U=K^3,\qquad T=K^7,\qquad s=K^{-2}e^{-K^2}.
 \tag{A5}
$$

Then $d_{\rm seq}=K^{-2}$. At $a=K$ the first preset term is $K^{-3/2}$. At any $a<K$ the second is at least $K^{-2}\exp(K^2/(K-1))$ for $K>1$. Thus $d_{\rm pre}=K^{-3/2}$ and the two caps have orders $K^{1/3}$ and $K^{1/4}$ respectively. This attains the upper order while both $d$ tend to zero.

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
 \tag{B1}
$$

The constant depends on $\Gamma$, the target, $\tau$ and $U$, independently of $M$. The $\sqrt\epsilon$ bound alone needs only the **forward** letter-change bound, with no assumption of a uniform total exit bound. A fixed bound on every exit implies a linear estimate by taking $\Gamma=M$ fixed. Both orders in (B1), including their dependence on $M$ for large $M$, occur for equilibrium machines with four states. A bound on mean activity alone fails by (11).

Write $K$ here for the candidate generator, $K^\dagger=K^*$ on $L^2(\pi)$, $L=\sum_i\mathcal E_i K\mathcal E_i$, $F_{ij}=\mathcal E_iK\mathcal E_j$ for $i\ne j$ and $F=K-L$. Let $L_0=\sum_i E_iQE_i$ and use $F^0_{ij}$ as in (3). The diagonal of $L$ retains killing at a change of letter. With both rate bounds, $K,L$ have norm at most $2M$ on $L^2$. Each of $F$ and its blocks has norm at most $\Gamma$. Indeed their forward and adjoint absolute row sums have the respective bounds, which give the $L^2$ estimates by Cauchy–Schwarz and summation against $\pi$. The semigroups of $L,L^*$ are contractions on $L^2$ and $L^\infty$ by killing. Conditioning on the successive changes gives the candidate version of (3), using $1,\mathcal E_i,L,F_{ij}$. The finite-exit bound also justifies the exponential expansion directly on $L^2$.

### B.2. The strong and projected generator errors

Put $\eta=\sqrt\epsilon$, $K_+=K$, $K_-=K^*$. With the maps in (5a) let

$$
 X_\pm=\int_1^2 e^{uK_\pm}J_\pm B(-u)\,du,\qquad
 H_\pm=K_\pm J_\pm-J_\pm Q .
$$

Equation (5a) gives $X_\pm-J_\pm=O_2(\eta)$. Differentiating the integrand and taking its values at the two endpoints gives $K_\pm X_\pm-X_\pm Q=O_2(\eta)$, since at both endpoints the integrand is $J_\pm+O_2(\eta)$. Thus
$H_\pm=K_\pm(J_\pm-X_\pm)+O_2(\eta)=O_2(M\eta)$.

We also have $J_-^*H_+=O(M\epsilon)$. Indeed, expand $J_-^*(e^{\tau K}J_+-J_+B(\tau))$ by Duhamel's formula. The left side is $O(\xi)$ by the grid identities. In the integral replace $J_-^*e^{(\tau-u)K}$ by $B(\tau-u)J_-^*$ using (5a). The replacement costs $O(\eta)\cdot O(M\eta)$, so

$$
 \int_0^\tau B(\tau-u) [J_-^*H_+] B(u)\,du=O(M\epsilon).
$$

Each entry in a $Q$ eigenbasis has a fixed strictly positive multiplier, the integral of two real exponentials. Division proves the estimate. The reverse estimate follows by the same argument.

For $G=L$ or $F_{ij}$ let $G_0$ be its target counterpart and $H_G=GJ_+-J_+G_0$. Then

$$
 H_G=O_2(M\eta),\qquad J_-^*H_G=O(M\epsilon),\qquad
 H_G=L V_G+W_G,\quad \|V_G\|_2+\|W_G\|_2\le C\eta .
 \tag{B2}
$$

For the first two bounds take the corresponding blocks of $H_+$ using exact intertwining of letters. For the last decomposition take those blocks of $K(J_+-X_+)+O_2(\eta)$. The part with $F$ is uniformly bounded by $C\eta$ and $L$ commutes with letter projections. The reverse version uses $L^*$.

### B.3. Integrating an error containing the fast generator

For bounded $f$ and $g\in L^2(\pi)$,

$$
 \int_0^U |\langle f,e^{tL}L g\rangle_\pi|\,dt
 \le C_U (\|f\|_2+\sqrt s\|f\|_\infty)\|g\|_2.
 \tag{B3}
$$

This estimate puts absolute values *inside* the integral. Write $R=(K+K^*)/2$, $A'=(K-K^*)/2$ and use subscripts $L$ for keeping their same-letter blocks. Let $\mathcal D(v)=\langle v,-R_L v\rangle_\pi$. This equals half the sum of $\pi_xR_{xy}(v_y-v_x)^2$ over ordered same-letter edges plus the sum of $\pi_xR_{xy}v_x^2$ over different-letter edges. For $f_t=e^{tL^*/2}f$ and $g_t=e^{tL/2}g$, differentiating squared norms gives
$\int_0^U\mathcal D(f_t)\,dt\le\|f\|_2^2$ and the corresponding bound for $g_t$. The integrand is $|\langle f_t,Lg_t\rangle|$. The symmetric part is controlled by Cauchy–Schwarz for the form and then in time.

On positive edges the paired flow inequality $(a-b)\log(a/b)\ge2(a-b)^2/(a+b)$ gives
$\sum_{x\ne y:R_{xy}>0}\pi_x(A'_{xy})^2/R_{xy}\le s/2$.
For a countable chain with bounded exits the entropy formula used here follows by integrating the jump log ratios. The negative part of the flow sum is finite since $a(\log(b/a))_+\le b$ and the total flow is finite. Since $A'1=0$,

$$
 (A'_L v)_x=\sum_{y:\,i(y)=i(x)} A'_{xy}(v_y-v_x)
           -v_x\sum_{y:\,i(y)\ne i(x)} A'_{xy},
$$

where $i(x)$ is the observed letter. Cauchy–Schwarz on these two sums gives
$|\langle f_t,A'_L g_t\rangle|\le C\sqrt s\|f\|_\infty\mathcal D(g_t)^{1/2}$,
including the killing contribution for the second sum. Integration proves (B3).

Put $Y(t)=e^{tL}J_+-J_+e^{tL_0}$. Duhamel with (B2) gives

$$
 Y(t)=O_2(\eta),\qquad J_-^*Y(t)=O(M\epsilon)\quad(0\le t\le U).
 \tag{B4}
$$

For the first bound the $W_L$ integral is immediate. Integrate by parts in $\int_0^t e^{(t-u)L} L V_L e^{uL_0}du$, leaving two endpoints and an integral with $L_0$ on the right. All are $O_2(\eta)$. This also proves the reverse strong bound. In the unsplit Duhamel integral for the second bound move the left semigroup across $J_-^*$ using that reverse bound. The loss is $O(\eta)\cdot O(M\eta)$ and the main term uses the projected estimate in (B2).

### B.4. From densities to TV

Pair each holding interval with the following switch. Its matrix factor $P(t)=e^{tL}F_{ij}$ has target version $P_0(t)$. Write

$$
 \Delta(t)=P(t)J_+-J_+P_0(t)=e^{tL}H_{F_{ij}}+Y(t)F^0_{ij}.
$$

Uniformly up to $U$, (B2)–(B4) give

$$
 \begin{aligned}
 \|\Delta(t)\|_2&\le CM\eta,\qquad
 \|J_-^*\Delta(t)\|\le CM\epsilon,\\
 \int_0^U|\langle f,\Delta(t)v\rangle_\pi|\,dt
   &\le C\eta(\|f\|_2+\sqrt s\|f\|_\infty)\|v\|.
 \end{aligned}
 \tag{B5}
$$

For the second bound move $e^{tL^*}$ across $J_-$ by the reverse of (B4). For the integral use (B3) on $L V_{F_{ij}}$. The adjoint factor $F_{ij}^*e^{tL^*}$ also has strong error at most $CM\eta$ against $J_-$ by (B4) and the reverse of (B2).

In the version of (3) with $j$ switches, move factors through $J_+$ successively from the right. The last holding time without a switch uses (B4). The fully transferred term has Gram error $O(\epsilon)$. Each other term pairs a candidate prefix applied in adjoint order to $1$ with a single residual acting on a target suffix. Denote the prefix vector by $f$ and the suffix vector by $v$. They satisfy $\|f\|_\infty+\|v\|\le C^{j+1}$ by the fixed letter-change bound and target dimension.

First integrate the absolute value over the duration $t$ of the factor containing $\Delta$. The prefix is independent of $t$. The suffix depends on $t$ through the final holding time, but expanding it in a fixed basis and taking suprema of the coefficients permits (B5), at cost at most $C^{j+1}\eta$. For the smaller bound, move the prefix through $J_-$ using the adjoint strong estimates. This writes $f=J_-w+f'$ with
$\|w\|+\|f'\|_\infty\le C^{j+1}$ and $\|f'\|_2\le(j+1)C^{j+1}M\eta$. Use the projected bound of (B5) on $J_-w$ and the integral bound on $f'$, obtaining at most $(j+1)C_U^{j+1}M\epsilon$ since $\sqrt{s}\le\eta$. If the residual is on the final hold itself, the two bounds follow pointwise from (B4) and the same prefix estimate.

After the one integration, the other variables range over a simplex of volume at most $U^{j-1}/(j-1)!$. The pointwise bounds use $U^j/j!$ instead. At $j=0$ use (B4). Both series are summable even with $d^{j+1}$ letter choices and the polynomial factors in $j$ from the telescoping. This proves (B1) under both rate bounds.

### B.5. Bounding only the forward letter-change rate

Use Section 2.1 to pass to the nonexplosive reversible companion $R$, paying $O(\sqrt s)$ in full path TV by Pinsker and $O(s)$ in extra grid error by (5). Denote the original and companion letter-change rates at $x$ by $q_x^{\rm ch}$ and $r_x^{\rm ch}$. Remove, in both directions, every different-letter edge incident on a state with $r_x^{\rm ch}>2\Gamma$. For such a state,

$$
 \sum_{y:\,i(y)\ne i(x)}(\sqrt{q_{xy}}-\sqrt{R_{xy}})^2
 \ge(\sqrt{q_x^{\rm ch}}-\sqrt{r_x^{\rm ch}})^2
 \ge (1-1/\sqrt2)^2 r_x^{\rm ch}.
$$

The $\pi$-average of the left side over all states is at most $2\sum_x\pi_x a_x\le s$, using the marked rates of Section 2.1 and the fact that $\sqrt{R_{xy}}$ lies between the two oriented square roots. By symmetry the total removed stationary flow is $O(s)$. In finite state spaces one may restore the row sums by changing the diagonal and couple up to the first removed jump. The path discrepancy on any bounded interval is at most its length times the removed flow. For countably many states further restrict to increasing finite sets, deleting edges to the outside and starting from the conditional stationary law. Coupling to $R$ costs in addition at most the probability of starting outside or leaving that set on the interval. This tends to zero by nonexplosion. Choose the interval to include both the grid and the desired horizon.

All the resulting finite equilibrium machines have letter-change rates at most $2\Gamma$, with some finite total exit bound possibly tending to infinity. Apply the square-root side of (B1), whose constant is independent of that total exit bound, to their grid errors $O(\epsilon)+o(1)$. Passing to the limit and adding the coupling costs proves the one-sided assertion. $\square$

### B.6. A four-state family attaining both orders

Use the rate-one flip of Section 4.1 as target. On the four states $(y,z)\in\{-1,1\}^2$ with uniform law, let $z$ flip at rate $R/2$ and $y$ at rate $1+a+bz$. Observe $y$. Take $R$ large, $0<b\le1/2$, and

$$
 \rho(c)=(\sqrt{R^2+4c^2}-R)/2,\qquad a=\rho(2b)/2.
$$

Each edge is symmetric. On $1,z$ the generator has eigenvalues $0,-R$. On the ordered basis $y,yz$ it is

$$
 -2(1+a)I+\begin{pmatrix}0&-2b\\-2b&-R\end{pmatrix}.
$$

Its slow eigenvalue is exactly $-2$, with a unit eigenvector whose second coordinate is $O(b/R)$. The compression of the semigroup to the span of $1,y$ differs from the target by $O(b^2/R^2)$ at all times. The blocks to and from the orthogonal complement are $O(b/R)$. Letter projections preserve both spaces. Expanding a product for a fixed number of readings, any term leaving the first space must return before pairing with $1$. The total TV error of the grid is therefore at most $C b^2/R^2$.

For a comparison using the complete path, kill the $z$ chain at rate $1+a+bz$. On $1,z$ its generator is the displayed matrix with scalar part $-(1+a)I$ and off-diagonal entries $-b$. Its largest eigenvalue is $-(1+a)+\rho(b)$. The probability of no switch is at most $\exp[-(1+a-\rho(b))U]$, whereas the target gives $e^{-U}$. Since
$a-\rho(b)=b^2/R+O(b^4/R^3)$, path TV is at least $c_U b^2/R$. Given a sufficiently large $M$ and small positive error allowance $\epsilon$, take $R=\min(M,\epsilon^{-1/2})$ and $b^2=c_1\epsilon R^2$ with sufficiently small fixed $c_1>0$. The grid fits to error $\epsilon$, the letter-change rate is at most two, total exits are at most $M$, and the path lower bound has order $\min(M\epsilon,\sqrt\epsilon)$.

For direct evaluation let $w(c)=\rho(c)/(R+2\rho(c))$. The stationary two-point correlation and no-switch probability are respectively

$$
 \begin{aligned}
 C(t)&=e^{-2t}\{1-w(2b)+w(2b)e^{-(R+2\rho(2b))t}\},\\
 h(t)&=e^{-(1+a-\rho(b))t}\{1-w(b)+w(b)e^{-(R+2\rho(b))t}\}.
 \end{aligned} \tag{B6}
$$

These are the two spectral decompositions in the first coordinate of each block. Flipping every $y$ sign preserves the law, so odd products of observations have zero mean. For readings $i,j,k\in\{-1,1\}$ at $0,t,2t$, the word probability is $(1+(ij+jk)C(t)+ik C(2t))/8$ by expanding the three indicators. This gives a finite check separate from the small-error limit.

### B.7. One probability without rate bounds

**Theorem C (constant-colour intervals).** Consider a sequence of candidates as in Proposition 1a with $\xi+s\to0$. Write $h(t)$ for the probability of no letter change in $[0,t]$ on a candidate and $h_0(t)$ for the target. Fix any one $t_0>0$. The following are equivalent.

1. $\liminf h(t_0)\ge h_0(t_0)$.
2. $h(t_0)\to h_0(t_0)$.
3. For every fixed $U>0$, the full output path TV on $[0,U]$ tends to zero.

There is no bound on state count, rates or mean activity. Agreement of the letters at the endpoints allows intervening switches. The event here excludes every intervening switch. The probability is supplied at the level of laws. For finite candidates [Theorem O](#appendix-k-finite-path-bounds-from-one-extra-observation) gives a quantitative form.

*Proof.* It suffices to prove that the first condition implies the third. Reduce to finite equilibrium machines by the companion comparison and finite restriction in B.5, this time without deleting any different-letter edges. We may take intervals increasing to infinity with the sequence and errors of finite restriction tending to zero. The companion comparison itself is required only on each fixed interval. Keep the notation $K,L,F$ of Appendix B and let $c_i=\mathcal E_i1$, $c_i^0=E_i e$.

First, $\limsup h(a)\le h_0(a)$ for each $a>0$. The event is bounded above by constancy on any finite mesh including both endpoints. Pass to the candidate limit by Proposition 1a and then to nested dense meshes of the target path. To prove the reverse bound for $0<a<t_0$, extract from any subsequence a further one on which
$J^*e^{aL}c_i\to v_i$ for each $i$. These vectors are bounded in the fixed finite space. By reversibility $e^{aL}c_i$ is the conditional probability that the preceding interval of length $a$ was entirely $i$, given the hidden state at its end. For any fixed future word with target vector $w$, (4) and the letter identities give a conditional word function $Jw+o_2(1)$ on the candidate. Thus the limiting joint probability for this past event and future word is $\langle v_i,w\rangle$.

The target counterpart is $\langle e^{aL_0}c_i^0,w\rangle$. Its excess over the limit is nonnegative for every future cylinder event. Indeed relax the past event to a finite mesh on the candidate, take the limit and then refine the mesh on the target. This argument applies to unions and differences of cylinders by specifying all their times. The excess therefore decreases on passing to smaller events.

Use future meshes requiring constant letter $i$ up to $u$ and take their mesh size to zero. The corresponding target vectors converge to $e^{uL_0}c_i^0$ by the product limit in (3). Hence

$$
 H(u)=\sum_i\langle e^{aL_0}c_i^0-v_i,\ e^{uL_0}c_i^0\rangle
$$

is nonnegative and nonincreasing, taking nested future meshes when comparing two lengths. At $u=t_0-a$, the candidate events with the exact past and the meshed future, summed over $i$, include the event of no switch up to $t_0$. Thus $H(t_0-a)\le h_0(t_0)-\liminf h(t_0)\le0$. It vanishes on a ray, so it vanishes everywhere by analyticity in the fixed target space. In particular $H(0)=0$ gives $h(a)\to h_0(a)$ along the extracted subsequence. Since every subsequence has this property, the convergence holds for the whole sequence at every such $a$.

### B.8. Detecting two switches by returns

In one finite equilibrium chain write $N(t)$ for the number of switches and $p(t)$ for the probability of equal endpoint letters. For every $\lambda>0$,

$$
 \int_0^\infty \lambda e^{-\lambda t}\Pr\{N(t)\ge2\}\,dt
 \le d\int_0^\infty \lambda e^{-\lambda t}(p(t)-h(t))\,dt .
 \tag{B7}
$$

To see this, split at the first and last switches on the event of at least two. Let the initial and final holding times be $a,b$ and the intervening duration be $v$. For starting letter $i$ and ending letter $j$, the integral on the left restricted to those letters is

$$
 \lambda\int_{a,b,v\ge0}e^{-\lambda(a+b+v)}
  \langle c_i,e^{aL}F e^{vK}F e^{bL}c_j\rangle_\pi\,da\,db\,dv
 =\lambda\langle z_i,(\lambda I-K)^{-1}z_j\rangle_\pi,\quad
 z_i=F(\lambda I-L)^{-1}c_i .
$$

Here the middle evolves freely, including zero further switches. Since $K$ is self-adjoint nonpositive, this matrix in $i,j$ is positive semidefinite. Its entry sum is at most $d$ times its trace, and equal endpoints with a switch require at least two. This proves (B7) even for more than two letters where a pair of switches can end at a different letter.

Take $\lambda=1/t$. By monotonicity the left side of (B7) is at least $e^{-1}\Pr\{N(t)\ge2\}$. On the right, for $0<u<t_0$ the difference $p(u)-h(u)$ tends to its target value by Proposition 1a and B.7. That value is $O(u^2)$ by integrating (3) for at least two switches. The tail integral beyond $t_0$ is at most $e^{-t_0/t}$ before multiplication by $d$. Bounded convergence for each fixed $t$, and $1-h_0(t)=O(t)$, give for all sufficiently small such $t$

$$
 \limsup \Pr\{N(t)\ge2\}\le Ct^2,\qquad
 \limsup \Pr\{N(t)\ge1\}\le Ct .
 \tag{B8}
$$

In (B8) the limit is over candidates, taken before sending $t$ to zero.

### B.9. Recovering the law of switch times

Fix $U$. Discard paths with a switch closer than $\rho$ to either endpoint or two switches within $\rho$ of each other. By (B8) and stationarity the upper limit of this discarded probability is at most $C_U\rho$. Use endpoint intervals of length $\rho$ and $O(1+U/\rho)$ intervals of length $2\rho$ spaced $\rho$ apart for close pairs. The target has the same bound.

For the remaining paths the number of switches is at most $U/\rho$. We need uniform smoothness of the candidate densities away from colliding switches. Write $L_i$ for the restriction to letter $i$. Symmetry of flows and Cauchy–Schwarz give

$$
 |\langle f,F_{ij}g\rangle_\pi|
 \le\langle f,-L_i f\rangle_\pi^{1/2}
    \langle g,-L_j g\rangle_\pi^{1/2},
 \qquad
 \|e^{aL_i} F_{ij}e^{bL_j}\|_2\le C/\sqrt{ab}\quad(a,b>0).
$$

The first bound uses the killing parts of the two forms on functions in the indicated blocks. The second uses $\|(-L_i)^{1/2}e^{aL_i}\|\le C/\sqrt a$. Split each holding semigroup in thirds. Allocate one part to each adjacent switch and keep the remaining part for the derivative estimate $\|L_i e^{aL_i}\|\le C/a$. Formula (3) for the candidate now gives density and first derivative bounds depending only on $U,\rho,d$ on paths with all gaps at least $\rho/2$. Passing from holding times to switch times uses at most two derivatives per switch time. The target bounds follow in fixed dimension.

Divide $[0,U]$ into equal cells of length $\Delta<\rho/4$. From the readings on this mesh insert one independent uniform switch time in each cell whose endpoint letters differ. For fixed mesh the two resulting laws approach one another in TV by Proposition 1a and data processing. To bound the reconstruction error on either law, consider every rectangle specifying one switch per designated cell and the succession of letters, whenever it contains at least one path with all gaps at least $\rho$. Include the paths without switches separately. These rectangles are disjoint up to null boundaries and every point in them has gaps at least $\rho/2$. Within each, resampling replaces the density by its average. The derivative bound gives integrated error at most $C_{U,\rho}\Delta$ summed over the rectangles, since dimension and word length are bounded and total simplex volumes are bounded. The complement has limiting upper mass at most $C_U\rho$. It may yield some of the same grid words, but resampling its restriction cannot increase that mass. Thus the limiting upper TV of the original paths is at most $C_U\rho+C_{U,\rho}\Delta$. Send $\Delta$ and then $\rho$ to zero. This proves Theorem C. $\square$

### B.10. A sharp bound from the mean number of colour switches

Activity counts all hidden jumps. Here we count only **observed switches**. Write $v_0$ for their mean per unit time on the target and $v$ for the corresponding mean on a candidate. Formula (3) gives finite $v_0$ and $\Pr_*\{i(0)\ne i(t)\}=v_0t+O(t^2)$ as $t\downarrow0$, since the expected count on paths with two or more switches is $O(t^2)$ and the stationary mean count is additive in time.

**Theorem D (mean excess).** Consider finite stationary candidates with $\xi+s\to0$ as in Section 2. Always $\liminf v\ge v_0$. Suppose $\limsup v\le v_0+\Delta$ for some $\Delta\ge0$. For every fixed $U>0$,

$$
 \limsup D_{\rm path}\le 1-e^{-U\beta},\qquad
 \beta=\min\left\{\frac{d-1}{d}\Delta,\frac{v_0+\Delta}{2}\right\}.
 \tag{B9}
$$

For two colours $\beta=\Delta/2$. Every binary target with a finite equilibrium realization attains this limit with a sequence of equilibrium machines of bounded size when grid error may tend to zero. Equating all sampled word probabilities *exactly* is a stronger condition.

*Proof.* Pass to reversible companions, which keep $v$ since they average the two opposite flows. Their path TV discrepancy from the original goes to zero by Section 2.1. Their finite-dimensional probabilities approach the target's. At every $t>0$ the chance of different endpoint colours is at most $tv$. Sending $t$ to zero after taking the candidate limit gives the lower bound on $v$.

Let $G_\rho$ be the paths with all switches separated by at least $\rho$ from one another and the two endpoints. Include paths with no switch. We claim

$$
 \limsup D_{\rm path}\le 1-\liminf \Pr(G_\rho).
 \tag{B10}
$$

Indeed any subsequence has a further subsequence on which the restricted candidate measures on $G_\rho$ converge in TV. The compact switch-time regions have uniformly bounded and equicontinuous densities by B.9, there are finitely many words, and we can also take limits of the no-switch masses. By finite-dimensional convergence the limiting subprobability is dominated by the target on every cylinder. Approximation by the cylinder algebra extends the domination to all events. Thus the common mass of candidate and target is at least the candidate's mass on $G_\rho$ up to an error tending to zero along that subsequence. Applying this to subsequences attaining the upper limit proves (B10).

Take an independent exponential duration of mean $h$, with $\lambda=1/h$. Write $N$ for the switch count over that duration and $p_{\ne}$ for the probability of unequal endpoint colours. For each equilibrium candidate,

$$
 \Pr(N\ge2)\le
 \min\left\{\frac{d-1}{d}(vh-p_{\ne}),\frac{vh}{2}\right\}.
 \tag{B11}
$$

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

For the rate-one target and the indicator of Section 4.1, take $U=\lambda=1$. For any $0<w<1$ the target's switch times form a unit Poisson process. Its expected number of chronological pairs within $w$ of one another is $\int_0^1\min(w,1-t)\,dt=w-w^2/2$. This follows by integrating the constant joint intensity for distinct ordered times with the earlier time first. The chance of such a pair is at most this expectation. Using the first indicator excursion as above gives

$$
 (1-p)(1-e^{-(1-w)})(1-e^{-(1-p)w/p})-w+w^2/2
 \ \le D_{\rm path}\le\ 1-(1-p)e^{-1}. \tag{B12}
$$

The no-switch gap (11) is a separate lower bound. It does not give the full limiting TV. For $p\downarrow0$ the latter tends to $1-e^{-1}$, since $\Delta=2$ and Theorem D applies. The script evaluates (B12) at $p=1/1000$ and $w=10p$, ten times the relaxation time of the indicator. For the printed interval it encloses each $e^{-x}$ by taking the alternating sums through degrees 17 and 18 at $x/16\in[0,1]$, raising both rational endpoints to the sixteenth power, and rounding outwards after substitution. The result is $0.617816\le D_{\rm path}\le0.632489$.

## Appendix C. Exact samples and hidden switches

Fix the sampling interval at one by choosing the unit of time. A different fixed spacing rescales the constants below. Let the target satisfy (1). Compare a stationary continuous-time machine with $m$ occupied states, generator $K$, and entropy production rate at most $s$. No uniform rate bound is assumed. Denote by $v,v_0$ the two mean rates of **observed** switches, and by $D_{\rm path}$ the TV error over $[0,U]$.

**Theorem E (exact grid).** If the joint law of $m+r-1$ consecutive readings agrees exactly with the target law, then all sampled word probabilities agree, and

$$
 |v-v_0|+D_{\rm path}\le C s\exp(C\sqrt m).
 \tag{C1}
$$

Here $C$ depends on the target and $U$. For a finite reversible target on the letters themselves, the **bound** (C1) also holds given just the two-time laws at lags $0,1,\ldots,m+d-1$. We make no all-word inference from this weaker hypothesis. In particular a discrepancy bounded below by a fixed positive number as $s\downarrow0$ requires at least order $(\log(1/s))^2$ states. For a general target the theorem does not assume that a finite exact sampled realization exists at every $s$.

The proof uses all-word agreement to constrain fast decay rates that are invisible to approximate samples. We give a continuous-time resolvent argument, and include the response estimate used both there and for paths.

### C.1. What the samples fix

On the direct sum of hidden and target spaces take the matrices
$\mathcal E_i e^K\oplus E_i e^Q$ acting on $1\oplus e$. The span generated by products of lengths at most $j$ starts in dimension one. Once it stops growing it is invariant, so it reaches the full generated space by $j=m+r-1$. The linear functional given by the difference of the two stationary expectations vanishes on these products by the hypothesis and marginalization, hence on all lengths.

Put $K_+=K$, $K_-=K^*$, $S=(K+K^*)/2$, $A'=(K-K^*)/2$. Here $S$ names the reversible generator. Let $J_\pm,J_s$ be the basis-word maps of Section 2.1 with $J_s$ built from $S$. They commute with letter projections, send $e$ to $1$ and are uniformly bounded into $L^\infty$. The grid identities give

$$
 J_-^*e^{kK}J_+=e^{kQ}\quad(k=0,1,\ldots),\qquad
 \|e^S J_s-J_s e^Q\|_2+\|J_\pm-J_s\|_2\le C\sqrt s .
 \tag{C2}
$$

For the fully observed Markov target use the same isometry for all three maps, lifting letter functions. The two-time identities through lag $m+d-1$ imply those at every integer by the linear recurrence given by the product of the two step characteristic polynomials. The norm estimate follows by the gluing calculation of (4) using the two-time laws at lags one and two. In either case, transposition gives the reverse of (C2).

Choose $R_0>1+2\|Q\|$. For $z\ge R_0$ outside the decay rates $-\operatorname{Re}\lambda$ of $K,S$, denote by $\Pi_K,\Pi_S$ the spectral projections onto the generalized eigenspaces with decay rate **greater** than $z$. In general $\Pi_K$ is oblique. It is a real polynomial in $e^K$ that can also be chosen to vanish at $e^Q$. Indeed the eigenvalues of $e^K$ inside the circle of radius $e^{-z}$ are precisely those coming from the selected spaces. Even if several logarithms give the same sampled eigenvalue, their real parts agree. Interpolate constants one inside and zero outside, with zero derivatives to the required Jordan orders and conjugate-symmetric data. Thus

$$
 J_-^*\Pi_K J_+=0,\qquad
 \langle \Pi_{K^*} J_-u,\Pi_K J_+u\rangle_\pi=0
 \quad(u\in V),
 \tag{C3}
$$

using $\Pi_{K^*}=\Pi_K^*$ and $\Pi_K^2=\Pi_K$.

### C.2. A finite-dimensional response estimate

If $h(t)$ is a real scalar impulse response of a stable $l$-dimensional system with no instantaneous term, so that $h(t)=v^*e^{tG}w$ for $t\ge0$ with $\operatorname{Re}\operatorname{spec} G<0$, then

$$
 \int_0^\infty |h(t)|\,dt\le 2l\,\sup_\omega|\widehat h(\omega)|.
 \tag{C4}
$$

Extend $h$ by zero to negative times. On the positive half-line the integral operator with kernel $h(x+y)$ is reflection followed by convolution and restriction. Its norm on $L^2$ is at most the displayed frequency supremum by Plancherel. Its rank is at most $l$ by factoring the matrix exponential. Multiply the output by $\operatorname{sgn}h(2x)$ and take the trace. Each factor in the finite-rank decomposition consists of square-integrable functions, so the trace is the diagonal integral $\int_0^\infty |h(2x)|dx$. It is bounded by the rank times the operator norm. This proves (C4).

For $G_0=K_\pm$ or its same-letter part $L_\pm=\sum_i\mathcal E_i K_\pm\mathcal E_i$, put $D_0=I-(G_0+G_0^*)/2$. Write $\|f\|_H=\|H^{1/2}f\|_2$ for a positive definite $H$. We use the estimate

$$
 \int_0^U |\langle v,e^{tG_0}w\rangle_\pi|\,dt
 \le C_U m\,\|v\|_{D_0^{-1}}\|w\|_{D_0^{-1}} .
 \tag{C5}
$$

Apply (C4) with generator $G_0-I$. The resolvent $(I+\mathrm i\omega-G_0)^{-1}$ has norm at most one from the $D_0^{-1}$ norm to the $D_0$ norm, by taking the real part of the inner product with the solution. This bounds the transform. Undoing the discount on $[0,U]$ costs at most $e^U$.

### C.3. Comparing projections without a smallest stationary mass

For $H=K,S$ set

$$
 L_H(z)=\prod_{\lambda\in\operatorname{spec}H}
   \frac{z-\operatorname{Re}\lambda}{|z+\operatorname{Re}\lambda|},
$$

counting algebraic multiplicities. We show

$$
 \|\Pi_{K_\pm}-\Pi_S\|_{\infty\to2}
    \le C m^2 L_K(z)L_S(z)\sqrt{s/z}.
 \tag{C6}
$$

Work over the complexified spaces and write $R_H(w)=(wI-H)^{-1}$, $w=-z+\mathrm i\omega$, $w'=z+\mathrm i\omega$. The matrix $(wI-K)(w'I-K)^{-1}$ is a contraction since $\operatorname{Re}\langle f,Kf\rangle_\pi\le0$. Its determinant has modulus at least $1/L_K(z)$ by comparing the distance ratios at each eigenvalue. Every singular value is at most one, hence its least singular value is at least $1/L_K(z)$. The two resolvents commute. Thus for $\|f\|_2=1$ and $g=R_K(w)^* f$,

$$
 \int_{\mathbb R}\|g\|_2^2\,\frac{d\omega}{2\pi}
 \le L_K(z)^2 \int_{\mathbb R}\|R_K(w')^* f\|_2^2\,\frac{d\omega}{2\pi}
 \le L_K(z)^2/(2z).
$$

The last inequality is Plancherel for $e^{-zt}e^{tK^*}f$ on the positive half-line.

For the symmetric matrix a different norm is needed. We claim

$$
 \|R_S(w)\|_{\infty\to\infty}
 \le C m^2 L_S(z)/(z+|\omega|).
 \tag{C7}
$$

Set $T=-S$ and $a=z-\mathrm i\omega$, so $R_S(w)=-(aI-T)^{-1}$. We bound $(aI-T)^{-1}$ in norm. For each positive eigenvalue $r'$ of $T$ use $b_{r'}(x)=(x-r')/(x+r')$ and multiply the factors to obtain $B_*(x)$. Let $P_0$ be the projection onto the zero eigenspace. It is a sup-norm contraction by the limit of $e^{-tT}$. Then $B_*(T)(I-P_0)=0$ and $|B_*(a)|\ge1/L_S(z)$. For any partial product $F$ with $j$ factors we have $\|F(T)\|_{\infty\to\infty}\le1+4j$. Indeed $F(x)-1$ is the Laplace transform of a real impulse response of dimension at most $j$ by partial fractions, with negative poles. Its frequency supremum is at most two. Use (C4) and the sup-norm contraction of $e^{-tT}$ in the Laplace integral.

Telescope $B_*(a)-B_*(T)$ after dividing by $aI-T$. In each term retain the scalar factors on one side, with modulus at most one, and use the partial product bound on the other. The divided difference of the single remaining factor equals $2r'/[(a+r')(T+r'I)]$, of sup-norm at most $2/|a+r'|$ by the Laplace resolvent. There are at most $m$ terms. Restrict on the right by $I-P_0$, use $|a+r'|\ge(z+|\omega|)/\sqrt2$, and then add the zero-space term $P_0/a$. This proves (C7), including reducible $S$.

Row sums of $A'$ vanish. The flow calculation of B.3 and Cauchy–Schwarz yield
$\|A'g\|_1\le C\sqrt{s}\,\|(-S)^{1/2}g\|_2$.
Since $(\overline w I-K^*)g=f$, the latter norm is at most $\sqrt z\|g\|_2+\|g\|_2^{1/2}$. The resolvent identity gives $R_K(w)-R_S(w)=R_K(w)A'R_S(w)$. Integrating along the line $\operatorname{Re}w=-z$ gives the difference of the fast projections by closing to the left, since the resolvent difference is $O(|w|^{-2})$ on the large semicircle for each fixed machine. Pair with $f$ on the left and a sup-norm unit vector on the right, using skew-adjointness to put $A'$ on $g$. By (C7) the remaining integral is bounded by

$$
 C m^2 L_S(z)\sqrt s
 \int_{\mathbb R}\frac{\sqrt z\|g\|_2+\|g\|_2^{1/2}}{z+|\omega|}\,d\omega .
$$

The first term uses Cauchy–Schwarz and $\|(z+|\omega|)^{-1}\|_{L^2}=O(z^{-1/2})$. The second uses Hölder with exponents $4,4/3$ and $\|(z+|\omega|)^{-1}\|_{L^{4/3}}=O(z^{-1/4})$. The preceding Plancherel bound and $L_K(z)\ge1$ give (C6). The same proof applies to $K^*$.

### C.4. From the fast tail to generator bounds

Use
$D=I-S$, $E=I-(L_++L_-)/2$, $F_\pm=K_\pm-L_\pm$,
$\gamma_\pm=F_\pm1$, $\gamma=(\gamma_++\gamma_-)/2$.
Write $W$ for multiplication by $1+\gamma$. As quadratic forms $W\le E$ and $D\le2E$, by bounding every across-letter squared difference by twice the sum of the two squares. The letter projections commute with $E$. Below $\zeta=s\exp(C\sqrt m)$, where increasing the constant $C$ a fixed number of times absorbs fixed powers of $m$ and fixed factors. We never replace $\zeta$ by a smaller power of $s$.

**Indicators.** Let $P_R$ denote the orthogonal spectral projection of $-S$ on $[R,\infty)$. We first prove for each letter indicator $c_i=\mathcal E_i1$ that

$$
 \|P_R c_i\|_2^2\le \zeta/R\qquad(R\ge R_0).
 \tag{C8}
$$

If $R\ge R_0 e^{2\sqrt m}$, choose $z$ between $R e^{-2\sqrt m}$ and $R e^{-\sqrt m}$ with $L_K(z)L_S(z)\le e^{C\sqrt m}$. Indeed the integral of the logarithm of this product over the whole positive axis under $dz/z$ is at most $Cm$. Each nonzero decay rate contributes the finite integral of $\log((1+x)/|1-x|)$ under $dx/x$, and a zero rate contributes zero. The interval has logarithmic length $\sqrt m$, so we can choose a point off the finitely many rates with the stated bound. Apply (C3) with $u=E_i e$, for which both lifts are $c_i$. The orthogonal pair of vectors in (C3) is within the right side of (C6) of the same vector $\Pi_S c_i$. If two orthogonal vectors lie within distance $b$ of a third, the latter has norm at most $3b$ by the triangle inequality and Pythagoras. This gives (C8) by $P_R\le\Pi_S$ and the lower bound on $z$. In the remaining range the estimate $\|P_{R_0}J_s\|_2\le C\sqrt s$ follows from (C2) on each target eigenvector since $e^{-R_0}$ lies strictly below the target step spectrum. Increase the exponential constant to obtain (C8) there too.

There are at most $m$ spectral atoms. Applying (C8) at each high atom bounds $\|P_{R_0} S c_i\|_{D^{-1}}$ by $C\sqrt{m\zeta}$. The corresponding part of $J_s Q E_i e$ has norm $O(\sqrt s)$ by the preceding step-spectrum separation. On bounded speeds $\lambda\in[0,R_0]$ and target speeds $r'$ we have $|\lambda-r'|\le C|e^{-\lambda}-e^{-r'}|$. Apply (C2) to each target eigenvector and sum. Absorbing $m$ yields

$$
 \|S c_i-J_s Q E_i e\|_{D^{-1}}\le C\sqrt\zeta .
 \tag{C9}
$$

On letter $i$, $\gamma=-S c_i$. Since $D\le2E$, we may take (C9) in the $E^{-1}$ norm and then restrict to the letter. Thus $\gamma$ is the sum of a uniformly bounded function and a function of $E^{-1}$ norm at most $C\sqrt\zeta$. For each real $w$ bounded by a fixed constant this implies

$$
 \|w\|_W^2\le C(\|w\|_D^2+\zeta),\qquad
 \|\mathcal E_i w\|_D^2\le C(\|w\|_D^2+\zeta).
 \tag{C10}
$$

In fact $\|w^2\|_E\le C(\|w\|_D+\|w\|_W)$ by the same-letter differences and the killing term. Pair the decomposition of $\gamma$ with $w^2$, absorb the term in $\sqrt\zeta\|w\|_W$ by the squared-norm inequality, and obtain the first bound. In the second, the only extra cost at letter boundaries is controlled by $\int\gamma w^2\,d\pi$.

**Word vectors.** By skew-adjointness and the edge estimate in C.3,
$\|A'f\|_{D^{-1}}\le C\sqrt s\|f\|_\infty$. Duhamel gives
$\|(e^{K_\pm}-e^S)f\|_D\le C\sqrt{s}\|f\|_\infty\int_0^1\|D e^{tS}\|\,dt\le Cm\sqrt s\|f\|_\infty$.
The last step bounds the maximum over speeds by the sum of $(1+\lambda)e^{-t\lambda}$, each of integral at most two. For a basis word first omit the initial letter restriction. The remaining function is one step applied to a shorter word function. The discrepancy of the shorter functions in $L^2$ is $O(\sqrt s)$ by the conditional path comparison of Section 2.1, whether or not the shorter word belongs to the basis. Since $D^{1/2}e^S$ is uniformly bounded, the pre-restriction difference is $O(m\sqrt s)$ in the $D$ norm. Restore the letter restriction with (C10). For single-letter words there is no discrepancy. We get

$$
 \|J_\pm-J_s\|_{V\to D}\le C\sqrt\zeta .
 \tag{C11}
$$

Repeat the proof of (C8) for a unit vector $u$ of $V$ using (C3). Each $\Pi_{K_\pm}J_\pm u$ differs from $\Pi_S J_s u$ by the projection error from (C6) times the bounded sup norm, plus $\|\Pi_S(J_\pm-J_s)u\|_2\le C\sqrt{\zeta/z}$ by (C11). The same logarithmic choice gives $\|P_R J_s\|_2^2\le\zeta/R$ after adjusting $C$. The spectral-atom argument of (C9) now applies to every target vector. Together with (C11), $\|Sw\|_{D^{-1}}\le\|w\|_D$ and the bound on $A'$, this yields

$$
 T_\pm=K_\pm J_\pm-J_\pm Q,\qquad
 \|T_\pm\|_{V\to D^{-1}}\le C\sqrt\zeta,\qquad
 \|J_\mp^*T_\pm\|\le Cm\zeta .
 \tag{C12}
$$

For the last inequality use (C2) at zero and one and expand twice,

$$
 \begin{aligned}
 0&=\int_0^1 e^{(1-t)Q} J_-^* T_+e^{tQ}\,dt\\
 &\quad+\int_{u,v\ge0,\ u+v\le1}
     e^{uQ} T_-^*e^{(1-u-v)K}T_+e^{vQ}\,du\,dv .
 \end{aligned}
$$

Use (C5) for $K$ on the second term, expanding the target factors in a fixed basis, to bound it by $Cm\zeta$. The first term has fixed positive entry multipliers in a target eigenbasis. Interchanging the orientations proves both inequalities. Projecting to letter blocks preserves the last bound and preserves the first norm bound with $E^{-1}$ in place of $D^{-1}$, by $D\le2E$. In particular take matrix entries at $E_i e,E_j e$ for $i\ne j$ to compare the mean oriented letter flows. Summing bounds $|v-v_0|$ as claimed.

### C.5. Summing over all paths without an exit cap

The generator residuals in (C12) are small in a weighted norm. We must use the weights before taking absolute values over arbitrarily many switches.

For a specified letter path of length $t\le U$ let $M_\pm,M_0$ denote the matrix densities of (3) before pairing the endpoints, using $K_\pm,Q$ respectively. Include the initial and final letter projections. Use counting measure on successive letters and Lebesgue measure on the ordered switch times, with one atom for each path without a switch. Write $\int_{\rm paths}$ for this integration and summation. The target matrices satisfy $\int_{\rm paths}\|M_0\|\le C_U$ by the factorial bound after (3). A signed law here is measured by the integral of the absolute density. Define

$$
 d_\pm(x)=\sup_{0\le t\le U}
 \int_{\rm paths} |(M_\pm 1)(x)-(J_\pm M_0 e)(x)|.
$$

These functions are bounded by $C_U$ since the first term is a probability density and the second has bounded total absolute mass. For each orientation take the finite family $\mathcal G_\pm$ of vectors $g=\mathcal E_i T_\pm E_j b$, over all letter pairs including $i=j$ and a fixed orthonormal basis $b$ of $V$. Set $p_\pm=\sum_{g\in\mathcal G_\pm}\int_0^U|e^{tL_\pm}g|\,dt$ with pointwise absolute value.

Apply (C5) to $L_\pm$ with $w=g$ and with $v=\sqrt{(1+\gamma(x))/\pi_x}\,\mathbf1_{\{x\}}$. Its $W^{-1}$ norm is one, so its $E^{-1}$ norm is at most one by $E\ge W$. Pairing against $v$ therefore controls the pointwise integral multiplied by $\sqrt{\pi_x(1+\gamma(x))}$. Squaring and summing over $m$ states and using (C12) gives

$$
 \|p_\pm\|_W^2+\|F_\pm p_\pm\|_{W^{-1}}^2\le C_U m^3\zeta .
 \tag{C13}
$$

For the second term use $(F_\pm p)^2\le\gamma_\pm F_\pm(p^2)$ and $\gamma_\pm\le2\gamma$, then take the adjoint against the constant.

For any nonnegative $h$, $u=(I-K_\pm)^{-1}h$ is nonnegative. Set $w=\min(1,u)$. Where $u-w>0$, one has $w=1$ and $K_\mp w\le0$. Hence
$\|w\|_D^2\le\langle w,(I-K_\pm)u\rangle=\langle w,h\rangle\le\|w\|_W\|h\|_{W^{-1}}$.
Applying (C10) and absorbing the product gives

$$
 \|\min(1,(I-K_\pm)^{-1}h)\|_W^2
 \le C(\zeta+\|h\|_{W^{-1}}^2).
 \tag{C14}
$$

**Conditional starts.** Telescope the matrix products in $M_\pm1-J_\pm M_0e$ from the right. At a switch $i\to j$ the residual is $\mathcal E_i T_\pm E_j$. During a hold use Duhamel with $L_\pm J_\pm-J_\pm L_0=\sum_i\mathcal E_i T_\pm E_i$. Thus each difference term consists of a candidate prefix, one residual block, and a target suffix. On summing over all paths, a switch insertion is integrated over its time as one of the switch coordinates. A hold insertion uses the additional integration variable from Duhamel. For either insertion, restricting the adjoining letters only decreases the estimates obtained by taking absolute values and summing all prefixes and suffixes. The suffix integral after expansion in the fixed basis costs at most $C_U$.

At insertion time $u$, with no previous switch the absolute prefix contribution at $x$ is bounded by $|e^{uL_\pm}g|(x)$. If there has been a switch, split at its last time $l$ before $u$. The prefix up to $l$ has nonnegative matrix density. Summing it and using the last switch and final hold bounds the contribution by

$$
 \int_0^u (e^{lK_\pm}F_\pm |e^{(u-l)L_\pm}g|)(x)\,dl .
$$

Integrate up to $U$, sum the finite residual family, and use $\int_0^U e^{lK_\pm}\,dl\le e^U(I-K_\pm)^{-1}$ entrywise. Together with the unconditional pointwise bound on $d_\pm$ this yields

$$
 d_\pm\le C_U\min\{1,p_\pm+(I-K_\pm)^{-1}F_\pm p_\pm\},
 \qquad \|d_\pm\|_W^2\le C_U m^3\zeta ,
 \tag{C15}
$$

using $\min(1,x+y)\le x+\min(1,y)$ for nonnegative numbers, (C13) and (C14). No residual estimate depending on the number of switches was summed. All density expansions are absolutely integrable for each fixed finite generator before the uniform bounds are taken.

**Stationary start.** The same expansion applies after averaging. The fully transferred target term is exact since $J_-e=1$ and $J_-^*J_+=I$. For a fixed $g\in\mathcal G_+$ the measure of a forward prefix weighted at its end by $g$ becomes, under path reversal, the measure with signed starting weights $g\pi$ and evolution by $K_-$. We bound its total absolute mass for each length $u\le U$.

For a prefix without a switch use
$Z(t)=J_-^*e^{tL_+}g$. It has $Z(0)=O(m\zeta)$ by (C12), and

$$
 Z'(t)=L_0 Z(t)+(L_-J_--J_-L_0)^* e^{tL_+}g .
$$

By (C5) and (C12) the forcing term has integrated norm $O_U(m\zeta)$. Thus $\sup_{t\le U}\|Z(t)\|\le C_Um\zeta$. The no-switch mass at any initial letter is obtained by pairing with $E_i e$. After the first switch in the reversed prefix, momentarily replace the remainder of that path by $J_-M_0 e$. The vector of first-switch contributions before the remainder is

$$
 J_-^*F_+e^{tL_+}g
 = F_0 Z(t)+(F_-J_--J_-F_0)^* e^{tL_+}g .
$$

Destination letter projections can be taken separately since $J_-$ intertwines them and $g$ is supported on one initial letter. Again the time integral of the norm is $O_U(m\zeta)$. Pairing with the target continuation and integrating costs only another factor $C_U$. Restoring the actual remainder costs at most

$$
 \int_0^u\langle F_+|e^{tL_+}g|,d_-\rangle_\pi\,dt
 \le\langle F_+p_+,d_-\rangle_\pi
 \le C_Um^3\zeta
$$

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
 \tag{D1}
$$

Here $U>0$ is arbitrary and fixed. Constants may depend on $\beta,a$ and in path estimates on $U$. In particular, the least state count at $\sigma\le s$ allowing a fixed path TV gap $b\in(0,1)$ is of order $(\log(1/s))^2$ as $s\downarrow0$. The order also holds for a fixed positive lower bound on $v-v_0$ or for both requirements together. The lower bound is Theorem E, even with just its two-time conditions. For the upper bound take $a$ large enough for strict inequalities in the limits, then $R=s^{-2}$. Thus the mean activity can stay bounded and the conditional entropy can vanish. The extra switches in (D1) attain the limiting bound in Theorem D even with exact grid probabilities, with $\Delta=a$.

### D.1. A positive matrix exponential with two sampled decay rates

Fix $\delta=1/1024$, $d_*=32\delta$ and $R'=(1-\delta)R$. For every sufficiently large $R$ we construct a real matrix $H_R$ of odd size $n=2l+1=O(\log R)$ with nonnegative off-diagonal entries. The diagonal lies between $-R$ and $-(1-\delta)R$, and the off-diagonal row and column sums are at most $R/10$. In particular the row and column sums of $-H_R$ lie between $4R/5$ and $11R/10$. Writing $b_n$ for the column of ones, at every integer $k\ge0$ we will have

$$
 b_n^* e^{kH_R} b_n=L e^{-kR'}-(L-n)e^{-kR},\qquad
 R^6\le L-n\le R^C .
 \tag{D2}
$$

Choose $n$ by rounding a sufficiently large fixed multiple of $\log R$ up to the next odd integer. Put $c=1/(8n)$ and $\gamma_j=2\pi j/(\delta R)$ for $1\le j\le l$. For all large $R$, $\gamma_l\le c$. Expand

$$
 F(z)=\prod_{j=1}^l ((z+c)^2+\gamma_j^2)
     =\sum_{i=0}^{n-1} a_i z^{n-1-i}.
$$

The coefficients are positive with $a_0=1$ and $a_i\le 2cl a_{i-1}\le a_{i-1}/4$ for $i\ge1$. Within each quadratic the coefficients in descending degree have consecutive ratios at most $2c$. For any product term contributing to $a_i$, decrease the first positive coefficient index by one. Each term of $a_{i-1}$ has at most $l$ preimages. This proves the bound.

In $(z-(1-c))F(z)$ every coefficient except the leading one is negative. Take its companion matrix $C$ with ones on the superdiagonal and the negated lower coefficients in ascending degree on the last row. Its eigenvector at $1-c$ has entries $v_i=(1-c)^{i-1}$ for $1\le i\le n$. Consequently

$$
 T=cI+\operatorname{diag}(v)^{-1} C\operatorname{diag}(v)
$$

is irreducible and stochastic, with simple eigenvalues $1$ and $\pm i\gamma_j$. In every row before the last it holds with probability $c$ and moves one place right with probability $1-c$. For its stationary vector $\nu$ the flow out of the first $i<n$ sites is $(1-c)\nu_i\le \nu_n$, hence $\nu_n\ge (1-c)/n$.

Set $D_{ii}=d_*^{n-i}$ and $H_R=-R I+\delta R D^{-1}TD$. The forward off-diagonal is at most $R/32$ and the total backward contribution of the last row is at most $\delta R$. This gives the stated row and column bounds. Since $H_R+RI$ is entrywise nonnegative, $e^{uH_R}$ is entrywise nonnegative at every $u\ge0$. At integer times all eigenvalues $-R\pm 2\pi i j$ have the same exponential. Thus for $\Pi=D^{-1}b_n\nu D$,

$$
 e^{kH_R}= e^{-kR'}\Pi+e^{-kR}(I-\Pi),\qquad
 d_*^{-(n-1)}(1-c)/n\le L=b_n^*\Pi b_n\le n d_*^{-(n-1)} .
$$

The choice of the multiple in $n$ gives (D2). The cancellation uses integer times only.

### D.2. Linking the speeds

Choose a constant $S_0$ large enough for D.1 and greater than $1000(1+\beta+a)$. Let $R_j=R(1-\delta)^j$, stopping at $S=R_J\in[S_0,S_0/(1-\delta))$. Use the matrices $H_j$ of D.1 at $R_j$ for $j<J$, with sizes $n_j$, columns $b_j$ and coefficients $L_j$. Put

$$
 w_0=1,\qquad
 w_{j+1}=\frac{w_j L_j}{L_j-n_j},\qquad
 t_j^2=\frac{w_j}{L_j-n_j},\qquad t_j>0 .
$$

Multiplying (D2) by $t_j^2$ gives two consecutive terms with opposite signs upon summation. In particular

$$
 e^{-kR}+\sum_{j<J}t_j^2 b_j^* e^{kH_j} b_j-w_J e^{-kS}=0
 \quad(k=0,1,\ldots).
 \tag{D3}
$$

Since $\log w_J\le\sum_{j<J} n_j R_j^{-6}$, summing along the geometric sequence back from $S$ gives

$$
 1\le w_J\le C,\quad
 \sum_{j<J}n_j=O((\log R)^2),\quad
 \sum_{j<J} n_j t_j^2 R_j^p(1+\log R_j)\le C_p
 \quad(0\le p\le4).
 \tag{D4}
$$

Also $t_j\ge R_j^{-C}$ by the upper bound in (D2).

### D.3. Making all sampled words agree

We use real functions with the stationary inner product. Give each colour $\sigma=\pm1$ mass $P=1/2$. The subspace $V$ of functions of the colour has orthonormal basis $1,f$, where $f(\sigma)=\sigma$, and target generator $B=-\beta f f^*$. Here $\sigma$ as a sign is local to the construction. In the mean-zero space within each colour use the following matrices and column vectors in orthonormal coordinates, to be specified in D.4,

$$
 H=(-R)\oplus\bigoplus_{j<J} H_j\oplus(-S),\qquad
 y=\sqrt{a/R}\begin{pmatrix}1\\ (t_j b_j)_{j<J}\\ \sqrt{w_J}\end{pmatrix},
 \qquad
 x=\sqrt{a/R}\begin{pmatrix}1\\ (t_j b_j)_{j<J}\\ -\sqrt{w_J}\end{pmatrix}.
$$

By (D3), $x^*e^{kH}y=0$ at all nonnegative integers, including zero. Let $\mathcal H$ be the direct sum on the two colours and let $\mathcal x,\mathcal y$ have coordinates $-\sigma x,-\sigma y$ in colour $\sigma$. Define

$$
 X=-f\mathcal x^*,\qquad Y=\mathcal y f^*,\qquad
 D_1=\begin{pmatrix}I&0\\Y&I\end{pmatrix}
     \begin{pmatrix}I&X\\0&I\end{pmatrix},\qquad
 K=D_1(B\oplus\mathcal H)D_1^{-1}.
 \tag{D5}
$$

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
 \tag{D6}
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

$$
 d=\beta-2x^*Hy=\beta+2a+O(1/R),\quad
 L=(-H^*-\beta I)x,\quad Z=(-H-dI)y .
$$

The estimate for $d$ follows by separating the coordinate at $0$ and applying (D4) to the other coordinates. The matrix kernel $H(i,j)=\sum_{kl}g_k(i)H_{kl}g_l(j)$ is a density relative to the destination mass. The density of $K$ from $(\sigma,i)$ to $(\rho,j)$ is

$$
 \mathbf1_{\sigma=\rho}H(i,j)-\sigma\rho W(i,j),\qquad
 W(i,j)=d+Z(i)+(1-y(i))L(j).
 \tag{D7}
$$

For example, the two upper blocks in (D5) are $B-X\mathcal H Y=-dff^*$ and $X\mathcal H-BX$. The lower blocks are $Y(-dff^*)-\mathcal H Y$ and $\mathcal H+Y(X\mathcal H-BX)$. This gives (D7). We show $W>0$ for all pairs and $H-W>0$ on distinct sites of a single colour.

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
 \tag{D8}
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

$$
 y(0)=\tau_*\sqrt{P'/P}=\sqrt{\tau_*^2-2a/R},\quad
 L(0)=(R-\beta)y(0),\quad Z(0)=(R-d)y(0).
$$

Thus $R(2-y(0))\to C_0+a/2$ and

$$
 \begin{aligned}
 W(0,0)&=2C_0+\beta-a+o(1),\\
 W(0,i)&=2R-C_0+O(1)+(1-y(0))B_i,\\
 W(i,0)&=2R-C_0+O(1)+A_i-u_i L(0).
 \end{aligned}
 \tag{D9}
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

At zero it is $\tau_*z(1,R-d,R-\beta)$. Use $P'/P\le z\le1$. The checked bounds $P'>49/100$ and $\sum_{\rm aux}\mu_i<P'/4$ imply $1\le d_i\le3$. Each component is enclosed by using these bounds and the sum of the absolute contributions of the last term. Round outwards to multiples of $2^{-80}$. Evaluate the two endpoints of each factor in $(1-y(i))L(j)$ in all four combinations. For $i,j\ne0$, $i\ne j$, the explicit same-colour lower bound used for $H(i,j)$ is

$$
 (4/5)(R_i+R_j)-R\mu_0/(PP')-9\sum_{l\ {\rm aux}}\mu_l R_l .
$$

Here the absolute value of each signed row sum of the auxiliary block is at most its speed, as checked directly. For pairs with $0$ use $2R$. Colour symmetry reduces the calculation to one source colour and both destination colours. The resulting strict inequalities cover $138\cdot137=18906$ directed rates. The example verifies signs and grid cancellation. It does not estimate a large-$R$ limit from finitely many values.

## Appendix E. Exact samples of an arbitrary finite equilibrium chain

We extend the state-count conclusion to every nonconstant reading of a finite irreducible equilibrium chain. We also determine when short visits through a third colour attain the larger coefficient in (B9). The extension needs two facts. One can give a generator positive rates between all pairs without spoiling exact samples. One can then specify both ends of a short visit.

### E.1. Statements

**Theorem G (finite equilibrium target).** Let $B$ be any finite irreducible reversible generator with stationary probability $\pi$. Give its states deterministic colours with at least two colours used. Let $v_0$ be the mean observed switch rate and $A_0$ the total mean jump rate. For every fixed $\Delta>0$ and all small $s>0$, there are finite stationary continuous-time machines with all off-diagonal rates positive and entropy production at most $s$, matching **every sampled word** at unit spacing, such that

$$
 m=O((\log(1/s))^2),\qquad
 A\to A_0+\Delta,\qquad v\to v_0+\Delta,\qquad
 D_{\rm path}\to 1-e^{-U\Delta/2}.
 \tag{E1}
$$

The same sequence works for every fixed $U>0$. It even matches the sampled law of the original physical states under a refinement of the colour map, with vanishing conditional entropy of the new state given the original state. Thus (B9) is attained on two colours with exact grid agreement. For any number of colours, keeping any fixed path TV gap in $(0,1)$ requires and suffices to use order $(\log(1/s))^2$ states under exact sampling and $\sigma\le s$, with no prescribed activity cap. Indeed choose $\Delta$ with strict slack for sufficiency and apply Theorem E for necessity. The finite equilibrium target satisfies (1) with the usual stationary inner product.

For the next formulation let the states of $B$ themselves be the $d$ colours. Regard $\pi$ as a row, put $P=\operatorname{diag}\pi$ and $f_{ij}=\pi_i B_{ij}$ for $i\ne j$. Choose

$$
 C=\sum_l a_l w_l w_l^{\mathsf T},\qquad
 a_l>0,\quad w_l\ge0,\quad \mathbf1^{\mathsf T}w_l=1,\quad
 (w_l)_{h_l}=0\text{ for some }h_l,\qquad
 C_{ij}\le f_{ij}\quad(i\ne j).
 \tag{E2}
$$

The sum is finite, possibly empty. Define $a_*=\mathbf1^{\mathsf T}C\mathbf1$, $\Delta(C)=a_*+\operatorname{tr}C$, $G=B-P^{-1}C$. The matrix $G$ is a generator with killing. Its off-diagonals are nonnegative, its row sums nonpositive.

**Theorem H (intermediate colours).** Under the same state and entropy production bounds and exact sampling as in Theorem G, one can obtain

$$
 v-v_0\to\Delta(C),\qquad
 D_{\rm path}\to 1-\pi e^{UG}\mathbf1 .
 \tag{E3}
$$

In particular for the chain jumping uniformly to the other $d-1$ colours at total rate $v_0$, every $\Delta\ge0$ attains (B9). For a general $B$ equation (E3) is an attainable family. Section E.6 below establishes optimality after an independent exponential stopping time.

### E.2. Filling missing edges with bounded rates

We first give an operation on any finite irreducible generator with bidirectional support. Stationarity is assumed, detailed balance is unnecessary. For each small $x>0$, it yields a refinement with positive rates on **all** distinct pairs, bounded size and maximum rate independent of $x$, and unchanged sampled words at all lengths. The added mass, changes of ordinary rates, mean activity and entropy production, and additional conditional entropy can be made $O(x^D)$ for any fixed $D>0$. All positive masses and rates are at least $x^C$ for some fixed $C$. By an ordinary rate we mean the rate between the retained representatives of two original sites. The reference measure for functions is always the current stationary distribution.

Take a centre $h$ with two distinct neighbours $i,j$ which are not neighbours of one another. For current dimension $n$ and site indicators $c_i$, set $\phi=c_i/\pi_i-c_j/\pi_j$. For a large $\ell$ set $z=-\ell\pm2\pi i k$ for $1\le k\le n$, where $i$ in this complex expression is the imaginary unit. With $p(z)=\det(zI-B)$ use the column and row

$$
 X_z=\frac{p(z)^2}{\prod_{\zeta\ne z}(z-\zeta)}(zI-B)^{-1}\phi,
 \qquad Y_z=\phi^*(zI-B)^{-1}.
$$

Take $\ell>2\max_i(-B_{ii})$ to avoid poles. On each real two-plane let $H$ multiply by the corresponding upper-half-plane $z$, let $Y$ return the real and imaginary parts of $Y_z v$, and let $X$ sum $2\operatorname{Re}(X_z u_z)$ for complex inputs $u_z$ on those planes. Then

$$
 XY=0,\qquad X H Y=\phi\phi^*,\qquad X e^{kH}Y=0\quad(k=0,1,\ldots).
 \tag{E4}
$$

Indeed pair conjugate terms and apply Lagrange interpolation to
$\operatorname{adj}(zI-B)\phi\phi^*\operatorname{adj}(zI-B)$
and to $z$ times this polynomial. The coefficients in degree $2n-1$ are respectively zero and $\phi\phi^*$. Also $e^{kH}=e^{-k\ell}I$. The rows and columns satisfy $Y1=X^*1=0$. By cancelling the resolvents, $XH-BX$ has output supported on $i,j$ and $YB-HY$ uses input only there.

Take a direct sum over all missing unordered pairs in the neighbourhood of $h$, of total real dimension $q$. If $q=0$ there is nothing to do. For each coordinate add a pair of sites of mass $\mu/2$ each in the class $h$, leaving mass $\pi_h-q\mu$ at its representative. Use the pair differences with values $\pm1/\sqrt\mu$ for the $q$ coordinates. For the remaining mean-zero functions constant within each pair use D.4's auxiliary basis, with $P'=\pi_h$, each group of mass $\mu$, and no return site. On this latter space act by

$$
 H_m=-(\ell/2)I+\frac{\ell}{8q}(\mathbf1\mathbf1^*-qI).
$$

Extend $X,Y$ by zero on this space, multiply both by $\eta>0$, and let $\mathcal H=H\oplus H_m$. Use the shears (D5) with this $B,\mathcal H,X,Y$. The proof in D.3 applies, since all added coordinates have letter $h$ and (E4) holds. The four blocks are

$$
 B-X\mathcal H Y,\quad X\mathcal H-BX,\quad
 YB-\mathcal H Y-YX\mathcal H Y,\quad
 \mathcal H+Y(X\mathcal H-BX).
 \tag{E5}
$$

The first block subtracts $\eta^2\sum\phi\phi^*$ from $B$, adding exactly $\eta^2$ of flow in each direction on each chosen pair. By the support properties, the two cross blocks touch only old neighbours of $h$ outside its class. Thus no other old missing edge receives a perturbation.

To verify positivity take $\ell\ge10\max_i(-B_{ii})$ and $\ell\ge1000q(1+2\pi n)$. Start with $\eta=0$ and use densities relative to the destination mass. Between the representative and a pair, the mean coordinates add $\ell/(2\pi_h)+O(\mu)$ to $B_{hh}/\pi_h$, by the row and column sums of $H_m$. For the two sites of one pair, the coefficient of $1/\mu$ is $\ell+(H_m)_{ii}\ge3\ell/8$. Between distinct pairs it is at least $\ell/(8q)-2\pi n>0$. The remaining terms are bounded as $\mu\downarrow0$ for the current matrix. Each negative diagonal density is multiplied by its site mass to get an exit rate, so all exits stay bounded. Take $\mu$ small, then take $\eta$ small enough to retain the signs and increase no exit by more than one. The new edges outside $h$ are positive by (E5).

Order the original vertices so each after the first has an earlier neighbour. Process each representative as centre once. The union of processed sites, their copies and their neighbours forms a clique after each step. The next centre belongs to that clique, all its neighbours become mutually adjacent, and its copies share that neighbourhood and are adjacent to each other. At termination all sites are adjacent. Each refinement preserves the sampled words of its predecessor.

Here are details of uniformity in $x$. The number of operations and each intermediate dimension have fixed upper bounds. The centres used for splitting have mass bounded below, since each is an unsplit original vertex. The successive $\ell$ can be chosen independent of $x$ by the exit bound. If old masses and positive rates are at least $x^{C_1}$, resolvents are uniformly bounded in the maximum norm by the series in $B/z$. All coefficients including ratios of site masses are bounded by a fixed power of $1/x$. First take $\mu=x^{C_2}$ with $C_2$ sufficiently large, then $\eta=x^{C_3}$ with $C_3$ sufficiently large. This preserves at least half of every previous positive margin, makes changes of representative rates and flows involving new sites as small a power of $x$ as needed, and retains a power lower bound on new positive rates. The latter follows from the displayed strict bounds within the class, the old rates times the new mass fractions across its boundary, and the explicit new flows $\eta^2$. Flow ratios have logs of size $O(\log(1/x))$. Changed old positive flows can be kept within a factor two, so the change of entropy production is controlled by the flow changes times a fixed power of $1/x$. New flows and new masses cost at most their total times $O(\log(1/x))$ in entropy production and entropy respectively. Taking the powers successively with slack proves the claimed bounds.

### E.3. Inserting one brief visit

Start with a full positive generator $B$, possibly nonreversible. Use one term $a w w^{\mathsf T}$ of (E2) with $w_h=0$. Extend $w$ by zero on all earlier auxiliary and return sites. Assume that each outside flow $\pi_i B_{ij}$ for distinct $i,j\ne h$ exceeds $a w_i w_j$. We split $h$ into a representative $b$, a brief visit site $0$ and auxiliaries. Put

$$
 p=\pi_h,\qquad
 \phi=\sum_j w_j c_j/\pi_j-c_h/p,\qquad N=\|\phi\|^2>1/p .
$$

Use one copy of $H,x,y$ from D.3, including the factor $\sqrt{a/R}$. Set $X=-\phi x^*$ and $Y=y\phi^*$ in (D5). Use D.4 with $P=p$, $\tau_*=1-R^{-1/3}$, $\kappa=1/100$, and $\epsilon>0$ sufficiently small. The lower speed cutoff $S_0$ will be taken large after fixing $\epsilon$, and $R$ large last. By (D3) the sampled laws and stationarity are preserved as before.

Write $b_{ij}=B_{ij}/\pi_j$ for the old density and $q_{uv}$ for the new one. Locally put $L=-H^*x$, $Z=-Hy$, $a_R=-x^*Hy=a+O(1/R)$, $g=\langle\phi,B\phi\rangle$. For distinct outside sites the flow change is exactly $-a_R w_i w_j$ by (E5). For an inside site $u$ and outside $k$, the same block product gives

$$
 \begin{aligned}
 q_{uk}&=(1-y(u))b_{hk}+y(u)\sum_j w_j b_{jk}
       +\frac{w_k}{\pi_k}\big(a_R/p+Z(u)-a_R N y(u)\big),\\
 q_{ku}&=(1-x(u))b_{kh}+x(u)\sum_j w_j b_{kj}
       +\frac{w_k}{\pi_k}\big(a_R/p+L(u)\big).
 \end{aligned}
 \tag{E6}
$$

For two inside sites,

$$
 \begin{aligned}
 q_{uv}={}&H(u,v)+b_{hh}-a_R/p^2
 +y(u)\big(\sum_j w_j b_{jh}-b_{hh}\big)
 +x(v)\big(\sum_j w_j b_{hj}-b_{hh}\big)+g y(u)x(v)\\
 &-Z(u)/p-L(v)/p+y(u)\big(a_R N/p+N L(v)\big).
 \end{aligned}
 \tag{E7}
$$

The direction of the two sums in each formula matters when $B$ is not reversible.

**Signs.** For $l\ne0$ write $u_l,v_l,A_l,D_l$ for the coordinates of $y,x,Z,L$ divided by $\sqrt{\mu_l}$ at an auxiliary site and set these four numbers to zero at $b$. In a block $u_l=v_l=\kappa$ and $(4/5)\kappa R_l\le A_l,D_l\le\kappa R_l$. At the terminal site the four numbers are $\epsilon/S,-\epsilon/S,\epsilon,-\epsilon$. The common terms of the basis in D.4, bounded by (D4), give uniformly

$$
 \begin{aligned}
 y(l)&=u_l+O(1/R),& x(l)&=v_l+O(1/R),\\
 Z(l)&=-a/p+A_l+O(R^{-1/3}),&
 L(l)&=-a/p+D_l+O(R^{-1/3}).
 \end{aligned}
 \tag{E8}
$$

Indeed the coordinate at zero contributes $-a/(\tau_*\sqrt{p(p-\mu_0)})$ to the second line. All auxiliary common terms are bounded by a constant times $\sum_{\rm aux}\mu_l(1+R_l)=O(1/R)$. At zero $x(0)=y(0)=t=\tau_*\sqrt{(p-\mu_0)/p}$ and $Z(0)=L(0)=Rt$.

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

**Uniform choices for repetition.** Put $z\downarrow0$. Suppose the current size, rates, reciprocal positive rates and reciprocal masses are bounded by $z^{-C}$, as are $a,1/a$, the reciprocals of positive $w_i$ and the reciprocals of the flow margins. In this application $w$ is fixed. One may achieve errors below any fixed $z^D$ in the preceding estimates, using relative-to-$R$ error for the return rates. To see this, choose $\epsilon=z^{C_1}$ for the terminal perturbations, then $S_0=z^{-C_2}$ to dominate the bounded terms in the signs. Finally take $R=z^{-C_3}$ with the exponents successively large enough. The constants multiplying $R^{-1}$ or $R^{-1/3}$ in (E8) are bounded by fixed powers of the earlier scales, independently of $C_3$. In particular the block sums in (D4) have uniform upper bounds for increasing $S_0$, and the terminal term in $\sum_{\rm aux}\mu_l(1+R_l)$ is at most $C a(1+S_0)^3/(R\epsilon^2)$. Terms with a speed factor in the sign estimates are compared with that speed. At $0$ the bounded remainders are covered by the $R^{2/3}$ margin. Thus all selected margins can be retained with fixed slack. The new masses and positive rates again have power lower bounds by (D2), the site masses and the sign estimates. Their upper bounds are powers as well, and there are only $O((\log(1/z))^2)$ new sites. This argument permits any fixed number of successive operations. On old edges with no prescribed subtraction one can also make the total entropy production change smaller than $z^D$, by the same derivative bound on positive flows as in E.2.

### E.4. Combining the visits

For Theorem H first apply E.2 with $x=s$ and changes $O(s^4)$. On the retained original sites implement each term in (E2) using amplitude $(1-s)a_l$, with $z=s$ in E.3. The receiver is the current representative of $h_l$. On every original edge of positive flow the remaining ordinary flow after the prescribed subtractions is at least $s f_{ij}$ before errors. Both directions therefore retain at least $s f_{ij}/2$ after errors of total size $O(s^4)$. If originally $f_{ij}=0$, every product $(w_l)_i(w_l)_j$ vanishes and there is no subtraction. All extra sites from earlier operations have weight zero in every later $w_l$. For the positive margins on those edges use the power bounds from E.2 and E.3. At every stage take the new errors sufficiently small to maintain those bounds.

The subtractions are symmetric. On each originally positive ordinary edge the flow difference of the two orientations is $O(s^4)$ throughout, so its entropy production is $o(s)$ by the margin just proved. The remaining changes and costs may each be kept $O(s^2)$ by E.2 and E.3, including the costs of the large return flows. There are a fixed number of splittings. Thus total entropy production is at most $s$ for small enough $s$, with the stated order of state count and vanishing extra conditional entropy. For $C=0$ one can simply use the original generator, or use E.2 if strictly positive rates are desired.

The total direct flow removed between distinct ordinary sites tends to $a_*-\operatorname{tr} C$. The visits contribute $2a_*+o(1)$ switches per time, since $h_l$ differs from every site in the support of $w_l$. Other auxiliary flow is $o(1)$. This proves the first limit in (E3).

Before any brief visit, the remaining ordinary rates tend to $B_{ij}-C_{ij}/\pi_i$ for $i\ne j$. The visit rate at $i$ tends to $\sum_j C_{ij}/\pi_i$. This yields the killed generator $G$, including diagonal $B_{ii}-C_{ii}/\pi_i$. On any fixed interval the submeasure of ordinary paths with no visit converges in TV to that killed path measure. This follows by coupling the finitely many convergent rates including killing. The chance of starting on other sites or of using an unintended auxiliary edge is $o(1)$ by stationarity. The limiting killed law is dominated by the target path law, since both the off-diagonal factors and the holding exponentials are bounded by the corresponding target factors. This gives common mass at least $\pi e^{UG}\mathbf1-o(1)$.

Conversely, except with probability $o(1)$ a first brief visit produces two switches a vanishing time apart within the interval. Take separation at most the inverse square root of the smallest first speed among the finitely many insertions. The probability of a first visit within this distance of the end tends to zero by its bounded initiation rate on the ordinary sites. Later refinements preserve earlier visit rates up to vanishing error, and the return destination lies in the prescribed support with probability tending to one. A fixed finite target has vanishing probability of such a close pair. This proves (E3).

For Theorem G take one term per physical site $i$, with $w=c_i$, weight $\pi_i\Delta/2$ and receiver of a **different observed colour**. These are pure returns. There is no subtraction from an ordinary off-diagonal. The total added activity and observed switch rate both tend to $\Delta$, irrespective of which ordinary jumps are visible. The killed law on physical paths is now $e^{-U\Delta/2}$ times the target, so the same domination and close-pair argument works after applying the colour map. The sampled identities before applying that map were retained throughout. This proves (E1). $\square$

### E.5. The switch budget when all other colours are equally likely

For $d\ge3$ take $\pi_i=1/d$ and $B_{ij}=v_0/(d-1)$ for $j\ne i$. At each $h$ use the uniform $w$ on all colours except $h$ with weight $a_1/d$. Add a pure return of weight $a_2/d$ at each starting colour. Omit zero weights. Set

$$
 a_1=\min\{(d-1)\Delta/d,\ v_0(d-1)/(d-2)\},\qquad
 a_2=\frac{\Delta-a_1 d/(d-1)}{2}.
 \tag{E9}
$$

The first collection contributes $a_1 d/(d-1)$ extra switches and uses $a_1(d-2)/(d-1)$ of total direct flow, equally on all distinct ordered pairs. The second adds $2a_2$ switches, using no direct flow. Thus (E2) holds, $\Delta(C)=\Delta$, and

$$
 G\mathbf1=-(a_1+a_2)\mathbf1,\qquad
 a_1+a_2=\min\{(d-1)\Delta/d,(v_0+\Delta)/2\}.
$$

This gives equality in (B9) even under exact sampling, for every $U$. At $\Delta=dv_0/(d-2)$ the direct transitions are exhausted in the limit. Beyond that point the extra allowance buys pure returns. For two colours only pure returns are possible in (E2), and Theorem G already gives equality. $\square$

### E.6. An independently stopped record

For a general chain on its colours in Theorem H, let the observer also record an independent exponential stopping time of rate $\lambda>0$, and the full path up to it. Use sequences of finite continuous-time machines with vanishing entropy production and vanishing TV error for three consecutive unit-spaced readings, and $\limsup v\le v_0+\Delta$. Three readings are sufficient for Section 2 because the target states are the colours. Write $\mathcal C_\Delta$ for (E2) subject to $\Delta(C)\le\Delta$.

**Theorem I (optimal stopped discrepancy).** The largest possible upper limit of stopped-record TV is

$$
 1-\min_{C\in\mathcal C_\Delta}
        \lambda\,\pi(\lambda I-B+P^{-1}C)^{-1}\mathbf1 .
 \tag{E10}
$$

It is the same under exact agreement of sampled words of every length. This is a finite-dimensional convex minimization. Indeed any conic combination in (E2) reduces to at most $d(d+1)/2$ terms by linear dependence and elimination of coefficients up to the first zero. The total coefficient is at most $\Delta$, and the possible $w$ form a compact set. Thus the feasible set is compact. The inverse quadratic form is convex by the variational identity used below. We retain the actual cone in (E2), including the zero-coordinate condition.

*Proof.* Stopped-record TV is $\int_0^\infty \lambda e^{-\lambda t}D_{\rm path}(t)\,dt$ since the duration is observed and has a common density, and the conditional path laws have the joint densities of switches including no-switch atoms. Passing to equilibrium companions changes this integral by $o(1)$ by bounded convergence, preserving $v$. Write $Q_n,\mu_n$ for these companions and $P_n$ for their diagonal matrices of colour probabilities.

Fix $0<h<1/\lambda$. Superpose the stopping clock with an independent Poisson clock of rate $1/h-\lambda$. The pieces have independent exponential lengths of mean $h$, with independent geometric count on the positive integers of parameter $\alpha=\lambda h$. Let $T_h=(I-hQ_n)^{-1}$ be the full transition over a piece and $K_h$ the transition keeping at most one switch in that piece. These are self-adjoint contractions by reversibility, positivity of the entries and row sums at most one. The probability of at most one switch in every piece equals

$$
 S_{n,h}=\langle1,\alpha K_h(I-(1-\alpha)K_h)^{-1}1\rangle_{\mu_n}.
$$

For each fixed duration the argument of (B10) gives common mass at least the candidate mass in $G_\rho$ up to a term tending to zero. Integrate the positive part of this deficiency by bounded convergence. On the event used for $S_{n,h}$ a close pair requires a switch within $\rho$ of a piece boundary. Endpoints can be included at the same cost. By stationarity, independence of the clocks and the finite expected number of pieces this costs $O_h(v\rho)$. Letting $\rho\downarrow0$, the upper limit of stopped TV is at most $1-\liminf_n S_{n,h}$.

Use the superscript $c$ for orthogonal compression to functions of the colour, with inner product given by $P_n$. These masses tend to $P$ and are positive for large $n$. For positive definite $M$,

$$
 \langle f,M^{-1}f\rangle
 =\sup_g\{2\langle f,g\rangle-\langle g,Mg\rangle\}.
$$

Restrict $g$ to functions of the colour and use the identity for $K_h(I-(1-\alpha)K_h)^{-1}$ obtained by subtracting $I$ from the inverse. This gives

$$
 S_{n,h}\ \ge\ \frac{\alpha}{1-\alpha}
 \big(\langle1,(I-(1-\alpha)K_h^c)^{-1}1\rangle_{P_n}-1\big).
 \tag{E11}
$$

For fixed $h$, $T_h^c\to(I-hB)^{-1}$ by the off-grid result and integration. Write
$P_n(T_h^c-K_h^c)/h=C_2+C_3$,
where $C_2$ counts joint endpoint probabilities divided by $h$ for exactly two switches and $C_3$ for at least three. Each is symmetric and entrywise nonnegative. Put

$$
 C'=C_2+\operatorname{diag}(C_3\mathbf1).
$$

The difference $C'-(C_2+C_3)$ is a graph Laplacian, hence positive semidefinite. Replacing $K_h^c$ in (E11) by $T_h^c-hP_n^{-1}C'$ decreases the right side by the inverse variational formula. This argument uses the order of inverses and makes no assumption about operator monotonicity of exponentials.

The matrix $C_2$ lies in the cone in (E2). In the Gram representation in B.10 for middle colour $j$ use

$$
 (h^{-1}I-L_j)^{-1}
 =\int_0^\infty e^{-t/h} e^{t L_j/2} e^{t L_j/2}\,dt .
$$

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

Return to Section 10 and the $p=2$ readings. These are 52 or 104 letters, or 72 with no fixed centre. Write $K$ for the candidate transition, $k$ for the number of steps between readings, $t$ for the observation gap, and $h=t/k$ for the step duration. We require every word of the projected $K^k$ chain to match the target at spacing $t$. The hidden one-step flow relative entropy is at most $hs$. We retain the same $K$ and the same deterministic labels at every step. Fix $0<t\le T_0$ with $h+\sqrt s\to0$. Put

$$
 \eta=\sqrt s,\qquad
 N_0=\mathcal A_\alpha(h^2+\eta),\qquad
 N_1=\mathcal A_\alpha(h^2+\sqrt{ht\eta}+\eta).
 \tag{F1}
$$

**Proposition J (general lower bounds).** Every finite or countable candidate satisfies

$$
 \pi(S^c)\ge B_c/12-C(N_1^{-1/2}+|S|/N_1),\qquad
 H(\pi)\ge (B_c/12)\log N_1-C .
 \tag{F2}
$$

Thus a finite candidate has at least $cN_1$ states. By using the one-step constructions of Section 10 at spacing $h$ and discarding intermediate readings, there is a candidate with $O(N_0)$ states and entropy at most $(B_c/12)\log N_0+C$. In particular these orders match for $\eta=O(h^3/t)$ or $ht=O(\eta)$. If $k$ stays bounded they match throughout. We first give two cases in which spectral information removes the middle term without any restriction on $k$.

### F.1. Exact recovery from the sampled transition

If $K$ is finite and normal in the stationary inner product, $K^\dagger K=KK^\dagger$, there is a reversible transition at spacing $2h$ on the very same states and weights giving the exact target words at that spacing. This yields the stronger lower bounds (F2) with $\mathcal A_\alpha(h^2)$, irrespective of the dissipation allowed. They match the reversible construction at spacing $h$.

To see this, put $L=K^k$. Replacing each transition in a sampled word by any real polynomial in $L$ preserves equality if one uses the corresponding polynomial in $B(t)$ on the target. Expand into monomials and sum out unspecified positions. A power zero simply multiplies simultaneous letter projections. In particular the minimal polynomial of $L$ annihilates $B(t)$, by inserting it between arbitrary words and using the two spanning word spaces on the target. Thus all eigenvalues of $B(t)$ occur in $L$. Interpolate a real polynomial with values $|z|^{2/k}$ at the distinct eigenvalues $z$ of $L$, possible by conjugate symmetry. Normality gives $K^\dagger K$ upon application to $L$ and $B(2h)$ upon application to $B(t)$. The former transition is nonnegative, stochastic and self-adjoint. Theorem 6 applies. In particular the minimum order among finite normal transitions is $\mathcal A_\alpha(h^2)$.

For a finite transition $K$, normality can be relaxed if we retain a dependence on the dissipation budget. Suppose a fixed positive integer $l$ has the following property. Nonzero eigenvalues of $K$ with the same $k$th power have the same $l$th power, and all Jordan blocks at zero have size at most $l$. Then (F2) holds with $N_0$. Indeed $K^{2l}$ is a real polynomial in $L$. The same polynomial argument with the two spanning spaces places the spectrum of $B(t)$ in that of $L$ independently of normality. At $z=\lambda^k\ne0$ interpolate the germ
$\lambda^{2l}(1+(w-z)/z)^{2l/k}$
through one less than the largest Jordan order involved. All branches give the same germ by assumption, the data respect conjugation, and at zero impose divisibility by $w^l$. The interpolation exists by relatively prime powers of distinct linear factors. On a positive sampled eigenvalue the corresponding $\lambda^l$ is real by comparison with the conjugate root, so the value is $|\lambda|^{2l}$. The target transition is therefore $B(2lh)$. The entropy production bound for this new transition follows by retaining the endpoints of a stationary $2l$-step path. Apply Theorem 6 and absorb fixed factors in (13).

At sufficiently small $t$ the latter lower orders are attained within that restricted class. The reversible construction (32) is positive definite on its invariant subspace and the orthogonal complement, so positive eigenvalues have no distinct coincident $k$th powers. In the driven regime the Section 8 generators have uniformly bounded exits, hence uniformly bounded imaginary parts of eigenvalues by the row disk bound. Exponentiation at small enough $t$ identifies no distinct generator eigenvalues. Sampling those generators at $h$ therefore satisfies the condition with $l=1$.

### F.2. Interpolation with a letter projection

We need a uniform estimate for the case of arbitrary internal steps. Let $W$ be a self-adjoint substochastic operator with nonnegative entries and spectrum in $[0,1]$ on our probability space. Let $E$ multiply by a letter indicator. Assume $\|[W^j,E]\|_{4\to2}\le K_0$ for $0\le j\le k$, with $[A,E]=AE-EA$. For $0\le j\le k$ write

$$
 g_j(x)=\frac{1-x^j}{1-x^k},\qquad g_j(1)=j/k.
$$

Then uniformly in $j,k$,

$$
 \|g_j(W)\|_{4\to4}\le C,\qquad
 \|[g_j(W),E]\|_{4\to2}\le C K_0 .
 \tag{F3}
$$

We give details since a bound only in $L^2$ would lose the short-time factor. Put $D=W^k$, $X=W^j$, $q=j/k$ and let $p_q$ be the degree-six Taylor polynomial of $x^q$ at one. The remainder $X-p_q(D)$ has an absolutely summable expansion in products of at least seven and at most a fixed number of factors $I-W^b$, $0\le b\le k$, with the total absolute coefficient sum uniformly bounded.

For the expansion use $L(x)=-\sum_{a=1}^6(1-x)^a/a$. For $j<k$ write $2j=ek+j'$ with $e=0,1$ and $0\le j'<k$, and set $X'=W^{j'}$. Then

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
$\|D^r V_a\|_{2\to2}\le C_a(1+r)^{-a}$.
The infinity norm is at most $2^a$, so interpolation gives $\|D^r V_a\|_{4\to4}\le C_a(1+r)^{-a/2}$. This proves convergence and the first bound in (F3). In a commutator with either exterior power of $D$, telescope at cost at most $r K_0$ and use the other power with all the differences. In a commutator with one difference, use the remaining differences with the powers on the left in $L^2$ and on the right in $L^4$. The $r$th bound in $L^4\to L^2$ is thus at most $C K_0(r(1+r)^{-7/2}+(1+r)^{-3})$, summable. The polynomial term satisfies the estimate by telescoping. This proves (F3), with the dual commutator estimate $L^2\to L^{4/3}$ as well.

### F.3. A long average and a short average

We prove (F2). If $\eta\ge h$, the proof of Sections 6–7 at the internal step, on a bounded positive observation spacing as in Section 10.1, gives lower bounds at scale $h+\eta=O(\eta)$. This works with 52 letters using their own site projections, and with the other two readings by retaining two colours. If $t^2\le\eta$, use Theorem 6 on $K^k$ by data processing, at scale $t^2+\eta=O(\eta)$. It remains to treat $\eta\le\min(h,t^2)$.

Use the full given alphabet. Put $G_{xy}=\sqrt{K_{xy}K^\dagger_{xy}}$, $W=G^2$, $S=(W-I)/(2h)$, $B=B(2h)=e^{2hQ}$ in this subsection, and $Q_h=(B-I)/(2h)$. Choose $n=k\lceil1/(2t)\rceil$, $b=2nh\in[1,1+2T_0]$. Define $J$ by (15) on the grid of gap $b$, with $W^n$ as transition and $\xi=0$. The choices are uniformly bounded as in Section 10.1. Powers of $W$ have spectrum in $[0,1]$, and

$$
 \|W^j J-JB^j\|_2\le C\eta\qquad(0\le j\le n)
 \tag{F4}
$$

by applying (15) in each eigenvector of $Q$. For $\beta=e^{2h\lambda}$, $|x^j-\beta^j|\le C|x^n-\beta^n|$ on $[0,1]$. Use the bounded derivative of $y^{j/n}$ above $\beta^n/2$ and boundedness of the values below it. For $l=n,k$ put

$$
 X_l=\frac1l\sum_{j=0}^{l-1}W^j J B^{-j},\qquad
 S X_l-X_l Q_h=(W^l J-JB^l)B^{1-l}/(2hl).
 \tag{F5}
$$

The identity telescopes. Both $X_l$ are bounded into $L^\infty$, both differ from $J$ by $O_2(\eta)$, and $SX_n$ is bounded into $L^\infty$ with $SX_n-JQ_h=O_2(\eta)$. For $X_k$ the corresponding estimates at this stage have the extra factor $1/t$.

For maps between the two spaces write $\operatorname{diag}$ for the part respecting letters and $\operatorname{off}$ for the rest. Write $E_i$ also for the candidate letter projections when acting on the candidate space, and $c_i=E_i e$ in the target. Set $R=W^k J-JB^k$. We have

$$
 R=O_2(\eta),\qquad \operatorname{off} R=O_2(t\eta),\qquad
 R c_i=O_2(t\eta)+O_1(t\eta^2).
 \tag{F6}
$$

The second assertion follows by (30) at gap $2t$. Its proof uses only self-adjointness of the geometric kernel, the eventwise domination by target masses, and the total mass deficit on any number of gaps. All hold for $G^{2k}$ by taking geometric means on full internal paths. The basis at spacing $b$ uses integer multiples of this gap. The target different-letter operator divided by $2t$ stays bounded for $t\le T_0$. For the third assertion use $\sum_i Rc_i=W^k1-1$ to recover the same-letter component. The deficit has mean absolute size at most $t\eta^2$ and magnitude at most one.

We may take $K_0=Ct$ in (F3). In fact put $U_j=\operatorname{off} W^j$, $f_j=U_j1$. By (F4) and the fixed target's bounded rates, $0\le f_j\le Ct+e_j$ for $j\le k$ with $\|e_j\|_2\le C\eta$ and $e_j\ge0$. The self-adjoint operator $U_j$ is a contraction. Thus
$\|U_j f_j\|_2\le Ct\|f_j\|_2+\|e_j\|_2\le C(t^2+\eta)\le C't^2$.
Weighted Cauchy–Schwarz gives $\|U_j f\|_2^2\le\langle U_j f_j,|f|^2\rangle$, and $|[W^j,E_i]f|\le U_j|f|$.

We claim the two improvements

$$
 \operatorname{off}(X_k-J)=O_1(t\eta),\qquad
 (X_k-J)c_i=O_1(t\eta).
 \tag{F7}
$$

On a target eigenvector with eigenvalue $\beta$ of $B$, the map $W^jJ-J B^j$ equals $R$ followed by the multiplier $(x^j-\beta^j)/(x^k-\beta^k)$ on $W$, extended continuously. It differs from $g_j(x)$ by $O(t)$ uniformly. Indeed it is the divided difference of $y^{j/k}$ between $x^k$ and $\beta^k$ in place of $x^k$ and one. For small $t$, use uniform second derivative bounds on $[1/2,1]$ if $x^k\ge1/2$, and denominators separated from zero otherwise. For $t$ bounded below the original comparison (F4) and the same divided difference bound with cutoff $\beta^k/2$ suffice. Since $B^{-j}=I+O(t)$,

$$
 W^jJ B^{-j}-J=g_j(W) R+O_2(t\eta).
$$

Commuting letter projections past $g_j(W)$ costs $O_{4/3}(t\eta)$ by (F3) and (F6), and $g_j(W)$ has uniformly bounded $L^2$ norm. This proves the first bound of (F7). For the second, the deficit in (F6) has $L^{4/3}$ norm at most $(t\eta^2)^{3/4}\le C t\eta$, and (F3) gives boundedness of $g_j(W)$ there by duality. Average the resulting estimates.

### F.4. The rate estimate

From (F5) at $l=k$ and $B^{1-k}=I+O(t)$,

$$
 \begin{aligned}
 S X_k-JQ_h&=O_2(\eta/t),\\
 \operatorname{off}(SX_k-JQ_h)&=O_2(\eta),\\
 (S X_k-JQ_h)c_i&=O_2(\eta)+O_1(\eta^2),\qquad
 \|S X_k\|_\infty\le C/t.
 \end{aligned}
$$

The cross-letter estimate uses (F6) on $R$ and the full $L^2$ estimate on $R(B^{1-k}-I)$. In Section 6.2's minimization take $v=(X_k c_i)_i$. Here $\mathbb E|v-c|\le Ct\eta$ by (F7), and for large enough fixed $C_0$,
$\mathbb E(|Sv|-C_0)_+\le C\eta^2$.
This follows by bounding the excess from an $O_2(\eta)$ term above a fixed threshold by its second moment times a constant, and using $L^1$ for the remaining error. In the supporting plane inequality the extra cost is at most $\|u-v\|_\infty C\eta^2\le C't\eta$. Thus we obtain exactly as there

$$
 0\le D\le C,\quad \mathbb E D\le Ct\eta,\qquad
 A'=S(I-DS)^{-1}=L+F
$$

with $F$ the uniformly bounded different-letter part. Use **this same $D$** for both averages.

Set $X'_l=(I-DS)X_l$, $L_h=\operatorname{diag} Q_h$, $F_h=\operatorname{off} Q_h$. For $l=k$, $X'_k-J=O_1(\eta)$ by the $C/t$ bound. For $V=\operatorname{off} X'_k$ we have $V=O_1(t\eta)$ since the off part of $S X_k$ is bounded plus $O_2(\eta)$ and $\|D\|_2\le C\sqrt{t\eta}$. Take the off part of $A'X'_k=SX_k$ and use the bound on $F$ to get
$FJ=JF_h-LV+O_1(\eta)$.
For the diagonal blocks take $Y=\operatorname{diag} X'_n$ from the long average. It satisfies $Y-J=O_1(\eta)$ and $LY-JL_h=O_1(\eta)$ by the diagonal part of the analogous identity.

With $a\ge1$, let $R_a=a(aI-L)^{-1}$, $R_a^0=a(aI-L_h)^{-1}$, now normalized to be contractions. The long-average equation gives $R_aJ=JR_a^0+O_1(\eta)$ uniformly in $a$ by applying $R_a/a$ to $aY-LY$. Apply $R_a$ to the short-average equation using $R_a L=a(R_a-I)$. It follows that

$$
 R_a F R_a J=J R_a^0 F_h R_a^0+O_1(\eta+a t\eta).
 \tag{F8}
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
 \tag{G1}
$$

If $\|n\alpha\|_{\mathbb Z}\ge c n^{-w}$ for some finite $w$ and every integer $n\ge1$, the order is $N_1$. In particular for $\alpha=\sqrt2-1,\ t=1,\ h=1/k,\ s=h^4$,

$$
 m_{\min}\asymp h^{-1/2},\qquad
 \inf H(\pi)=\tfrac1{48}\log(1/h)+O(1).
 \tag{G2}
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
 \tag{G3}
$$

the quotient proof in D.3 gives all sampled words. Now $K1=K^*1=1$ and the one-step blocks are (E5), with $H$ for $\mathcal H$. We need only check entrywise signs, entropy production and the size and weights.

### G.2. Replacing a fast sampled power

Fix $0<\beta<1$. For any sufficiently small prescribed $\rho>0$, and a sufficiently large fixed lower rate $R_0\le r$, there exist bounded-dimensional real matrices $Z_p$, unit vectors $A_p,D_p$, real nonzero coefficients $b_p$ and rates $L_p\in[R_0,r]$ such that

$$
 z^{jk}=\sum_p b_p A_p^* Z_p^{jk} D_p\quad(j=0,1,\ldots),\qquad
 \|Z_p-(1-hL_p)I\|\le\rho hL_p,\qquad
 |b_p|\le C(1+L_p)^{-12}.
 \tag{G4}
$$

There are $O(1+r^\beta)$ terms and boundedly many per unit rate interval. The dimension bound can be fixed before $\rho$ is chosen.

Start with a scalar term at $R_0$ and telescope from $L$ to $L'=\min(r,L+L^{1-\beta})$. The step count follows from the increments of $L^\beta$. For even $D$ with $\beta D\ge12$ take a complex upper bidiagonal matrix with diagonal

$$
 w_0=1-hL',\qquad
 w_1,\ldots,w_D=(1-hL)\exp(\pm 2\pi i b/k),\quad 1\le b\le D/2
$$

and superdiagonal $\gamma hL$. The nodes are distinct for large $k$. The top-right entry of $f(Z)$ for a polynomial $f$ is $(\gamma hL)^D$ times the leading coefficient of its degree-at-most-$D$ interpolant at these nodes. This follows by reducing modulo the characteristic polynomial and counting the $D$ superdiagonal steps. If $f(w)=w^{jk}$ all nodes except $w_0$ give the same value. Multiplying the entry by
$\prod_{b=1}^D(w_0-w_b)/(\gamma hL)^D$
gives the desired difference between the two rates. The multiplier is real and bounded by $C L^{-\beta D}$ since $1/k=h/t$. Use real and imaginary parts as real coordinates and select the real endpoints. Choose $\gamma$ small, then $R_0$ large, for the norm bound. The starting scalar has coefficient one, absorbed by the fixed constant in (G4).

For an orthogonal projection $P_1$ commuting with $T$, put $P_0=I-P_1$ and $H(z)=T(P_0+zP_1)$. Then $H(Z)=(TP_0)\otimes I+(TP_1)\otimes Z$. In a word in $H(Z)^k$ and letter projections acting on the first factor, the second-factor dependence is a polynomial in $Z^k$ with exactly the coefficients obtained in the scalar case. In particular (G4) replaces **every** such word in matrix elements, using $A_p,D_p$ at its ends. No commutation of letter projections with $P_1$ is needed.

We also need to decrease one diagonal by order $h$ without changing sampled matrix elements on the original coordinates. On a plane use $F=(1-L_g h)\operatorname{Rot}(2\pi/k)$, with a large fixed $L_g$. Apply the shears of G.1 to $1\oplus F$ with $Y=\kappa(1,0)^{\mathsf T}$, $X=\kappa(0,1)$ and small $\kappa>0$. Call this three-dimensional matrix $G$. Its first diagonal is $1-\kappa^2(1-L_gh)\sin(2\pi/k)=1-b_gh$ with $0<c_g\le b_g\le C_g$ for small $h$. Its links between the first and last two coordinates are $O(\kappa(L_g+1/t_0)h)$. Its last block differs from $(1-L_g h)I$ by $O((1/t_0+\kappa^2(L_g+1/t_0))h)$. These follow from (E5). Since $F^k$ is scalar, $G^k$ preserves the line of $Y$ in the plane and sends the first unit vector $e_0$ to itself plus a vector on that line. Thus in a tensor product with $G$ the two extra coordinates for each original coordinate may be assigned together to another letter. All sampled words between first coordinates remain unchanged. This uses the invariant line and the quotient, also when the assigned letter depends on the original coordinate.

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
 \tag{G5}
$$

Indeed the leaf value of $Qd_i$ is $\sqrt8\,g\cdot d/4$ on local leaves. Averaging $(g\cdot d)^2$ over the six permutations gives seven. Summing over signs removes the phase term and the permutation covariance is scalar on the plane of type contrasts. Thus the planes in (G5) are invariant, mutually orthogonal and orthogonal to the invariant space of functions constant on each centre and each set of its twelve leaves. In the two-dimensional matrix of $B$ on any such plane write $B_{df}=qh+O(h^2)$ and $B_{ff}=1-h+O(h^2)$.

Let $A$ be square adjacency, $M$ the permutation interchanging $0,3$ and $1,2$. It is symmetric and commutes with $A$. Choose a small fixed $\chi>0$ and $0<\psi<\pi/4$ with $r\sin\psi\cos\psi=\chi$. On the ordered lists of $U,w$ coordinates set

$$
 P_1=\begin{pmatrix}
 \cos^2\psi I&\sin\psi\cos\psi M\\
 \sin\psi\cos\psi M&\sin^2\psi I
 \end{pmatrix},\qquad
 T_0=\exp(h(-3I+A/3)),\qquad
 T=T_0/(1-rh\sin^2\psi).
$$

Here $T_0$ in a matrix expression denotes this square matrix. The projection $P_1$ commutes with $\operatorname{diag}(T,T)$. Use the matrix $H(z)$ in G.2 with that doubled $T$. Its blocks are

$$
 H_{ww}=T_0,\qquad H_{Uw}=H_{wU}=-\chi h TM,\qquad
 H_{UU}=(1-rh\cos^2\psi)T .
 \tag{G6}
$$

With $b$ the common diagonal of $H_{UU}$, put $bI$ on $u^-$ and put the restriction of the ordinary interpolated polygon exponential from Section 10.2 on the harmonics orthogonal to constants and first harmonics. That final space can be empty. These exhaust the ordinary complement. We have $B_{ff}-b\asymp rh$ since $r$ is large and $rh$ small. Define the ordinary parts of the shears by

$$
 Y_0=v\sum_i U_i f_i^*,\qquad X_0=-Y_0^*,\qquad
 v=-\frac{B_{df}\tan a}{B_{ff}-b},\qquad |v|\asymp a/r=\epsilon\eta .
 \tag{G7}
$$

In particular $B_{df}\sin a+(B_{ff}-b)v\cos a=0$ exactly.

**Copies of the signed system.** For each term of (G4) use $H_p=H(Z_p)\otimes G$. For an original coordinate at centre $i$ keep its first component there and assign the other two components together to $M(i)$. Each real coordinate of this tensor system is a unit sign on an equiprobable pair of states of conditional group mass

$$
 \mu_p=C_* v^2 |b_p| L_p^2 .
$$

Write $\widehat U_i$ for the formal $U_i$ coordinate inside that tensor. Put

$$
 \begin{aligned}
 Y_p&=v\sqrt{|b_p|}\sum_i(\widehat U_i\otimes D_p\otimes e_0)f_i^*,\\
 X_p&=v\operatorname{sign}(b_p)\sqrt{|b_p|}
            \sum_i f_i(\widehat U_i\otimes A_p\otimes e_0)^* .
 \end{aligned}
$$

By (G4) and the invariant-line operation, their contributions to (G3) cancel $X_0 w Y_0$ for every word. The signed part of $X H Y$ has form $\sum D_{ij}f_i f_j^*$, with

$$
 D_{ij}=D_{ji},\qquad |D_{ij}|\le C v^2 rh\,h^{d(i,j)},
 \tag{G8}
$$

where $d(i,j)$ is square distance. Indeed each $UU$ block uses $T_{ij}$ times identical coefficients for all centre pairs and $T_{ij}=O(h^{d(i,j)})$. In those coefficients the identity portions cancel by (G4) at $j=0$. The remaining factors are $O(rh)$ in the ordinary block and $O(hL_p+h)$ in the copies, summable with weights $|b_p|$.

Add one further group per $p$ at each centre, also of mass $\mu_p$, with a bounded number of equally likely points specified in G.5. The number of groups per $p$ is bounded independently of the chosen $\rho$ in (G4). With $\mu_a=\mu_p$ for a group $a$ at level $p$, we have at each centre

$$
 \sigma=\sum_a\mu_a,\qquad
 \sum_a\mu_a(1+L_p)^j\le C v^2\quad(0\le j\le6).
 \tag{G9}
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

At distance $j=1,2$ take $h^j(b_j I+c_4\mathbf1\mathbf1^*)$ with $b_1=1/2,b_2=1/4$ in this formula only, matching corresponding coordinates. Choose $c_2$ below one quarter of the diagonal lower constant. For the maximum group count $q$ per centre at one level, take $q c_3<c_2/4$, $q c_4<1/20$ and $\delta$ sufficiently below $c_3,c_4$.

Subtract $e^{-3h}I$ on the **whole centre** when considering off-diagonal entries there. If $w_b$ is the row sum of $W$ at group $b$, then $-w_b\ge3 c_2\lambda_b/4$. For two auxiliary groups $b,c$ the conditional density contributed by the remaining group means divided by $h$ equals

$$
 \mathbf1_{\text{same level}}W_{bc}/\mu_b
 -\frac{w_b+w_c}{1+\sqrt{\mu_0}}
 +\frac{\sum_a\mu_a w_a}{(1+\sqrt{\mu_0})^2}.
 \tag{G10}
$$

The last sum includes all levels. This is the direct expansion of $g_a$ on both sides using equal mass within a level. For an ordinary and an auxiliary endpoint it is $-w_b/\sqrt{\mu_0}+O(v^2)$, and for two ordinary endpoints $O(v^2)$ by (G9). Thus there is a positive contribution of order at least $h\lambda_b$ between group $b$ and an ordinary point, at least $h(\lambda_b+\lambda_c)$ between different auxiliary groups, and in addition a positive multiple of $h\min(\lambda_b,\lambda_c)/\mu_b$ for distinct groups at one level. In the last case the sign entries consume only a small fraction of that last bound. For opposite sites of one pair the sign diagonal deficit contributes $h d_a/\mu_a$ against the cost $h c_2\lambda_a/\mu_a$. True self-transitions remain positive, with loss $O(hL)$ from one. The letter-constant block differs on the same centre from $e^{-3h}$ by $O(h^2)$, absorbed by the displayed bounds for pairs involving auxiliary sites.

At distance $j=1,2$ the constant-to-constant component gives density $h^j(1+O(h))$, from the two shortest routes for distance two and one edge for distance one. The analogue of (G10) subtracts at most $(b_j+q c_4)/\sqrt{\mu_0}+O(v^2)$ times $h^j$ with an ordinary endpoint and $2(b_j+q c_4)/(1+\sqrt{\mu_0})+O(v^2)$ times $h^j$ with both endpoints auxiliary. Nonconstant ordinary components vanish at auxiliary endpoints. Thus for pairs touching auxiliaries a fixed multiple of $h^j$ remains. At the same level there is in addition the positive $h^j/\mu_b$ coefficient, strictly exceeding the absolute sign coefficient by the gaps $1/2-1/3$ and $1/4-1/9$ or by $c_4-\delta$ for noncorresponding coordinates. With two ordinary endpoints the group-mean correction is $O(v^2h^j)$.

### G.5. Supplying enough probability to reach another centre's leaves

A sign term at centre $j$ can affect a leaf of centre $i\ne j$ at order $h^{d(i,j)}$. The direct probability there is only of order $h^{d(i,j)+1}$. We use the additional group at each centre to supply equal positive entries in both directions at the larger order. This step is needed even if the coefficient of the sign term is small.

Within the additional group at level $p$, centre $i$, take an orthogonal decomposition of its mean-zero functions into a line with unit vector $e_i$ and a space $D_i$. Use one more equimass point than the dimension of this mean-zero space. At this level on the lines, group means, and $D_i$ spaces in that order, use

$$
 H_m=\begin{pmatrix} C_L&F&0\\0&C&E\\0&0&Z\end{pmatrix},
 \quad C_L=(1-2K_0 Lh)I,\quad
 V_i=c_5\sum_{j\ne i} h^{d(i,j)}
                \sum_{a\text{ sign pair at }j\text{ in level }p}g_a,\quad
 F=\sum_i e_i V_i^*,\quad E=\sum_i V_i A_i^* .
 \tag{G11}
$$

Here $C$ is the preceding group-mean matrix, $A_i$ acts on $D_i$, and $c_5$ is small. In (G11) all coordinates are orthonormal in the global space. We choose a block diagonal $Z$ and vectors $A_i,B_i$ of bounded norm in $D_i$ with

$$
 A_i^* B_i=1,\qquad H_m^k B_i=\zeta B_i,\qquad 0<\zeta<1.
 \tag{G12}
$$

Indeed put $C'=\left(\begin{smallmatrix}C_L&F\\0&C\end{smallmatrix}\right)$ of dimension $p_0$. For even $n_0\ge p_0+1$ let $Z$ on each $D_i$ consist of real planes representing multiplication by conjugate pairs

$$
 z_j=(1-2K_0Lh)\exp(\pm2\pi i b\lceil L\rceil/k),\qquad
 1\le b\le n_0/2.
$$

Take $rh$ sufficiently small for these points to be distinct, nonreal and at mutual distances at least $c Lh$. The spectrum of $C'$ is real. All $z_j$ have the same $k$th power $\zeta$. Define

$$
 \beta_j=\frac{\det(z_j I-C')(z_j-1)^{n_0-1-p_0}}
                    {\prod_{l\ne j}(z_j-z_l)} .
$$

These are uniformly bounded since $\|I-C'\|=O(Lh)$ and $|z_j-1|=O(Lh)$, with constants allowed to depend on $K_0$. Lagrange interpolation of the monic numerator gives $\sum_j\beta_j=1$. Multiplying by $(z_j I-C')^{-1}$ leaves a polynomial numerator of degree at most $n_0-2$ by the adjugate identity, so $\sum_j\beta_j(z_j I-C')^{-1}=0$. In each upper-half-plane coordinate let $B_i$ have complex entry one and let $A_i^*$ take twice the real part after multiplication by $\beta_j$, summing the results. In the upper-right block of the $k$th power the contribution on $B_i$ is
$\sum_j\beta_j(z_j^k I-(C')^k)(z_j I-C')^{-1}(0,V_i)$,
which vanishes. This proves (G12). The dimensions are fixed by the number of groups before $K_0$ is chosen, and $\beta_j$ are bounded uniformly for $c_5\le1$.

On the additional group's internal mean-zero functions the matrix is $(1-2K_0Lh)I+O(Lh)$ with the remainder from rotation angles bounded independently of $K_0$ if $2K_0Lh<1$. Choose $K_0$ large after the dimensions. For two distinct points of that group the scalar loss gives a positive $2K_0Lh/\mu_p$ in the conditional density after subtracting the common identity, up to $O(h/\mu_p)$ from the baseline $e^{-3h}$. This dominates the $c_2 K_0 Lh/\mu_p$ cost of the group mean and all rotation terms. Between distinct centres the blocks $F,E$ in (G11) use at most $C c_5 h^j/\mu_p$ on corresponding level pairs, and $C c_5 h^j$ elsewhere, by expansion of the single group-mean basis factor. Taking $c_5$ small preserves the margins in G.4. The self-transition probabilities stay positive for sufficiently small $rh$.

Finally let $\phi_i$ be minus one on centre $i$, plus one on all its twelve leaves and zero elsewhere. It has mean zero. At level $p$ add to $X,Y$

$$
 X_m=\tau_p\sqrt{\mu_p}\sum_i\phi_i e_i^*,\qquad
 Y_m=-\tau_p\sqrt{\mu_p}\sum_i B_i\phi_i^*,\qquad
 \tau_p=c_6/L
 \tag{G13}
$$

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

$$
 \sqrt2\,\chi h\sin a\,(TM)_{ij'}(w(x)+w(y)).
 \tag{G14}
$$

On an edge paired by $M$ we have $(TM)_{ij'}=1+O(h)$. If either endpoint is on the polygon the sum of $w$ values is bounded below by a positive constant because $\gamma$ stays strictly below $1/2$. If both are the zero point there is already a positive direct term of order $h$. On other adjacent edges $(TM)_{ij'}=O(h^2)$. In particular (G14) pays for the possibly signed interpolation term on the twisted edge when

$$
 \Delta_n\le c_1\chi a
 \tag{G15}
$$

for sufficiently small $c_1$. For the other adjacent edges a route using the twist takes at least three steps. For identical or opposite centres it takes at least two. The original positive lower bounds suffice there. We retain positive fixed fractions of all the lower bounds.

**Leaves and additional shear terms.** On the $(d_i,f_i)$ plane of (G5), the coefficient of $u_i f_i^*$ from $B$ and the linear shear is exactly zero by (G7), and the same holds in reverse. The $d_i f_i^*$ change is $O(h a^2)$ since the coefficient becomes $B_{df}/\cos a$. The same-centre $w f_i^*$ term is $O(\chi h^2|v|)$ and the cubic term from $Y X H Y$ is $O(|v|^3rh)$ by (G8). All fit inside an arbitrarily small multiple of $h^3$. At another parent of distance $j$ these changes cost at most $C(|v|+|v|^3 rh)h^j$, small against $h^{j+1}$ because $|v|=O(\epsilon h/r^2)$. The leaf-to-leaf change in (G8) costs at most $C v^2 r h^{j+1}$, with $v^2r/h=O(\epsilon^2 h/r^3)$.

Within a centre $B_{df}$ produces further shear terms $O(h|v|)$ between $d'$ and $U$. For the quadratic block $Y(XH-BX)$ on ordinary coordinates the bound is $O(v^2rh)$ at one centre and $O(v^2 h^j)$ at distance $j=1,2$. In fact the diagonal factor uses $B_{ff}-b=O(rh)$, and the other factors come from (G6). These fit the $h^2$ and $h^3$ margins, using $v^2 h=O(\epsilon^2 h^3)$ on adjacent type-one pairs.

**Restoring auxiliary mass.** On the ordinary part of a centre every mean-zero function acquires the same factor $1/\sqrt{1-\sigma}$. To keep the estimates uniform for large $n$, take out $e^{-3h}I$ on the whole centre before estimating. In a same-centre block the constant remainder is $O(h^2)$. The nonnegative kernels of paths confined to the polygon can be kept with their full new scale $1/(1-\sigma)$. This avoids estimating individual point densities of a deterministic shift by a uniform constant. Equivalently in each ordinary block one may multiply the two-nonconstant terms and the corresponding constant term by the same new factor and subtract only the extra constant term. Between centres the base target takes constants to constants, without mixed terms. Between a leaf and a centre there is only one centre endpoint to rescale. Thus the adverse constant corrections are $O(\sigma h^j)$ between centres at distance $j$, $O(\sigma h)$ to a local leaf, and $O(\sigma h^{j+1})$ to a leaf of a different parent. The signed corrections already estimated change by bounded factors. The ordinary pairs receive group-mean terms of order $v^2 h$ at one centre or on adjacent centres and $v^2 h^2$ on opposite centres, as well as the $O(v^2 h^j)$ terms of G.5 to another parent and its leaves. By (G9) these fit the margins after the fixed auxiliary constants have been chosen and $\epsilon$ taken sufficiently small.

### G.7. Auxiliary probabilities and cost

Evaluate the remaining blocks of (E5) at individual sites. Each internal unit coordinate of an auxiliary group has absolute value at most $C/\sqrt{\mu_p}$ on its support. Thus the amplitudes of $X_p,Y_p$ at those points are bounded by $C/(\sqrt{C_*}L)$, and those of (G13) by $C\tau_p$. All following constants can be fixed before selecting $c_6,C_*,\epsilon$.

For the sign pairs consider $X_p H_p-B X_p$ and $Y_p B-H_p Y_p$. At the original letter $H_p-I=O(h L)$ and otherwise the relevant blocks have order $h^j$ at distance $j$. Formula (G5) localizes the $B$ term to the same centre and its leaves. This gives the following estimates.

- The change to one's own centre or its leaves is $O(h/\sqrt{C_*})$. The constant-to-leaf contribution there is bounded below by $c h$ because each leaf has a strictly positive average rate. G.4 supplies the same-letter margin.
- Toward another parent's leaves the change is at most $C h^j/(\sqrt{C_*}L)$. The cubic term $-Y_p X H Y$ has bound $C v^2rh\, h^j/(\sqrt{C_*}L)$ by (G8), also for $j=0$. For $j\ge1$ choose $C_*$ large enough to charge these terms to less than half the gain $c_7 c_6 h^j/L$ from G.5. The common error $O(v^2h^j)$ there is small compared with the constant-to-leaf margin $c h^{j+1}$.

For the additional group, applying $H_m-I$ inside its letter in (G13) costs at most $C h L\tau_p=C c_6 h$. The other group-mean terms were computed in G.5. The action of $B$ on $\phi_i$ at a distinct centre and its leaves at distance $j$ is bounded respectively by $C h^j$ and $C h^{j+1}$ by the number of edges required to reach the support. With the factor $C\tau_p$ these fit the ordinary positive backgrounds for small $c_6$.

For the quadratic term $Y(XH-BX)$ the sign and additional systems have zero mixed terms by (G5). Within the sign system the contractions across $B$ use only $B_{ff}$ at the same parent. Within the additional system they use $\langle\phi_i,B\phi_j\rangle=O(h^{d(i,j)})$. For coincident parents subtract the identity in both $H$ and $B$ before taking bounds. At least one endpoint in an auxiliary group then gives bounds
$C(c_6+1/\sqrt{C_*})h$ at the same letter and $C(c_6+1/\sqrt{C_*})h^j$ between centres at distance $j$. For example the same-letter $O(Lh)$ is multiplied by a factor $O(1/L)$ from that level, and on an ordinary endpoint $rh|v|=O(ah)$. For group means evaluated away from their own groups, the common contributions sum using (G9). All these terms fit the margins in G.4.

Thus every off-diagonal involving an auxiliary point has a forward and reverse density comparable to the same positive quantity. Within a group the common scale is the diagonal loss divided by group mass. Between groups at one level it includes the symmetric group-mean term and the smaller background in (G10) or its different-letter counterpart. The gain to other parents' leaves is equal in both directions. Each auxiliary point at level $p$ leaves itself with probability $O(hL)$ since its diagonal loss before rescaling back from densities is at most $O(hL/\mu_p)$. Stationarity and (G9) therefore bound the entropy production from all such pairs by $C h v^2$ per step.

For ordinary pairs the base matrix, the main complement and the linear shear with $X_0=-Y_0^*$ are self-adjoint. Group means contribute symmetrically on ordinary endpoints. In particular the leaves have symmetric change (G8). Remaining directional differences in density have the following upper bounds.

- Between a centre and its own leaf the bound is $C|v|^3rh$. At a leaf of another parent include the $O(v^2 h^j)$ common correction from G.5 as well. For the latter pair the cubic term is $O(|v|^3 rh\, h^j)$.
- Within one centre the bound is $C v^2rh$, and between centres at distance $j$ it is $C v^2h^j$.

For two positive densities the paired entropy production divided by the product of masses is at most the squared difference divided by the smaller density. With G.6's lower bounds the preceding contributions are $O(hv^2)$, uniformly in the ordinary states. For instance $v^4 h^2/h^3=O(hv^2)$ on adjacent centres, $v^4 r^2h^2/h^2=O(hv^2)$ within a centre, and $v^6r^2 h^2/h^3=O(hv^2)$ at one's own leaf by (G7). Summing the mass products preserves the bound. True self-transitions have zero cost.

To make the choices simultaneous, first fix $\beta$ and the dimension bounds in (G4), hence the group counts. Choose $c_2,c_3,c_4$ with the fixed fractional diagonal margin of G.4 and then the required $\delta$. Take $L_g$ large, $\kappa$ small and positive, then $\chi,\rho$ small enough and $R_0$ sufficiently large. Fix the additional group sizes, then $K_0$ and the upper bound on $rh$. Choose $c_5,c_6$ small, $C_*$ large and finally $\epsilon$ and the upper bound on $h$ small enough. Constants in (G9) may depend on $C_*$ but the ordinary errors containing them are multiplied by $v^2$. The resulting per-step entropy production is at most $C h\epsilon^2\eta^2\le hs$.

### G.8. State count and entropy

With $t$ bounded above and below in this range, the argument of $\mathcal A_\alpha$ in $N_1$ is comparable to $h/r$. A sufficiently large fixed multiple of $N_1$ as $n$ meets (G15) by (13). There are $O(n+1+r^\beta)$ states and $r\le C/h$. Every phase on every polygon has equal mass and their total mass is

$$
 (1-\sigma)\gamma/6=1/24+O(\sqrt h+v^2).
$$

The additional groups have total mass $O(v^2)$ and entropy $O(v^2(1+|\log |v||))$. To see the latter, bound $\mu_p$ by $C v^2(1+L_p)^{-10}$, use monotonicity of $x\log(1/x)$ at sufficiently small masses and sum over the bounded number of terms per unit interval. The remaining ordinary states have bounded count. Since (13) gives $N_1=O(1/h)$ by using the trivial nearest-integer bound, the total entropy is at most $(1/24)\log N_1+O(1)$. This proves (G1) and the mass assertion by (F2). If the stated power bound on rational approximation holds, $N_1\ge c h^{-1/(w+2)}$ in the intermediate range. Choose $\beta<1/(w+2)$. Finally the two arguments $h^2+\eta$ and $h^2+\sqrt{ht\eta}+\eta$ at $t=1,\eta=h^2$ have orders $h^2$ and $h^{3/2}$. Substituting into (13) gives (G2). $\square$

### G.9. An interpolation identity and three arithmetic scales

For a finite example of the polynomial identity in G.2 use $k=4$ and one conjugate pair. Take diagonal $14/16,15i/16,-15i/16$ and superdiagonal $1/16$. Multiplication of the top-right element of the $j$th power by 421 gives $(14/16)^j-(15/16)^j$ when $4$ divides $j$, since $421=14^2+15^2$. At $j=1$ the matrix element vanishes and the difference is $-1/16$. The routine **finer_clock** checks the five multiples of four from zero through sixteen and the first power, using rational real and imaginary parts. This example isolates the interpolation. It uses a smaller degree than the decay estimate in (G4) and makes no claim of a stochastic realization at $k=4$.

For (G2) the same routine uses $k=2^8,2^{12},2^{16}$, successive equal increments on a logarithmic scale with $h^{3/2}$ rational. It computes the first integer in (13) at both $2h^2$ and $2h^2+h^{3/2}$ by testing every integer from three up to success. For each $n$ let $b=\lfloor\sqrt{2n^2}\rfloor$. At tolerance $u$, accept exactly if $(b+un^2)^2\ge2n^2$ or $(b+1-un^2)_+^2\le2n^2$. The three ordered pairs $(N_0,N_1)$ are $(29,12),(169,70),(985,239)$. They evaluate the arithmetic scales in the bounds. Neither the exact state minimum at an individual step nor the constants in the asymptotic inequalities are estimated by these pairs.

## Appendix H. Short observation intervals for the 52 names

The constants in G.2 and G.5 used a positive lower bound on the time between observations. We now allow it to decrease to zero. The difficulty is that changing a sampled power without changing the corresponding one-step entry can require an internal motion at rate at least of order $1/t$. Allocating the same mass to all parts of that motion would give the wrong entropy production bound.

**Theorem L.** For the 52 names, uniformly for $0<t\le T_0$ and $h+\eta\to0$ in Appendix F, the entropy and tail bounds (F2) are sharp up to $O(1)$ in entropy and $o(1)$ in mass outside a bounded set. The state bounds (G1) hold. Thus for every angle with the power lower bound on rational approximation in Theorem K the minimum state count has order $N_1$ of (F1).

Use the time unit $\tau=\min(t,1)$. All sampled powers below use the actual integer $k=t/h$. It will be convenient to keep this convention also when $t>1$. Outside the range

$$
 r=\sqrt{h/(\tau\eta)},\qquad u=\tau r\ge U_*,\qquad rh\le b_*
 \tag{H1}
$$

with fixed large $U_*$ and small $b_*>0$, the conclusion already follows from Appendix F. Indeed $u<U_*$ gives $h\tau\le U_*^2\eta$, and $rh>b_*$ gives $\eta<h^3/(\tau b_*^2)$. Include $\eta=0$ in the latter case. In (H1) put

$$
 a=\epsilon h/r,\qquad v=a/r=\epsilon\tau\eta,\qquad z=1-rh .
$$

Here $\epsilon$ is small, $h/\tau=rh/u$ is small, and $\eta\le h\tau$. The argument of $\mathcal A_\alpha$ in $N_1$ is comparable to $h/r$. We continue to seek (G15). We give the details of two algebraic operations because they will preserve **all** sampled words even if a new coordinate is assigned to another observed letter.

### H.1. Moving an entry through another letter

Let the original signed transition be $I+xA$ with $x>0$ small and $A$ a bounded real matrix of fixed dimension $d$. Suppose we wish to subtract $xT$ with $T=\theta uv^*$ of small norm, $u,v$ real unit vectors in this paragraph. Choose $2d$ distinct nonreal numbers $\zeta_j$ in conjugate pairs, separated from the spectrum of $A$, at which $f(w)=(1+xw)^k$ takes a common value $c$. Assume uniform bounds on their magnitudes and positive lower bounds on their separations from one another and the spectrum. Write

$$
 p(w)=\det(wI-A),\quad Z(w)=\prod_j(w-\zeta_j),\qquad
 \rho(w)=\theta v^*(wI-A)^{-1}u,\qquad
 q(w)=Z(w)-p(w)^2\rho(w).
$$

The last polynomial is monic of degree $2d$. For small $|\theta|$ it has simple roots $d_j=\zeta_j+O(|\theta|)$, one near each specified point, by the implicit function theorem, uniformly by the separation and norm bounds. The strictly proper function

$$
 g(w)=1-p(w)^2/q(w)=\sum_j c_j/(w-d_j)=b^*(wI-D)^{-1}a
$$

has bounded residues by the same separation. Realize $D$ by multiplication by the upper-half-plane roots on real two-planes, taking the input in each plane to be one and the output to be twice the real part after multiplication by its residue. This gives bounded $a,b$. For any nonzero real $l$ set

$$
 U=l u b^*,\qquad V=(\theta/l)a v^*,\qquad
 L=\begin{pmatrix}A-T&U\\V&D\end{pmatrix}.
 \tag{H2}
$$

The new step is $I+xL$. The links can thus be balanced or made unequal while keeping the product of their size bounds of order $x^2|\theta|$.

We claim that after assigning the added coordinates together to **any one** letter, compression of every word in $(I+xL)^k$ and the new letter projections to the old coordinates gives the corresponding word for $(I+xA)^k$. First, the rank-one determinant formula gives

$$
 \det(wI-L)=p(w)q(w)\big(1+(1-g(w))\rho(w)\big)=p(w)Z(w).
$$

Solve $YA-DY=V$ and $AX-XD=U$, possible by spectral separation. Then $UY=XV=T$ and $XY=0$. In a complex eigenbasis of $D$ the first identities use $g(A)=I$. The last applies to $T$ the sum
$\sum_j c_j(A_l-d_j)^{-1}(A_r-d_j)^{-1}$
for left and right multiplication by $A$. This is the negative divided difference of $g$. At an eigenvalue of algebraic multiplicity $m$, $g-1$ vanishes to order at least $2m$. At two distinct eigenvalues of multiplicities $m,n$, all partial derivatives of orders below $m,n$ in the respective variables therefore vanish in that divided difference. At equal eigenvalues all derivatives of total order at most $2m-2$ vanish. Expanding on pairs of Jordan blocks proves the assertion.

For $G=\left(\begin{smallmatrix}I\\Y\end{smallmatrix}\right)$ and $F=(I,X)$ we have $LG=GA$, $FL=AF$ and $FG=I$. The restriction of $L$ to $\ker F$ has the distinct eigenvalues $\zeta_j$. Hence

$$
 f(L)=c I+G(f(A)-cI)F . \tag{H3}
$$

With $E'$ an extended letter projection and $E$ its original part, $F E'G=E$ since $XY=0$. Also $R E'G=F E'R^*=E$ for the coordinate restriction $R$. Expand (H3) throughout the word, multiplying consecutive projections first. The compressed word identity follows. This proof also works if (H2) is applied to a reducing subspace of the old transition and extended by the identity on the other coordinates in $G,F$. The intervening letter projections need not preserve the subspace.

Here and below use $x=hR/\tau$, with dimensionless $R\ge1$, and take

$$
 \zeta_j=\frac{(1-\Lambda x)\exp(\pm2\pi i b\lceil R\rceil\lceil t/\tau\rceil/k)-1}{x}
 \tag{H4}
$$

for distinct positive integers $b$. For a bounded number of applications choose disjoint frequency indices $b$ at each use with the same $R$. The real parts equal $-\Lambda+O(x)$, and the imaginary parts are bounded and separated, since $\lceil R\rceil/R$ and $\tau\lceil t/\tau\rceil/t$ are between one and two. These estimates are for sufficiently small $x$ after the frequencies and $\Lambda$ are fixed. Earlier added eigenvalues are exactly the prescribed $\zeta_j$ by the determinant identity. It suffices to separate the real parts from the original spectrum at each scale. The new diagonal loss is $x(\Lambda+O(x+|\theta|))$. Its plane rotation costs at most $C_b x+O(|\theta|x)$ with $C_b$ fixed by the frequencies. As a result the latter can be made a small fraction of the diagonal loss.

For example, suppose the desired route has successive link bounds $x d_1,\ldots,x d_m$ with $0<d_i\le1$. An original entry at most $\xi x\prod_i d_i$ in absolute value can be moved onto that route, with each link at most $C\xi^{1/m} x d_i$, for small $\xi$ and bounded $m$. Split off the first link in (H2) using $|l|=\xi^{1/m}d_1$, leaving a rank-one link for the rest, and iterate. The direction at each new end has support in its assigned letter. The dimension at most triples at each operation. This argument applies to one directed entry at a time and leaves the other old entries unchanged.

### H.2. Three copies of a space of group means

Suppose three copies of a space of group means have identical letter projections and the same transition $C$. In the three-dimensional index of the copies use the mutually orthogonal vectors

$$
 q=(\sqrt\tau,1,1),\qquad
 \lambda=(1,-\sqrt\tau/2+c,-\sqrt\tau/2-c),\qquad
 \beta'=(1,-\sqrt\tau/2-c,-\sqrt\tau/2+c),\qquad c=\sqrt{1/2+\tau/4}.
 \tag{H5}
$$

Arbitrary other coordinates may already couple to the $q$ direction. Suppose the global constant lies in those other coordinates and the projections respect the decomposition into those coordinates and the three copies. For a map $G$ from the other coordinates to one copy with $G1=0$, add directly to the step the two blocks $\lambda\otimes G$ and $(\beta')^*\otimes G^*$ in opposite directions. In the order $\lambda$, then the other coordinates together with $q$, then $\beta'$, the result is block upper triangular. Consequently every word between constants, even at individual internal steps, and both unit identities are unchanged. This addition is made **after** any shears.

If corresponding groups have masses $\tau\nu,\nu,\nu$ within each letter, the common parts of the basis functions $g_a$ in G.4 cancel in both new blocks, by orthogonality to $q$. At the first group the two entries in density have the same coefficient $1/\sqrt{\tau\nu}$ times the row of $G$ and its transpose, up to the fixed letter normalization. At the other two groups coefficients are bounded by $C/\sqrt\nu$. This supplies positive transitions in both directions in the first copy using smaller changes in the other two.

### H.3. The signed coordinates and their sampled words

Use the ordinary sites, the coordinates $d',U,u^-,w,f$ and the angle $a$ of G.3 with (H1). Retain $B=e^{hQ}$, the $w$ block $T_0$, and the higher harmonics of the interpolated polygon. Replace (G6) on $(U,w)$ by the symmetric block

$$
 H_0=\begin{pmatrix}
 \operatorname{diag}(1-hr_i)&-\chi h M\\
 -\chi h M&T_0
 \end{pmatrix},\qquad
 Y_0=\sum_i v_i U_i f_i^*,\quad X_0=-Y_0^*,\quad
 v_i=-\frac{B_{df}\tan a}{B_{ff}-1+hr_i}.
 \tag{H6}
$$

Put $1-hr_i$ also on $u_i^-$. We use a fixed large integer $J$. Assign $j=J+1,\ldots,J+4$ bijectively to the four centres and tune $r_i\asymp r$ so that the four fast eigenvalues are $z^j$. Indeed in $(I-H_0)/h$ the prescribed values $l_j=(1-z^j)/h$ have pairwise separations at least $cr$ and are at distance at least $cr$ from the bounded slow block. Vary each $r_i$ in the interval $[l_j-1,l_j+1]$ assigned to it. The eigenvalue near it is $r_i+O(1/r)$ uniformly, by first using the bounded perturbation of the block diagonal matrix and then the Schur complement of all but that row and column. The update $r_i\mapsto l_j-(\text{eigenvalue}-r_i)$ gives a continuous self-map of the product of the four intervals for large $r$. Brouwer's fixed point theorem gives the tuning. We have $|v_i|\le C v$ and the exact cancellation in (G7) at each centre.

Use (G4) at dimensionless step $h/\tau$, terminal rate $u$, and frequency indices multiplied by $\lceil t/\tau\rceil$. The sampled powers still have exponent $jk$. The rotation angles in the proof of (G4) have order $h/\tau$, with the same bounds up to fixed factors. Write $l$ for a dimensionless rate and $L=l/\tau$ for its physical value. There are $O(1+u^\beta)$ terms, boundedly many per unit interval of $l$, with

$$
 l_0\le l\le u,\qquad
 \|Z_p-(1-hL)I\|\le\rho hL,\qquad |b_p|\le C(1+l)^{-12}.
 \tag{H7}
$$

If $P_j$ is the fast eigenprojection and $P_s=I-\sum P_j$, form at each level $p$

$$
 H'=H_0P_s\otimes I+\sum_j P_j\otimes Z_p^j .
$$

Use $Y_p$ with each $U_i$ in $Y_0$ replaced by $\sqrt{|b_p|}\, U_i\otimes D_p$. In $Y_0^*$ replace $U_i^*$ by $\operatorname{sign}(b_p)\sqrt{|b_p|}\, U_i^*\otimes A_p^*$ to give $X_p$. The second factor carries no new letter. In each sampled word its dependence is polynomial in $Z_p^k$, with the same matrix coefficients as for the substitution $Z_p=z$. Thus (G4) cancels the ordinary term of (G3). All subsequent operations of H.1 preserve the identity with the maps zero on new coordinates.

### H.4. Localizing the links at the auxiliary sites

We describe the needed sizes in detail. The distance is the number of square edges between letters. In this subsection $\xi$ denotes a positive coefficient that can be made arbitrarily small, independently of the clock parameters satisfying (H1), by choosing the fixed constants in the order given below. The notation can denote different such coefficients in successive bounds.

In a unit fast eigenvector with leading coordinate $U_i$, the other coordinates at distance $d\ge1$ are bounded by $\xi/r^d$. Other coordinates at the same letter and all other $U$ coordinates are bounded by $\xi/r^2$. To prove this, remove the leading coordinate in the eigenvalue equation of $(I-H_0)/h$. Invert the diagonal differences, of magnitude at least $cr$, and expand in the bounded off-diagonal matrix. The first link costs $\chi$. A link between distinct letters of distance $d$ costs at most $C h^{d-1}$ before the denominator, hence $C/r^d$ after it since $rh$ is small. Reaching the original letter again or reaching another $U$ needs at least two links. The terms beyond any fixed distance are bounded by a geometric series because the dimension is fixed. This proves the estimates, including the same bounds on the projection tails.

Consequently the $U_i$ diagonal block of $H'$ equals $Z_p^j+O(\xi h/r)$ and the $w,w$ block equals $T_0\otimes I+O(\xi h/r)$. In positions between distinct coordinates of the same letter outside the $U_i$ diagonal block the change from $H_0\otimes I$ is $O(\xi h/r)$. These assertions follow by multiplying the two eigenvector coordinates by $Z_p^j-z^j I=O(rh)$. At distance $d=1,2$ with $b\ge1$ endpoints of type $U$ the bound is

$$
 \xi h L^{1-d}(L/r)^b. \tag{H8}
$$

For one $U$ and distance one use
$H'-I=(H_0-I)P_s\otimes I+\sum P_j\otimes(Z_p^j-I)$.
The slow block has norm $O(h)$, $\|P_s U_i\|\le\xi/r$, and the fast factors after subtracting identity are $O(h L)$. For two different $U$ endpoints the slow term uses that projection bound on both sides, and in every fast term the product of the coordinates is at most $\xi/r^2$. This gives (H8) for both distances. For one $U$ and distance two the original entry is zero and the change from $H_0\otimes I$ is at most $\xi h/r$ by the projection tails. For distance two with no $U$ the size is $O(h^2)+\xi h/r\le \xi' h/L$ with small $\xi'$ by making $rh$ small.

We now modify $H'$ by two applications of the method of H.1.

1. For each real $w$ coordinate $e$ subtract $\delta\tau h(P_se)(P_se)^*$, on the slow space, using $P_s\otimes I$ in this formula. Take $R=1$ in (H4), with a large fixed $\Lambda_0$. The dimensionless size is at most $\delta\tau^2$ and the two links are $O(\sqrt\delta h)$. Assign the added coordinates to a neighbour of the letter of $e$. Include earlier added coordinates in the slow space at each new application. Its normalized matrix remains bounded by (H2). The original $w$ diagonals are now $e^{-3h}-\delta\tau h+O(h/r+h^2)$, with an error small relative to $\delta\tau h$ by (H1). A new link to a coordinate at distance $d$ from the new letter uses a tail of $P_s e$ at distance at least $d-1$ from the old one. In particular links at distance two have the extra factor $\xi/r$, and a link to any $U$ has at least that factor even at distance one. Thus (H8) and the $d=2$ estimates persist. Off-diagonals touching $w$ within its own letter are bounded by $\xi h/r$. The leading new link goes to a different letter.
2. Use $R=l$ in (H4) on the enlarged space, with $\Lambda=2J$. Move every directed distance-two entry along a shortest route. For **each** endpoint of type $U$ insert an additional group in its own letter immediately next to the endpoint, also doing this on distance-one entries with such endpoints. Prescribe size $h$ to each ordinary route edge and $hL^2/r$ to each inserted same-letter end link. With $x=hL$ in H.1, the resulting allowed size before routing is

$$
 \frac{h^d(hL^2/r)^b}{(hL)^{d+b-1}}
 =h L^{1-d}(L/r)^b .
$$

The small coefficients in (H8) therefore give arbitrarily small coefficients on the routed links. The same argument covers $d=2,b=0$. The number of original directed entries and the number of operations for each are bounded in terms of the initial dimension alone.

Call the resulting matrix $H_p$. A slow added coordinate has scale $1/\tau$, a fast added coordinate and each $U$ have scale $L$, and each $w$ has scale $\tau$. We have proved the following bounds.

- The rows and columns of every $U$ stay in its own letter. Outside its original diagonal block, its links to a fast addition cost at most $\xi hL^2/r$, and those to $w$ or a slow addition cost at most $\xi h/r$. Here the projection tail at a slow addition of the same letter uses the distance-one bound just proved.
- Between distinct letters there are only nearest-neighbour entries. Corresponding $w$ coordinates have coefficient $h/3+O(h^2+h/r)$, and the others are at most $C\sqrt\delta h+\xi h$ in magnitude.
- Relative to $e^{-3h}$, the losses on $w$, slow additions, $U$ and fast additions are respectively comparable to $\delta \tau h,\Lambda_0 h/\tau,J hL,2J hL$. For the last three the constants can be taken between $1/2$ and $2$ of the listed values. Within a letter, the off-diagonals touching $w$ have size $\le \xi h/r$. The same bound holds between $U$ and the slow additions. Other off-diagonals within the fast class have size $\le\xi hL$ except for the plane rotations in (H4). The plane rotations can be made an arbitrarily small fraction of their diagonal losses. There are no additional same-letter links between a slow addition and a fast addition. Indeed the only same-letter links inserted in step 2 outside its new planes have an original $U$ endpoint.

For the uniform choice of dimensions, fix $\beta$ and hence the initial dimension bound in (H7) first. The counts in the two operations and the frequency list in (H4) can now be bounded independently of $J,\Lambda_0,\delta,\chi,\rho$. Choose $\Lambda_0$ large for the slow rotations and $J$ large for the fast ones. The initial slow spectrum has bounded size in units $h/\tau$. At the fast scale the slow and earlier slow-added spectra have normalized size $O((1+\Lambda_0)/l)$, while $Z_p^j$ has normalized loss close to $j$, by choosing $\rho,rh$ small. Thus the choices of $\Lambda$ in the two operations have the required separation, with $l_0$ large. Distinct frequency indices separate earlier additions at the same scale. Next take $\delta$ sufficiently small, then $\chi,\rho$ sufficiently small and positive, then increase $l_0,U_*$ and decrease $b_*,h$ as needed. All operations have uniformly bounded normalized matrices and coefficients, since their number is bounded and the hypotheses of H.1 hold at each stage.

Finally put together $X,Y$ from (H6) and all the levels. Because the $U$ rows and columns in the copies stay at the same centre and (H6) has diagonal $UU$ block, we have

$$
 XHY=\sum_i D_i f_i f_i^*,\qquad |D_i|\le C v^2rh . \tag{H9}
$$

This uses $XY=0$, the bounds on $H_p-I$ and summability of $|b_p|$. The expression is a real diagonal on these four coordinates, even though each copy can be asymmetric.

### H.5. Weights and positive backgrounds

At each centre give each real coordinate of $H_p$ a group with two equiprobable sites supporting its unit sign. Give it two corresponding groups of one site each, carrying no sign. Inside that centre the three masses are respectively $\mu_p,\nu_p,\nu_p$, where

$$
 \nu_p=C_* \epsilon^2\eta^2 |b_p|l^2,\qquad \mu_p=\tau\nu_p .
 \tag{H10}
$$

The number of groups per level per centre has a fixed bound $q_0$. We need not balance that number across centres. Let $\sigma_i$ be their total conditional mass at $i$, and use the group-mean basis of G.4 there with $\mu_0=1-\sigma_i$. Then
$\sum_p(1+l)^6\nu_p\le C C_* \epsilon^2\eta^2$ by (H7), and $\sigma_i\le C C_* \epsilon^2\eta^2$. Use the ordinary normalization of G.3 with this local $\sigma_i$.

For each $p$ put the same symmetric block $C$ on the group means in each of the three copies. Use zero between different copies or different levels. Write $\lambda_a=\tau,1/\tau,L$ for $w$, slow additions, and the fast class ($U$ or fast additions), respectively. In a single letter use $e^{-3h}I+hW$ with

$$
 W_{aa}=-c_2\lambda_a,\qquad W_{ab}=c_3\min(\lambda_a,\lambda_b)\quad(a\ne b)
$$

before the following symmetric additions of row sum zero. Inside the slow additions add $c_5\Lambda_0/\tau$ at each distinct pair and subtract the row sum on the diagonal. Inside the fast additions do the same with $c_5 J L$. Between adjacent centres give all pairs $c_4 h$, adding a further $h/2$ at corresponding $w$ coordinates. Use zero between opposite centres.

Choose $q_0 c_4<1/8$ and $q_0 c_5<1/16$. The dimensions precede those choices. Take $\Lambda_0,J$ large enough for the plane rotations to cost less than half the corresponding $c_5$ term. Take $\delta$ small for the $C\sqrt\delta h$ links between centres, then $0<c_2<\min(1,\delta)/16$, $0<q_0 c_3<c_2/4$. In H.4 choose $\xi$ small and $U_*$ large enough that the remaining same-letter off-diagonals fit within half the $c_3$ terms, using $1/r=\tau/u$. All noncorresponding intercentre entries then fit within half the $c_4$ term, and corresponding $w$ entries within a strict fraction of $h/2$. On the diagonal the loss in $C$ relative to $e^{-3h}$ is smaller by a fixed fraction than the corresponding sign loss.

As in G.4 compare densities per conditional destination probability. For pairs of distinct sites inside one letter subtract the common $e^{-3h}I$. In (G10) use as one block the combination of a level and a copy, since within this combination every group has the same mass. Its row sums before multiplication by $h$ satisfy $w_a\le-3 c_2\lambda_a/4$ and $|w_a|\le c_2\lambda_a$. The constant correction has magnitude at most

$$
 C h\sum_p \nu_p L\le C C_* \epsilon^2\eta^2 h/\tau=o(h\tau).
 \tag{H11}
$$

The last bound is uniform since $\eta\le h\tau$. The exact letter-constant part has remainder $O(h^2)$, small relative to $h\tau$ by (H1). Hence between a group $a$ and an ordinary site the density is at least $c h\lambda_a$. Between different groups $a,b$ it is at least $c h(\lambda_a+\lambda_b)$. In addition, in the same block one keeps a fixed fraction of $h W_{ab}$ divided by their mass. The sign entries can subtract at most the fraction just allowed. For opposite signs within a pair the sign diagonal loss exceeds the group-mean loss, giving positive density comparable to the sign loss divided by the group mass. On the actual diagonal all losses are $O(h L)$ in probability, so the self-transition stays positive.

On adjacent centres the row sum of the cross block is at most $5h/8$ in either direction. The coefficient one of the constant transition in conditional density therefore leaves a fixed positive fraction of $h$ at every pair with an auxiliary endpoint. Indeed the common subtractions in the analogue of (G10) use at most one such row sum divided by $\sqrt{1-\sigma_i}$ at an ordinary endpoint or two divided by $1+\sqrt{1-\sigma_i}$ and $1+\sqrt{1-\sigma_j}$ at auxiliary endpoints, up to $O(h\max_i\sigma_i)$. The additional direct block divided by the common mass strictly covers the sign entries. Opposite centres receive the constant density of order $h^2$. At leaves of the same or a different parent the letter-constant density at an auxiliary endpoint has order $h^{d+1}$ for parent distance $d$, by the strict positivity of the averaged leaf rate. All these comparisons hold in reverse as well.

### H.6. The shears and the actual probabilities

At each level apply H.2 with $\phi_i$ as in G.5 and the row of $G$ given by $c_6 h\sqrt{\nu_p}\,\phi_i^*$ at each fast group at $i$, zero at the other groups. Here $c_6$ is fixed and small. This uses the three copies of the group means after the sign shears (E5). The sign coordinates and the ordinary space are among the other coordinates in H.2. Since each $\phi_i$ is a combination of letter constants, $\phi_i^*1=0$ and there is no action on the group means through $\phi_i$. For either direction, a first-copy fast group gains a density at least $c c_6 h/\sqrt\tau$ at every one of its parent's leaves. The negative part in that same centre is of size $O(c_6 h/\sqrt\tau)$, covered by the $hL$ background. In the other two copies both changes are $O(c_6h)$. The cancellation of common parts in H.2 leaves ordinary pairs untouched.

We verify that the terms from (E5) fit these probabilities. The sitewise magnitude of $X_p,Y_p$ on the first-copy $U$ pairs is at most

$$
 \frac{C v\sqrt{|b_p|}}{\sqrt{\mu_p}}
 \le \frac{C\sqrt\tau}{\sqrt{C_*}\,l}. \tag{H12}
$$

They vanish on all other auxiliary groups. The linear changes use $B-I$ and $H_p-I$. By (G5), $B-I$ here uses only the local centre and its leaves, with magnitude $O(h)$. Its centre component is supported on ordinary sites. The $U$ rows and columns of $H_p-I$ stay in the local letter. On the fast class their size is $O(hL)$, so the change to leaves is at most $C h/\sqrt{C_*\tau}$. For $w$ and slow additions the relevant entries are $O(\xi h/r)$ and carry the same factor (H12), since these sites at the level have the same pair mass. This gives a small multiple of $h$ at their own leaves. Thus with $C_*$ large after $c_6$ the gain and the backgrounds suffice. The cubic term $-YXHY$ has an extra factor $O(v^2rh)$ on (H12) by (H9) and is covered at the same leaves.

For clarity, the quadratic term $Y(XH-BX)$ need not vanish across centres. In it $Y$ selects the $f_i$ row. If the right coordinate is auxiliary, that row of $XH-BX$ is local at $i$ and the bounds are those for $H_p-I$ just obtained together with $O(h)$ times (H12). The left endpoint has amplitude bounded by (H12) or by $Cv$ on ordinary sites. With two fast endpoints the change is at most $C h/C_*$, with $w$ or a slow addition on the right and a fast left endpoint it is even smaller. If the left endpoint is ordinary and the right is $w$ or a slow addition, the bound is
$C v h\sqrt\tau/(\sqrt{C_*}l)$, small compared with $h\tau$. With the ordinary endpoint on the right, the local $U_i$ coefficient before multiplying by $Y$ is $O(vrh)$. There is also a coefficient of size $\chi h|v_i|$ at **the neighbouring** $w_{M(i)}$ from $X_0 H_0$ in (H6). It contributes at most $C\chi h v\sqrt\tau/(\sqrt{C_*}l)$ with a first-copy left endpoint, covered by the adjacent-centre background. With two ordinary endpoints it costs $O(\chi h v^2)$. These estimates include cases with different levels since no bound uses equality of their rates.

For two ordinary endpoints use the positive paths in G.6. Relative to that baseline, (H6) has no $UU$ movement between centres. Reducing the diagonal on $u,u^-$ together again gives mixing of the two signs within each type, without a term between types two and three. The local error from rotating $d,u$ is $O(arh)=O(\epsilon h^2)$. The $Uw$ term occurs only on the paired edges. On two type-one endpoints there it adds exactly $\sqrt2\chi h\sin a\,(w(x)+w(y))$ before restoring the ordinary normalization. This pays for the interpolation error under (G15), by the sign argument for (G14). With another type present the $O(\chi h)$ term fits the positive direct edge. On all other edges the path bounds in G.6 suffice.

At a local leaf the $u f_i^*$ coefficient and its transpose cancel by (H6), leaving a change $O(ha^2)$ in the $d f_i^*$ coefficient and a cubic term $O(v^3rh)$. At the neighbouring parent's leaves the $Uw$ link costs $O(\chi h v)$ and there is no further nonlocal leaf change. Between leaves (H9) costs $O(v^2rh)$ within one parent. The local centre terms outside the rotated plane cost $O(hv+v^2rh)$, and the off-centre quadratic term just computed is $O(hv^2)$. They fit respectively the $h^3,h^2,h^2,h^2,h^3$ margins of G.6 since $a=\epsilon h/r$ and $v=\epsilon h/r^2$.

As in G.6 rescale the nonnegative polygon products together with their constant terms, keeping the common identity within each centre intact. The group-mean change between ordinary sites is bounded by (H11) at the same centre and $C h\max_i\sigma_i$ on adjacent centres. The additional changes to the constant terms between centres at distance $d>0$ and at their leaves are bounded by $C h^d\max_i\sigma_i$ and $C h^{d+1}\max_i\sigma_i$, respectively. The latter bound includes $d=0$ for the local leaf. Since $\eta\le h\tau$, (H11) is at most $C C_*\epsilon^2 h^3\tau$ and the adjacent-centre and local-leaf changes are at most $C C_*\epsilon^2h^3$. Take $\epsilon$ sufficiently small after $C_*$. This preserves fixed positive fractions of all margins, uniformly in polygon size. The diagonal probabilities on ordinary sites keep their no-jump contribution up to a small loss $O(rh+h)$.

### H.7. Paying for each internal step

On pairs involving a first-copy site the forward and reverse densities lie between fixed positive multiples of the same quantity. The common quantity consists of the backgrounds just described, the large symmetric group-mean entries where present, the diagonal-loss difference on opposite signs, and the two-way leaf gain on fast sites. All signed changes fit strict fractions of these bounds. Every first-copy site leaves itself with probability at most $C h L$, including the addition in H.2. Thus the contribution of these pairs to one-step entropy production is bounded by

$$
 C h\sum_p\mu_p L\le C C_* \epsilon^2 h\eta^2 .
$$

For the second and third copies the large same-letter entries of $C$ are symmetric in stationary density. Away from the first copy the only directional differences involving these groups come from H.2. Their densities differ by at most $C c_6 h$ and have bounded forward-to-reverse ratios in either direction. Integrating the absolute difference and using the bounded log ratio costs at most $C h\sum_p\nu_p\le C C_*\epsilon^2h\eta^2$. Charging the full exit probabilities of these two copies would have lost a factor $1/\tau$.

For ordinary pairs, the baseline, the linear shears with $X_0=-Y_0^*$, the group means and (H9) are symmetric. The local quadratic term acts diagonally on the $U_i$ coordinates. The off-centre quadratic difference is $O(hv^2)$, and the local cubic difference at leaves is $O(v^3rh)$. Applying the squared difference bound of G.7 with the $h^3$ margins gives total cost at most
$C(v^4/h+v^6r^2/h)\le C h v^2$.
Thus the step is stochastic, stationary by (G3) and H.2, and has entropy production at most $h\eta^2$ for sufficiently small $\epsilon$. The same arguments give exact agreement of all required samples.

Finally choose $n$ a sufficiently large fixed integer multiple of $N_1$ for (G15). There are $O(n+1+u^\beta)$ states, with $u\le C/h$. The mass of all polygons is $\gamma\sum_i (1-\sigma_i)/24=1/24+O(\sqrt h+\epsilon^2\eta^2)$ with constants allowed to depend on the fixed choices. The entropy of the added groups is $O(\eta^2(1+|\log\eta|))$ by (H7), (H10) and $\tau|\log\tau|\le1$. The other ordinary states have bounded count. The argument of G.8 now gives the entropy and state upper bounds, including $N_1\ge c h^{-1/(w+2)}$ in (H1) under the power condition. Proposition J gives the lower bounds. $\square$

### H.8. A rational check of the two operations

For (H2) take one old coordinate, $A=-1$, $x=1/4$, $k=4$, $\theta=1/4$ and $u=v=1$. Choose $\zeta=-4\pm2\mathrm i$ so that $1+x\zeta=\pm\mathrm i/2$. Write $q(w)=w^2+q_1 w+q_0$ with $q_1=8-\theta$ and $q_0=20-\theta$. The same rational function $1-(w+1)^2/q(w)$ is realized with

$$
 D=\begin{pmatrix}0&-q_0\\1&-q_1\end{pmatrix},\quad
 a=(1,0)^{\mathsf T},\qquad b^*=(q_1-2,q_0-1-q_1(q_1-2)).
$$

This companion form avoids rounding the roots. Take $l=1/2$ in (H2) and give the two new coordinates one shared letter different from the old letter. The two maps are $F=(1,1/2,-27/8)$ and $G=(1,27/104,1/26)^{\mathsf T}$. The routine **letter_route** checks both intertwining identities, both compressed projections and every entry of (H3). The first entry changes from $3/4$ to $11/16$ and the first entry of the fourth power is still $81/256$. This is a signed matrix illustrating the word identity only. For (H5) take $\tau=1/4$ so that $\sqrt{\tau}=1/2$ and $c=3/4$. The same routine checks all three orthogonality identities giving the common-part cancellation and the factor two at the first group.

## Appendix I. Keeping a separate waiting site for every position

**Theorem M.** In the range of Appendix F, for the 104 names and for the 72 names with no fixed centre, the least stationary entropy over finite or countable candidates is

$$
 \frac{B_c}{12}\log N_1+O(1),\qquad
 N_1=\mathcal A_\alpha(h^2+\sqrt{ht\eta}+\eta),\qquad \eta=\sqrt s .
 \tag{I1}
$$

The coefficient in the tail estimate (F2) can be attained up to $o(1)$ outside a bounded set. For each fixed $0<\beta<1$ the finite minimum is between $cN_1$ and $C_\beta(N_1+h^{-\beta})$. Under the power condition of Theorem K its order is $N_1$. In particular the two state-count exponents in (G2) and the following paragraph apply to both readings. The corresponding coefficients of $\log(1/h)$ are $B_c/24$ and $B_c/18$.

The lower bounds are Proposition J. It suffices to construct the 104 names since their exact law gives the desired 72 names on coarsening. We use (H1) and the notation $\tau,u,r,h,a,v,z$ there, with $\epsilon$ small. Outside (H1) use the bounds in Appendix F. Write $\gamma=hr$ in this appendix, using $\gamma_{\rm pol}=(2-\sqrt h)^{-2}$ for the weight of the polygon in type one. We need $\gamma$ small but impose no comparison between $\gamma^2$ and $h$.

The extra difficulty is the direct edge from a centre to its waiting copy. On that edge the target transports the entire internal position. A coordinate measuring the difference between the polygon and the zero point already uses the full leading transition probability. Even a small additional term of either sign requires a source of positive probability. Also a leaf now has its own waiting copy. To reach this copy a term arising from a one-step change at a centre must have the size of a **two-step** probability. We first derive the cancellations, then assign masses and check individual entries.

### I.1. Ordinary sites

Write $C_i,W_i$ for centre $i$ and its wait, and $L_i,D_i$ for the lists of its twelve leaves and their respective waits. The lists are block indices only. Every entry in either list has its own letter. Use the stationary orthonormal coordinates of Section 10.2. Denote the letter masses by $\pi_x$, and put $\kappa_i=\sqrt{d_i/2}$ at a centre, so $\pi_{W_i}=\kappa_i^2\pi_{C_i}$. The same rule holds at leaves. Use the unmodified target coordinates $V$ and transition $B=e^{hQ}$ in these coordinates. At $C,W$ use G.3's choice of polygon, zero point and types. The four nonconstant target coordinates in conditional normalization are

$$
 x=d,\ e',\ \sqrt6\operatorname{Re}z_{\rm ph},\ \sqrt6\operatorname{Im}z_{\rm ph},
$$

where $z_{\rm ph}$ is the phase coordinate of radius $2-\sqrt h$ on the polygon and zero elsewhere. The additional contrast $w$ of G.3 and the higher harmonics complete the space before splitting types two and three. The polygons, including the waits, have the same size $n$.

Split each of types two and three at $C_i$ into the same power of two of equiprobable signs. Use orthogonal nonconstant Walsh functions, that is the nontrivial products of independent fair signs on this set. Make the normalized functions on the two types agree, multiplying by $\sqrt{3/2}$, and provide a second copy changing sign on type three. They are mutually orthonormal. Assign a separate list of $n_*$ such functions from the first copy to each $x$. The number $n_*$ is fixed in I.3. Use the smallest power of two allowing these lists. Rotate $x_C$ through $a$ towards $p\cdot u$, where $u$ denotes the list of signs here and $p$ is a real unit column in that list. Denote the orthogonally rotated signs by $U$. Use distinct lists for the four rotations. Do not rotate the second copies.

Only the lists for $x=d$ at $i=0,3$ couple to other complement coordinates. At each corresponding $W_i$ use two signs in each of types two and three, obtaining one normalized sign and its reversed copy. Rotate $d_W$ towards the first sign through $a_0=a e_0$, $e_0=b^*p>0$ for a small column $b$ with positive entries. Write $U_0$ for the rotated sign there. For uncoupled lists put $b=0$ and $a_0=0$ and omit this added coordinate. In particular $W_1,W_2$ need no signs. As in H.5 each nonconstant ordinary function is extended by zero and divided by the square root of the ordinary fraction and of its letter mass for global normalization. Letter constants use the entire letter.

Use the block $T$ for the eight $w$ coordinates given by the exponential at time $h$ of the following symmetric matrix. Its diagonal at $C_i,W_i$ is $-d_i,-1$. Its edges are $\kappa_i$ on $C_i,W_i$ and $\sqrt{d_i d_j}/18$ on neighbouring centres. These are exactly the rates transporting the polygon versus zero-point distinction in (32). Preserve the higher harmonics by the corresponding interpolated block in (32). At each $W_i$ subtract from the same-letter block on $w$ and all higher harmonics

$$
 P_i I,\qquad P_i=\kappa_i^2 h r v^2/J , \tag{I2}
$$

where $J$ is a large fixed positive integer. This small subtraction will agree to leading order with a change on all four nonconstant target coordinates there.

On a list of $U$ coordinates write $F=\operatorname{diag}(r_j)$ for positive rates close to $Jr$, and $G=(F-I)^{-1}$. On each list and its $U_0$ when present use the symmetric blocks

$$
 H_{UU}=I-hF,\qquad H_{U,U_0}=h\kappa_i b,\qquad
 H_{U_0,U_0}= B_{d_W,d_W}-h q_0,\qquad q_0=\kappa_i^2 b^*G b .
 \tag{I3}
$$

Duplicate these blocks on the signs reversed on type three. Give unused signs and their reversed copies diagonal $1-hJr$. For each end $i$ of the edge $0,3$ connect its coupled $U$ list to $w$ at the other end, for both choices $C$ and $W$ there. Use column $-\chi h^j p'$ where $j$ is the distance between the letters in the square with the $C,W$ edges attached. Use $-\chi h^j/e_0$ for a link from $U_0$ to the corresponding $w$, again with the distance of its endpoints. Include the transposes. These links have no reversed-sign duplicates. Take $\chi$ sufficiently small after $e_0$ has a positive lower bound. The column $p'$ will obey $(p')^*p=1$.

Write $H_0$ for the block on $U,U_0,w$, including (I2) on $w$. The reversed signs, unused signs and higher harmonics do not enter this block. As in (H6) its fast eigenvalues are tuned to $z^j$ with different indices $j=J+1,\ldots,J+16 n_*$. The $r_j$ use the same indexing. On an uncoupled list set $r_j=(1-z^j)/h$ exactly.

### I.2. Choosing the columns at leaves and waits

As before use (G3), (E5), with $X_0=-Y_0^*$. On the list for $x$ at $i$, $Y_0$ has only three blocks of columns, for $L_i,D_i$ and the one coordinate $x_W$ at $W_i$. Suppress $i$. Write $f=Q_{x_C,L}$, $R=Q_{L,D}$, and $M$ for the diagonal of leaf exit rates. Thus $R$ is positive diagonal, $R^2=M/2$, $Q_{LL}=-M$, $Q_{DD}=-I$. Write $c_L,c_D$ for the restrictions of the unit to these lists in orthonormal coordinates. We have $c_D=R c_L$ and $f c_L=0$ since the total rate to local leaves is constant. Choose a row $g$ supported on a leaf with $g_1=0$ in Section 5's permutation notation, scaled to $g c_L=1$. Both types two and three have positive rate to this leaf.

For an individual row of the list put $X=r_j$, $G_X=(X-1)^{-1}$. Define

$$
 \begin{aligned}
 l&=-a p_j f[XI-M-G_X R^2]^{-1},\\
 L_0&=l-\frac{l(c_L-G_X R c_D)}{g(c_L-G_X R c_D)}g,\qquad
 D_0=-G_X L_0 R,\\
 R_2&=-(M+I)R,\qquad E_2=I+R^2,\\
 L'_1&=a p_j f/2,\qquad
 D'_1=-G_X\big[L'_1 R+(a/2)p_j f R+(L_0 R_2+D_0 E_2)/2\big],\\
 b_1&=-\frac{L'_1 c_L+D'_1 c_D}{g(c_L-G_X R c_D)},\qquad
 L_1=L'_1+b_1 g,\qquad D_1=D'_1-G_X b_1 g R,\\
 D_2&=a p_j f R/6,\qquad L_2=-(D_2 c_D)g .
 \end{aligned} \tag{I4}
$$

Use the rows together to form

$$
 Y_L=L_0+hL_1+h^2L_2,\quad Y_D=D_0+hD_1+h^2D_2,\quad
 Y_W=-\kappa_i G(a p-a_0 b).
 \tag{I5}
$$

All inverses exist for large $r$. At each order $L_j c_L+D_j c_D=0$. The leading uncorrected row $l$ is $-a p_j f/X+O(v/r)$, and its correction is $O(v/r)$ by $f c_L=0$. Also $b_1,D_1=O(v)$. Thus $Y_L=-a F^{-1}p f+O(v/r+ha)$, $Y_W=O(v)$, $Y_D=O(v/r)$ since $hr\le b_*$. The exact row identities needed below are

$$
 \begin{aligned}
 (F-I)D_0+L_0R&=0,\\
 (F-I)D_1+L_1R+(a p f R+L_0R_2+D_0 E_2)/2&=0 .
 \end{aligned} \tag{I6}
$$

Moreover $F L_0-L_0M+D_0R+a p f$ has size $O(v)$ and is supported on the single leaf chosen for $g$. Indeed it vanishes for the rows $l,-G_X l R$ before the correction and the matrix multiplying $g$ is diagonal. The vanishing constant and the support condition serve different purposes. The former preserves stationarity and the latter confines a larger error to an allowed leaf.

### I.3. Simultaneous choice of directions and speeds

At a coupled list we impose a finite collection of rational cancellation identities. The following description fixes the number of sign coordinates without knowing the slow eigenvalues in advance. In the variable $X$ include the following strictly proper rational functions, removing constant scalar factors and the factor $p_j$ from the corresponding rows.

- Include all components of $L_0,D_0,b_1,D_1$ in (I4), and $1/(X-1)$.
- Include the components of $L_0$ after multiplication by $X/(X-1)$, and by any further power $1/X^i$ for $0\le i\le4$. Include also the components of $L_0/X^i$ in this range.
- For each function so obtained include its product with $1/(X-\lambda)$ for every slow eigenvalue $\lambda$ of $(I-H_0)/h$.

These forms suffice in I.5. Use the product of all denominators, clearing the explicit factors in (I4) even when a cancellation is possible. Take the same list across the finitely many coupled directions. The monic product $D$ has bounded roots and fixed degree $d_0$, since the number of slow eigenvalues is the number of $w,U_0$ coordinates, independent of the list length. In particular $g(c_L-G_X R c_D)$ tends to one and its possible zero is bounded. Take $n_*\ge d_0+3$.

Use $b$ of a fixed positive direction. With $\widetilde D(X)=X^{n_*-1-d_0}D(X)$ choose the unit column $p$ and a bounded column $p'$ by

$$
 \begin{aligned}
 b^*F^l\widetilde D(F)^{-1}p&=0\quad(0\le l\le n_*-2),\qquad b^*p=e_0>0,\\
 (p')^*p&=1,\qquad (p')^*G b=0,\qquad
 (p')^*F^l D(F)^{-1}p=0\quad(0\le l<d_0).
 \end{aligned} \tag{I7}
$$

For the first line the Vandermonde cofactors give nonzero components of alternating sign in order of the $r_j$. The remaining scalar $b^*p$ cannot be zero because $\widetilde D$ is monic of degree $n_*-1$. In the second line $p$ and the $d_0$ columns with denominator $D$ are independent by polynomial degree. If $G b$ were in their span, multiplying by $D(r_j)/p_j$ in each row would give a polynomial of degree at most $d_0$ alternating sign at $n_*$ points. This is impossible. After scaling the variable to $X/r$, the polynomials $D(r y)/r^{d_0}$ approach $y^{d_0}$ uniformly on the fixed positive range of $y$. The scaled nodes are close to distinct integers for small $\gamma$ and large $r$. The same independence holds at the limits. Thus with $b$ fixed, $e_0$ stays bounded away from zero and the minimum-norm $p'$ is continuous and bounded. The magnitude of $b$ can be made small with its direction fixed without changing either normalized direction. In an uncoupled list any fixed unit $p$ suffices.

To tune the speeds include ordered slow eigenvalue candidates as extra variables in the fixed point argument of H.3. Use a common closed bounded interval enclosing the slow block with room to spare. With these variables and the $r_j$ compute (I7), then $H_0$. The new slow variables are the ordered actual slow eigenvalues of $(I-H_0)/h$, continuous even at coincidences. The fast variables update as in H.3. For small $b,\chi$ and large $r$, the bounded off-diagonal blocks and separated fast diagonal keep the slow spectrum inside the chosen interval and move the fast values by $O(1/r)$. The argument on the product of the intervals and the closed ordered simplex therefore applies. Repeated slow values simply contribute repeated factors in $D$.

In particular both $b^*$ and $(p')^*$ kill every column $t(F)p$ for the prescribed proper functions $t$. At the coupled lists this gives

$$
 \begin{aligned}
 b^*Y_L&=a_0 h f/2+O(a h^2),& b^*Y_D&=a_0 h^2 fR/6,\\
 \kappa_i b^*Y_W&=a_0 q_0,& (p')^*Y_W&=0,\qquad (p')^*Y_D=O(a h^2).
 \end{aligned} \tag{I8}
$$

If the extra factors $1/(X-\lambda)$ were included for $t$, the column $t(F)p$ has zero projection on the slow subspace. In fact the fast coordinates of a slow eigenvector are obtained by multiplying its other coordinates by the coupling into the list and then by $-(F-\lambda I)^{-1}$. The coupling uses only the columns $b,p'$.

### I.4. Interpolating the sampled powers and their endpoint factors

We need the following extension of (H7), with the same bounds on dimensions, coefficients and counts. For $q(y)=h/(1-y)$ we can impose simultaneously

$$
 z^{bk} q(z)^i=\sum_p b_p A_p^* Z_p^{bk} q(Z_p)^i D_p,
 \qquad b=0,1,\ldots,\qquad 0\le i\le4 .
 \tag{I9}
$$

Here $A_p,D_p$ are real unit vectors as in G.2. In particular $\|q(Z_p)\|\le 2/L$ for small $\rho$.

Use the dimensionless rates $l$ of H.3 and the same sequence of increments. At a rate $l'$ put $L'=l'/\tau$. Use five points

$$
 y_a=(1-h L')\exp(2\pi i k_a/k),\quad
 k_a=a\lceil c l'\rceil\lceil t/\tau\rceil,\qquad 0\le a\le4.
$$

For sufficiently small fixed $c>0$ and large $l_0$, the points lie within $\rho h L'/8$ of $1-h L'$ and are separated by a fixed positive multiple of $hL'$. The five numbers $L' q(y_a)$ are then bounded and separated since $|1-y_a|\asymp hL'$. Lagrange interpolation at $L'/r\le1$ gives bounded weights $c_a$ with $\sum c_a q(y_a)^i=r^{-i}$ for all five powers. At the initial rate use this combination, multiplying by the common sampled power there. It is important that the prescribed inverse moments already use the **final** rate $r$.

For the increment from $l$ to $l'$ use one complex upper bidiagonal matrix for each $a$ with diagonal

$$
 w_0=y_a,\qquad
 w_b=(1-hL)\exp(2\pi i(k_a+b\lceil t/\tau\rceil)/k)\quad(1\le b\le m)
$$

and superdiagonal $\delta_1 hL$, choosing an integer $m>4$ with $\beta m\ge12$. These nodes are distinct. Choose $\delta_1$ small and $l_0$ large after the dimension, so (H7) holds. Put $P_a(y)=((1-y)/(1-w_0))^4$. Its value on the matrix is bounded by a fixed constant. For any polynomial $f$, apply the top-right-entry calculation of G.2 to
$f(y^k)q(y)^i P_a(y)$. We may first subtract $f((1-hL)^k)$ from $f(y^k)$ because $q(y)^iP_a(y)$ is a polynomial of degree at most four. The only remaining nonzero nodal value is at $w_0$. Multiplication of the matrix entry by

$$
 c_a\prod_{b=1}^m (w_0-w_b)/(\delta_1 hL)^m
$$

gives $c_a q(y_a)^i[f((1-hL')^k)-f((1-hL)^k)]$. Each numerator factor has size $O(hL l^{-\beta})$, giving the coefficient decay. Sum over $a$ and telescope. Pass to real coordinates by taking real parts, incorporating $P_a$ into the input column and the complex phase into the output row and normalizing the two. Zero terms can be omitted. Using monomials $f$ proves (I9).

### I.5. Endpoint functions for the second leaf step

For each level let $w_*=(I-Z_p)/h$. In expressions with a scalar variable $w_*$ the reference value is $r$. The symbol $w$ without a subscript continues to denote the polygon contrast. For a fast row $X=r_j$ put

$$
 \psi(y)=\frac{\log(1-\gamma y)}{\log(1-\gamma)},\qquad
 c=\psi(X/r),\qquad T_w=c w_* .
 \tag{I10}
$$

Thus $c$ is bounded above and away from zero and $c=X/r+O(\gamma)$. Retaining the whole logarithm in this coefficient lets the estimates below apply on both sides of $r=h^{-1/2}$.

Take $b_0=c_L+R c_D$ and a fixed row $g'$ with $g'c_L=1,\ g'b_0=0$, possible since $R^2$ has distinct diagonal entries and $c_L>0$. For the row of $Y_L$ in (I5) define

$$
 \begin{aligned}
 u_1&=-(1-1/(cr))^{-1}Y_L(I-b_0g'/(cr)),\\
 V(w_*)&=u_1 R/T_w+(u_1 b_0)g'R/T_w^2,\\
 \mathcal L(w_*)&=-(T_w-1)V(w_*)R^{-1},\\
 \mathcal D(w_*)&=V(w_*)+D_*,\qquad D_*=Y_D-V(r).
 \end{aligned} \tag{I11}
$$

The inverse in $u_1$ is a scalar. These expressions are polynomials of degree at most two in $1/w_*$. They are applied entry by entry as matrix functions on the interpolation coordinates. The identity $g'b_0=0$ gives $\mathcal L(r)=Y_L$. Also
$\mathcal L(w_*)c_L+V(w_*)c_D=-u_1 c_L$,
so adding $D_*$ makes the combined rows annihilate the constant for every $w_*$. By (I6) and $cr=X+O(hr^2)$,

$$
 D_*=Y_D+(cr-1)^{-1}Y_LR=O(hv).
$$

Indeed the inverse changes from $(X-1)^{-1}$ by $O(h)$, and $Y_D+G Y_LR=O(hv+h^2a)=O(hv)$. Therefore

$$
 \|\mathcal L\|\le C v,\qquad \|\mathcal D\|\le C v/L,\qquad
 \|\mathcal L R+(T_w-1)\mathcal D\|\le C h L v . \tag{I12}
$$

Use the blocks $\mathcal L,\mathcal D,Y_W$ for each row, multiplied on the right by $D_p\sqrt{|b_p|}$ to obtain $Y_p$. For $X_p$ interchange the list and target indices and multiply the **same matrix functions** on the left by $\operatorname{sign}(b_p)\sqrt{|b_p|} A_p^*$. The interpolation matrices are not transposed. Before routing, take $H'=H_0 P_s\otimes I+\sum_j P_j\otimes Z_p^j$ with the projections for the present $H_0$. For any sampled word the interior contributes a polynomial in $Z_p^k$. The two endpoint factors contribute powers of $q(Z_p)$ of total degree at most four. They commute on that factor. Thus (I9) gives (G3) after summing the copies and using $X_0=-Y_0^*$. All maps kill the unit in the required direction.

We next specify some directions to which a smaller link bound applies. In (I11) replace $c$ by $X/r$, replace $Y_L$ by $L_0$, and retain only $V(w_*)$. At each centre let $E$ be the span of the images of its two coefficient matrices for $1/w_*,1/w_*^2$ on the fast rows. Take direct sums across centres and tensor with the interpolation coordinates when needed. Denote its projection by $P_E$. Put $A=(I-H_0)/h$ and let $J_0$ be its block from the fast coordinate space $U$ to all other coordinates. Here $U$ is the span of the original fast signs and can differ from the fast eigenspace. By I.3 we have

$$
 J_0 P_E=0,\qquad P_s P_E=0,\qquad A P_E=F P_E,\qquad
 \|(I-P_E)\mathcal D(w_*)\|\le C v\gamma/L .
 \tag{I13}
$$

For the first three identities, in the replaced formulas $cr=X$ and the factors $1/c,1/c^2$ add just powers of $r/X$. The additional factors in $u_1$ are $X/(X-1)$ and $1/X$. These are precisely the prescribed functions when multiplied by components of $L_0$. The uncoupled lists are already invariant. For the bound use $c-X/r=O(\gamma)$, $Y_L-L_0=O(v\gamma)$ and $D_*=O(hv)$ with $hL\le\gamma$. This estimate uses no inverse bound for a basis of $E$.

### I.6. Compression to the original fast rows

A bound on $H'-I$ alone would give an error of order $h v$ at the extra leaf step. We show

$$
 \left\|\left[\frac{(I-H')_{UU}}{h}
        -\operatorname{diag}_j(\psi(r_j/r) w_*)\right]\mathcal D(w_*)\right\|
       \le C h L v . \tag{I14}
$$

The subscript $UU$ denotes orthogonal compression. For every fast eigenvalue $\lambda_j=(1-z^j)/h$ of $A$, $\psi(\lambda_j/r)=j$. Since $Z_p=I-hw_*$ with $\|w_*\|=O(L)$, spectral decomposition gives

$$
 (I-H')/h=\psi(A/r)\otimes w_*+
   (A P_s)\otimes I-(\psi(A/r)P_s)\otimes w_*+O(h L^2).
$$

The last term after multiplication by $\mathcal D$ is $O(hLv)$ by (I12). The two slow terms compressed to $U$ have norm $O(1/r^2)$, since $\|P_s|_U\|=O(1/r)$ by the separated fast diagonal, $A$ is bounded on the slow space and $\psi(A/r)=O(1/r)$ there. They kill $E$, so their contribution is at most $C v\gamma/(L r^2)\le C h L v$.

For the remaining term,

$$
 \|[\psi(A/r)]_{UU}-\psi(F/r)\|\le C\gamma/r^2 .
$$

Indeed in a power of $A/r$ all products contributing to the difference contain at least two off-block factors, each $O(1/r)$. For the $m$th power their sum has norm at most $C_0^m/r^2$ with $C_0$ fixed. The linear coefficient cancels and the power series of $\psi$ has coefficients bounded by $C\gamma^{m-1}/m$ for $m\ge2$. Take $\gamma C_0<1/2$. Multiplication by $w_*\mathcal D$ costs only $O(v)$. This proves (I14). The estimate holds in reverse for the left factors of I.5 by the symmetry in the original indices and commutation of all functions of $w_*$.

### I.7. Links involving waiting letters

Use graph distance between the $C,W$ letters. Only $0,3$ have coupled fast lists, and their centres are adjacent. We use $\xi$ for arbitrarily small constants in the sense of H.4. For distinct letters at distance $d$, let $b$ be the number of endpoints in $U$ and $e$ the number in $E$, working in bases adapted to $E$ within each centre. For $b\ge1$ we have the routing bound

$$
 |H'_{ij}|\le \xi h L^{1-d}(L/r)^b\gamma^e .
 \tag{I15}
$$

For $b=0$ the bound applies at distance at least two. We justify the needed tail estimates, including the improvement for $e>0$.

In $A$ every link of length $d\ge1$ has size $O(h^{d-1})$. For a link involving a fast coordinate the constant can be made small by the choices of $b$ in (I3) and $\chi$. Below the vector $b$ in (I3) is distinct from the endpoint count. The expansion used in H.4 gives a fast unit eigenvector, led by a coordinate at $C_i$, with tails bounded by $\xi/r^d$ at distance $d\ge1$ and $\xi/r^2$ at the other coordinates of $C_i$. There are stronger estimates at a few positions.

- From a coupled list the only direct destinations are its own $U_0$ and the opposite end's two $w$ coordinates. Thus the $w$ of its own $C_i,W_i$ require total lengths at least two and three, respectively. All $w$ coordinates at waits have tails $\le\xi/r^2$.
- The other coupled centre's $U$ coordinates have tails $\le\xi/r^3$, since the two lists have no direct edge or common immediate neighbour. Its $U_0$ needs length at least four. Indeed it is reached either through that centre's $U$ or from a $w$ at the first centre or its wait, with at least two further units of length.

These are weighted lengths, counting a factor $O(h^{d-1}/r)$ as at most $C/r^d$. The eigenvector expansion sums the longer products by the fixed-dimensional geometric bound of H.4. For $e=0$ use this bound in
$H'-H_0\otimes I=\sum_jP_j\otimes(Z_p^j-z^j I)$.
For $b=0,d\ge2$ the change is at most $\xi h/r^{d-1}$ and the old term is $O(h^d)$, giving (I15) for small $rh$. For $b=1,d\ge2$ the change and original entry satisfy the same estimates with small coefficients, hence are bounded by $\xi h L^{2-d}/r$. At distance one use the slow projection at the $U$ endpoint and the fast factors $Z_p^j-I$ as in H.4. For two $U$ endpoints at different centres only the coupled lists can interact. They have distance one and the product of fast eigenvector coordinates is at most $\xi/r^3$. Project the slow term on both sides as in H.4.

For $e>0$ use instead

$$
 \begin{aligned}
 H'-I&=-h\big[A\otimes (w_*/r)+A P_s\otimes(I-w_*/r)\big]
       +\sum_j P_j\otimes E_j,\\
 E_j&=Z_p^j-I+(1-z^j)w_*/r,\qquad \|E_j\|\le C h^2 r L .
 \end{aligned} \tag{I16}
$$

The first term is zero across letters by (I13). For one fast endpoint the last sum is at most $C\xi h^2 L/r^{d-1}$, which suffices. For two fast endpoints use the product bound $\xi/r^3$. If both endpoints are in $E$, expand once more. With $\theta_j=(1-z^j)/(hr)$,

$$
 E_j=\tfrac12 h^2 r\,\theta_j(\theta_j-1)(w_*^2/r-w_*)+O(h^3r^2L).
$$

On $E$ the sum of $\theta_j(\theta_j-1)P_j$ agrees with $A^2/r^2-A/r$ by (I13). Both $A$ and $A^2$ vanish between the two fast lists, since they have no common neighbour. The remaining bound $C\xi h^3 L/r$ suffices for the required $\xi' h^3 L^2$. This proves (I15). Within one centre the block from $U$ to coordinates outside $U$ has size $\le \xi h/r$, and restricted to $E$ at most $C\xi h^2 L$ by (I16). The reverse bounds are the same.

For each real coordinate of $w$ at a centre and each $U_0$ at a wait, apply the slow-space subtraction of H.4 of size $\delta\tau h$ to its projected vector. Place the new coordinates at a neighbouring centre for a $w$ and at its own parent for $U_0$. Do not subtract at $w$ on a wait. The slow additions have links of size at most $C\sqrt\delta h$ and loss comparable to $\Lambda_0 h/\tau$. Their off-site tails obey (I15). Indeed $P_s e_i-e_i$ for an old slow coordinate is a sum of fast eigenvectors times their coordinate at $i$. At distance $d\ge1$ it has size at most $\xi/r^d$, and at the original letter at most $\xi/r^2$ away from a fast endpoint. Each new letter is placed one edge from the old one. A link using one tail and shifted by an edge thus costs at most $\xi h/r^{d-1}$ at the new distance $d\ge2$. At a fast endpoint the additional required $1/r$ for $d=1$ follows from the fast projection of the old slow coordinate. All terms touching $E$ are zero by (I13). In (I14) the new $UU$ change divided by $h$ has norm $O(\tau/r^2)$ and annihilates $E$, so the estimate persists.

Here are the more precise estimates within a parent, on the original coordinates after these additions. In this display $T_{CC},T_{WW},T_{CW}$ denote entries of $T$ at that parent, multiplying the identity on interpolation indices.

$$
 \begin{aligned}
 H'_{w_C,w_C}&=T_{CC}I-\delta h\tau I+O(\xi h\tau),\\
 H'_{w_W,w_W}&=(T_{WW}-P_i)I+O(\xi h\tau^3),\\
 H'_{U_0,U_0}&=T_{WW}I-\delta h\tau I+O(\xi h\tau),\\
 H'_{w_C,w_W}&=T_{CW}I+O(\xi h\tau^2).
 \end{aligned} \tag{I17}
$$

The same bounds apply to transposed positions. At a wait the link between $w_W$ and $U_0$ is $\le\xi h\tau^3$. From $w_C$ to the local $U_0$ it is $\le\xi h\tau^2$. To check the exponents, changes from replacing fast eigenvalues cost $O(hr)$ times the product of the two eigenvector tails. Two wait $w$ coordinates give at most $C\xi h/r^3$. At the same wait, a $U_0$ tail of order $1/r$ is paired with the **own** $w_W$ tail of order $1/r^3$, and the other fast list has only a $1/r^4$ tail at that $U_0$. Between $w_C,w_W$ the two powers are at least one and two, and between $w_C,U_0$ they total at least three. For $U_0$ itself, $hq_0=O(\xi h/r)$ and $B_{d_W,d_W}-T_{WW}=O(h^4)$ since the first three steps confined to a returning wait retain the coordinate. The slow subtractions on other coordinates use the same products with a smaller coefficient. The slow addition at a centre links to its own $w_W$ by at most $\xi h/r^3$ because the projected off-diagonal uses a $w_C$ or $U_0$ tail paired with the $w_W$ tail. Now $1/r=\tau/u$ gives (I17). Retaining the whole $T$ avoids discarding terms of order $h^2$ when the available bound is only $h\tau^3$.

### I.8. Routing to single edges and splitting a pair

Move entries at distances at least two as in H.4. Also route every interletter entry touching $U$ through an added coordinate within that endpoint's centre. Use a basis separating $E$ and its orthogonal complement within the fast space at each centre. For the link at this extra end prescribe size $hL^2/r$ and on $E$ size $h^2 L^2$. These differ by the factor $\gamma$. All other prescribed sizes are $h$. Thus (I15) is exactly the product bound for H.1. The intermediate letters on shortest routes are all centres. The additional coordinates have loss comparable to $2J h L$ and all routed links have arbitrarily small coefficients relative to the prescribed sizes. The finite dimension and frequency choices of H.4 apply unchanged with the new fixed number of initial coordinates.

There is one special edge. A $U$ list and the $w_W$ of its own wait have coefficient at most $\xi h/r^2$ by the own-wait tail and the absence of a direct link. On $E$ it is also bounded by $\xi h^2$ by (I16). Route this edge through one group at $C$. Its link to $w_W$ can have size $\xi' h$, and its link to $U$ can use $\xi' h\min(\tau,L/r)$, with the further bound $\xi' h^2 L$ on $E$. Indeed the product divided by $hL$ allows $h\min(\tau/L,1/r)$ before the small coefficient, and in the restricted case also $h^2$. These suffice since $r^{-2}\le\tau/L$ and $r\ge1$. For a route to a different parent the added groups at the $U$ and $w_W$ ends are distinct. Between them there is at least one centre edge.

Call the new matrix $H_p$. Its $U$ rows and columns have support only at the same centre. Restore the original basis in $U$. Its same-centre $UU$ blocks retain the old values, differing from $\operatorname{diag}_j Z_p^j$ by $O(\xi h/r)$ by the fast tails. The diagonal losses are comparable to $JhL$, and off-diagonals in those blocks can be made smaller than any fixed multiple of $hL$. The remaining local links from $U$ have size at most $\xi h L^2/r$, or $\xi h^2 L^2$ on $E$. In particular the weaker $O(\xi h/r)$ bounds at $w_C$ and slow additions use the improvement on $E$ from (I16) or the exact zero of (I13) as appropriate. For the estimates on $\mathcal D$ we have

$$
 \|h\mathcal L R+(I-H_p-hI)\mathcal D\|\le C h^2 L v .
 \tag{I18}
$$

Here the columns are extended by zero off $U$, before contraction with the endpoint vector. Restricting (I14) to the same-centre blocks suffices since the functions for a given parent are supported there. Together with (I12) it gives the result within $U$. Outside $U$ use
$C[h^2L^2(v/L)+(hL^2/r)(v\gamma/L)]\le C' h^2 L v$
by (I13). The same proof applies in the reverse direction. We need no commutation of the new links with $w_*$.

At a parent call the corresponding $w_C,w_W$ at a level a **pair** of groups, one at each letter. A $U_0$ at a wait will have a separate group. All further groups for signs are at centres. A final link of order $h$ to $w_W$ from a new routing coordinate could overwhelm the small probability available for an unmatched sign. Use the following arrangement for **only** the new coordinates immediately adjacent to $w_W$ on each routed edge. They are at its own centre and assigned to its paired $w_C$ group. Each new block has a link to this particular $w_W$ in only one direction, by (H2). A route between different waits uses different added blocks at its two ends.

Split each of the two signs in that $w_C$ group into the same number of equal points, one more than the number of real coordinates to be placed there. In the conditional probability within a sign use orthonormal mean-zero functions $f_j$. Write $\sigma=\pm1$ for the group's sign. Use $\sigma f_j$ for the new coordinates. Keep $f_j$ without the sign for the following last operation, performed after all other changes. Put on these unsigned functions the same internal diagonal blocks as on $\sigma f_j$, with the same rotations. For a link with the sign $\sigma'$ of $w_W$ add the same directed link on $f_j$ using in place of that sign the normalized indicator of the $w_W$ group. If its full mass is $m$, replace this indicator by

$$
 \mathbf1_{\rm group}/\sqrt m-\sqrt m\,\mathbf1_{L_i}/\pi(L_i)
 \tag{I19}
$$

to annihilate constants. The corresponding term now has factor $1+\sigma\sigma'$ and is zero for opposite signs. The correction at the leaves has density $O(\xi h)$ since the two group masses have bounded ratio, as specified in I.10.

For each added block the unsigned coordinates are connected to the previous space only in one direction. Their internal blocks do not connect different directed routes. Ordering the unsigned blocks with incoming links first, the previous space second and the unsigned blocks with outgoing links last gives a block triangular operator, with the choice of order reversed if one uses the opposite matrix convention. Every letter projection preserves these spaces. Both unit identities and all words between constants are unchanged. In the paired group itself the contributions from $f_j$ and $\sigma f_j$ cancel across opposite signs. Within each sign their common loss $2JhL$ gives positive density of order $hL$ divided by group mass on distinct points. Indeed the projection onto the mean-zero functions of the subpoints equals identity minus averaging. The errors in diagonal losses and plane rotations use a sufficiently small fraction by the frequency choice in (H4), since the number of subpoints is bounded. The other links out of those blocks use adjacent-centre entries of size $\xi h$ or the special local $U$ link of size $\xi h\tau$ just proved.

### I.9. Why the quadratic subtraction has a useful sign

Let $Z=XHY$ on the ordinary and copied sign systems. It is supported separately at each parent on $L,D$ and the four $x_W$ coordinates. This follows from the locality of the $UU$ blocks after routing. It is symmetric. In fact the same-centre $UU$ blocks before routing have symmetric first-factor coefficients times functions of $w_*$, including the symmetric slow subtraction. Routing preserves those blocks. With the endpoint convention of I.5 the functions commute on the interpolation factor and reversing the two target indices gives the same scalar after applying $A_p^*,D_p$. The ordinary term is symmetric by (I3).

Write $f$ now for the four rows $Q_{x_C,L}$ together. For any prescribed small $\rho_1>0$ we can ensure

$$
 \begin{aligned}
 Z_{WW}&=P_i(I+O(\rho_1)),&
 Z_{WL}&=(P_i/\kappa_i)(f+O(\rho_1)),\\
 Z_{WD}&=(hP_i/(2\kappa_i))(fR+O(\rho_1)),\\
 Z_{LL}&=O(P_i),& Z_{LD}&=O(hP_i),& Z_{DD}&=O(h^2v^2).
 \end{aligned} \tag{I20}
$$

Use $XY=0$ to write $Z$ as $hY_0^* F Y_0$ on the ordinary lists minus the corresponding sum using $(I-H_p)_{UU}$ between the copied endpoints, with the signs of $b_p$ in that sum. Away from the $D$ columns the copy sum is at most $C h v^2\sum_p |b_p|L\le C h v^2/\tau$. Its ratio to $P_i$ is at most $C J/u$, small when $U_*$ is large after the interpolation constants. In the ordinary term make $F/(Jr)$ close to identity by first choosing $J$ large relative to the number of rows, then $\gamma$ small and $r$ large. In (I5) the column $p$ is a unit vector and $e_0 b$ is small. Thus the $WW$ and $WL$ products give the stated leading coefficients. For example $Y_W$ and $Y_L$ at leading order are $-\kappa_i v p/J$ and $-v p f_x/J$ in each list, with errors arbitrarily small relative to $v/J$. This uses the freedom to decrease $hr$ after fixing $J$.

At the $D$ endpoint, add $h Y_L R-hY_D$ to $(I-H)Y_D$ in the same signed sum, using the appropriate copied endpoint functions. This changes the total by zero because these are combinations of columns of $XY$. By (I18) the copied part then costs at most $C h^2 v^2/\tau$, or $C h^2 v^2$ with a left $D$ endpoint, using the extra $1/L$ in (I12). On the ordinary rows, (I6) gives

$$
 h[(F-I)Y_D+Y_L R]=-(a h^2/2)p f_x R+O(h^2 v+h^3ra).
$$

The error relative to $a h^2$ is $O(1/r+\gamma)$. Multiplying by the negative leading $Y_W^*$ gives the positive coefficient in $Z_{WD}$. The other two bounds use $\|Y_L\|\le C v,\ \|Y_D\|\le C v/r$. This proves (I20). Bounding the two $D$ contributions separately before the zero addition would lose the required power of $h$.

We check the ordinary entries before restoring auxiliary mass. Compare with (32) at $h$, redrawing the type-two and type-three signs on every move. Densities here are relative to stationary destination mass. Fixed letter factors are harmless except when matching leading coefficients. For different parents let $j$ be their square distance plus the number of steps from either endpoint to its own parent, zero for $C$, one for $W,L$, two for $D$. The positive paths in G.6 give $c h^j$, except at neighbouring parents with two type-one centre or wait endpoints, where the uniform bound is $c h^{j+2}$. Indeed the wait edges transport the coordinate, and the detour through a different type costs two extra steps. For one parent, the bounds within $C$, between $C,W$, and within $W$ are respectively $c h^2,c h^3,c h^4$ on distinct sites, in addition to any direct contribution. At $C$ to $L,D$ we have $c h^3,c h^4$ even when the leaf has zero direct rate. At $W$ to $L,D$ the corresponding bounds are $c h^4,c h^5$. Between distinct leaves or their waits the bounds are $c h^2,c h^3,c h^4$ according to the number of waits, by choosing a type common to the two permitted sets. These statements concern the positive part before the first-harmonic correction, as in G.6.

**The linear terms.** Use the rotation of the target coordinates and $Y_0 B-H_0Y_0$ together with its transpose. We detail the potentially larger errors.

- At $C$ to $L$ the first coefficient is $h(a p f+F L_0-L_0M+D_0R)$. Its $O(hv)$ residual occurs only at the leaf selected in (I4). On types two and three there is a direct strictly positive contribution there. On type one the $U$ value is $O(a)$ so this residual is $O(hva)$. The remaining errors have size $O(h^2(ra+a+v)+ha^2)=O(\epsilon h^3)$ by expansion of $B$ and the rotations.
- At $C$ to $D$ the first two orders, before rotation remainders, are

$$
 h[(F-I)Y_D+Y_LR]+(h^2/2)[a p fR+Y_LR_2+Y_D E_2].
$$

The order $h$ and $h^2$ coefficients vanish by (I6). The rest is $O(h^3(ra+a+v)+a^2h^2)=O(\epsilon h^4)$. These expansions follow from $Q_{L,D}=R$, $(Q^2)_{L,D}=R_2$, $(Q^2)_{D,D}=E_2$ and $(Q^2)_{x_C,D}=f_xR$.
- At $W$ to $L,D$ the rotated sign at the wait gives respectively
$a_0\kappa_i h^2f/2-h\kappa_i b^*Y_L$ and
$a_0\kappa_i h^3 fR/6-h\kappa_i b^*Y_D$.
Their leading terms cancel by (I8). Taylor remainders and higher powers of the angle leave $O(\epsilon h^4),O(\epsilon h^5)$, respectively, since $a\le\epsilon h$.
- Between $C,W$ use $(F-I)Y_W=-\kappa_i(a p-a_0 b)$ and $a_0=a b^*p$. This cancels the potentially large sign-to-contrast terms in both positions. The rest is $O(h^2(a+v)+ha^2)=O(\epsilon h^3)$. The unrotated sign transfer $h\kappa_i b$ and its reversed copy cancel between different types. Within a matching type the direct $h$ term absorbs them by smallness of $b$.
- At $C$ the unrotated losses on same-type signs give positive mixing, of order $Jrh$ on distinct signs of a single type. This follows by summing the Walsh projections, which give identity minus averaging there. On different types the reversed copies cancel. Since the sign count precedes the choice of $J$, the deviations from a common loss use only a small fraction of the mixing. The remaining changes have size $O(arh+h v)=O(\epsilon h^2)$.
- At $W$ the largest contrast-to-sign coefficient is $h(a_0 q_0-\kappa_i b^*Y_W)=0$. Indeed in the plane $d_W,U_0$ the original two diagonals differ by $h q_0$ and the linear shear contributes $-h\kappa_i b^*Y_W$ off-diagonal. Undoing the rotation leaves diagonal and off-diagonal changes of order $O(h a_0^2 q_0)$ and $O(h a_0^3 q_0+h^4a)$ respectively. The $h^4a$ bound uses that the $WW$ action is scalar through order three. At these orders every return via $C$ keeps the internal position. Since $q_0=O(\|b\|^2/(Jr))$ and $e_0\le\|b\|$, the first two changes involving $q_0$ use an arbitrarily small fraction of $P_i$ by choosing $b$ small.

**Subtracting $Z$.** At $W$ the sign in the first block of (E5) is minus. By (I20) the four nonconstant target coordinates lose $P_i I$ to small relative error. By (I2) the other nonconstant coordinates of the unsplit space have the same loss. The kernel of their sum of projections is the identity kernel minus one in conditional density. Thus the change adds $P_i$ between different unsplit sites. On two opposite signs of the same split site, the old negative contribution from that projection has bounded size $O(P_i)$, since types two and three each have fixed mass. The two sign diagonals $B_{d_W,d_W}-h q_0$ lose $h q_0+O(h^2)$ relative to the sign baseline $e^{-h}$. For small $rh$ after fixing $b$, this positive mixing overwhelms $P_i$ on opposite signs, and cancels between different types. For the projection estimate the error on four coordinates has size $O((\rho_1+a)P_i)$ in density because these coordinates are uniformly bounded. The higher harmonics use the exact projection identity, independently of $n$. Thus all distinct ordinary $W$ sites retain density at least $c(h^4+P_i)$.

At a given leaf let $b_\ell$ be its rate function in Section 5 before the positive parent multiplier, and $\bar b_\ell$ its strictly positive conditional average. On $W$ the four-coordinate part of $\kappa_i f$ in that column evaluates to a fixed positive multiple of $b_\ell-\bar b_\ell$, since the first edge $W\to C$ keeps the position. For the leaf's wait there is one more positive diagonal factor $R$. Hence wherever $b_\ell\le\bar b_\ell/2$, subtracting $Z_{WL},Z_{WD}$ gives positive density at least $cP_i,c hP_i$, respectively, for small $\rho_1$ and then small $a$. Elsewhere the positive $h^2,h^3$ direct terms suffice since $P_i=O(\epsilon^2 h^3/r^3)$. At $LL,LD,DD$ the remaining bounds in (I20) fit the $h^2,h^3,h^4$ margins. There is no $Z$ on different parents.

**Across parents.** At both ends of the edge $0,3$, if the two endpoints are of type one, (I3) and the links following it give the additional conditional coefficient

$$
 \sqrt2\,\chi a h^j(w(x)+w(y))+O(\chi a^3h^j)
$$

up to fixed positive letter normalization. The formula uses $(p')^*p=1$ at a centre and $a_0/e_0=a$ at a wait. As in (G14) this gives the required positive margin unless both are the zero point, where a direct positive term already exists. It covers the polygon correction when $\Delta_n\le c_1\chi a$. At other adjacent parents a corrected path takes at least two extra steps. At the same or opposite parents the stated detours suffice. When an endpoint has another type, the new direct links cost at most a small multiple of the positive $h^j$.

For the terms through $H_0 Y_0$, an endpoint in $W$ could have cost $O(\chi v)$ times the power for a link from the centre. Such a term at the other parent's $w$ vanishes exactly by $(p')^*Y_W=0$. At $L,D$ the respective factors are $O(v),O(a h^2)$ by (I8), enough for the one or two extra edges there. In $Y_0 B$ any movement to another parent must first return from $W,L$ or $D$ to the original centre. When both endpoints are type one, the rotated $U$ at a centre adds an extra factor $O(a)$ on top of $O(v h^{j+1})$. Direct changes to the two phase coordinates on type-one endpoints have relative size $O(a^2)$ because the unrotated signs vanish there. These bounds fit even the $h^{j+2}$ margins. On other pairs the direct power is sufficient. This completes the comparisons of the ordinary linear terms and $Z$.

### I.10. Group means and a common group at each centre

Use the three copies of H.2 with masses as in (H10), and put $s_0=\sum_p\nu_p$. Conditional on a letter, use masses $\tau\nu_p,\nu_p,\nu_p$ except at a paired group on $W$, where all three are multiplied by $(1+\zeta\tau^2)^2$ with $\zeta>0$ small. Only the first copy carries the signs. Use one group with equiprobable signs for each real coordinate of $H_p$, subject to the split inside a paired group of $C$ in I.8. A group without a sign has one site. At a wait the only groups are paired groups and separate groups for $U_0$ when present. At a centre the groups other than the paired ones are the slow additions and the fast ones ($U$ and the fast additions outside the paired groups). Pad each category as necessary with groups without signs to have the same counts and matching indices across levels. The bounds on these numbers precede the choice of all constants controlling the entries. Add at each centre **one** further group common to the levels, of mass $\tau s_0$. Use the basis of G.4 at each letter with its own ordinary mass $\mu_0(x)=1-\sigma_x$. We have

$$
 \max_x\sigma_x\le C s_0,\qquad \sum_p (1+l)^6\nu_p\le C C_*\epsilon^2\eta^2 .
 \tag{I21}
$$

The symmetric matrix $C_m$ on the group means is the same in each of the three copies, with the common group connected only to their $q$ direction in (H5). Unless specified otherwise, all couplings are at the same level in the same copy. We specify orthonormal entries in both directions.

- Within a letter $x$ put $T_{xx}I+h W_x$. In $W_C$ use diagonal $-\lambda\tau$ at a paired group, $-\lambda/\tau$ at every fast or slow group, and $-\kappa_*/\tau$ at the common group, before the zero-row-sum additions below. In $W_W$ use diagonal $\alpha_W\tau^3/2$ at a paired group and $-\lambda\tau$ at a separate group. Here $\lambda,\kappa_*>0$ are small and $\alpha_W$ is specified below.
- At $C$ put $c_1\tau$ between any two different groups involving a paired group, and $c_1/\tau$ between a slow group and another slow or fast group. The common group is handled separately. At $W$ put $c_1\tau^3$ between different groups involving a paired group and $c_1\tau$ between separate groups. Within all fast groups of $C$ put the complete symmetric mixing with off-diagonals $c_f L$ and zero row sums, including the negative diagonal. Add a further such mixing on fast additions only, with coefficient $c_2 J L$, and on slow additions only, with coefficient $c_2\Lambda_0/\tau$. These additions to $W_C$ preserve the common direction of the fast groups.
- Between neighbouring centres use $c_3 h$ at all pairs of groups at the same level and copy, adding $h\sqrt{d_i d_j}/12$ at corresponding paired groups. Between $C_i,W_i$ use $c_4 h\tau^2$ when either group is paired and $c_0 h$ otherwise. At corresponding paired groups add $(1+\zeta\tau^2/3)T_{CW}$.
- From the common group at $C_i$ to each local paired group of $C_i$ and $W_i$ use respectively

$$
 h B_C\sqrt\tau\sqrt{\nu_p/s_0}\,q_j,\qquad
 h B_W\tau^{3/2}\sqrt{\nu_p/s_0}\,q_j \tag{I22}
$$

for copy index $j$. No other off-diagonals are used.

The subspace given by coefficients proportional to $\sqrt{\nu_p/s_0}$ across levels and to $q$ across copies, constant across the fast groups within each centre, together with the four common group means, is invariant. Indeed the fast mixing kills that common direction and every coupling from other categories to a fast group at that level has the same value. All remaining entries other than (I22) are independent of the level in this restriction. It has bounded dimension and $\|C_m-I\|\le C h/\tau$ there. This explains why the fast group **mean** loss outside the mixing uses $\lambda/\tau$ instead of a multiple of $L$.

In each common group take equal masses on $2+\dim D_i'$ sites and decompose the conditional mean-zero space into a unit line $e_i$ and $D_i'$. Use the triangular matrix (G11) with $C=C_m$ and $C_L=(1-Kh/\tau)I$. Take $V_i$ supported on the paired means with coefficients (I22) using smaller $c_C,c_W$ in place of $B_C,B_W$. Use (G12) on the invariant restriction above with the lines adjoined. Explicitly use the conjugate nodes
$(1-Kh/\tau)\exp(\pm2\pi i b\lceil t/\tau\rceil/k)$.
Their mutual separation is at least $c h/\tau$ for the fixed frequency list and they have equal $k$th powers. The triangular restriction has real eigenvalues. The determinant and adjugate calculation of G.5 gives $D_i'$ of bounded dimension and uniformly bounded $A_i,B_i'$ with $A_i^*B_i'=1$ and $H_m^k B_i'$ on its own line. Only the restriction is needed because $V_i$ belongs to it. Fix $K$ large relative to the dimension and frequency bounds and take $c_C,c_W$ sufficiently small relative to $B_C,B_W$ after the vector bounds are known.

Set $\phi_i=\mathbf1_{W_i}/\pi_{W_i}-\mathbf1_{C_i}/\pi_{C_i}$ and add the shear maps

$$
 X_m=\omega\tau\sqrt{\tau s_0}\sum_i\phi_i e_i^*,\qquad
 Y_m=-\omega\tau\sqrt{\tau s_0}\sum_i B_i'\phi_i^*
 \tag{I23}
$$

for small fixed $\omega>0$. By G.5 this preserves (G3) and $X_m H_m Y_m=0$. The sign and mean systems are different summands in $H$. In (E5) we gain the term
$\omega\tau\sqrt{\tau s_0}\sum V_i\phi_i^*$
and its transpose. Omitting the common subtractions of the group basis for the moment, a paired group sends additional probability to the whole of $W_i$ and subtracts the same amount towards the whole of $C_i$. Its row changes are

$$
 h\alpha_C\tau^2\quad\text{at }C_i,\qquad
 h\alpha_W\tau^3\quad\text{at }W_i,\qquad
 \alpha_C=\frac{\omega c_C}{\sqrt{\pi_{C_i}}},\qquad
 \alpha_W=\frac{\omega c_W}{(1+\zeta\tau^2)\sqrt{\pi_{W_i}}}.
 \tag{I24}
$$

These follow by evaluating the first term of $g_a$ in G.4 and using $q_j/\sqrt{\mu_{p,j}}=1/\sqrt{\nu_p}$ for the three unmodified masses $\mu_{p,j}$. The transpose adds equal stationary density in the reverse positions. The factors in (I24) are bounded above and below by positive constants after their choices.

### I.11. Entry bounds for the group means

Use density times $\sqrt{\pi_x\pi_y}/h$ between letters $x,y$. At $x=y$ first subtract $T_{xx}I$ on the whole letter when considering distinct sites. The constant block before division by $h$ is at least $T_{xx}$, and at a parent and its wait at least $T_{CW}$. To see this, retain in the positive path expansion only the centre and wait moves transporting the polygon distinction. The constant transition includes all types, with the same holding and wait factors and larger centre-edge coefficients.

For a group-mean block with entries $h M_{ab}$ after this subtraction, write
$r_a=\sum_b M_{ab}\sqrt{\mu_b/\mu_a}$ with the corresponding conditional masses, and let $r_b'$ use the transpose. At auxiliary groups $a,b$ the normalized contribution is

$$
 \frac{M_{ab}}{\sqrt{\mu_a\mu_b}}
 -\frac{r_a}{1+\sqrt{\mu_0(y)}}-\frac{r_b'}{1+\sqrt{\mu_0(x)}}
 +O\left(\sum_a\mu_a |r_a|\right).
 \tag{I25}
$$

With one auxiliary endpoint $a$ it is $-r_a/\sqrt{\mu_0(y)}$ plus the same last error. With both endpoints ordinary only that error remains. These are the expansions of the two group basis factors. The error bound also follows using the other letter's transposed row sums. It is $O(s_0/\tau)$ within $C$, $O(s_0\tau)$ within $W$, and $O(s_0)$ on an edge. The fast mixing has zero weighted row sum. The omitted common subtractions from (I24) cost at most $C s_0\tau^2$ for a $C$ row and $C s_0\tau^3$ for a $W$ row. Since $s_0\le C C_*\epsilon^2 h^2\tau^2$, these errors are small even on the scales $\tau^3$ within $W$ and $\tau^2$ between $C,W$.

We specify the available positive bounds before the first term in (I25), using the gains in (I24).

- Inside $C$, at a paired group $-r_a$ is at least $3\lambda\tau/4$ for small $c_1,B_C$. The common group's contribution to $r_a$ is exactly $B_C\tau$. The other groups give $-r_a\ge c/\tau$, including the common group where the sum from (I22) is $O(B_C)$ against the loss $\kappa_*/\tau$. Take $\alpha_C$ small compared with $\lambda$. A paired endpoint then gives at least $c\tau$ and an unpaired endpoint at least $c/\tau$.
- Inside $W$ a separate group gives at least $c\tau$. At a paired group the positive row sum is at most $(\alpha_W/2+C c_1)\tau^3$, paid by the $\alpha_W\tau^3$ increase of (I24). Take $c_1$ small compared with the lower bound of $\alpha_W$. This leaves $c\tau^3$. In both same-letter comparisons, two auxiliary endpoints use nearly half the row costs from each side in (I25) and the full gains or losses from both. The choices fit also with the doubled losses at $C$.
- On $C_i,W_i$ let $T'=T_{CW}/h=\kappa_i+O(h)$. At a paired group the two row costs are

$$
 T'(1+\zeta\tau^2/3)(1+\zeta\tau^2)+O(c_4\tau^2),\qquad
 T'\frac{1+\zeta\tau^2/3}{1+\zeta\tau^2}
      +O((c_4+B_W)\tau^2).
$$

The contributions from (I24) in the units of (I25) are $+\alpha_C\tau^2/\kappa_i$ at the centre and $-\kappa_i\alpha_W\tau^3$ at the wait. Choose $\zeta$ sufficiently small relative to every $\alpha_C/\kappa_i^2$, then $B_W,c_4,\alpha_W$ sufficiently small relative to $\zeta$. Against $T'$ both one-sided comparisons leave $c\tau^2$. If both groups are paired, the average cost is bounded by $T'+O(\zeta\tau^2)$ and the sum of the two changes still suffices. If an auxiliary endpoint is unpaired, its row cost is small, including $O(B_W\tau)$ at the common group. With the other endpoint ordinary or auxiliary the margin is then at least a positive constant.
- On adjacent centres the constant coefficient is $\sqrt{d_i d_j}/6+O(h)$. The row cost at any group is at most $\sqrt{d_i d_j}/12+C c_3$, leaving a fixed positive margin for small $c_3$. Other letter pairs have no group-mean edge. If one endpoint is auxiliary the constant transition supplies at least the power of $h$ for the shortest path between the letters, in the original density units. In particular each individual leaf has positive mean incoming rate from its centre.

The first term in (I25) covers the sign entries inside the indicated blocks. Here are the comparisons that involve smaller margins.

Inside a paired group opposite signs use the difference of the mean and sign diagonals. By (I17) this is at least $c h\tau$ at $C$ when $\lambda$ is small relative to $\delta$, and at least $c h\tau^3$ at $W$ by the extra $\alpha_W h\tau^3/2$ on the mean. In either case divide by the group mass. For the subpoints of one sign at $C$ use the mixing in I.8. The same-letter links to another paired group or a separate group at $W$ cost at most $\xi h\tau^3$, and separate groups have the larger diagonal loss and the $c_1 h\tau$ links available. At $C$ the links from a paired group to other groups of that letter cost at most $\xi h\tau$, including the special link of I.8. At the other groups the fixed small mixing coefficients cover the plane rotations by large $J,\Lambda_0$, and cover the remaining $\xi hL$ entries between fast groups. Their total diagonal cost stays a small fraction of the sign losses by choosing $c_f,c_2$ sufficiently small relative to the reciprocal of the number of groups. Choose $c_1$ also small so that $c_1/\tau$ entries fit the other row and diagonal margins.

Between corresponding paired groups of $C,W$ the mean exceeds $T_{CW}$ by $\zeta\tau^2 T_{CW}/3$. This covers the error in (I17). On like signs the leading terms add, and therefore cover the directed changes from (I19), of order $\xi h$ before division by the geometric mean of group masses. Across unlike signs (I19) makes that change exactly zero. On other edges from a paired group to its parent's other letter use $c_4 h\tau^2$. The $w_C,U_0$ bound and the bounds for slow additions to $w_W$ were proved after (I17). All routes needing larger links to $w_W$ use the split inside its own paired group. Edges involving a separate $W$ group and an unpaired $C$ group have the larger $c_0 h$ entry, including the case of the $O(\sqrt\delta h)$ slow addition. Across neighbouring centres, corresponding paired entries have coefficient $\sqrt{d_i d_j}/18+O(h+1/r)$ after division by $h$. The other entries use small fractions of $c_3 h$ by (I15) and small $\delta$.

Finally the common group has internal mean-zero loss $K h/\tau$ up to a rotation bounded by the fixed frequency list times $h/\tau$. With $K$ large the within-group distinct-point margin is at least $c K h/\tau$ divided by its group mass. In (G11) the links through $V_i$ to paired group means cost at most a fixed constant times the entries in (I22) with $c_C,c_W$ in place of $B_C,B_W$, before normalizing the endpoints. Their common subtractions in density have bounds $C c_C h$ to $C$ and $C c_W h\tau$ to $W$. For example the first estimate uses
$\sum_{p,j}\sqrt{\nu_p/s_0}\,q_j\sqrt{\nu_p}q_j=O(\sqrt{s_0})$
and division by the common group's $\sqrt{\tau s_0}$ after the factor $\sqrt\tau$ in (I22). Choose $c_C,c_W$ small relative to $B_C,B_W$ and the positive backgrounds. There is no use of a small waiting-pair margin at a common endpoint.

### I.12. Completing the step

Assemble the ordinary and signed blocks and the common-group system by (E5). Add H.2 directly to this step. The $q$ direction already couples to the common group and its associated coordinates, but the other two directions have remained independent identical copies. Write $c_i,w_i,l_i,d_i'$ for the indicators of $C_i,W_i,L_i,D_i$, each divided by the total probability of that set. Each now has mean one. Use the following rows in the map of H.2, with fixed small positive $\alpha,\alpha'$.

- At **all** centre groups of level $p$ use $\alpha h^2\sqrt{\nu_p}(d_i'-l_i)^*$.
- At fast groups outside the paired groups add $\alpha h\sqrt{\nu_p}(l_i+w_i-2c_i)^*$.
- At paired centre groups add $\alpha' h\tau^2\sqrt{\nu_p}(w_i-l_i)^*$.

They act on letter constants, and the common subtractions cancel by (H5). In the first copy at every centre group both directions acquire positive density of order $\alpha h^2/\sqrt\tau$ to each leaf's wait. The cost at a local leaf fits its $h$ margin since $h\le\tau$. At a fast group outside the pairs we gain order $\alpha h/\sqrt\tau$ to local leaves and the parent wait, at a cost within the $h/\tau$ same-centre background. A paired group gains order $\alpha' h\tau^{3/2}$ to the parent wait at cost $O(\alpha' h\tau^{3/2})$ to local leaves. In the other two copies the magnitudes are bounded by $C\alpha h^2$, $C\alpha h$, $C\alpha' h\tau^2$ for the respective operations. Take these constants small enough for the margins in I.11. In particular the last term uses the $h\tau^2$ margin even at a paired group facing an ordinary waiting site. Finally add the one-direction links (I19), whose compensating terms at the leaves cost at most $C\xi h$. The triangular arguments in H.2 and I.8 give preservation of sampled words and both unit identities.

Here are the remaining estimates for (E5). Bounds on auxiliary sites include their actual normalization by the square root of their mass.

**First-copy signs.** On $U$ the endpoint functions of I.5 are bounded in magnitude by

$$
 C\sqrt\tau/(\sqrt{C_*}\,l)
 \tag{I26}
$$

by (H10) and (I12), with an additional $1/L$ at the $D$ columns. At an auxiliary endpoint only the local $U$ pairs carry these maps directly. The linear terms use $B-I$ and $H_p-I$ because the identity terms cancel. To local $D$ the relevant terms are (I18) and a Taylor remainder $O(h^2v)$ before the $\sqrt{|b_p|}$ factor. Indeed the $L,D$ step is $h R+O(h^2)$ and the $D,D$ step $(1-h)I+O(h^2)$. From $x_W$ to $D$ takes three edges. Thus the changes there have density at most $C h^2/(\sqrt{C_*}\sqrt\tau)$ after normalization, including rows outside $U$ in the same letter. This is paid by the first gain above.

For a fast group outside the pairs the $O(hL)$ bound at $U$ times (I26) gives $C h/(\sqrt{C_*}\sqrt\tau)$ to local $L$ or $W$. To its own $C$ the same upper bound fits the larger same-centre background. At a slow addition the $U$ link is at most $\xi h/r$ and there is no direct endpoint map. At a paired $C$ the $w_C$ or split-group link to $U$ is at most $\xi h\tau$. The latter costs at most $C h\tau^{3/2}/\sqrt{C_*}$ to the local $W$, the reason for the last gain above. The $x_W$ column vanishes on auxiliary sites of $W$. To local $L$ the $h$ margin suffices for these two categories. At other parents only the $B$ terms occur for these auxiliary endpoints. Each uses at least the necessary number of edges by the location of the $L,D,x_W$ columns. The reverse estimates use the left form of (I18). All fit by taking $C_*$ sufficiently large after the margins are fixed.

**Common group.** The pointwise size of (I23) on the internal common coordinates is at most $C\omega\tau$. After the gain (I24) the remaining linear terms there cost $O(\omega h)$ towards the local centre and its wait, using $O(h/\tau)$ for the internal change. From another letter the number of edges to the support of $\phi_i$ is at least its distance to $C_i$ unless it is the local wait itself. Thus the bound is $C\omega h^j$ at the other letters of distance $j$. The same estimates hold for the transpose term. The common endpoint has an unpaired margin and $\omega$ can be chosen before $\zeta$.

**Higher orders.** The term $-YXHY=-YZ$ vanishes on the common group because $\phi_i$ is orthogonal to the $L,D,x_W$ columns. The remaining rows are $U$ rows. With (I20) the change at ordinary endpoints is at most $C v P_i$ to $W,L$ and $C h v P_i$ to $D$, and at auxiliary endpoints one can replace the factor $v$ in these bounds by (I26). Here $h^2v^2\le C hP_i$. All fit the preceding margins since $vP_i\le C\epsilon^3 h^4/r^5$.

For $Y(XH-BX)$ the left endpoint is a $U$ or common-group internal coordinate. For clarity we separate the possible right endpoints.

- In the sign system with an auxiliary right endpoint the $XH$ part after subtracting $X$ uses the local $U$ links. Its magnitude before the left factor is at most $C h/(\sqrt{C_*}\sqrt\tau)$ on fast additions and $U$, and at most $C h\tau^{3/2}/\sqrt{C_*}$ on paired or slow groups. The $(B-I)X$ part has a right endpoint only at $U$, with the ordinary powers of $h$ for its letters. Multiplication by the left factor $Cv$ or (I26) costs at most $C h/C_*$ with two auxiliary fast sites, and uses a small fraction of the $h\tau$ same-letter margin with a paired right endpoint. These estimates do not require the two auxiliary levels to agree.
- With an ordinary right sign endpoint the local $UU$ term is $O(vrh)$ before the left factor, and links to a local $U_0$ or to another parent's $w$ are $O(vh^j)$ for distance $j$. This includes the off-centre quadratic term arising as in H.6. In the remaining part the ordinary $B-I$ factor again costs at most $O(h)$ locally and $O(h^j)$ on other parents. An auxiliary left factor here occurs only at a fast group outside the pairs, which has the stated large margins to its centre and wait.
- Between the mean and sign systems $YXH$ has no cross terms by the orthogonality of $\phi_i$ to the sign maps' target columns. In $YBX$ the mixed terms thus have $B-I$ locally and the appropriate $h^j$ factor across different centres. Only the common group and $U$ support these factors. Within the common system the $O(h/\tau)$ factor from the internal matrix between the two $O(\omega\tau)$ amplitudes costs $O(\omega^2 h\tau)$. For an endpoint at a paired group the row of $X_m H_m$ on its means is exactly the gain term of (I24) before multiplying by $Y_m$. The product with $Y_m$ costs at most $C\omega^2\tau h$ to a paired $C$ and $C\omega^2\tau^2 h$ to a paired $W$, and its other endpoint is always common. It never consumes a small margin between paired sites alone.

For ordinary pairs the quadratic estimates reduce to $O(h r v^2)$ within $C$, $O(h v^2)$ to the local $W$ from the $U,U_0$ link and $O(v^2 h^j)$ across different parents for the distance $j$ between their centre or waiting letters. These fit $h^2,h^3,h^{j+2}$ respectively. There is no quadratic change on two ordinary waiting sites. The same bounds control the asymmetric parts, since the earlier ordinary terms including (I20) are symmetric.

### I.13. Restoring mass and summing the costs

Restore the actual fraction of ordinary points at each letter. For ordinary pairs use the rescaling argument of G.6. Subtract $T_{xx}I$ in a single letter before comparing off-diagonals. Keep all positive polygon products with their new scale and subtract only the extra constant term. With $\sigma=\max_x\sigma_x$ the resulting adverse changes, including group means, are bounded as follows.

- Within $C$ the bound is $C\sigma h/\tau$ by (I25). Between $C,W$ and on other edges it is $C\sigma h$. At other parents each additional edge costs a further factor $h$. Since $\sigma\le C C_*\epsilon^2h^2\tau^2$, these fit the $h^2$ and $h^3$ local margins and even the two-extra-edge bounds across parents.
- Within $W$ the group-mean cost is $O(\sigma h\tau)$ by (I25). The constant remainder after the common identity costs at most $O(\sigma h^2)$, which is smaller. By (I2) and (I21), $\sigma h\tau/P_i\le C C_* J/u$, small after increasing $U_*$. This is where the additional positive $P_i$ on every distinct ordinary pair within $W$ is needed. From $W$ to $L,D$ the changes are $O(\sigma h^2),O(\sigma h^3)$ and fit the original $h^4,h^5$ margins.
- The common subtraction of the $V_i$ terms in (I24) has already been included in these bounds. Both the changes of normalization on the symmetric terms and the ordinary-to-ordinary contributions of those means are symmetric. The three-copy and final unsigned additions vanish on ordinary pairs.

True diagonal entries retain probability $1-O(rh+h)$ on ordinary sites, $1-O(h L)$ at first-copy sites and $1-O(h/\tau)$ at common sites. At the other copies the bound $1-O(h L)$ suffices. These follow by multiplying the same-letter diagonal loss in density by the site mass, with the original no-jump path retained. The split group uses a bounded number of subpoints. Taking $rh$ sufficiently small therefore gives positive diagonals. All other entries were compared in both directions with the same positive bounds. In particular paired sites with **opposite** signs use the excess of the group mean over the transported sign, whereas those of the same sign use their sum. The correction (I19) is zero in the smaller of these two comparisons. Thus on pairs involving an auxiliary point both directional densities are within fixed factors of one another.

The first copies and the common groups cost at most

$$
 C h\left(\sum_p \tau\nu_p L+\tau s_0/\tau\right)
 \le C C_*\epsilon^2 h\eta^2
$$

in one-step entropy production by (I21), the exit bounds and the bounded ratios. In the other copies the fast mean motion is symmetric. Away from the sites already counted, the mean contribution of (I24) is symmetric and all remaining directional differences at those copies are from the direct additions of H.2. The integral of their absolute difference per point is $O(h)$. The cost is at most $C h s_0$. On ordinary pairs, use the squared difference divided by the smaller density. With the bounds in I.12 it suffices to check

$$
 \frac{(hrv^2)^2}{h^2},\qquad
 \frac{(v^2h^j)^2}{h^{j+2}}\ (j\ge1),\qquad
 \frac{(v P_i)^2}{h^4}.
$$

Each is at most $C\epsilon^2 h v^2$ for $\epsilon\le1$, by $v=\epsilon h/r^2$, $r\ge1$. Summing the stationary mass products preserves the bound independently of $n$. Thus total entropy production per step is at most $h\eta^2$ for sufficiently small $\epsilon$.

For clarity, constants may be fixed in the following order. Fix $\beta$ and the degree four used in (I9), then $n_*$ and the uniform bounds on all dimensions, subpoints and frequency indices. First specify the desired small relative errors in (I20) using the finitely many positive mean leaf rates. Choose $J,\Lambda_0,K$ large enough for the sign mixing, the leading terms of (I20) and the required rotation bounds. The small coefficients of the mixing on additions and the intercentre and unpaired edge coefficients can be set from the dimension bounds first. Take $\delta$ small for those edges, then $\lambda$ below the diagonal margin. Fix $\kappa_*$ small. Choose $B_C,c_C,\omega,\zeta,B_W,c_W$ successively small as in I.10–I.11, using the lower bounds in (I24) to choose $c_1,c_4$ and then $\alpha,\alpha'$. Next take the vector $b$ small, then $\chi$ small and positive, then the relative error $\rho$ in (H7) small and $l_0$ large. The arbitrarily small routing factors are available after these fixed choices by H.1 and I.7. Take $C_*$ large for the pointwise inequalities, $U_*$ sufficiently large and $b_*$ small for the comparisons in (H1), including (I20), and finally choose $\epsilon$ and the upper bound on $h$ small enough. Bounds involving $C_*$ in the cost multiply $\epsilon^2$.

The resulting step preserves every sampled word by (I9), (H3), (G3), the invariant lines of (I23) and the two triangular operations. It preserves the unit on both sides. Take $n$ a sufficiently large fixed multiple of $N_1$ for (G15) as in H.7. The number of states is $O(n+1+u^\beta)$. The total auxiliary entropy is $O(\eta^2(1+|\log\eta|))$ by (I21) and the decay of $|b_p|$. Since each centre and wait has ordinary fraction $1-O(\eta^2)$ and conditional fraction $\gamma_{\rm pol}/3$ on its polygon, the total polygon mass is $B_c/12+O(\sqrt h+\eta^2)$. There are only boundedly many other ordinary sites. The entropy upper bound and the power-condition assertion follow as in H.7, proving Theorem M. $\square$

### I.14. Five inverse moments in a finite example

Take $k=8,\ t=\tau=1,\ h=1/8$ and rates $1,2,3$. Their radii are $7/8,3/4,5/8$. This uses the smallest power of two with at least five distinct rotations, and two successive rate increments so that the intermediate radius also has to cancel. For each radius take the five rotations with indices $0$ through $4$. The target reciprocal is $q(5/8)=1/3$. Use the initial five scalar weights and at each subsequent radius the construction of I.4 with $m=5$, frequency increments one and superdiagonal $h L/2$ for the preceding rate $L$. These sizes demonstrate the interpolation identity independently of the small relative norm required for positivity.

The routine **inverse_moments** works with four rational coefficients in the basis $1,\zeta,\zeta^2,\zeta^3$ for $\zeta=\exp(2\pi\mathrm i/8)$. It uses $\zeta^4=-1$ and computes reciprocals by multiplying by the other three embeddings and dividing by the rational norm. For each triangular step it applies $P_a(Z)$ to the last coordinate, repeatedly solves $(I-Z)c_{\rm next}=h c$ and computes the first coordinate after the specified number of actual step multiplications. All four coefficients of the result are compared with those of $(5/8)^j/3^i$ for every $0\le i\le4$ and $j=0,8,16$. These fifteen comparisons test both the sampled powers and the extra inverse factors at the ends of the word.

## Appendix J. Total state count and the mass on frequently used states

For general irrational angles the number $N_1$ need not give the order of the minimum state count. We show how that count and the concentration of stationary mass can separate. The experiment is still the one in Appendix F, with any of its three readings. Write $m$ for the number of occupied states of a finite candidate and $k$ for its steps per reading.

**Theorem N.** For $0<\eta=\sqrt{s}\le h$ and $h$ small,

$$
 m\ge c\,\mathcal A_\alpha\!\left(h^2+(h\eta^2)^{1/3}\exp(C\sqrt m)\right).
 \tag{J1}
$$

For an upper bound choose any $0<\tau\le\min(t,1)$, put $x=\sqrt{h\tau\eta}$ and suppose $x\ge C_0(h^2+\eta)$ for a sufficiently large fixed constant. Then

$$
 m_{\min}\le C\big[\mathcal A_\alpha(x)+(1+\log(x/\eta))^2\big].
 \tag{J2}
$$

One can always also use the $O(N_0)$ upper bound of Appendix F. At $\tau=\min(t,1)$ the upper construction of (J2) has the entropy and mass conclusions of Theorems L and M. These bounds and (F2) do not identify the minimum state order for every irrational number and every choice of the parameters.

There is a single irrational $\alpha$ and a sequence $h\downarrow0$ with $t=1,\ s=h^4$ such that for all three readings, writing $M=m_{\min}$,

$$
 M\asymp(\log(1/h))^2,\qquad N_1\asymp M^{1/4},\qquad
 \inf H(\pi)=\frac{B_c}{48}\log M+O(1).
 \tag{J3}
$$

Along this sequence a machine of order $M$ can place probability tending to one on $O(M^{1/4})$ states. The positive tail in (F2) applies to sets small relative to $N_1$. It cannot in general be extended to every set of size $o(M)$.

### J.1. An estimate for spectral projections

Set $U=(K+K^\dagger)/2$, $T=K^2$, $P=U^2$. All norms below use the stationary weights. For $0<b<1/4$ put $\rho=1-b$ and avoid eigenvalue moduli of $T,P$. Let $\Pi_C$ project onto the generalized eigenspaces inside this circle for $C=T,P$, using the projection along the other generalized eigenspaces. Put

$$
 D_C=\prod_{\lambda\in\operatorname{spec} C}
       \frac{1-\rho|\lambda|}{|\rho-|\lambda||}
$$

with algebraic multiplicities. Then

$$
 \|\Pi_T-\Pi_P\|_{\infty\to2}
 +\|\Pi_{T^\dagger}-\Pi_P\|_{\infty\to2}
 \le C m^2 D_T D_P \eta\sqrt{h/b}.
 \tag{J4}
$$

Write $R_C(z)=(zI-C)^{-1}$ for $z=\rho\exp(\mathrm i\theta)$. The contraction $(zI-T)(I-\bar z T)^{-1}$ has determinant of modulus at least $D_T^{-1}$. Indeed the contraction follows by subtracting its squared action from the identity, leaving the conjugate of $(1-|z|^2)(I-T^\dagger T)$ by the inverse factor. Each eigenvalue gives a ratio $|z-\lambda|/|1-\bar z\lambda|$ minimized at alignment of the arguments. Hence the smallest singular value is at least $D_T^{-1}$, and

$$
 \|R_T(z)\|_{2\to2}\le D_T/b,\qquad
 \int_{-\pi}^{\pi}\|R_T(z)^* f\|_2^2\,\frac{d\theta}{2\pi}
 \le C D_T^2\|f\|_2^2/b.
 \tag{J5}
$$

For the second bound put $z'=1/\bar z$. The resolvent identity gives $R_T(z)=[I+(z'-z)R_T(z)]R_T(z')$. The factors commute. The bracket has norm at most $C D_T$. For $R_T(z')^*f$ use Parseval on the powers of the contraction $T^\dagger$, with geometric weights $\rho^{j+1}$.

For the self-adjoint stochastic $P$ we also need

$$
 \|R_P(z)\|_{\infty\to\infty}\le C m^2 D_P/|1-z| . \tag{J6}
$$

First note that any product $F$ of $l$ factors $(w-\lambda)/(1-\lambda w)$ with $0\le\lambda<1$ has Taylor coefficients $a_j$ satisfying $\sum_{j\ge0}|a_j|\le1+2l$. The two matrices $(a_{i+j+1})_{i,j\ge0}$ and $(a_{i+j+2})_{i,j\ge0}$ have norm at most one. They are compressions of multiplication by $F$ on the unit circle, from negative powers to nonnegative powers, shifting the input by one further place for the second matrix. Each has rank at most $l$ by the coefficient recurrence after multiplying by the denominator of $F$. In fact every column from index $l$ on is a combination of earlier ones. On any finite principal block multiply the diagonal by phases via left row multiplication and take the trace as in (C4). The sum of absolute diagonal entries is at most $l$. The two diagonals cover all positive orders, proving the bound.

Take $F$ over the eigenvalues of $P$ less than one. Then $|F(z)|\ge1/D_P$ and $F(P)(I-E)=0$ for $E=\lim_{j\to\infty}P^j$, the projection at one. This limit exists since the spectrum is in $[0,1]$, and is an infinity-norm contraction even for reducible $P$. Telescope $F(z)I-F(P)$ and multiply by $R_P(z)(I-E)$. A single divided difference of a factor is
$(1-\lambda^2)/[(1-\lambda z)(1-\lambda w)]$.
On $P$ its infinity norm is at most $4/|1-z|$ by the geometric series and $|1-\lambda z|\ge|1-z|/2$. The scalar partial products have modulus at most one and the partial products on $P$ have infinity norm at most $1+2m$. Sum over at most $m$ factors, divide by $F(z)$ and include $E/(z-1)$ to prove (J6).

Write $A=(K-K^\dagger)/2$. The one-step relative entropy bound gives

$$
 \|Af\|_1\le C\eta\sqrt h\,(\|f\|_2^2-\|Uf\|_2^2)^{1/2}.
 \tag{J7}
$$

Indeed $\sum_{ij}\pi_i A_{ij}^2/U_{ij}\le C h\eta^2$, omitting zero denominators, by $(a-b)\log(a/b)\ge2(a-b)^2/(a+b)$. Subtract $Uf(i)$ from $f(j)$ within row $i$ and use Cauchy–Schwarz. The second factor is the averaged row variance. Also
$\operatorname{Re}\langle y,T^\dagger y\rangle=\|Uy\|_2^2-\|Ay\|_2^2$
by expanding $(U-A)^2$. For $g=R_T(z)^*f$ with $\|f\|_2=1$, either $y=g$ or $y=K^\dagger g$ satisfies $T^\dagger y=\bar z y-f'$ with $\|f'\|_2\le1$. Since $T-P=KA+AU$, (J7) gives

$$
 \|(T-P)^*g\|_1
 \le C\eta\sqrt h\big[(\sqrt b+|\theta|)\|g\|_2+\sqrt{\|g\|_2}\big].
$$

Integrate $R_T(z)(T-P)R_P(z)$ along the circle, pairing with $f$ and an input bounded by one. In (J6), $|1-z|\asymp b+|\theta|$. The function $(\sqrt b+|\theta|)/(b+|\theta|)$ has bounded angular $L^2$ norm. For the last term use Hölder with exponents $4,4/3$ and $\|(b+|\theta|)^{-1}\|_{4/3}\le C b^{-1/4}$. Equation (J5) now gives (J4) by the contour formula, applying the same argument to $K^\dagger$. No lower bound on an individual stationary mass has been used.

### J.2. What exact samples imply at every speed

Let $E_R$ denote the orthogonal projection of $(I-P)/h$ on $[R,\infty)$ and $c_i$ an observed letter indicator. For $R_0\le R\le1/h$, with $R_0$ a sufficiently large fixed constant, we claim

$$
 \|E_R c_i\|_2\le C\eta \exp(C\sqrt m)/\sqrt R .
 \tag{J8}
$$

First suppose $R\ge R_0 e^{2\sqrt m}$. Choose $b/h$ between $R e^{-2\sqrt m}/2$ and $R e^{-\sqrt m}/2$. For an eigenvalue with $a=1-|\lambda|$, its contribution to $\log D_C$ is at most $\log((a+b)/|a-b|)$. This has bounded integral over $db/b$ on $(0,\infty)$, by substitution $b/a$ when $a>0$, and is zero for $a=0$. The logarithmic singularity at one is integrable. The log length of the interval is $\sqrt m$, so choose $b$ there with $D_T D_P\le\exp(C\sqrt m)$.

The circle lies inside every eigenvalue modulus of $B(2h)$ and $E_R$ is a subprojection of $\Pi_P$. The projection $\Pi_T$ is a real polynomial in $T^k$. Interpolate the constants one and zero with enough derivatives zero on the two parts of its spectrum, including also value zero on $B(2t)$. Equal $k$th powers have equal moduli, so these conditions are compatible even for colliding eigenvalues. Exact sampled words, here just two letters separated by any even number of reading gaps, give

$$
 \langle \Pi_{T^\dagger}c_i,\Pi_T c_i\rangle
 =\langle c_i,\Pi_T c_i\rangle=0 .
$$

The two vectors are within the bound in (J4) of the same vector $\Pi_P c_i$. Expanding their inner product gives $\|\Pi_P c_i\|_2$ at most a constant times that bound. Absorbing $m^2$ and the ratio $\sqrt{Rh/b}$ into the exponential gives (J8).

For the other speeds repeat the long-grid construction (F4)–(F5) with $W=P=U^2$, using $n=k\lceil1/(2t)\rceil$ there. This substitution is valid. On finite internal paths $U$ dominates the geometric step entrywise, and the total mass difference on any bounded time interval is $O(\eta^2)$ by Section 6.1. The geometric path measure in turn is dominated by the orientation mixture. Both orientations project to the exact law on the chosen grid. Thus the glued inner products for $U$ have error $O(\eta^2)$, giving $J^*J=I+O(\eta^2)$ and (F4). Write $X=X_n$, $S=(P-I)/(2h)$ and $Q_h=(B(2h)-I)/(2h)$. Then

$$
 X-J=O_2(\eta),\qquad SX-JQ_h=O_2(\eta).
$$

Both $J,X$ are uniformly bounded into $L^\infty$ and $J$ carries the target letter indicators to the actual ones. On the range of $E_{R_0}$ the norm of $P^n$ is at most $e^{-R_0/2}$, separated from the fixed lower bound on the eigenvalues of $B(2nh)$ for large $R_0$. Hence $E_{R_0}J=O_2(\eta)$ by (F4) on each eigenvector. This proves (J8) also for $R<R_0 e^{2\sqrt m}$ after increasing the exponential constant. Moreover $E_R X=O_2(\eta/R)$ by the equation for $SX$.

### J.3. Recovering the type coordinates at better precision

Use $Z_i=(J-X)c_i$ with $c_i$ now the target indicator. Put $H_m=\exp(C_1\sqrt m)$ for the exponential in (J8). Then for $R_0\le a\le1/h$,

$$
 \|E_a Z_i\|_2\le C\eta H_m/\sqrt a,\qquad
 \|(I-E_a)S Z_i\|_2\le C\eta H_m\sqrt a .
 \tag{J9}
$$

For the second estimate split the speeds between $R_0$ and $a$ into dyadic intervals. Multiply the upper speed on each by the projection bound at its lower end and sum a geometric series. Below $R_0$ use $X-J=O_2(\eta)$. The same argument up to $1/h$, including the endpoint, gives $\|SZ_i\|_2\le C\eta H_m/\sqrt h$.

Decompose $S=L+F$ into its same-letter and different-letter blocks and likewise $Q_h=L_h+F_h$. The different-letter row sum $k_F=F1$ has bounded $L^2$ norm since (F4) at $j=1$ gives error $O_2(\eta/h)$ in $S J c_i-JQ_h c_i$ and $\eta\le h$. By symmetry $F$ maps $L^2$ boundedly into $L^1$. For $Y=\operatorname{diag} X$, $V=\operatorname{off} X$, the diagonal and off-diagonal equations are therefore

$$
 LY=J L_h+O_1(\eta),\qquad FJ=J F_h-LV+O_1(\eta),
 \qquad Y-J,\ V=O_2(\eta).
 \tag{J10}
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

$$
 0\le k_F\le C+e,\qquad \|e\|_2\le C\eta H_m/\sqrt h\le C\sqrt\delta .
 \tag{J11}
$$

This uses (J9) up to $1/h$ in $S Jc_i=JQ_h c_i+SZ_i+O_2(\eta)$, and $\eta^2/h\le(h\eta^2)^{1/3}$ when $\eta\le h$. Consequently a bounded function of $L^1$ size $O(\delta)$ has integral against $k_F$ of order $O(\delta)$ by Cauchy–Schwarz. This permits rounding even when the different-letter row sums have no uniform pointwise bound.

### J.4. Comparing the angles without dividing by a small mass

At an original centre let $y$ be the list of its coordinates under $Y$ in (J10), including its constant $y_0$, and $d$ its total exit. We have $\|Ly+dy\|_1\le Ch$ and $\|y_0-1\|_2\le C\eta$ within the centre. All coordinate functions here are uniformly bounded. On this letter $L1=-k_F$. Set

$$
 \Gamma(x)=\sum_{x'\ne x} L(x,x')|y(x')-y(x)|^2
$$

using only the same letter. For bounded $g$,

$$
 \langle k_F-d,g\rangle=\langle y_0-1,Lg\rangle+O(h\|g\|_\infty)
$$

by the equation for $Ly_0$. For $g$ a bounded Lipschitz function of $y$, the row bound $-L(x,x)\le1/(2h)$ gives
$\|Lg\|_2\le C_g(1+\sqrt{\mathbb E\Gamma/h})$
by Cauchy–Schwarz on the differences and $\|k_F\|_2\le C$. Integrals here use the unnormalized restriction of $\pi$. Apply the last two estimates to $g=|y|^2$. Symmetry gives

$$
 \mathbb E\Gamma=-2\langle y,Ly\rangle-2\langle k_F,|y|^2\rangle
 \le C h+C\eta\sqrt{\mathbb E\Gamma/h}.
$$

Thus $\mathbb E\Gamma\le C h$ since $\eta\le h$. We obtain a uniform $L^2$ bound on $L\psi(y)$ for every function of bounded value and Lipschitz constant on the fixed coordinate range.

Pair the second equation of (J10) with $\psi(y)$ supported on the centre. Move $L$ onto that test function at cost $O(\eta)$ using $\|V\|_2$. One may replace $Y$ in the test by $J$ since their difference is $O_2(\eta)$ and $FJ$ is bounded in $L^2$ by $k_F$. Dividing the adjacent centre blocks by the factor in (31) at $2h$ therefore gives the two adjacent identities of Section 7.3 to error $O(h^2+\eta)$ **against such tests** before rounding. Denote the corrected blocks by $T_{ij}$.

Use the same nonnegative joint measure $3\nu_i(x)T_{ij}(x,y)/a_i$ on the type-one sets as in Section 7.3. The indicator of the type-one set can be replaced by the first type coordinate clipped to $[0,1]$ at integrated cost $O(\delta)$ even with either row or column weights, by (J11). The same applies to the replacement of $Jz$ outside that set by zero. Hence for $x_1=e^{\mathrm i\theta_{ij}} Z_i$, $y_1=Z_j$ the measure has marginals equal to the indicated laws up to $O(\delta)$ against bounded Lipschitz functions, and the integral of $(y_1-x_1)\psi(x_1)$ is $O(\delta)$ for those functions. For the second marginal use the reverse block and $\pi(D_i)a_i=\pi(D_j)a_j+O(\delta)$ from (18). The respective second moments are $1+O(\delta)$. Testing the mean equation by the real and imaginary coordinates of $x_1$ therefore gives $\int|y_1-x_1|^2=O(\delta)$. Taylor expansion with Lipschitz first derivatives and the mean equation now compare the two angular distributions at each edge. Summing around the square, with $Z=Z_0$ under $\nu_0$,

$$
 \left|\mathbb E[f(e^{2\pi\mathrm i\alpha}Z)-f(Z)]\right|
 \le C\delta \|f\|_{C^{1,1}}
$$

on a fixed disk containing the coordinate range. The norm bounds the value, first derivatives and their Lipschitz constants.

For a periodic 1-Lipschitz angular function $g$ let $\bar g$ be its uniform circle average, and $G$ a periodic primitive of $g-\bar g$ with zero average. Then $f(z)=|z|^2 G(\arg z)$ extended by zero has uniformly bounded $C^{1,1}$ norm. Away from zero the gradient is radius times a bounded Lipschitz angular vector. Its extension to zero is Lipschitz by comparing radii first and then the shorter circular arc. Use the $q,\phi$ of Section 7.4 with $N'=\mathcal A_\alpha(\delta)$. Summing $q$ rotated tests, dividing by the signed small angle and taking the first-order remainder gives

$$
 |\mathbb E[|Z|^2(g(\arg Z)-\bar g)]|\le C(q\delta/\phi+\phi)\le C'/N' .
$$

The value of the argument at zero is immaterial. Take $g$ equal to circular distance to the set of nonzero arguments occurring in $Z$. This set has at most $m$ points and is nonempty by the second moment. Its mean distance is at least $\pi/(2m)$ since a gap of length $l$ contributes $l^2/4$ to the distance integral. The left side equals $\bar g\,\mathbb E|Z|^2$. Hence $m\ge cN'$, which is (J1) after absorbing the squared exponential into $C$.

### J.5. Reducing the number of auxiliary states

We prove (J2) using the constructions of H and I. We can take their time unit to be any $\tau$ in (J2), because

$$
 r=\sqrt{h/(\tau\eta)},\qquad x=h/r,\qquad
 u=\tau r=x/\eta,\qquad rh=h^2/x .
$$

Thus (H1) holds for large $C_0$. All frequency indices already include $\lceil t/\tau\rceil$, so angles in units $h/\tau$ stay within a factor two of their prescribed values. The powers are still the actual $k$th powers. No divisibility condition on $\tau/h$ is involved. Choose the polygon size a sufficiently large fixed multiple of $\mathcal A_\alpha(x)$.

The goal is to use only $O((1+\log u)^2)$ extra sites. In (G4) and (I9) change the increments of the dimensionless rates to $l'=\min((1+c)l,u)$ for a small fixed $c>0$. Use a degree $m_l$ equal to the smallest even integer at least $C_1\log(1+l)$, with $C_1$ sufficiently large. There are $O(1+\log u)$ levels counting the bounded number of scalar or angular choices per increment. The real interpolation dimension $q_p$ at level $p$ is $O(1+\log l)$. In the top-right-entry calculation the ratios of nodal differences to the superdiagonal are bounded by

$$
 C\left(c+\frac{m_l}{l}\right)/\delta_1 .
$$

The initial angular index of each group of nodes is common in their differences, so only the increment of frequency needs this bound. Choose $c$ small compared to the fixed superdiagonal coefficient $\delta_1$, then the initial rate large. The ratios are at most $1/2$. The five inverse-moment weights in I.4 are still bounded, as is the norm of $P_a(Z)$ there by its fixed degree. We obtain

$$
 |b_p|\le C(1+l)^{-16},\qquad \sum_p q_p\le C(1+\log u)^2 .
 \tag{J12}
$$

The norm bounds can use the maximum absolute row or column sum, since $Z_p$ is bidiagonal over the complex numbers. Increasing the initial rate and decreasing the common size of the angular offsets relative to $l$ makes the normalized deviation as small as needed after choosing $\delta_1$ small.

The previous dimension bound for (H2), applied directly to all $q_p$ coordinates, would be insufficient. We explain why the routing can be done in a fixed dimension **before** substituting the interpolation matrix.

**One complex variable.** Replace $Z_p$ by the scalar $1-hL+hL y$ on a disk $|y|\le c_*$ of sufficiently small fixed radius. In the endpoint formulas $w_*=L(1-y)$. Use transposes in algebraic expressions, without complex conjugation of $y$. All entry estimates of H.4 and I.7 hold in this disk. Indeed the fixed projections of the original $H_0$ and the choice of $E$ are independent of $y$. The estimates involving the variable use $|w_*|\asymp L$ and finite powers of $1-hw_*$. The diagonal $Z_p^j$ in a fast block has variation of size $O_J(c_* hL)$ from its value at zero. The slow adjustments on $P_s$ are constant. The improved bounds at components touching $E$ follow from the same polynomial expansion (I16). The argument of I.6 uses the same bounded power series and applies also with this scalar variable.

Apply H.1 now in these fixed dimensions. At each route split a rank-one product into a column and row with the prescribed bounds by rescaling with fixed numbers, allowing one factor to vanish. In (H2) absorb the scalar $\theta$ into either of them and use their bilinear pairing through the resolvent for $\rho(w)$. No division by the actual length of a variable vector is needed. The coefficients of the characteristic polynomials are holomorphic in $y$, and the specified roots for the extra coordinates are uniformly separated from the spectrum. This follows at the two scales from H.4 and the exact determinant formula for earlier additions. Choose $c_*$ small enough for the initial fast spectrum. The perturbed roots $d_j$ are holomorphic since each is the unique simple root in a fixed small disk around its assigned point. For instance the integral of $w q'(w)/q(w)$ around that disk divided by $2\pi\mathrm i$ gives the root. The residues are holomorphic and bounded. For a conjugate pair at real $y$ form real-coordinate blocks using the sum of the two root functions and their difference divided by $\mathrm i$, and likewise for the residues. These expressions are holomorphic on the disk and real on the real interval. The dimension, the number of steps and the required frequency bounds of H.1 now depend only on the original scalar construction.

The compressed word identities hold first for real $y$, hence throughout the disk. In every entry substitute

$$
 Y_p'=[Z_p-(1-hL)I]/(hL)
$$

by power series. This preserves all sums, products and identities since the substituted functions commute. In particular all sampled powers and projected products agree with the required ones. The scalar construction has merely acquired the factor $q_p$ in dimension. Entry bounds also hold uniformly upon substitution. The scalar real-coordinate indices of $Y_p'$ have bandwidth at most two and the maximum absolute row and column sums can be made below $c_*/16$. For an analytic scalar entry bounded by $A$ throughout the disk, the power series and Cauchy's estimates give

$$
 |f(Y_p')_{ij}|\le C A\,2^{-|i-j|}.
 \tag{J13}
$$

Indeed a nonzero contribution at distance $d$ uses degree at least $d/2$. By reducing the norm bound we can additionally make the off-diagonal coefficient arbitrarily small relative to $A$. Absolute row and column sums in (J13) are bounded independently of $q_p$.

**The wait endpoint.** In I.8 a newly added block next to $w_W$ must use that wait's own interpolation index to implement the same-sign split. Put the constant factor of (H2) at this end. In fact its real-plane input is fixed and the corresponding output carries the residues. Transpose the construction if needed. Split off this end first using the fixed link bound independent of $y$, and put the variable factor on the remaining route. If both ends are waits split the other end next. They belong to different parents, leaving at least one centre link between the two added blocks. In the special local route of I.8 use the constant end on the wait as well.

The internal two-plane rotation in such an added block can depend slightly on $y$. Its difference from the specified plane is bounded by $C|\theta|h L$ by the root estimate in H.1. The entry being removed next to the wait is at most $\xi h/L$ for a route of distance at least two, or $\xi h/r^2$ for the local special route. With waits at both ends the second split still has at least two edge lengths to process, with arbitrarily small coefficients by the product bounds in H.1. Thus the variation in the actual step has magnitude at most $C\xi' h/L\le C\xi' h\tau$. Between indices it has also the decay (J13). The unsigned functions in I.8 receive the identical internal matrix, with all indices of one directed route in the same triangular block. Within an index the number of subpoints stays bounded. Between different indices the variable part fits the small same-centre allowance for distinct paired groups described next.

**Keeping the row estimates.** For each scalar group in H or I use $q_p$ groups at level $p$, one per real interpolation index, in each copy. In (H10) multiply $\nu_p$ and $\mu_p$ per group by $q_p^2$. For I use $s_0=\sum_p q_p\nu_p$ with these new per-group values. The factor in the total mass is at most $q_p^3$. By (J12) the estimates through the sixth weighted moment in (I21) and the entropy estimates in H.7 still hold, summing over the geometrically spaced $l$ with a possible shorter last increment.

For links between categories of groups use the row-stochastic symmetric weights

$$
 W_{ij}=\frac{2^{-\operatorname{dist}(i,j)/2}}
                 {\sum_b 2^{-\operatorname{dist}(i,b)/2}},
$$

where distance is cyclic on $q_p$ indices. The denominator is independent of $i$ and bounded above and below by positive constants. Multiply the small positive off-diagonal link coefficients in H.5 and I.10 by these weights. Keep the main transported components such as $T_{CW}$, its prescribed fractional increase and the extra corresponding-$w$ coefficient between neighbouring centres on the identical index only. For a mixing within one category omit the true diagonal from the links and subtract the resulting row sum on the diagonal. For a new link between distinct indices of the same category use the corresponding small same-letter coefficient, with this zero-row-sum convention. Thus the absolute loss used by that extra mixing is bounded by that small coefficient. In particular on paired waits take it small relative to $\alpha_W \tau^3$ in the units of $W_W$. Terms moving an index in a plane or between groups are covered because (J13) decays faster than the positive weights, and the diagonal plane rotations were made a small fraction of their prescribed mixing after fixing the scalar dimension. The split blocks at waits use the preceding $C\xi' h\tau$ estimate. The equal-index main links retain their original margins.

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
 1/q_2<u_1<1/q_2+2/q_2^4 .
$$

At both endpoints of the resulting interval for $x_1=u_1/4$ the inequalities $k^3 x_1^2\le1<(k+1)^3 x_1^2$ give $k=10321$. For $N_0,N_1$ the tolerances are $2/k^2$ and $(2+\sqrt k)/k^2$. For each integer from three up to the respective first success use the distance to an integer at the lower endpoint of the interval for $n\alpha$, with error at most its length since the distance is 1-Lipschitz. Move the rational term to the left and square only if positive for the comparison with $\sqrt k$. This gives $(N_0,N_1)=(204,4)$. The smaller illustrative tolerance $x_1/q_1^4$ gives $\mathcal A_\alpha(x_1/q_1^4)=1024$. At multiples of four up to that point one has $n u_1<1/2$ and the same $u_1$ cancels from both sides of the inequality. At every nonmultiple the lower distance bound suffices to exclude it. These exact evaluations concern (13). They do not bound $M$ in (J3) numerically.

## Appendix K. Finite path bounds from one extra observation

[Theorem C](#b7-one-probability-without-rate-bounds) determines whether a sequence converges. We now bound its error at finite precision. The extra observation can be a mean number of switches or the probability of a whole interval without a switch. The side of the error that matters is different in the two cases.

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
 \end{aligned} \tag{K1}
$$

If the target colours are Markov, it suffices that $\xi$ bound the TV errors for each of the two-time laws at lags zero, one and two. The constants have no dependence on the candidate's dimension, masses or rates. No common bound on the expected number of hidden jumps is needed. Theorem D gives an asymptotically sharp function of a fixed excess in the switch rate. Here the issue is how small the path error is when the excess is itself small. Matching either additional observation exactly still leaves a square-root error possible for a target with memory, as shown below.

### K.1. What the excess measures

Use $K_\pm,S,A',D,E,W,\gamma_\pm,\gamma$ of C.1 and C.4. Thus $K_+=K$ is the generator, $K_-=K^*$, $L_\pm$ are their same-letter blocks including the diagonal, $L_s=(L_++L_-)/2$, $D=I-S$, $E=I-L_s$ and $W$ multiplies by $1+\gamma$. Write $L_0=\sum_i E_i Q E_i$ for the corresponding target matrix and $\mathcal E(f)=\langle f,-Sf\rangle_\pi$ for the energy. The projections $\mathcal E_i$ continue to denote candidate letters. Put $c_i^0=E_i e$, $c_i=\mathcal E_i1$ and write $J$ for the word map built from $S$ in Lemma 1. In the Markov case one may use $V=L^2$ of the stationary colours and $J$ the lift of colour functions. The three pair laws then give all three compressions needed in (4) using (5).

Define $Z=e^S J e^{-Q}$. We have

$$
 \begin{gathered}
 Ze=1,\qquad \|Z\|_{V\to\infty}\le C,\qquad
 \|Z-J\|_2+\|SZ-ZQ\|_2\le C\sqrt\epsilon,\\
 J^*Z=I+O(\epsilon),\quad Z^*Z=I+O(\epsilon),\quad
 J^*SZ=Q+O(\epsilon),\quad Z^*SZ=Q+O(\epsilon).
 \end{gathered}\tag{K2}
$$

The first line follows from (4) and $|\lambda-r'|e^{-\lambda}\le C|e^{-\lambda}-e^{-r'}|$ on $\lambda\ge0$ for each target decay rate $r'$. To see the second line, the three compressions $J^*e^{jS}J=e^{jQ}+O(\epsilon)$ are known for $j=0,1,2$. For $x\log x$ and $x^2\log x$ on $[0,1]$, subtract the linear interpolant at the two target step eigenvalues of a matrix entry, using value and derivative if they coincide. The remainder is the product of the two linear factors times a bounded function. On $e^S$ each end factor costs $O_2(\sqrt\epsilon)$ by (4). This argument works for any continuous function on $[0,1]$ twice continuously differentiable near the target step spectrum.

The mean rate is $v=\sum_i\mathcal E(c_i)$, since each directed change occurs in two squared indicator differences and the form has factor $1/2$. In (3), or by differentiation at zero, $v_0=-\sum_i\langle c_i^0,Qc_i^0\rangle$. Consequently

$$
       \sum_i\|c_i-Zc_i^0\|_D^2=v-v_0+O(\epsilon).
       \tag{K3}
$$

Indeed the squared $L^2$ errors are $O(\epsilon)$ and both cross terms of the energy expansion are controlled by (K2). This proves the lower bound on $v$. With $\delta=\epsilon+(v-v_0)_+$ we also have

$$
 \|S c_i-J Q c_i^0\|_{D^{-1}}\le C\sqrt\delta,\qquad
 \gamma=b+q,\quad \|b\|_\infty\le C,\quad \|q\|_{E^{-1}}\le C\sqrt\delta .
 \tag{K4}
$$

Use $\|Sf\|_{D^{-1}}\le\|f\|_D$ and then (K2). On letter $i$, $\gamma=-S c_i$. Take the $E^{-1}$ norm and restrict to that letter, using $D\le2E$. In particular (C10) and (C14) hold with $\delta$ in place of $\zeta$, with no state-count factor. It suffices to prove the path estimates for small right sides, since TV is at most one.

### K.2. Transferring paths without a factor for the number of states

We isolate the estimates that replace (C5) in C.5. Suppose $\eta\ge s$, (K4)'s decomposition of $\gamma$ holds with $\eta$ in place of $\delta$, and we have two fixed finite lists of real vectors $g_\pm$ with

$$
 \|g_\pm\|_{E^{-1}}^2\le C\eta,\qquad
 |g_\pm(x)|\le C(1+\gamma_\pm(x)).
 \tag{K5}
$$

For arbitrary choices from the two lists,

$$
 \left\|\int_0^U |e^{tL_\pm}g_\pm|\,dt\right\|_W^2\le C_U\eta,
 \qquad
 \int_0^U|\langle g_-,e^{tL_+}g_+\rangle|\,dt\le C_U\eta .
 \tag{K6}
$$

The first absolute value is pointwise. We prove both estimates, since just integrating a pointwise error against stationary probabilities would lose the weight needed after the first switch.

**The reversible estimate.** If $\|a\|_{E^{-1}}^2\le C\eta$ and $z(t)=e^{tL_s}a$, the spectral theorem gives

$$
 \int_0^\infty e^{-t}\|z(t)\|_2^2\,dt
 =\langle a,(I-2L_s)^{-1}a\rangle\le C\eta,\qquad
 \int_T^{2T}\|z(t)\|_E^2\,dt\le C\eta e^T(1+1/T).
 \tag{K7}
$$

For the second estimate $\|z(T)\|_2^2\le C\eta e^T/T$ by monotonicity. Integrate the derivative of the squared norm and use monotonicity again for the identity part of $E$. Both inequalities hold for $w(t)$ obtained by applying a fixed bounded 1-Lipschitz scalar function vanishing at zero to $z(t)$. Indeed the form of $E$ is a sum of squared same-letter differences and weighted squares. Thus

$$
 \|w(t)\|_W^2
 \le C\|w(t)\|_2^2+C\sqrt\eta\,\|w(t)^2\|_E
 \le C\|w(t)\|_2^2+C'\sqrt\eta\,\|w(t)\|_E .
$$

By Cauchy–Schwarz and (K7), the $W$ norm of $\int_T^{2T}e^{-t}|w(t)|\,dt$ is at most $C\sqrt\eta\,e^{-T/2}\sqrt{T(1+T)}$. For example in the squared norm use $T e^{-2T}\int_T^{2T}\|w(t)\|_W^2dt$ and bound the integral of the $E$ norm by $\sqrt T$ times its quadratic integral to the power $1/2$. This is summable in norm over $T=2^j$, $j\in\mathbb Z$.

For $g_s$ satisfying (K5) with $\gamma$ in place of $\gamma_\pm$, apply this result to $|e^{tL_s}g_s|$ clipped at a large fixed $M$. Positivity and substochasticity give

$$
 |e^{tL_s}g_s|\le C(1+e^{tL_s}\gamma)\le M+C(e^{tL_s}q)_+ .
$$

The negative part of $e^{tL_s}q$ is bounded because $q\ge-\|b\|_\infty$. It too has the clipped estimate. The signed discounted integral equals $E^{-1}q$, of $E$ norm $O(\sqrt\eta)$ and hence of the same order in $W$. This bounds the positive part as well. We obtain the first estimate of (K6) for $L_s$, removing the discount up to $U$.

**Stopping at the first switch.** For either direction start at $x$ and stop at the earlier of an independent exponential clock of rate one and the first letter change. Include the jump at that change. Let $d_\pm(x)$ be the relative entropy of this stopped hidden path under $K_\pm$ against the stopped path under $S$. All total exits coincide. The expected log ratio is the expected integral up to stopping of

$$
 a_\pm(x)=\sum_{y\ne x}(K_\pm)_{xy}\log((K_\pm)_{xy}/S_{xy}).
$$

Indeed the log ratio sums these log factors at jumps, and before stopping each jump has its original rate. Thus

$$
 d_\pm=(I-L_\pm)^{-1}a_\pm,\qquad
 \int(1+\gamma_\mp)d_\pm\,d\pi=\int a_\pm\,d\pi\le s/2 .
 \tag{K8}
$$

The identity uses $(I-L_\mp)1=1+\gamma_\mp$ and adjointness. The last bound is the full-time relative entropy comparison of Section 2.1 applied over one unit of time. The edge inequality in B.3, summed by Cauchy–Schwarz over the changes out of each state, gives

$$
 \int\frac{(\gamma_+-\gamma_-)^2}{\gamma_++\gamma_-}\,d\pi\le Cs,\qquad
 \int(\gamma_\pm-2\gamma_\mp)_+\,d\pi\le Cs
 \tag{K9}
$$

with zero quotients at zero denominators. On the set where one rate exceeds twice the other the fraction dominates a constant times the larger rate.

For each $g_\pm$ in (K5) put $f=g_\pm/(1+\gamma_\pm)$ and $g_s=f(1+\gamma)$. The function $f$ is bounded. By $E\ge W$ and (K9), $\|g_s-g_\pm\|_{E^{-1}}\le C\sqrt s$. In particular $\|g_s\|_{E^{-1}}\le C\sqrt\eta$. With $u_\pm(t)=e^{tL_\pm}g_\pm$ and $u_s(t)=e^{tL_s}g_s$, the signed densities of the stopping time weighted by $f$ at the state immediately **before** stopping are $e^{-t}u_\pm(t)$ and $e^{-t}u_s(t)$. This holds for both possible stopping causes together. The two directions may use different $f$. Pinsker's inequality gives

$$
 \int_0^\infty e^{-t}|u_\pm(t)-u_s(t)|\,dt
 \le C\min(1,\sqrt{d_\pm(x)})
$$

at each $x$. Its squared $W$ norm is $O(s)$ by (K8)–(K9), using
$1+\gamma\le C(1+\gamma_\mp)+(\gamma_\pm-2\gamma_\mp)_+$. The reversible estimate now gives the first assertion of (K6).

**A product with opposite orientations.** Write $m_\pm(t)=e^{tL_\pm}\gamma_\pm$, $m_s(t)=e^{tL_s}\gamma$. Use $d\mu=e^{-t}dt\,d\pi$ and $\Phi(x)=\min(x^2,|x|)$. We claim

$$
        \int\Phi(u_\pm)\,d\mu\le C\eta . \tag{K10}
$$

For the two stopped-path measures let $p,q'$ be their densities on the paths at a given stopping time, with the common $e^{-t}$ factored out. The inequality
$|\int f(p-q')|^2\le 2\|f\|_\infty^2\int(p+q')\int(\sqrt p-\sqrt{q'})^2$
uses Cauchy–Schwarz. Their clock densities before discount are at most one and their switch densities are $m_\pm,m_s$. The integrated squared difference of square roots is at most the relative entropy, as follows by Jensen applied to the affinity. By (K8), also restricting to switches and marginalizing for the second term,

$$
 \int\frac{|u_\pm-u_s|^2}{2+m_\pm+m_s}\,d\mu
       +\int(\sqrt{m_\pm}-\sqrt{m_s})^2\,d\mu\le Cs .
$$

By (K7) the integrals of $u_s^2$ and $(m_s-e^{tL_s}b)^2$ are $O(\eta)$. On $m_s>M$ for a sufficiently large fixed $M$, the integral of $1+m_s$ is therefore $O(\eta)$. On $m_\pm>4M$, either $m_s\ge m_\pm/4$ or the squared difference of roots dominates $m_\pm/4$. In particular the integral of $1+m_s+m_\pm$ on the union of the two exceptional sets is $O(\eta)$. Use $|u_\pm|\le C(1+m_\pm)$ there and the bounded denominator elsewhere. This proves (K10).

Apply (K10) also to $w_\pm=e^{tL_\pm}(\gamma_\pm-b)$, which satisfies the input conditions by (K9). These two functions are bounded below by $-\|b\|_\infty$, so $(w_+ w_-)_-\le C(\Phi(w_+)+\Phi(w_-))$. On the other hand

$$
 \int w_+ w_-\,d\mu
 =\langle \gamma_--b,(I-2L_+)^{-1}(\gamma_+-b)\rangle=O(\eta).
$$

The symmetric part of $I-2L_+$ dominates $E$, hence its inverse has norm at most one from the $E^{-1}$ norm to the $E$ norm, by pairing the equation with its solution. Thus $\int|w_+ w_-|\,d\mu=O(\eta)$. Since $m_\pm-w_\pm$ are bounded,

$$
 |u_+u_-|\le C\big[\Phi(u_+)+\Phi(u_-)+|w_+ w_-|\big].
$$

When both absolute values exceed a sufficiently large constant use the last product, and otherwise use the first two terms. Integrate and split $e^{tL_+}$ at $t/2$ to obtain the second assertion of (K6).

**Consequence for the whole record.** Let $J_\pm$ be uniformly bounded from $V$ to $L^\infty$, sending $e$ to one and preserving letters. Use $T_\pm=K_\pm J_\pm-J_\pm Q$. Suppose

$$
 J_-^*J_+=I+O(\eta),\qquad
 J_\mp^*T_\pm=O(\eta)
 \tag{K11}
$$

and that (K5) holds for all letter blocks of $T_\pm$ on a fixed basis. Then $\mathcal D_U\le C_U\eta$. Indeed (K6) gives (C13) and the forcing integral in the equation for $Z(t)$ of C.5 with right sides $C_U\eta$. The weighted Cauchy–Schwarz bound for the term with $F_\pm$ is unchanged. Equation (C14) uses only the assumed decomposition of $\gamma$ and holds with $\eta$. Thus (C15) has right side $C_U\eta$ for the squared norm. In the stationary argument (K11) gives the initial projected error and now also a Gram error of size $O(\eta)$ multiplying the target path matrices of bounded integrated norm. The remaining estimate pairs two $O_U(\sqrt\eta)$ norms exactly as at the end of C.5. This proves the consequence without any factor depending on the hidden state count.

### K.3. Getting the projected generator error from one step

The following way of verifying (K11) is useful for either orientation. Assume $J_-^*J_+=I+O(\eta)$,
$J_\mp^*e^{K_\pm}J_\pm=e^Q+O(\eta)$ and $\|T_\pm\|_{V\to D^{-1}}\le C\sqrt\eta$. Then $J_\mp^*T_\pm=O(\eta)$. Indeed put $Y_\pm(t)=e^{tK_\pm}J_\pm-J_\pm e^{tQ}$. Each column $y$ satisfies $y'=K_\pm y+T_\pm e^{tQ}z$ for a unit basis vector $z$. From the symmetric part of $K_\pm$,

$$
 (\|y\|_2^2)'+\|y\|_D^2\le 2\|y\|_2^2+C\eta.
$$

The zero initial condition gives $\sup_{t\le1}\|Y_\pm(t)\|_2^2+\int_0^1\|Y_\pm(t)\|_{V\to D}^2dt\le C\eta$. In the Duhamel integral for $J_\mp^*Y_\pm(1)$ replace $e^{(1-t)K_\mp}J_\mp$ by $J_\mp e^{(1-t)Q}$. The price is $O(\eta)$ by the integrated energy estimate paired with $T_\pm$. Thus
$\int_0^1 e^{(1-t)Q}J_\mp^*T_\pm e^{tQ}\,dt=O(\eta)$. In a target eigenbasis every matrix element is multiplied by a fixed positive number. This proves the assertion.

When the target is Markov take $J_+=J_-=J$ lifting the colour functions. Equations (K3)–(K4) and $\|A'f\|_{D^{-1}}\le C\sqrt s\|f\|_\infty$ from C.4 give the required generator error with $\eta=\delta$. The first two pair laws supply the compressions. For (K5) use $D\le2E$, the commutation of the projections with $E$, and the bound by $\gamma_\pm$ for the absolute value of $K_\pm c_i$. Applying K.2 proves the switch-count bound for Markov targets.

### K.4. Additional prediction coordinates

For targets with memory we first compare the candidate to $S$ at path cost $O_U(\sqrt s)$ by Section 2.1. The switch rate is unchanged. We give a version of the remaining argument that also works after deleting short excursions in K.5.

Let $\widehat S$ be a stationary reversible generator with its own $D,E,\gamma$ as above, marked by hats. Suppose $\widehat\gamma$ has the decomposition in (K4) with squared error $O(\eta)$. Suppose there is a uniformly bounded map $Z'$ sending $e$ to one with the following properties in the new stationary measure:

- $Z'^*Z'=I+O(\eta)$,
- for a fixed basis of letter-supported vectors including $c_i^0$, the part of each column outside its letter, and $Z'c_i^0-\widehat c_i$, are $O_1(\eta)$,
- $\widehat S Z'-Z'Q=O_1(\eta)$.

Here $O_1$ denotes the operator bound into $L^1$ or the $L^1$ bound of an individual column. We show that the path law under $\widehat S$ has error $O_U(\eta)$.

Smooth by $V'=\int_1^2 e^{t\widehat S}Z'e^{-tQ}\,dt$. Then $V',\widehat S V'$ are uniformly bounded pointwise. The latter follows by integrating a derivative and adding $V'Q$. The same derivative and $L^1$ contraction show that $V'-Z'$ and $\widehat S V'-V'Q$ are $O_1(\eta)$. For each letter-supported basis vector $z$, set $J_0 z$ equal to $V'z$ restricted to that letter and zero elsewhere, except that $J_0 c_i^0=\widehat c_i$. Thus $w=(J_0-V')z$ is bounded with $\|w\|_1\le C\eta$ and

$$
 |\widehat S J_0z|+|\widehat S w|\le C(1+\widehat\gamma).
$$

Indeed the commutator with a letter projection has only across-letter edges. With $I_w=\int\widehat\gamma |w|\,d\widehat\pi$ this gives

$$
 \|w\|_{\widehat D}^2\le C(\eta+I_w),\qquad
 I_w\le C\eta+C\sqrt\eta\big(\|w\|_{\widehat D}+\sqrt{I_w}\big).
 \tag{K12}
$$

For the second estimate pair the decomposition of $\widehat\gamma$ with $|w|$. Taking absolute values contracts the $\widehat E$ form. Its same-letter energy is bounded by the full energy and its killing term by $C I_w$ since $w$ is bounded. Absorption gives $\|w\|_{\widehat D}^2+I_w\le C\eta$. Thus $T=\widehat S J_0-J_0 Q$ has $\widehat D^{-1}$ norm $O(\sqrt\eta)$, using also that bounded columns of $L^1$ size $O(\eta)$ have $L^2$ size $O(\sqrt\eta)$. The projected residual $J_0^*T$ is $O(\eta)$ directly. In the term with $\widehat S w$ move $\widehat S$ to $J_0$ and use (K12). Every other term is $O_1(\eta)$ against bounded columns. Likewise $J_0^*J_0=I+O(\eta)$. The letter blocks satisfy (K5), so K.2 applies with both orientations equal to $\widehat S$ and both maps equal to $J_0$.

To obtain the switch-count assertion in general take $\widehat S=S$, $Z'=Z$ and $\eta=\sqrt\epsilon+(v-v_0)_+$. The hypotheses follow from (K2), (K4) and the letter identities for $J$. This proves the first path bound of (K1).

### K.5. A trace chain removes rare visits

We give a sufficient condition on columns supported in individual letters. Suppose there exist uniformly bounded $\psi_i$ supported in letter $i$ with

$$
 \sum_i\|\psi_i-Zc_i^0\|_D^2\le C\rho,\qquad \epsilon\le\rho .
 \tag{K13}
$$

Then $\mathcal D_U\le C_U(\rho+a(\epsilon))$. We can assume $\rho$ small. Although (K13) looks like (K3), it allows arbitrarily many switches at sites that the trajectory almost never visits.

Let $\psi=\sum_i\psi_i$, $G=\{\psi\ge1/2\}$ and $C_0=G^c$. Since $Ze=1$, $\|1-\psi\|_D^2\le C\rho$. In particular $\pi(C_0)\le C\rho$. The chance of *visiting* $C_0$ before $U$ is $O_U(\rho)$ under $S$. In fact for the hitting time $\tau_0$ the function $u(x)=\mathbb E_x e^{-\tau_0}$ equals one on $C_0$ and satisfies $Du=0$ on $G$. This follows by conditioning on the first jump and includes the value zero on components never hitting $C_0$. It minimizes the squared $D$ norm subject to those boundary values by orthogonality. Moreover
$\int u\,d\pi=\langle1,Du\rangle=\|u\|_D^2$. Compare with $\min(1,2|1-\psi|)$ and multiply by $e^U$. The visit event is time-reversal invariant on this fixed interval, so (5) gives the same bound for $K$.

We need a product estimate. For a column $w=Zz$ on the unit ball and a uniformly bounded real $f$,

$$
 \sum_{x,y}\pi_x S_{xy} f(x)^2(w(x)-w(y))^2
 \le C(\|f\|_D^2+\epsilon).
 \tag{K14}
$$

The left side equals $\langle f^2,S(w^2)-2wSw\rangle$. The term with $Sw$ costs $C(\|f\|_2^2+\sqrt\epsilon\|f\|_2)$ by (K2). After summation by parts the other term is bounded by the square root of the left side times $C\sqrt{\mathcal E(f)}$, using bounded $w$, symmetry of the edges and Cauchy–Schwarz. Absorb the product.

Set $\widetilde c_i=\psi_i/\max(\psi,1/2)$. It agrees with $c_i$ on $G$. The multiplier $f=1/\max(\psi,1/2)-1$ is bounded with $\|f\|_D^2\le C\rho$ by Lipschitz continuity and its zero at $\psi=1$. Split $f\psi_i=fZc_i^0+f(\psi_i-Zc_i^0)$. For the first product expand edge differences and apply (K14), and for the second use boundedness and the two small $D$ norms. Thus

$$
 \|\widetilde c_i-Zc_i^0\|_D^2\le C\rho,\qquad
 \mathcal E(\widetilde c_i)\le-\langle c_i^0,Q c_i^0\rangle+C\rho .
 \tag{K15}
$$

For the energy, the cross term of $Zc_i^0$ with $c_i-Zc_i^0$ is $O(\epsilon)$ by (K2). The extra term with $\widetilde c_i-c_i$ is supported on $C_0$ on its second side and costs $O(\pi(C_0)+\sqrt{\epsilon\pi(C_0)})$ by (K2).

For $P=K$ or $P=S$ delete the time spent in $C_0$, obtaining a chain $P^G$ on $G$ with stationary law $\pi_G=\pi(\cdot\mid G)$. For a function on $G$ extend it harmonically under $P$ on $C_0$ by expectation at first return. Use zero on closed components missing $G$. Applying $P$ to this extension and restricting to $G$ gives $P^G$, by conditioning on the first jump from $G$ and the return point. Returns to the same state can be discarded by memorylessness. Integrating the generator identity proves stationarity. Conditioning the initial law costs $O(\rho)$, and the paths agree until the original process visits $C_0$, so the path TV change over any fixed horizon is $O_U(\rho)$.

This operation satisfies

$$
 \sigma(P^G)\le \sigma(P)/\pi(G),\qquad
 v(P^G)\le v_0+C\rho .
 \tag{K16}
$$

For the first inequality assign a weight to every jump string from $G$ up to the next point of $G$, including direct steps and returns to the same state. Use stationary flow on the first edge and embedded jump probabilities thereafter. Its log ratio to the reversed string is the sum of edge log flow ratios, since the internal exit factors cancel. Every edge on a component meeting $G$ is used with total weight equal to its stationary flow. Indeed on $C_0$ the incoming weight vector is the sum of the entrance vector propagated by powers of the internal jump matrix. On the relevant components this matrix is transient, and flow conservation gives the same unique solution. Components missing $G$ contribute nonnegative dissipation separately. Grouping strings by their endpoints now gives the claim by the log-sum inequality. A return to the same state contributes zero after grouping. This also gives reversibility of $S^G$.

For the second inequality let $u_i$ be the harmonic extension of $c_i|_G$ for $P$ and $a_i=\widetilde c_i-u_i$. Thus $a_i$ vanishes on $G$ and $0\le u_i\le1$. With $P=S+A_P$ we have $\langle a_i,P u_i\rangle=0$ and

$$
 \mathcal E(u_i)=\mathcal E(\widetilde c_i)-\mathcal E(a_i)-2\langle a_i,A_P u_i\rangle .
$$

The last term has magnitude at most $C\sqrt s\,\|a_i\|_D$ by C.4. Absorb the energy of $a_i$ and use its boundedness and support on $C_0$ for the $L^2$ term. Since $v(P^G)=\sum_i\mathcal E(u_i)/\pi(G)$, (K15) proves (K16).

For the Markov target apply K.3 to $K^G$, whose pair-law errors are $O(\rho)$ and whose switch excess and dissipation are $O(\rho)$ by (K16). For a general target first pass to $S$, then to $\widehat S=S^G$. We must avoid taking a square root of the error $\rho$ of the trace. Use K.4 with $Z'=Z|_G$ and $\eta=\sqrt\epsilon+\rho$. The Gram and letter bounds follow from (K2), boundedness and $\pi(C_0)=O(\rho)$. Apply (K4) afresh to $\widehat S$ using its grid error and switch excess $O(\rho)$ to get the required decomposition of $\widehat\gamma$. To verify the $L^1$ residual for $Z'$, extend any sup-norm unit test function $f$ on $G$ harmonically by $S$ to $\bar f$. Then

$$
 \pi(G)\langle f,\widehat S Z'z\rangle_{\pi_G}
        =\langle \bar f,S Zz\rangle_\pi .
$$

Indeed $S\bar f$ vanishes on $C_0$, so the extension of the other column there does not affect this pairing. Use (K2) and the omitted mass bound to obtain the claimed residual. K.4 and the two path comparisons now prove the consequence of (K13).

### K.6. The probability of one whole constant interval

Let $h_s(T)$ denote the probability for $S$. By reversal invariance $|h_s(T)-h(T)|\le Ts/2$. Work first with a general target, $0<\epsilon\ll1$ and one letter $i$. Write

$$
 c=c_i,\quad c^0=c_i^0,\quad
 u(t)=e^{tL_s}c,\quad y(t)=e^{tL_0}c^0,\quad
 w(t)=u(t)-Zy(t),\qquad I_w=\int_0^T\|w(t)\|_D^2dt .
$$

Let $F_s=S-L_s$. The vector $F_s u(t)=Su(t)-u'(t)$ is nonnegative and supported outside letter $i$. Define $A_t(z)=\langle Zz,F_s u(t)\rangle$. Differentiation gives

$$
 \begin{aligned}
 \langle c^0,y(T)\rangle-\langle c,u(T)\rangle
      &=\int_0^T A_t(y(T-t))\,dt+O_T(\sqrt\epsilon),\\
 \tfrac12(\|w(t)\|_2^2)'&=-\mathcal E(w(t))+A_t(y(t))+O_T(\sqrt\epsilon).
 \end{aligned}\tag{K17}
$$

For the first identity differentiate $\langle Zy(T-t),u(t)\rangle$. On letter $i$, $(SZ-ZL_0)y$ is $O_2(\sqrt\epsilon)$ because $(Q-L_0)y$ belongs to the other letters and $J$ preserves letters. Use (K2) at the two endpoints. For the second use $w'=Sw-F_su+(SZ-ZL_0)y$, $\langle u,F_su\rangle=0$ and that $w$ is $O_2(\sqrt\epsilon)$ off the letter. There is no uniform bound on $F_s$ and $Zz$ can be signed.

**Positive comparison vectors.** In $E_iV$ take the cone of finite nonnegative sums of word vectors starting at $i$ with arbitrary positive gaps. It includes $c^0$ and, with each word $z$, also $c^0-z$ by summing the other words on the same schedule. Since the words span the block, every nonzero functional nonnegative on the cone is strictly positive on $c^0$. The slice of such functionals with value one on $c^0$ is compact by using any fixed word basis, and is nonempty by (1). For each such functional $l$, $l(y(t))$ is nonnegative and nonincreasing. Indeed discretize a constant interval as in (3), and compare two lengths by refining the shorter mesh and adding conditions for the remaining time. The difference of the event vectors is a sum of word vectors. Analyticity and $l(y(0))=1$ now give strict positivity for every finite $t$, since a zero would force vanishing thereafter.

By compactness there is a fixed $b_0>0$ such that $y(t)-b_0c^0$ lies in the interior of the closed cone for every $t\in[0,T]$. Consequently there are finitely many actual words $z_j$ and nonnegative bounded functions $a_j$ of bounded variation with

$$
 y(t)=b_0 c^0+\sum_j a_j(t) z_j . \tag{K18}
$$

To see this choose a small simplex around each interior point and approximate its vertices by elements of the cone so that the point stays inside. Use barycentric coordinates in a neighbourhood and pass to a finite partition of the interval. The coefficients are smooth on each piece. The same reasoning applies to any compact subset of the interior.

**Keeping the signs in the candidate.** Realize each word $z_j$ as its actual conditional function $v_j$ under $S$. Then $0\le v_j\le c$ and $\|v_j-Jz_j\|_2\le C\sqrt\epsilon$ by telescoping (4) along that word. For $c^0$ use $v_c=c$. Put $\lambda=\epsilon^{-1/2}$, $V_j=\lambda(\lambda I-S)^{-1}v_j$ and $R_j=V_j-Zz_j$, with the analogous definitions for $c$. Positivity gives $0\le V_j\le V_c$ and

$$
 \|R_j\|_2\le C\sqrt\epsilon,\qquad \|R_j\|_D\le C\epsilon^{1/4}.
$$

Apply the normalized resolvent to $v_j-Zz_j$ using the $L^2$ contraction and its $L^2$ to $D$ norm $O(\sqrt\lambda)$. The remainder is $(\lambda I-S)^{-1}SZz_j$ with $\|SZz_j\|_2\le C$. For any of the fixed coefficients in (K18), their time reversals or a constant, on any subinterval $I\subset[0,T]$,

$$
 \left|\int_I a(t)\langle R_j,F_s u(t)\rangle\,dt\right|
        \le C_a\big(\sqrt\epsilon+\epsilon^{1/4}\sqrt{I_w}\big).
 \tag{K19}
$$

Indeed use $F_su=Su-u'$. Integrate the derivative term by parts, using bounded variation, $\|u(t)\|_2\le1$ and the $L^2$ bound for $R_j$. In the other term write $u=Zy+w$, use the uniform $L^2$ bound for $SZy$ and then the energy pairing with $w$.

Set $\Lambda=\int_0^T\langle V_c,F_su(t)\rangle dt\ge0$. By (K18)–(K19) the integral in the first line of (K17) is at least $b_0\Lambda-C(\sqrt\epsilon+\epsilon^{1/4}\sqrt{I_w})$. The integral of the $A_t$ term in the second line over any initial subinterval is at most $C(\Lambda+\sqrt\epsilon+\epsilon^{1/4}\sqrt{I_w})$. Integrate the second line to bound both $\sup_t\|w(t)\|_2^2$ and the energy integral, using $w(0)=O_2(\sqrt\epsilon)$. Absorb the product with $\sqrt{I_w}$ to obtain

$$
 I_w\le C(\Lambda+\sqrt\epsilon),\qquad
 \langle c^0,y(T)\rangle-\langle c,u(T)\rangle
       \ge (b_0/2)\Lambda-C\sqrt\epsilon .
 \tag{K20}
$$

Summing over letters gives the upper bound on $h(T)$ and controls the sum of the $I_w$ by $C_T(\sqrt\epsilon+(h_0(T)-h(T))_+)$. In finite dimension $c^0=y(0)$ belongs to the span of $y(t)$ at $0<t<T$ by continuity. Replace a basis of these vectors by averages over small intervals, preserving the span. Thus for a bounded signed weight $a_i$ we have $\int_0^T a_i(t)y(t)dt=c^0$. Set $\psi_i=\int_0^T a_i(t)u(t)dt$. These columns are bounded, supported on their letters and satisfy (K13) with this last error bound for $\rho$. This proves the general assertion.

### K.7. Removing the square root for a Markov target

Let $r_i$ be the target exit rate at letter $i$, $z_0=Zc_i^0$, $c=c_i$ and $r'=r_i$. For every fixed $\theta>0$ and real $z$ supported on letter $i$ with a fixed sup-norm bound,

$$
 \mathcal E(z)-r'\|z\|_2^2\ge
       -\theta\|z-c\|_2^2-C_\theta\epsilon .
 \tag{K21}
$$

First set $f=z-z_0$. Expanding the form on the left gives

$$
 \mathcal E(f)-r'\|f\|_2^2+O(\epsilon+\sqrt\epsilon\|f\|_2).
$$

The constant term uses (K2). The cross term with $(-S-r'I)z_0$ has a residual of $L^2$ size $O(\sqrt\epsilon)$ and a bounded combination of the other letter indicators, since $J$ is now the colour lift. On those letters $f=-z_0$ and the indicator pairings are $O(\epsilon)$ by $J^*Z=I+O(\epsilon)$.

For a fixed small $a>0$,

$$
 \mathcal E(f)\ge a^{-1}\langle f,(I-e^{aS})f\rangle
 \ge \frac{1-B(a)_{ii}}{a}\|f\|_2^2
             -C_a(\epsilon+\sqrt\epsilon\|f\|_2)
$$

where $B(a)_{ii}$ is the target return probability. In fact the part of $f$ outside letter $i$ has norm $O(\sqrt\epsilon)$. With $f_i=\mathcal E_i f$, kernel positivity and symmetry give
$\langle f_i,e^{aS}f_i\rangle\le\langle f_i^2,e^{aS}c\rangle$.
On $i$ the latter semigroup column equals $B(a)_{ii}+O_2(\sqrt\epsilon)$ by (4), and $\|f_i^2\|_2\le C\|f\|_2$. Now $(1-B(a)_{ii})/a\to r'$ as $a\downarrow0$. Choose $a$ to approximate $r'$ within a small fraction of $\theta$, absorb the cross term and use $\|z_0-c\|_2^2=O(\epsilon)$ to obtain (K21).

Use $z(t)=e^{r't/2}e^{tL_s/2}c$, $b(t)=\|c\|_2^2-\|z(t)\|_2^2$ and $m=\max_{0\le t\le T} b(t)\ge0$. Then

$$
 \|z(t)-c\|_2^2=2b(t/2)-b(t),\qquad
 b'(t)=\mathcal E(z(t))-r'\|z(t)\|_2^2 .
$$

The function $b$ is concave by the spectral theorem on the letter. By (K21),
$b'(t)-\theta b(t)\ge-2\theta m-C_\theta\epsilon$. Fix $\theta T$ sufficiently small and integrate the derivative of $e^{-\theta t}b(t)$ from a maximum to $T$. This gives $b(T)\ge m/2-C_T\epsilon$. Concavity and $b(0)=0$ then give $\sup_{t\le T}|b(t)|\le C_T(m+\epsilon)$. Thus $\|z(t)-z_0\|_2^2\le C_T(m+\epsilon)$. In the expansion preceding (K21) integrate the identity for $b'(t)$ to get

$$
       \int_0^T\|z(t)-z_0\|_D^2dt\le C_T(m+\epsilon).
$$

The sum of $e^{-r_iT}b_i(T)$ over letters is $h_0(T)-h_s(T)+O(\xi)$ by the one-time masses. Hence $h(T)-h_0(T)\le C_T\epsilon$ and the sum of the maxima is bounded by $C_T(\epsilon+(h_0(T)-h(T))_+)$. The columns $\psi_i=T^{-1}\int_0^T z_i(t)dt$ satisfy (K13) with this value of $\rho$ up to a fixed factor. Apply K.5. At $\epsilon=0$ the oriented output agrees at all times by Proposition 1a, or in the Markov case by (4) at zero error using the pair laws. Thus (K1) holds also on the boundary. $\square$

### K.8. Sharp errors even when an additional observation is exact

We give two ways of reading the same perturbation. With one white state and two black states it preserves the visible switch rate and changes the probability of an entirely black record. With three black states we can also make the **total** probability of no switch at one prescribed duration agree exactly. In both cases the target generator $Q$ is symmetric with uniform stationary measure. The black states have pairwise rates one, and the white state connects to them at respective rates $1,2$ or $1,2,3$ in both directions. Write $P$ for the white stationary mass, $f$ for the black indicator and $u$ for a unit vector supported on black with $\langle u,f\rangle=0$. Fix a small constant $\kappa>0$.

**Grid error alone.** Split the white state into two equally weighted sites. On the old space and the single normalized white contrast take the self-adjoint generator

$$
 \begin{pmatrix}
 Q-\kappa^2 uu^*/R & \kappa u\\
 \kappa u^* &-R
 \end{pmatrix}. \tag{K22}
$$

It kills the constant. For large $R$ the white pair has positive density from the contrast, of order $R$. The other off-diagonals are uniformly small perturbations of positive densities for small $\kappa$. Both letter indicators are orthogonal to $u$, so $v=v_0$ exactly. The all-white probability is unchanged at every duration.

On starting a unit column on the old space, denote the evolved column by $(a(t),b(t))$. Then

$$
 b(t)=\kappa\int_0^t e^{-R(t-z)}u^*a(z)\,dz
     =\kappa u^*a(t)/R+O(R^{-2}+e^{-Rt}/R).
$$

Indeed contraction gives $b=O(1/R)$ from the integral and the equation for $a$ gives $a'=O(1)$, so we may integrate by parts. The term of order $1/R$ cancels the perturbation in the equation for $a$. The integrated error on a bounded interval is $O(R^{-2})$. Thus the old-space compression of the semigroup is $e^{tQ}+O(R^{-2})$, and both off-diagonal blocks are $O(R^{-1})$ by symmetry. Letter projections preserve the two summands. A product between old-space endpoints uses either no cross terms or at least two. This gives joint TV error $O(R^{-2})$ at any fixed number of times within a bounded interval.

**Dissipation alone with exact samples.** Use the integer-time blocks of D.1–D.2, with the terminal speed $S$ above a sufficiently large fixed lower bound. In this construction $S$ denotes that scalar. Set

$$
 H=(-R)\oplus\bigoplus_{j<J}H_j\oplus(-S),\qquad
 y=\frac{\kappa}{R}\begin{pmatrix}1\\(t_j b_j)_{j<J}\\\sqrt{w_J}\end{pmatrix},
 \qquad
 x=\frac{\kappa}{R}\begin{pmatrix}1\\(t_j b_j)_{j<J}\\-\sqrt{w_J}\end{pmatrix}.
$$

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

Extend $x,y$ by zero on these means, put $\mathcal H=H\oplus M$, and use (D5) with $X=-u x^*$, $Y=y u^*$, and $Q$ in the target block. All the added coordinates are in white, so (D3) and the invariant subspace argument of D.3 give exact sampled words. The transformed generator kills the constant on both sides and its blocks are

$$
 \begin{aligned}
 K_{11}&=Q-d_R u u^*,&
 K_{12}&=u(-\mathcal H^*x)^*+(Qu)x^*,\\
 K_{21}&=(-\mathcal H y)u^*+y u^*(Q-d_R u u^*),&
 K_{22}&=\mathcal H+Y K_{12}.
 \end{aligned}\tag{K23}
$$

We verify the signs and cost. Before the transformation the old target block has bounded density, strictly positive between distinct old sites. On white its constant part is a fixed negative diagonal density. Between different white pairs $i,l$, expanding the mean basis of D.4 gives a term $d_l R_i/2$ for an auxiliary endpoint $i$ and $d_i R_l/2$ for an auxiliary endpoint $l$. This uses equal masses in each block and its row and column sums $-R_i/2$. The double subtraction costs $O(\sum_l\mu_l R_l)=O(R^{-2})$ with the sum over auxiliary pairs. When both indices are in the same block there is also $(M_{il}\pm(H_j)_{il})/\mu_l$ in the density according to the signs. This term is nonnegative and comparable in both directions whenever nonzero. Within one auxiliary pair the opposite-site coefficient $(M_{ll}-H_{ll})/\mu_l$ is at least $R_l/(5\mu_l)$, and within the ordinary pair one gains $R/\mu_b$. As the $d_l$ in D.4 are bounded above and away from zero, choosing the terminal speed sufficiently large leaves a uniform positive lower bound on all off-diagonals and bounded directional ratios.

In actual function values $x,y$ are $O(\kappa/R)$ on the ordinary pair and $O(\kappa/R_l)$ on auxiliary pairs. Consequently $\mathcal H^*x,\mathcal H y$ are uniformly $O(\kappa)$, using the row and column bounds and identical masses within each block. Equation (K23) changes densities by at most $C(\kappa+\kappa^2)$ and preserves the preceding signs and ratios for small fixed $\kappa$. Total flow touching auxiliary pairs is $O(R^{-2})$, since their point exits are $O(1+R_l)$ by the diagonal entries. Away from those pairs $K_{12}-K_{21}^*$ has density $O(R^{-2})$, since $x=y$ and $\mathcal H^* x=\mathcal H y$ there. The ordinary contrast part of $Y K_{12}$ is symmetric there and $K_{11}$ is symmetric. Hence the dissipation is $O(R^{-2})$ by bounded ratios on the auxiliary edges and the squared-difference estimate on the other edges.

For both letter indicators $c$, $u^*c=0$. Therefore $v=v_0$ and for all real $t\ge0$

$$
 e^{tK}c=(e^{tQ}c,\ Y e^{tQ}c),\qquad
 c^*e^{tK}=(c^*e^{tQ},-c^*e^{tQ}X).
$$

At three arbitrary times the middle letter projection on the added coordinates is zero or the identity, and $XY=0$. All such laws agree exactly. At four black readings with gaps $a,t,b$, both internal projections remove every added coordinate. The difference is
$\langle f,e^{aQ}u\rangle(x^*e^{tH}y)\langle u,e^{bQ} f\rangle$.
With two black sites the outer factors have nonzero derivatives at zero, as does the middle one by the formula for $d_R$. Thus some four-time laws differ.

**A black interval.** In either construction let $L$ be the target restriction to black and put $d_R=\kappa^2/R$ in (K22). The probability of an entirely black interval of length $t$ differs from its target value by

$$
 \begin{aligned}
 \langle f,(e^{t(L-d_R u u^*)}-e^{tL})f\rangle
     &=-d_R I_u(t)+O_U(R^{-2}),\\
 I_u(t)&=\int_0^t g_u(z)g_u(t-z)\,dz,\qquad
 g_u(z)=\langle u,e^{zL} f\rangle .
 \end{aligned}\tag{K24}
$$

This is Duhamel expanded twice, uniformly over $t\le U$ and the unit sphere. For (K23) the probability of an entirely white interval differs by only $O_U(R^{-2})$. Indeed in the white compression the old diagonal is unchanged and the cross blocks with the old white coordinate are $O(1/R)$ in operator norm because only multiples of $x,y$ remain there. The full white compression and each diagonal compression generate contractions by dissipativity. Two Duhamel insertions are necessary to return to the old white coordinate. For (K22) the white probability agrees exactly.

With two black sites $g_u$ is a nonzero multiple of the difference of two real exponentials. The eigenvalues are distinct, $g_u(0)=0$ and $g_u'(0)\ne0$. Hence $I_u(U)>0$ for every $U>0$. This gives a path gap of order $1/R$ by (K1) and (K24) while $v=v_0$.

With three black sites $L=\mathbf1\mathbf1^\top-\operatorname{diag}(4,5,6)$ in ordinary coordinates. No eigenvector is perpendicular to $f$, since it would then be an eigenvector of the diagonal matrix with distinct entries and have zero sum. Thus the three eigenvalues are simple and $f$ is cyclic on black. In particular the target dimension is four by invariance under $L$ on this letter. There is a unit $u_+$ perpendicular to $f$ with $I_{u_+}(T)>0$, by using a difference of just two of the three exponentials. Take a unit $u_-$ perpendicular to both $f$ and $e^{(T/2)L}f$. The nonzero combination $g_{u_-}$ has zeros at $0,T/2$. A nonzero combination of three distinct real exponentials has at most two zeros counting multiplicities, by division by one exponential followed by Rolle's theorem and the corresponding fact for two exponentials. Both zeros are simple, so $g_{u_-}(z)g_{u_-}(T-z)<0$ for $0<z<T$ except at the midpoint. Thus $I_{u_-}(T)<0$.

At each sufficiently large $R$, vary $u$ continuously on the unit circle perpendicular to $f$ in black. By (K24) and the white estimate, the two signs force an intermediate $u_R$ with $h(T)=h_0(T)$ exactly. For every unit $u$ on this circle, analyticity and cyclicity imply a fixed nonzero sign of $g_u$ just to the right of zero, so $\max_{0\le t\le U}I_u(t)>0$. This maximum is continuous in $u$ and has a strictly positive minimum on the circle. The probability of an entirely black subinterval therefore gives $\mathcal D_U\ge c_U/R$ even for $u_R$.

For any small error budget choose $R$ a sufficiently large constant times its inverse square root. This proves sharpness of the $\sqrt\xi$ and $\sqrt s$ orders separately for both bounds in (K1), even imposing $v=v_0$ and $h(T)=h_0(T)$ together. For $\xi$ the construction uses five states in the four-state target example and is reversible. For $s$ every sampled word is exact, every triple of times agrees, and $O((\log(1/s))^2)$ states suffice by (D4). This state order is necessary to retain a gap at least $c_U\sqrt s$ under exact samples by (C1).

For the linear switch excess term let $\Delta\downarrow0$ and take the machines of Theorem F separately at each $\Delta$, with limiting switch excess $\Delta$. Choose them far enough along their respective sequences for $s\le\Delta^2$, $v-v_0$ between $\Delta/2$ and $2\Delta$, and the path gaps at $U,T$ between half and twice their positive limiting values $1-e^{-\Delta U/2}$ and $1-e^{-\Delta T/2}$, respectively. The Markov version of (K1) then forces $h_0(T)-h(T)\ge c\Delta$. Its upper bound is the path gap at $T$. This also proves sharpness of the linear deficit term. In the Markov case a common small reduction of both rates of a symmetric two-state target gives linear error in $\xi$ with neither positive switch excess nor no-switch deficit. This follows from the nonzero derivative of the two-time return probability and the matrix exponential bound on a fixed grid. In the three-cycle mixture of Section 2.2 the switch rates agree, both equal to $2(a_++a_-)/3$. At a fixed lag in $(0,\min(U,\tau/2)]$ the return probability gap is a positive multiple of the mixture weight, by the same cosine formula. Thus the linear term in $s$ in the switch-count bound is needed even with exact samples.

### K.9. Enclosing a cancellation with five states

Take the four-state target of K.8 and the reversible split (K22), with $R=32$ and $\kappa=1/4$. The white pair has individual masses $1/8$, contrast values $\pm2$ and internal rate $(R-6)/2$ in both directions. On black put $u=2a/|a|$ in ordinary coordinates, for a nonzero real triple $a$ of sum zero. Then $\|u\|_{L^2(\pi)}=1$ and all entries of $u$ are bounded by two in absolute value. Each rate from white to black loses at most $1/4$ from a baseline of at least one. In reverse the loss is at most $1/8$ from a baseline of at least $1/2$. A black-to-black rate loses at most $d_R=\kappa^2/R=1/512$ from one. These bounds hold along the entire continuous interpolation below.

The function **silent_interval** uses eight directions. The first two are the first and second differences $(1,0,-1)$ and $(1,-2,1)$. To vary the relative size of the two consecutive differences it uses $(j,-2j-1,j+1)$ for every $j=1,\ldots,6$. For each it encloses the no-switch deficit at duration one by applying Section 10.5's **exponential_action** to the black matrices $L$ and $L-d_R aa^\top/|a|^2$ on the column of ones, then summing with weights $1/4$. The white probabilities cancel exactly. The signs in this order are $+,+,+,-,-,+,+,+$. In particular with $a=(1,-1-p,p)$, the deficits at $p=2$ and $p=3/2$ are in $[45499,45500]$ and $[-6257,-6256]$, respectively, in units of $10^{-12}$. There is a value strictly between these two settings where $h(1)=h_0(1)$ and $v=v_0$.

For every $3/2\le p\le2$, both matrix exponentials, paired between $u$ and the black indicator $f$, give functions zero at the origin with derivative

$$
     -\frac{p-1}{2\sqrt{1+(1+p)^2+p^2}}\le-\frac1{4\sqrt{14}}<-1/16 .
$$

Their second derivatives have absolute value at most $64$ by contraction and the operator norm bound $8$ for both black generators. For $0\le z\le t=1/1024$ the two functions are therefore at most $-z/32$. The exact Duhamel formula for the deficit on this shorter interval uses the product of the two functions at $z$ and $t-z$. It gives the strictly positive lower bound $d_R t^3/(6\cdot32^2)=1/(6\cdot 2^{49})$, including at the setting where the longer deficit vanishes. This uses a sign change and a uniform bound on the whole parameter interval, so no numerical choice of an exact zero is required.

## Appendix L. How many freely spaced readings constrain path error?

A fixed consecutive grid and a bound on the number of times in a joint law are different observation rules. Here we may choose the gaps freely. The number of times needed for exact equilibrium prediction can be smaller by one than the number needed for a path error linear in dissipation. The distinction is present already with four hidden states in the target.

For the target (1) define subspaces of its minimal symmetric representation by

$$
 \begin{gathered}
 A_1=\operatorname{span}\{E_i e\},\quad H_0=\operatorname{span}\{e\},\quad
 H_j=\operatorname{span}_{t\ge0} B(t) A_j,\qquad
 A_{j+1}=\sum_i E_i H_j\quad(j\ge1),\\
 m_*=\min\{j:A_j=V\},\qquad
 p_*=2m_*-\mathbf1_{\{H_{m_*-1}=V\}} .
 \end{gathered} \tag{L1}
$$

The space $A_j$ uses at most $j$ readings including the current colour. In $H_j$ the first reading may instead be delayed. Thus $A_j\subset H_j\subset A_{j+1}$. Each inclusion is strict if its smaller space is still proper. Indeed $A_j$ is invariant under letters, $H_j$ under the semigroup, and equality would give both invariances on a space containing $e$. Hence $m_*\le1+\lceil(r-d)/2\rceil$. To generate $H_j$ one can use $I,Q,\ldots,Q^{r-1}$ on $A_j$, or take times $0,1,\ldots,n-1$ if $Q$ has $n$ distinct eigenvalues. This follows by spectral interpolation. Any open interval of positive times generates the same span by analyticity.

**Theorem P.** Compare finite continuous-time stationary candidates to the target, with no uniform rate or dimension assumption.

1. There is a finite list of schedules with at most $p_*$ times each such that errors at most $\xi$ in their joint laws and dissipation at most $s$ imply $O_{k,U}(\xi+s)$ TV error for *any* $k$ readings in $[0,U]$ at fixed $k,U$. Thus exact agreement at equilibrium determines the full law. With exact agreement at **all** schedules of at most $p_*$ times, the path error tends to zero as $s\downarrow0$.
2. Exact agreement at all schedules of at most $2m_*$ times gives path error $O_U(s)$. This conclusion uses arbitrarily close times. A finite-precision variant below keeps an additional right derivative.
3. Suppose the target admits a finite equilibrium realization with every off-diagonal rate strictly positive. Then $p_*$ is minimal in part 1, even for identification within equilibrium, and $2m_*$ is minimal in part 2. If $p_*=2m_*-1$, the worst path error under exact agreement at all $p_*$ times has order $\sqrt{s}$ for each $U>0$. The lower bound persists with exact agreement on every word on the unit grid. If $p_*=2m_*$ and one omits a reading, the path error can stay positive at equilibrium.
4. Over all targets of given $r\ge d\ge2$, the largest $2m_*$ is $2+2\lceil(r-d)/2\rceil$. The lower examples for this maximum can have all off-diagonal rates positive.

These counts concern how many times are joined in any one probability. They do not bound the total number of distinct times in all schedules or the sample size for estimating probabilities.

### L.1. Prediction at finitely many times

If $p_*$ is even, take a word basis of $A_{m_*}$ grouped by starting letter and containing the $c_i^0=E_i e$. If it is odd, take a basis of $H_{m_*-1}$ including the same indicators and allowing initial delays. Use each pair of basis words as a reversed past and a future with separation $0,1,2$ between their reference times. Reference times at which no reading is required cost nothing in this count. In the odd case include also the schedules with separation zero and a single letter at the common reference time. Include the reversals. Coincident readings require a single letter, or give the empty event if incompatible. Each schedule has at most $p_*$ readings.

Use the maps $J_\pm,J$ of Section 2.1 for these words and $K_\pm,S$ as in Appendix K. They all send $e$ to one, and the three compressions on the reversible companion, and the forward and reverse compressions, satisfy

$$
 J^*e^{aS}J=B(a)+O(\epsilon),\qquad
 J_\mp^*e^{aK_\pm}J_\pm=B(a)+O(\xi)
 \quad(a=0,1,2),\qquad \epsilon=\xi+s .
 \tag{L2}
$$

This is the same gluing argument as (4), with the errors of (5) for the companion. The comparison of conditional path functions gives $J_\pm-J=O_2(\sqrt s)$. The time-factor proof of (5a)–(5b) uses only these compressions and conditional comparison. Thus $e^{tK_\pm}J_\pm-J_\pm B(t)$ has norm $O_2(\sqrt\epsilon)$ and its compression by $J_\mp^*$ is $O(\epsilon)$ on fixed bounded time intervals.

In the even case letter factors have zero residual. In the odd case the additional central reading gives $J_\mp^*\mathcal E_i J_\pm=E_i+O(\xi)$ and $J^*\mathcal E_iJ=E_i+O(\epsilon)$. Expanding the squared norm with $J^*J=I+O(\epsilon)$ gives $\mathcal E_iJ-J E_i=O_2(\sqrt\epsilon)$. Thus the two oriented maps have the same error bound, and their compression from the other side again has error $O(\epsilon)$. Telescope the entire product as at the end of Section 2.1, now treating projections in exactly the same way as time factors. This proves the finite-list assertion and the equilibrium conclusion.

With exact laws for all schedules of at most $p_*$ times, the two-time laws give $v=v_0$ by the right derivative at zero of the probability that the letters differ. Here $p_*\ge2$. The grid error needed for (K1) is $O(s)$ by the finite-list assertion. Consequently $\mathcal D_U=O_U(\sqrt s)$, proving convergence and the upper part of the odd-case comparison.

### L.2. A derivative criterion for linear path error

We retain $2m_*$ readings. Choose the even-case basis as above irrespective of $p_*$. For each basis word other than a single letter, average its first gap uniformly over a sufficiently small fixed positive interval around the chosen gap. One may choose the original nontrivial gaps positive since zero gaps can be eliminated. The new vectors remain a basis by continuity. When joining words average the two first gaps independently.

Form $J_\pm,J$ with these averaged words. They preserve the letter projections. Define
$G(t)=J_-^*e^{tK_+}J_+$, $z=v-v_0$ and $T=\operatorname{tr}(Q-G'(0+))$. The matrices $G(t)$ are determined in the target coordinates by the joined word probabilities via a fixed basis change, and $v=-\sum_i\langle c_i^0,G'(0+)c_i^0\rangle$. If $\xi$ bounds $\|G(a)-B(a)\|$ at $a=0,1,2$, then for some fixed $a_*>0$

$$
 \mathcal D_U\le C_U\big[s+\xi+(T+a_* z)_+\big].
 \tag{L3}
$$

Thus only an upper bound on the excess in one right derivative is used. Exact agreement for all the $2m_*$-time schedules gives $\xi=T=z=0$ and proves part 2. An error bound on probabilities alone gives no bound on the error of a derivative at zero.

With these averaged words (L2) still holds by linearity and (5). For $J$ the indicators and the other colour vectors are actual averages of bounded conditional probabilities. Equations (K2)–(K4) require only these properties, letter preservation and the three reversible compressions. Use $\epsilon=s+\xi$, $\delta=\epsilon+z_+$. We have $z\ge-C\epsilon$ and (C10) holds with $\delta$.

**Averaging the leading gap.** For a basis word starting at $i$, before restricting to $i$ we have functions

$$
 U_\pm=\frac1{b-a}\int_a^b e^{tK_\pm}w_\pm\,dt,\qquad
 K_\pm U_\pm=\frac{e^{bK_\pm}-e^{aK_\pm}}{b-a}w_\pm
$$

with $w_\pm$ the remaining word functions. Use $U_s$ analogously for $S$ and the constant one for a single letter. All these functions and the displayed generator values are uniformly bounded. Both $U_\pm-U_s$ and $K_\pm U_\pm-SU_s$ are $O_2(\sqrt s)$ by the conditional comparison, using the two endpoints for the second bound. Since $\|A' U_\pm\|_{D^{-1}}\le C\sqrt s$ by C.4, we obtain $\|D(U_\pm-U_s)\|_{D^{-1}}\le C\sqrt s$. Restrict by $\mathcal E_i$ using (C10). Hence

$$
 \|J_\pm-J\|_{V\to D}\le C\sqrt\delta .
 \tag{L4}
$$

Every letter block of $K_\pm J_\pm-J_\pm Q$ has pointwise bound $C(1+\gamma_\pm)$. Across letters use the bounded columns. Within a letter use $\mathcal E_i K_\pm\mathcal E_i U_\pm=\mathcal E_i K_\pm U_\pm-\mathcal E_i F_\pm(I-\mathcal E_i)U_\pm$ and the endpoint formula.

**Controlling all columns.** For a real orthonormal eigenbasis $Qb_j=-r_j b_j$ set $u_j=Jb_j$ and $Z_j=\|(S+r_j I)u_j\|_{D^{-1}}$. For $\lambda\ge0$,

$$
 \lambda-r_j-1+e^{r_j-\lambda}
      \ge c\frac{(\lambda-r_j)^2}{1+\lambda}.
$$

The left side has a double zero at $r_j$, is positive elsewhere and grows linearly at infinity. Integrate on the spectrum of $-S$ at $u_j$ and apply (L2) at zero and one to the constant and exponential terms. Then

$$
 c Z_j^2\le-\langle u_j,(S+r_j I)u_j\rangle+C\epsilon .
$$

Replace the pairing by $\langle J_- b_j,(K_++r_j I)J_+ b_j\rangle$. The error is at most $C(\sqrt\delta Z_j+\delta)$. Indeed (L4) gives the two terms with just one changed column and bounds the product of the two column changes for the symmetric part. For $A'$ its pairing on the same real vector is zero. Pair the differences using (L4), the uniform bounds on all columns and the $D^{-1}$ estimate on $A'$. Summing and using $G(0)=I+O(\xi)$ gives

$$
 \sum_j Z_j^2\le C_1 T+C_2\delta .
$$

Here the positive coefficient $C_1$ is kept the same when absorbing the product terms, since $T$ can be signed. Add $\delta$ on both sides and use $z_+\le z+C\epsilon$. With $a_*=(C_2+1)/C_1$ and $\eta=\epsilon+(T+a_* z)_+$ this yields $\sum_j Z_j^2+\delta\le C\eta$.

Finally use (L4), the estimate on $A'$ and $\|Sf\|_{D^{-1}}\le\|f\|_D$ to get $\|K_\pm J_\pm-J_\pm Q\|_{V\to D^{-1}}\le C\sqrt\eta$. The letter blocks satisfy (K5) by the earlier pointwise bound and $D\le2E$. Equations (L2) and K.3 give (K11). Apply K.2 to prove (L3).

### L.3. Why the equilibrium count is minimal

Assume there is a finite equilibrium realization with every off-diagonal rate positive. By the zero-error version of Lemma 1, identify $V$ with its invariant observation subspace there. The generator and the letter projections preserve the orthogonal complement as well by symmetry. In the constructions below $Q$ and the letters act on the full physical space when needed.

If $H_{m_*-1}\ne V$, choose a unit $u\in V\ominus H_{m_*-1}$. Replace $Q$ by $Q+\theta uu^*$ for small nonzero real $\theta$. This preserves the unit, stationary law and symmetry, and the rates remain positive. Evolution on $H_{m_*-1}$ is unchanged for $m_*>1$ by its invariance and for $m_*=1$ by the definition of $H_0$. Thus all word vectors of at most $m_*$ readings starting at the current letter are unchanged. Up to $2m_*-1$ times the probability is the inner product of two such vectors with a common middle reading. Shorter schedules may be padded with repeated times. All agree. At $2m_*$ times two full words can be separated by a variable gap. Taking linear combinations on both sides to give $u$, the derivative at zero changes by $\theta$. Some such probability differs.

If $H_{m_*-1}=V$, then $m_*\ge2$. Choose a letter $i$ and a unit $u\in E_i V\ominus E_i A_{m_*-1}$. Split one physical site of a different letter into two equal-mass copies. The old space consists of functions constant on the pair. Give its normalized contrast $w$ an eigenvalue $-R$ with $R$ larger than the old site's exit rate. The two internal rates are each half the difference of these rates, strictly positive. Other off-diagonal rates remain positive. Call the enlarged generator $\widetilde Q$. Rotate by a small nonzero angle $\theta$ in the $u,w$ plane, with orthogonal operator $O$, and take $O\widetilde Q O^*$. The unit and the letter indicators are fixed by $O$. This is an equilibrium generator by strict positivity and continuity.

Undo the rotation in the word probabilities. The time evolution is again $e^{t\widetilde Q}$, and the letters are $O^*E_jO$. On $A_{m_*-1}$ these letters act as before since $O$ fixes this entire space and the space is invariant under the old letters. Every word with at most $m_*-1$ readings including its starting letter is unchanged. Indeed before its first projection the column is in $H_{m_*-2}\subset A_{m_*-1}$ or is the unit. Pairing two such words across any gap gives agreement through $2m_*-2$ readings. With one central reading of $i$ we may instead synthesize $u$ on each side from $H_{m_*-1}=V$. The central pairing becomes $\cos^2\theta$ in place of one. This proves the odd lower bound.

All gaps in the distinguishing schedules can be chosen arbitrarily short, because a word difference is analytic in the gaps, and a nonzero analytic expression cannot vanish on an open box. Thus the lower examples distinguish path laws even on any prescribed positive horizon.

### L.4. Exact short words with a larger error in paths

It remains to prove the lower bound for linear path control in the odd case. In fact assume $m_*>1$, take $q=m_*-1$ and choose $u\in E_i V\ominus E_i A_q$ of norm one in any letter with a nonzero such subspace. The construction below applies in both parity cases.

In the given positive realization choose a site of a different letter and split **that site** into all the pairs of (K23), using its stationary mass $P$. The target may have additional physical sites of either letter. The block on the old space is now the full physical generator. All formulae in (K23) continue to hold with this $Q$ and $u$. To verify the requirements used in K.8, the old density between distinct sites has a fixed positive minimum and the old diagonal density of the split site is finite. The estimates within the added pairs use just $P$, the old diagonal and the chosen auxiliary matrices. The perturbation bounds use only the fixed norms of $u,Qu$. For the ordinary pair the cross-block asymmetry is still $O(R^{-2})$ in density since $x=y$ and $\mathcal H^*x=\mathcal H y$ there. Thus the positivity and dissipation estimates in K.8 apply. Every unit-grid word agrees exactly. We have $v=v_0$ since $u$ is perpendicular to every letter indicator.

To count arbitrary times write the generator in its original block coordinates via the similarity $D_1$ of (D5), now with $X=-u x^*$, $Y=y u^*$. A physical letter $E\oplus F$ acts in those coordinates by

$$
 D_1^{-1}(E\oplus F)D_1
 =
 \begin{pmatrix}
 E & EX-XF\\
 FY-YE & F+(FY-YE)X
 \end{pmatrix}, \tag{L5}
$$

because $XY=XFY=0$. The extra space has a single letter. The unit and its adjoint are unchanged. The path through the upper left blocks alone gives the target word. In any term visiting the added space, consider the first entry from the right through $FY-YE$. With no letters to its right the input is the unit and gives zero. With $1\le j<q$ letters to its right the input belongs to $H_{q-1}\subset A_q$, so it and its projection by $E$ are perpendicular to $u$. This contribution is zero too. Thus at least $q$ readings must lie strictly to its right. The final exit needs at least $q$ readings strictly to its left by the transposed argument, since the old generator is self-adjoint. Entry and exit occupy two further readings. Hence **all** schedules through $2q+1=2m_*-1$ times agree exactly.

To detect a short visit, choose a small $a>0$ with $a<U/3$ and require no change out of $i$ throughout the central interval of length $a$. Use a bounded linear combination of word indicators from either end, in reversed time at the earlier end, to synthesize $u$ in the target. All gaps can be chosen short enough for the total record to fit in $U$, by the span argument after (L1). In the candidate the endpoint functions, restricted to $i$, differ from $u$ by $O(R^{-2})$ on the old space. Indeed the similarity gives semigroup compressions $e^{tQ}-X e^{t\mathcal H}Y$ and off-diagonal blocks of norm $O(R^{-1})$, since $\|x\|+\|y\|=O(R^{-1})$ and $e^{t\mathcal H}$ is a contraction. The latter follows from the row and column bounds of D.1 and symmetry and nonpositive row sums for $M$. Each return to the old space needs two off-diagonal factors, and letter $i$ kills all the added coordinates. The same argument works for the past by transposition.

On the central interval the compressed generator on letter $i$ is exactly $L_i-d_R uu^*$ where $L_i=E_i Q E_i$ restricted to the letter. Thus the target expectation minus the candidate expectation equals

$$
 d_R\int_0^a\langle u,e^{tL_i}u\rangle
                \langle u,e^{(a-t)L_i}u\rangle\,dt+O_U(R^{-2}).
$$

The integral is strictly positive. The statistic is bounded by a constant fixed before $R$ is chosen. This gives $\mathcal D_U\ge c_U/R$. As in K.8 take $R$ a sufficiently large constant times $s^{-1/2}$. Theorem O supplies the matching upper bound here from exact samples and $v=v_0$. The cost of keeping this order of discrepancy with exact samples is again of order $(\log(1/s))^2$ states by Theorem E and (D4). In the case $m_*=1$ the two-time requirement is already forced by the even equilibrium example in L.3.

### L.5. Worst case at given dimension and alphabet size

For $r=d$ use the fully named states of an equilibrium chain with positive rates. Otherwise start with two letters and dimension $r'=r-d+2$. Write $p=1+\lceil(r'-2)/2\rceil$, so $r'=2p-1$ or $2p$. Use $p$ black sites and $r'-p$ white sites, giving each colour mass $1/2$ uniformly within the colour. Take the unit $e$, the unit black-minus-white function $b_0$ and orthonormal mean-zero black vectors $b_1,\ldots,b_{p-1}$. On the $b$ space let $A$ be the adjacency matrix of a path of $p$ vertices and put

$$
 T_1=\tfrac12 I+\frac{A}{4\cos(\pi/(p+1))},\qquad
 T=T_1\ \text{if }r'=2p-1,\qquad T=T_1/2\ \text{if }r'=2p .
$$

The sine eigenvectors of $A$ have entries $\sin(lj\pi/(p+1))$ for $1\le l\le p$ at frequency $j$, with eigenvalues $2\cos(j\pi/(p+1))$. Thus $T_1$ has both endpoints zero and one simple, while $T_1/2$ reaches only zero of these endpoints. For each eigenvector $u_a$ of $T$ with eigenvalue $0<a<1$, choose a different orthonormal mean-zero white direction $w_a$. This uses exactly $r'-p-1$ directions. Form the orthogonal projection $\Pi$ onto the span of $\sqrt a\,u_a+\sqrt{1-a}\,w_a$ and any eigenvector at one. Then $\Pi e=0$ and the compression to the $b$ space is $T$. The generator $Q=-\beta(I-ee^*)+\Pi$ has strictly positive off-diagonals for large fixed $\beta$.

The black compression of $\Pi$ in the basis starting with the normalized black indicator and followed by the $b_j$ for $j\ge1$ is $D T D$ with $D=\operatorname{diag}(1/\sqrt2,1,\ldots,1)$. It is tridiagonal with positive neighbour entries. Its first coordinate is cyclic, so every black direction is reached, and $e$ supplies $b_0$ together with the black indicator. Applying $\Pi$ and projecting onto white now supplies every $w_a$ since $\sqrt{a(1-a)}>0$. The minimal space is the full physical space.

To check the required depth, let $T_i$ denote the compression of $\Pi$ to colour $i$ and $S_{ij}=E_i\Pi E_j$ for the two distinct colours. We have

$$
 S_{ij}c_j^0=-T_i c_i^0,\qquad
 S_{ij}T_j=(I-T_i)S_{ij}.
$$

These follow from $\Pi e=0$ and $\Pi^2=\Pi$. Since $e\in A_l$, $H_l=A_l+\Pi A_l$ by the generator formula. Induction now gives
$E_i A_l=\operatorname{span}\{c_i^0,T_i c_i^0,\ldots,T_i^{l-1}c_i^0\}$.
The two identities keep every cross contribution within the next span and the same-letter contribution supplies the next power. Thus reaching the last black direction needs $p$ readings.

For $d>2$ add $d-2$ singleton letters of positive mass, rescaling the two-colour part by the remaining positive mass. First leave them isolated. The larger spaces are direct sums with those singleton directions. Add a positive rate of independent stationary redraws as in Section 2.2 to make every rate positive. Since every $A_j$ contains the unit, adjoining the projection onto it to the generator with this rate and subtracting the same multiple of identity does not change the invariant span defining $H_j$. Thus the dimension is $r$ and $m_*=p=1+\lceil(r-d)/2\rceil$. This completes Theorem P. $\square$

### L.6. Two answers on the same four sites

Take four equally likely sites, the first two black. In the stationary inner product use the orthonormal vectors

$$
 e=(1,1,1,1),\quad c=(1,1,-1,-1),\quad
 f=(1,-1,1,-1),\quad g=(1,-1,-1,1).
$$

Put $Q_\theta=-4(I-ee^*)+cf^*+fc^*+\theta gg^*$ for $0\le\theta\le1$. All off-diagonal rates are at least $1-2/4-1/4=1/4$. Here $H_1=\operatorname{span}\{e,c,f\}$, whereas $E_{\rm black}f=(f+g)/2$ supplies the missing direction to $A_2$. Thus $m_*=2$ and $p_*=4$. Every three-time law is independent of $\theta$ because the vectors on either side of the middle letter belong to $H_1$ and evolve identically there.

At four readings with gaps $t,u,t$, multiply the two outer signs $c$ and require black at both middle times. Its expectation is the pairing of $E_{\rm black}e^{tQ_\theta}c$ with its evolution for $u$. Since $e^{tQ_\theta}c=e^{-4t}(\cosh(t)c+\sinh(t)f)$, the only term involving $\theta$ is

$$
          \tfrac14 e^{-8t}\sinh^2(t)\,e^{(-4+\theta)u}.
$$

For $t=u=\log 2$ the increase from $\theta=0$ to $\theta=1$ is $9/262144$. At these two parameter values the transition is exactly
$ee^*+5(cc^*+ff^*)/64+3(cf^*+fc^*)/64+(2^\theta/16)gg^*$.
This makes rational word enumeration possible.

Now change $Q_0$ to $Q_0+(fg^*+gf^*)/2$. The same positive lower bound on all rates holds. The span of $c,Qc,Q^2c$ now includes $f,g$, giving $H_1=V$. Thus $m_*=2$ but $p_*=3$. Knowing every triple determines the equilibrium law and bounds the error for each fixed number of observations to order $s$ under exact triple agreement. It still leaves a possible path gap of order $\sqrt s$ by L.4. Agreement at four freely spaced times gives the linear path estimate. The routine **free_times** computes both spans by exact rational elimination in all three displayed generators, and enumerates the eight triples and sixteen quadruples at the rational transitions.

## Appendix M. Weighting a constant interval by the colours on either side

In (K1) the probability of one constant interval can leave a square-root error. In (L3) a derivative can eliminate it. Here we obtain linear control from a bounded score at fixed gaps. The extra information is a continuous observation of whether a switch occurs in one interval, together with readings before and after it. This score is used to control a path law. Section 9.5 has a different purpose and uses only discrete readings.

Use the target (1), $m_*$ of (L1), and the finite stationary candidates of Appendix K. Choose a basis $b_\ell$ of $A_{m_*}=V$ from future words, grouped by starting letter and including each single letter, with fixed positive gaps within each longer word. Write $W_\ell^+(t)$ for the indicator of seeing that word from $t$ forwards, $W_\ell^-(t)$ for seeing it from $t$ backwards. The components of the two column vectors $W^\pm$ use identical lists of times relative to their starts, in opposite directions. Define the positive definite matrix $G_{\ell k}=\langle b_\ell,b_k\rangle$. It is block diagonal by starting letter.

For $L_0=\sum_i E_i Q E_i$ let $-r_j$ be its eigenvalues with multiplicity. Fix one duration $0<a\le1/(1+\max_j r_j)$. Use the score and target mean

$$
 \begin{split}
 Y_a &=\mathbf1_{\{\text{constant colour throughout }[0,a]\}}\,
       W^-(0)^*G^{-1}W^+(a),\\
 H&=\mathbb E Y_a,\qquad H_0=\operatorname{tr}e^{aL_0}.
 \end{split} \tag{M1}
$$

A stationary record covering the times in (M1) suffices to compute one value. The inverse Gram matrix depends only on the target. Each summand uses at most $2m_*$ readings in addition to the test for no switches, counting the endpoints among the readings. The score is bounded and may have either sign. Its bound depends on the basis. No bound on sampling variability uniform in the target or the choice of basis is asserted.

**Theorem Q.** Let $\xi$ bound the absolute errors in $\mathbb E[W^-_\ell(0) W^+_k(t)]$ for every $\ell,k$ and $t=0,1,2$. If dissipation is at most $s$, then, on every fixed horizon $U$,

$$
 H-H_0\le C(\xi+s),\qquad
 \mathcal D_U\le C_U\big(\xi+s+(H_0-H)_+\big).
 \tag{M2}
$$

One may instead use for $\xi$ the TV error on the single grid in Section 1. The constants are independent of the candidate's state count, rates and activity. The bound requires the actual mean of (M1) or a lower bound on it. Agreement of the two endpoint colours alone does not test for switches in between.

### M.1. The mean and a projection in the energy norm

Choose an orthonormal eigenbasis $z_j$ of $L_0$ within the letter spaces. Let $A$ give its coefficients in the chosen word basis, so $z_j=\sum_\ell b_\ell A_{\ell j}$. Since $A^*GA=I$, $AA^*=G^{-1}$. Thus (M1) pairs the same combination of words on both sides for every $j$. In the target the central constant interval acts by $e^{aL_0}$ by (3), with the exterior words attached at its endpoints. The mean is $\sum_j\langle z_j,e^{aL_0}z_j\rangle=H_0$. The same reasoning for the reversible companion gives the sum of $\langle Jz_j,e^{aL_s}Jz_j\rangle$ with the map $J$ made from the present words. As a path function $Y_a$ is bounded and invariant under time reversal about $a/2$ on a suitable symmetric window. Equation (5) therefore gives

$$
 H=\sum_j\langle Jz_j,e^{aL_s}Jz_j\rangle+O(s).
 \tag{M3}
$$

Here and below we use the notation of K.1. Write $\epsilon=\xi+s$. The hypotheses give (L2) for the present word maps, after a fixed change of basis. The argument of L.1 thus gives $O(\epsilon)$ error in any fixed number of reading probabilities on bounded intervals, uniformly in the times. The reverse implication for grid input in the theorem follows from Proposition 1a. On the reversible companion each bounded-length word column, including one with an initial delay, differs from the image under $J$ of its target column by $O_2(\sqrt\epsilon)$, by (4) and telescoping the time factors. Letter projections intertwine exactly.

Let $Z=e^S J e^{-Q}$ as in (K2). For any unit $z\in V$ put $U_z=D^{-1}J(I-Q)z$. Then

$$
 \|D(U_z-Zz)\|_2\le C\sqrt\epsilon,\qquad
 \|U_z\|_D^2=\langle z,(I-Q)z\rangle+O(\epsilon).
 \tag{M4}
$$

The first estimate is (K2). The second follows from
$J^*D^{-1}J=(I-Q)^{-1}+O(\epsilon)$ by the interpolation in K.1 with the function $1/(1-\log x)$ extended by zero at zero.

For $z=z_j$ of letter $i$ and eigenvalue $-r_j$, take

$$
 \psi_z=(1+r_j)(I-L_s)^{-1}Jz .
$$

It is bounded uniformly in the candidate, since the killed semigroup contracts the supremum norm. It is supported in letter $i$ and equals the orthogonal projection of $U_z$ onto that support in the $D$ inner product. Indeed $\mathcal E_i D U_z=(1+r_j)Jz$ and the compression of $D$ to that letter is the corresponding block of $I-L_s$. By (M4),

$$
 \|U_z-\psi_z\|_D^2
     =(1+r_j)-(1+r_j)^2\langle Jz,(I-L_s)^{-1}Jz\rangle+O(\epsilon).
 \tag{M5}
$$

For $F(x)=\exp(a-a/x)$ on $(0,1]$, $F(0)=0$, the tangent at $b=1/(1+r_j)$ lies above $F$ everywhere on $[0,1]$. Indeed $F''$ has the sign of $a-2x$ and $b\ge a$. Concavity gives the bound from $a/2$ to one. The tangent's intercept $F(b)(1-a/b)$ is nonnegative. On $[0,a/2]$ the function is convex so checking both endpoints suffices. Apply this scalar inequality in the spectral measure of $(I-L_s)^{-1}$ at $Jz$. Its mass is $1+O(\epsilon)$ and $F'(b)=aF(b)/b^2$. Hence

$$
 e^{-a r_j}-\langle Jz,e^{aL_s}Jz\rangle
    \ge a e^{-a r_j}\|U_z-\psi_z\|_D^2-C\epsilon .
 \tag{M6}
$$

Extend $z\mapsto\psi_z$ linearly from the eigenbasis, writing the map as $\Psi$. It intertwines letter projections. Summing (M6) and using (M3)–(M4) yields

$$
 H-H_0\le C\epsilon,\qquad
 \|\Psi-Z\|_{V\to D}\le C\sqrt\eta,\qquad
 \eta=\epsilon+(H_0-H)_+ .
 \tag{M7}
$$

This step uses every eigenvector of the same-letter generator. A single unweighted probability only uses the constant vector at either end.

### M.2. From the projection estimate to the path law

Use (M7) on the $c_i^0$ to obtain (K13) with $\rho=\eta$. We can take $\eta$ small, since otherwise the path inequality is immediate. Apply the trace construction of K.5 to the original generator $K$. By (K16) the resulting stationary chain has dissipation $O(s)$ and switch rate at most $v_0+C\eta$. The change of path law on any fixed interval is $O(\eta)$, so the errors in the original joined probabilities and in the mean of the bounded score increase by at most $C\eta$.

Rebuild $K_\pm,S,J_\pm,J,Z,\Psi,D,E$ on this trace chain. Equations (M3)–(M7) hold again with errors based on $C\eta$. We need no commutation between taking a trace and forming the reversible companion. By (K4) the rate $\gamma$ has the decomposition needed in K.2. In particular (C10) bounds $\|\mathcal E_i f\|_D^2$ by $C(\|f\|_D^2+\eta)$ for uniformly bounded $f$.

For the proof only, replace the basis by the one with an averaged first gap as in L.2, writing $\widetilde J_\pm,\widetilde J$ for the new maps. Since errors for any fixed number of readings are uniform over bounded gaps, the three compressions (L2) for these maps have errors $O(\eta)$. These averages require no new observation. We show

$$
 \|\widetilde J_\pm-Z\|_{V\to D}\le C\sqrt\eta.
 \tag{M8}
$$

Take a new basis vector $z=E_i v$ with column $v$ just before the initial projection, and let $f$ be the analogous pre-projection column for $S$. For a single letter use $v=e$, $f=1$. The column comparison in M.1 gives $\|f-Jv\|_2\le C\sqrt\eta$. Also $\|Sf-JQv\|_2\le C\sqrt\eta$, since differentiating an averaged semigroup in its starting delay gives the difference of its endpoint values divided by the averaging length. Hence $\|D(f-Zv)\|_2\le C\sqrt\eta$ by (K2), so $\|f-\Psi v\|_D\le C\sqrt\eta$ by (M7). Both columns are bounded in supremum norm. Apply (C10) to their difference and use $\mathcal E_i\Psi v=\Psi z$. This gives $\|\widetilde J z-\Psi z\|_D\le C\sqrt\eta$. Equation (M7) handles $\Psi-Z$ and (L4) handles $\widetilde J_\pm-\widetilde J$ using the switch-rate bound on the trace. This proves (M8).

For $T_\pm=K_\pm\widetilde J_\pm-\widetilde J_\pm Q$, (M8) and (K2) give $\|T_\pm\|_{V\to D^{-1}}\le C\sqrt\eta$ using $\|Sf\|_{D^{-1}}\le\|f\|_D$ and the bound on $A'$ in C.4 on the bounded columns of $\widetilde J_\pm$. For (K5) restrict to letters using $D\le2E$, and use the pointwise generator bound of L.2 for the averaged basis. The compressions at zero and one give (K11) by K.3. Now K.2 bounds the path TV of the trace by $C_U\eta$. Restoring the discarded intervals costs $O_U(\eta)$ by K.5. This proves (M2). $\square$

### M.3. A score on the four sites of L.6

Use the family $Q_\theta$ of L.6 with target $\theta=1$ and candidate $\theta=0$. At $t=\log 2$, $e^{tQ_\theta}c=(5c+3f)/64$. Within each letter $\sigma=\pm1$ we may use the orthonormal pair $\sqrt2\,\mathbf1_\sigma,\sqrt2\,\mathbf1_\sigma f$ in (M1), since the score is independent of the orthonormal basis used to factor the inverse Gram matrix. On a constant interval of colour $\sigma$, write $p,q$ for the signs $t$ before and $t$ after the interval. The score at $a=1/6$ is

$$
    2\left(1+\frac{(64p-5\sigma)(64q-5\sigma)}{9}\right).
    \tag{M9}
$$

Give zero if the interval contains a switch. The bound on the absolute score is $1060$. The conditional expectation of $(64p-5\sigma)/3$ given the left hidden state is $f$ there, by reversibility. The right endpoint has the same identity for $q$. Together with the single letter these functions span the word space of the pair, so this is exactly (M1). The generator restricted to the letter, with its old diagonal, has matrix

$$
          B_{\sigma,\theta}=
          \begin{pmatrix} -2&\sigma/2\\ \sigma/2&-4+\theta/2\end{pmatrix}
$$

in this pair. Its operator norm is at most $9/2$ by absolute row sums. Thus $a\le1/(1+\max_j r_j)$ as required. By reflection between the colours, the mean of (M9) is $2\operatorname{tr}e^{aB_{+,\theta}}$ and the ordinary no-switch probability is $(e^{aB_{+,\theta}})_{11}$.

For the score, differentiation in $\theta$ gives $a(e^{aB_{+,\theta}})_{22}\ge a e^{-9a/2}>1/24$. For the probability, the derivative is
$\tfrac12\int_0^a (e^{uB_{+,\theta}})_{12}(e^{(a-u)B_{+,\theta}})_{12}\,du$.
The off-diagonal entries of this semigroup are positive at positive times and at most $u/2$ at time $u$, by positivity and the first-row differential equation with the diagonal entry bounded by one. The probability difference is therefore positive and at most $a^3/48=1/10368$. The two differences are on different scales. The large bound on (M9) matters for estimating its mean from data.

The routine **weighted_interval** evaluates all eight triples of $p,\sigma,q$ with no central switch. With $i,j$ the hidden states at $0,a$ respectively, the summand in their joint probability is
$\tfrac14 (64+p(5c_i+3f_i))(e^{aL_\theta})_{ij}(64+q(5c_j+3f_j))/128^2$ for $c_i=c_j=\sigma$, with $L_\theta$ the block diagonal part of $Q_\theta$ in physical coordinates. The script uses the exponential enclosure of Section 10.5 and checks the weighted sum against its trace representation. For $\theta=1$ minus $\theta=0$, the probability difference lies in $[59905,59906]\cdot10^{-9}$, the mean score difference in $[89578506,89578507]\cdot10^{-9}$.

## Appendix N. Hidden jump counts without a mean bound

Activity measures a mean rate. Even if a stationary process has finitely many jumps almost surely on every bounded interval, its mean count can be infinite. Here we give a criterion that uses the distribution of the count itself. We keep all actual hidden jumps, including those that leave the observation unchanged.

Fix a symmetric target (1) and the spanning grid in Section 1. For a finite candidate let $\delta$ be the sum of grid TV and dissipation rate. For a stationary jump process write $N_U$ for the count of state changes on $(0,U)$ with $U>0$. There is no jump at a fixed endpoint. Let $\mathcal J$ consist of exact equilibrium jump realizations on standard Borel spaces with finite exit rate almost everywhere and no explosion from stationarity. We impose no integrability on that rate. Let $\mathcal R$ be the compact set of rational-time laws defined in N.1 and $\mathcal N_U$ the count defined there, possibly infinite.

**Theorem R.** The following conditions are equivalent.

1. $\mathcal J$ is nonempty.
2. There exists a sequence of finite candidates with $\delta_j\to0$ and uniformly tight counts at some $U>0$, meaning $\lim_{n\to\infty}\sup_j\Pr(N_U^{(j)}\ge n)=0$.
3. A **single** member of $\mathcal R$ has $\mathcal N_U<\infty$ almost surely for some $U>0$.

One may strengthen condition 2 by requiring all candidates to be at equilibrium, convergence of their entire output paths in TV on every fixed interval and tightness for every $U$. For every $p>0$,

$$
 \inf_{\mathcal J}\mathbb E N_U^p
  =\inf_{\delta_j\to0}\liminf_j\mathbb E (N_U^{(j)})^p
  =\inf_{\mathcal R}\mathbb E\mathcal N_U^p .
 \tag{N1}
$$

Empty infima are infinite. All three minima exist when the common value is finite. At $p=1$ this recovers $U$ times the minimum in Theorem 3. Fractional powers below one need no first moment.

There is a corresponding statement for simultaneous upper bounds on probabilities $\Pr(N_U\ge n)$ at specified pairs $U,n$. Suppose these include all $n$ for one positive $U$ with bounds tending to zero as $n\to\infty$. Attainability by one member of $\mathcal J$, by one member of $\mathcal R$ using $\mathcal N_U$, and by a single sequence in condition 2 with the bounds on the respective upper limits are equivalent.

Finally fix **any** realization in $\mathcal J$. There is a sequence of finite equilibrium machines approximating, in TV on every fixed interval, the joint record of the initial colour, every hidden jump time and the colour just after every jump. For each $p>0$ with finite $p$-th moment of the original count, the integral of $1+N_U^p$ against the variation measure of the difference also tends to zero. One can include any fixed finite-valued measurable label of the original state. The approximation concerns times and labels, with no claim of TV convergence of the hidden state values on a continuum.

### N.1. Rational trajectories and tail constraints

Use $K_0$ of Section 11.1. The coordinates are the constant, letters, products, and applications of the transition at a positive rational time, iterated finitely often. Take probability laws of $Y=(Y_t)_{t\in\mathbb Q}$ on $K_0^{\mathbb Q}$. Define $\mathcal R$ by these conditions.

- The law is stationary under rational shifts and invariant under reversal. At every time the constant is one, letters form a unit coordinate vector and products have their indicated values.
- For every coordinate monomial $f$, rational $u>0$, rational $t$ and polynomial $g$ in finitely many coordinates at rational times no later than $t$, require $\mathbb E[g f(Y_{t+u})]=\mathbb E[g f_u(Y_t)]$, where $f_u$ is the coordinate obtained by taking the indicated product then applying the transition for time $u$.
- The output word probabilities at rational times equal the target probabilities.

These are closed affine conditions, using integrals of squared discrepancies for pointwise identities. Thus $\mathcal R$ is compact and convex. Its coordinate process is time-homogeneous Markov on the rationals by the polynomial and monotone-class argument of Section 11.1. Full rational trajectories are convenient here. We only need a real-time realization when the count is almost surely finite.

Set

$$
 \mathcal N_U=\sup_{\substack{0<t_0<\cdots<t_k<U\\t_j\in\mathbb Q}}
             \sum_{j=1}^k\mathbf1_{\{Y_{t_j}\ne Y_{t_{j-1}}\}} .
 \tag{N2}
$$

Refining a partition never reduces its count. One can enumerate the interior rationals and insert one at a time. For any $n$, $\{\mathcal N_U\ge n\}$ is open, since unequal points in $K_0$ form an open condition and a finite list witnesses any finite threshold. Probability of this event and expectation of $\mathcal N_U^p$ are lower semicontinuous on the compact law space.

There is also a finite description of each obstruction to a **given** family of bounds. Enumerate coordinates by $i=1,2,\ldots$ and for $l\ge1$ put

$$
 d_l(x,y)=\sum_{i=1}^l 2^{-i}(x_i-y_i)^2,\qquad
 b_l(x,y)=1-(1-d_l(x,y))^l .
$$

These $b_l$ increase to $\mathbf1_{\{x\ne y\}}$. On a finite rational partition use each $b_l$ as the success probability of an independent Bernoulli variable conditional on the path, one per adjacent pair. The conditional tail and the conditional $p$-th moment of the sum are polynomials in the success probabilities, nondecreasing in each. As $l$ increases these tests recover the true finite-partition values. Then refine the partition. An upper bound on the true value is therefore equivalent to that bound on **all** such polynomial tests. The base conditions for $\mathcal R$ likewise use only polynomial integrals, testing stationarity and reversal on monomials by density. If a family is inconsistent, compactness makes some finite subfamily inconsistent. Each finite set uses a finite cube of coordinates and times. Its vector of $D$ integrals is a point in the convex hull of a compact image there. At most $D+1$ atoms suffice by Carathéodory's theorem. Unused path coordinates can be filled arbitrarily at this finite stage. This yields polynomial conditions with specified real constants for the target probabilities, bounds and powers of the finite counts. It gives no general finite termination guarantee for feasibility or for choosing a vanishing sequence of tail bounds.

### N.2. Restoring a process from tight counts

If $\mathcal N_U$ is finite almost surely, rational translates of $(0,U)$ cover each bounded interval by finitely many overlapping intervals. Thus, simultaneously on every bounded interval, the rational path has only finitely many changes. For example choose a deterministic sequence of overlapping rational translates covering the line locally finitely and apply the count bound on each. On a compact interval one can split into finitely many pieces lying in those translates.

On either side of any real time the values on a sufficiently short open one-sided interval are constant on the rationals. Otherwise disjoint intervals approaching that time with unequal rational values would produce arbitrarily large counts. Taking the right-hand values yields a right-continuous piecewise constant path with locally finite jumps. To see that values at rational times are preserved, include as exceptional any rational time where the left value, the point value and the right value are not all equal. There are almost surely only finitely many such times on $[0,1]$ by (N2). Enumerate distinct rationals there. The fraction of exceptional times among the first $k$ tends to zero almost surely, while its expectation is the exception probability at zero by rational stationarity. Bounded convergence gives zero, without any expected count bound. Countability and stationarity now give simultaneous agreement at all rational times.

Stationarity of the right-continuous path under all shifts follows by approximating times and shifts from above by rationals. In particular the same fraction argument at distinct real times shows that there is no jump at a fixed time. Alternatively the probability of a fixed jump is constant in time and its time integral vanishes by local finiteness. Thus reversal at deterministic times also extends, (N2) equals the actual count almost surely and (1) holds at all times by continuity of its matrices.

The kernel reconstruction in Section 11.1 from **Recovering a rate kernel** through the dyadic restarting argument requires only the rational Markov property, regular conditional laws and locally finite right-continuous paths. These properties now hold. In particular the conditional survival of the first holding time tends to one at zero almost everywhere, so multiplicativity gives a finite exit rate almost everywhere. Visits to a stationary null set would be witnessed at a rational time. We obtain a nonexplosive jump realization. It is at equilibrium by reversal. Even when the mean is infinite, the expected measures of jumps between sets agree in the two directions by reversing the path, so the stationary rate measure is symmetric. This proves condition 3 implies 1.

Conversely the map to $K_0$ of any exact equilibrium realization gives a member of $\mathcal R$. For a jump realization this deterministic map can merge states and can only decrease every count. Thus it cannot increase any tail or any positive moment.

### N.3. The lower bound along approximations

Take a sequence of finite machines with $\delta_j\to0$. Replace each by its arithmetic reversible companion. By Section 2 its colour probabilities converge to the target at any fixed finite set of times. On each fixed interval the TV distance of the two **hidden** path laws for that $j$ tends to zero by the divergence comparison in Section 2.1. This controls every count tail. We make no comparison of unbounded moments by TV alone.

Evaluate all the coordinates on the companions, then pass to a weakly convergent subsequence of the rational trajectory laws. The limit belongs to $\mathcal R$. Since each mapped trajectory count is bounded by the companion count, openness of the finite-threshold event gives, along this subsequence,

$$
 \Pr(\mathcal N_U\ge n)\le\liminf_j\Pr(N_U^{(j)}\ge n)
             \qquad(U>0,\ n\ge1).
 \tag{N3}
$$

The same subsequence works for all thresholds and durations, as every open event in (N2) is tested under a common weak convergence. Tightness for one duration implies condition 3. For (N1) start with a subsequence giving the lower limiting moment, extract the trajectory subsequence and apply Fatou's lemma to the sum of (N3) weighted by $n^p-(n-1)^p$. Compactness gives attainment on $\mathcal R$ for a finite infimum. A finite moment ensures the path reconstruction applies.

### N.4. A random clock preserving the full list of times in the limit

Fix an exact equilibrium jump process $X_t$ of semigroup $P_t$ and take an independent Poisson process $K_t$ of rate $1/h$. Observing $X_{hK_t}$ gives the bounded-rate equilibrium generator $(P_h-I)/h$. Its count through time $U$ is at most $N_{hK_U}(X)$. We show TV convergence of the record of jumps and labels as $h\downarrow0$. Mere proximity of jump times under a coupling would not suffice.

Given a count $k$ and one label string of length $k+1$, the joint subprobability of the ordered jump times has an integrable density on
$D_k=\{0<t_1<\cdots<t_k<U\}$ for $k>0$. Condition on the sequence of destinations, use exponential holding densities and final survival, then integrate over the states. For $k=0$ use a single atom. Transfer $t_i$ to the $j_i$-th arrival of the same Poisson process for each $i$, with $j_i=\lceil t_i/h\rceil$. Discard the list if two indices coincide or the last arrival is at least $U$. This gives a subprobability kernel $R_h(t,ds)$ on $D_k$ satisfying

$$
             \int_{D_k}R_h(t,ds)\,dt\le ds .
             \tag{N4}
$$

Indeed each strictly increasing index list occupies input volume at most $h^k$. The sum of the joint densities of arrivals over all increasing index lists is $h^{-k}$. To see this, write the indices by successive positive increments. In each successive time difference $u$ the sum of the gamma densities is
$\sum_{n\ge1} e^{-u/h}(u/h)^{n-1}/[h(n-1)!]=1/h$.
This proves (N4).

At every interior input the output tends in probability to that input with surviving mass tending to one. The arrival means are $hj_i\to t_i$ and variances $h^2j_i\to0$. For $f$ continuous on the closed simplex the variation norm of $(f\,dt)R_h-f\,ds$ is bounded by

$$
 \iint |f(t)-f(s)|R_h(t,ds)\,dt
       +\|f\|_\infty\left(|D_k|-\int R_h(t,D_k)\,dt\right)
$$

by (N4). Both terms vanish by bounded convergence. Approximation in $L^1$ and contraction of variation under the kernel prove the same for any integrable density. Sum over finitely many strings and truncate large counts using the original tail. Thus the transferred record tends to the original in TV.

Couple the transfer and $X_{hK_t}$ by the same original path and clock. With probability tending to one, $hK_U\le U+1$, the original jumps through $U+1$ all occupy distinct mesh intervals, and there is no original jump between $U$ and $hK_U$. This uses local finiteness, absence of a fixed jump and $hK_U\to U$ in probability. On that event the entire lists coincide, including the case of no jumps. This proves the TV convergence of the actual random-clock record.

If $\mathbb E N_U^p<\infty$ then, by splitting into intervals of length at most $U$ and using subadditivity or convexity,

$$
 \mathbb E N_t^p\le C_{p,U}(1+t)^{\max(1,p)}\mathbb E N_U^p .
$$

The variables $hK_U$ have uniformly bounded exponential moments of any fixed positive order for $0<h\le1$. Independence controls the contribution of $hK_U>T$ to $\mathbb E N_{hK_U}^p$ uniformly as $T\to\infty$ by this polynomial bound. On the complementary event $N_T^p$ dominates. Thus the powers of the random-clock counts are uniformly integrable. Truncating the weight now proves convergence in variation weighted by $1+N_U^p$.

### N.5. Finite states and actual changes

Fix $h$. Choose increasing finite measurable partitions $\mathcal P_l$ refining the labels, separating points and generating the state sigma-field. Write $\Pi_l$ for conditional expectation onto the cells and discard cells of zero stationary mass. The transition $D_l=\Pi_l P_h\Pi_l$ on cell functions is reversible. Run this finite transition at Poisson times of rate $1/h$.

Condition first on a finite number $k$ of clock arrivals. For any fixed coarser partition $\mathcal P_b$, as $l\to\infty$ the $k+1$ successive coarse cells converge in law to those of $X_0,X_h,\ldots,X_{kh}$. Indeed $\Pi_l$ tends strongly to $I$ on $L^2$ by density, and the probability of any such string is a finite product of bounded transition and cell multiplication operators paired with the unit. This gives TV convergence for the finite list of coarse strings.

By construction the stationary two-cell law for the fine chain at each step is **exactly** the projection of $(X_0,X_h)$ onto $\mathcal P_l$. Thus for $l\ge b$ the chance of different fine cells but equal coarse cells is at most

$$
 p_b=\Pr\{\mathcal P_b(X_0)=\mathcal P_b(X_h),\ X_0\ne X_h\}
            \longrightarrow 0 .
$$

For the original steps the same bound holds with actual states in place of fine cells. A union bound over the $k$ steps on each side shows that the limiting upper TV discrepancy of the joint label string and stepwise change indicators is at most $2kp_b$ for every $b$. This proves convergence even for changes within a label.

Restore the Poisson count. Given the count the clock times have the same law independently of the strings. The label path and the actual hidden jump times are a function of the clock times, label string and change indicators. All powers of the clock count are integrable at fixed $h$. Consequently the joint records converge in variation even with any fixed power of the clock count as weight, including that count in the records for this estimate.

For $h=1/j$ choose $l=l(j)$ to make the latter variation error on $[0,j]$ with weight $1+K_j^j$ less than $1/j$. Restriction to any fixed $[0,U]$ for large $j$ only reduces the unweighted error, and $1+N_U^p\le1+K_j^j$ whenever $j\ge p$. Combining with N.4 gives the simultaneous approximation claimed in Theorem R. In particular TV convergence of the count implies uniform tightness, since every finite prefix of the sequence has tight counts. It gives the upper bound on the middle term of (N1) whenever finite and all prescribed simultaneous tail bounds in the limit. Equations (N2)–(N3) and N.2 give the reverse directions. This proves Theorem R. $\square$

**Example.** For a rate-one two-colour flip the count of visible changes has the Poisson law of mean $U$. Every exact realization has at least that many hidden changes on its own path. The two-state chain attains equality simultaneously at all thresholds. Thus for any $p>0$ the three values in (N1) are
$e^{-U}\sum_{n\ge1}n^p U^n/n!$. In particular the minimum probability of at least one hidden change is $1-e^{-U}$. This conclusion uses the output path and the count inequality. It would be insufficient to minimize the mean and infer optimality for other losses without that argument.

## Appendix O. Binary laws forcing heavy tails of hidden motion

A mixture of fast and slow chains can have an infinite mean number of jumps with no explosion. Such a mixture by itself says little about whether an alternative realization could do better. Here the distribution of a **binary** record forces a lower tail bound in every equilibrium jump realization. We give two related records. A small number of Fourier coordinates suffice for forcing the tail of the current exit rate. To force the number of actual jumps in a fixed time we also keep one angle marking changes of speed. Neither the speed nor this extra angle is observed.

**Theorem S.** Fix positive integers $l,m$, here local construction parameters, and $\alpha=l/(2m)$. There are symmetric binary targets of minimal dimensions

$$
             r_0=46+36lm,\qquad r_1=82+108lm .
             \tag{O1}
$$

Both have exact equilibrium jump realizations, nonexplosive from stationarity and of finite exit rate at almost every state. For either target the exit rate $q$ at the current hidden state of every such realization obeys

$$
 \liminf_{u\to\infty}u^\alpha\Pr(q>u)\ \ge\ c_*>0
 \tag{O2}
$$

with the respective explicit constants in O.4. A realization attains the limit. In particular the minimum possible mean activity is infinite for $\alpha\le1$.

For the second target and every $U>0$, there are constants $c_U,C_U>0$ such that for all sufficiently large integers $n$,

$$
 \begin{split}
   \Pr(N_U\ge n)&\ge c_U n^{-\alpha}
        &&\text{in every exact equilibrium jump realization},\\
   \liminf_j\Pr(N_U^{(j)}\ge n)&\ge c_U n^{-\alpha}
        &&\text{along any finite-machine approximation with }\delta_j\to0 .
 \end{split}\tag{O3}
$$

Here the second line concerns sequences of finite machines, without any uniform hidden size bound. Each $n$ is fixed **before** passing to the limit. Use $\delta_j$ of Theorem R, with the grid of $2r_1-1$ consecutive binary observations at any fixed spacing. There is a single exact equilibrium realization attaining the upper bound $C_U n^{-\alpha}$, and a sequence of finite equilibrium approximations satisfying this bound uniformly in the sequence and converging in output path TV on every fixed interval. Thus for any $p>0$, uniform boundedness of $\mathbb E(N_U^{(j)})^p$ along some such sequence is possible exactly for $p<\alpha$. At and above the boundary every sequence with $\delta_j\to0$ has moments tending to infinity.

### O.1. Two motions on a torus

Use Haar probability on angles modulo $2\pi$. The variables are $x$, a vector $t=(t_1,\ldots,t_l)$ and, in the second version only, $\eta$. Let $a=0$ for the first version and $a=1$ for the second. Omit $\eta$ and all its terms if $a=0$. Put

$$
 b(t)=\frac{\sum_j(1-\cos t_j)^m}{l\,2^{m-1}},
 \qquad c(t)=1+2b(t),\qquad \bar c=\int c(t)\,dt .
$$

Thus $0\le b\le2$ and $b$ vanishes only at the origin. Define an equilibrium generator $L$ by the following two moves.

- At rate $1/b(t)$ add $\pm\arccos(1-b(t))$ to $x$, with the signs equally likely.
- At rate $c(t)$ keep $x$, replace $t$ by an independent value with density $c(t')/\bar c$ and, if present, add $\pi$ to $\eta$.

The first flow is symmetric by translation and equal sign probabilities. The second is symmetric by the product of the $c$ factors and the half turn being its own inverse. Exclude the null set $t=0$ and its countable orbit under the translation below. The redraw rate is at most five, and between redraws the first rate stays finite and constant. This gives nonexplosion. The stationary measure and reversibility follow, for instance, by detailed balance of each finite-jump path with its reversal, summing over all counts.

Use

$$
 \mathcal K=\{0\}\cup\{k e_j:1\le j\le l,\ 1\le |k|\le m\},\quad
 z=e^{ix},\quad w=e^{2ix},\quad
 Y_{kq}=w e^{i(k\cdot t+q\eta)}\quad(k\in\mathcal K,\ -a\le q\le a).
$$

Here $e_j$ are the coordinate vectors and $q$ in a frequency subscript is an integer. The real span of $1$, the two parts of $z$ and the two parts of every $Y_{kq}$ has dimension
$D_a=3+2(1+2lm)(1+2a)$. We have $Y_{00}=w$, $Lz=-z$ and

$$
 L(w e^{iq\eta} f(t))
     =w e^{iq\eta}\left[-5 f(t)+(-1)^q c(t)
                   \frac{\int cf\,dt}{\bar c}\right]
 \tag{O4}
$$

for $f$ in the span of the frequencies $\mathcal K$. The first move contributes decay $4-2b(t)$ at frequency two, which together with $c(t)$ gives five. The function $c$ belongs to that span. In particular $Lw=-(4-2b(t))w$ and $w$ need not be an eigenvector. The first move alone acts on each $x$ frequency by an exponential with the indicated bounded decay on our list, so the generator calculations hold in $L^2$ even for unbounded jump rates. The redraw operator is bounded. Equivalently, conditioning on its first attempt at a rate-five clock gives the bounded perturbation series. Thus this finite space is invariant under the actual semigroup. Here $\|-L\|\le5$ for $a=0$ and $\|-L\|\le10$ in either version, since $\int c^2/\bar c\le5$.

### O.2. Encoding the variables by two colours

Use four centres, numbered zero to three, carrying copies of the torus. Only at centre zero run the internal motion $L$. Join the four centres in a cycle with rates one each way, keeping the coordinates except along one edge, where a constant $\omega$ is added forwards and subtracted backwards. Choose $1$ and the entries of $\omega/(2\pi)$ rationally independent, for example the successive powers from zero through $l+1+a$ of $2^{1/(l+2+a)}$ including the initial one. Independence follows from Eisenstein's criterion at two. The integer translates are dense. Indeed the Cesàro averages of every nonconstant character under repeated translation vanish by a geometric sum, and trigonometric approximation gives Haar averages for every continuous function.

The leaves at centre zero correspond to nonnegative real functions. Put $H_j=Y_{e_j,0}$ and, if present, $V_1=Y_{0,1}$. Start with
$1-\Re z,(1-\Re z)^2,1-\Re H_j$ for all $j$ and $1-\Re V_1$ when present. For each remaining $Y_{kq}$ other than $w,H_j,V_1$ write the formal product

$$
        w^{1-\sum k_j-q}\prod_j H_j^{k_j}V_1^q
                       =\prod_b A_b^{n_b}.
$$

The second expression just names the factors and integer powers in the first, omitting the last factor for $a=0$. Add the leaf function

$$
           \left(\sum_b|n_b|\right)\sum_b|n_b|(1-\Re A_b)
                           -(1-\Re Y_{kq}).
           \tag{O5}
$$

Indeed $|1-\prod A_b^{n_b}|\le\sum |n_b||1-A_b|$. Square, use weighted Cauchy–Schwarz and $|1-A_b|^2=2(1-\Re A_b)$. The integral of (O5) is $(\sum|n_b|)^2-1>0$ because the powers sum to one and the single-factor cases were excluded. Take a constant $B$ one larger than the sum of the individual upper bounds, using two for a single difference, four for the square and $2(\sum|n_b|)^2$ for (O5). Add one more leaf with the residual needed to make the sum $B$. There are $L_a=2+(1+2lm)(1+2a)$ leaves in total.

Each leaf is a single site. For function $f$ jump to it at rate $f/B$ and return at rate one with torus density $f/\int f$. The masses are $1/5$ at each centre with Haar conditional law and $\int f/(5B)$ at a leaf. The total rate to a **different place** is $R_v=3,2,2,2$ at the centres respectively and one at each leaf. Number the leaves after the centres in any fixed order. For each place $v$ put

$$
           d_v=4^{v+1},\qquad \lambda_v=d_v/(2R_v).
$$

Multiply the original clock at that place by $\lambda_v$, including the motion at zero. Attach a waiting copy of each place, entering it at rate $d_v/2$ and returning at rate one, preserving all coordinates and freezing them in the copy. Colour the cycle alternately and each leaf and waiting copy oppositely to its parent. Every change of place now changes colour. If $\rho_v$ were the original masses, the new masses before common normalization are $\rho_v/\lambda_v$ and $R_v\rho_v$ in the two respective copies. This verifies all flow symmetries. Write

$$
 P=\frac{1/(5\lambda_0)}{\sum_v\rho_v(1/\lambda_v+R_v)},\qquad
 \lambda=\lambda_0=2/3 .
$$

All rates other than the primary $x$ jumps have a common finite bound on their sum. Between these other jumps the primary rate is constant and finite, proving nonexplosion after the time changes too.

Keep the finite space of O.1 on each centre, constants at leaves and their copies on the waiting side. This space is invariant under colours and evolution, since the new couplings are bounded, the leaf functions are in the indicated span and translations preserve frequencies. With generator $Q$ on that space, the binary record has representation (1) of dimension $2(4D_a+L_a)=r_a$. We next show minimality and the consequences that hold in every realization.

### O.3. Recovering places, phases and their distribution

Write $L_c=\sum_i E_i Q E_i$ and $F=Q-L_c$ for the same-colour block and the cross-colour part on the proposed finite space. The switch operator $F$ is a limit of sums $h^{-1}E_i e^{hQ}E_j$ over distinct colours. The operator $e^{uL_c}$ is obtained by multiplying many short steps with the same colour required at every step, as in (3). Rational positive times suffice for these limits. Also

$$
 P_w=\lim_{u\to\infty} e^u e^{u L_c}
$$

is the projection to the waiting copies. Their decay is exactly one and every original place has decay at least four. On waiting constants $P_w F e^{uL_c}F P_w$ multiplies the component at $v$ by $(d_v/2)e^{-u d_v}$. For $u=1/d_v$ this multiplier is uniquely largest at $v$. Divide by that maximum and iterate on $P_w e$ to obtain the indicator $h_v$ of the waiting copy. Then $o_v=(2/d_v)F h_v$ is the original indicator. These operations preserve the rational word span and each is positive in the sense of a limit of nonnegative combinations of products of observation operators.

On the full space $A=F P_w F$ acts by $d_v/2$ on every original column at $v$ and by zero on waiting columns. Ordinary polynomial interpolation gives each original-place projection. Taking $F o_v$ for a leaf and restricting to centre zero supplies its function up to a positive factor. The first two leaves and the constant give $\Re z,\Re w$. The next leaves give $\Re H_j,\Re V_1$ when present, and (O5) then gives all remaining real parts. A circuit of the original centres using $F$ and place projections implements the translation, after dividing by its positive rate product. Every frequency has nonzero sine of its translation angle by rational independence. The translated real parts therefore supply all imaginary parts. Transfers along the cycle and $P_w F$ supply the other copies. This proves minimality.

For the lower bounds take either an exact equilibrium realization or any law in $\mathcal R$ of N.1 for this target. In both cases at rational times we have a stationary self-adjoint transition acting on $L^2$ and the given binary probabilities. The rational word vectors in the proposed space map isometrically by $J$ to the corresponding conditional columns in this realization. Indeed all their inner products follow by gluing a reversed past and a future at the same starting time. The map intertwines the letter projections and all rational-time transitions, sends $e$ to one and has bounded columns in supremum norm by finite spanning. We work only with these columns. Even for a law in $\mathcal R$ with infinitely many rational changes, there is no need to define generator products on the ambient space.

All operators obtained as limits of positive combinations above preserve the order $Ju\ge0$ by positivity of the actual transitions and closedness of the positive cone in $L^2$. Hence the images of $h_v,o_v$ are nonnegative, orthogonal and sum to one, so they are indicators of disjoint sets of the correct masses. The other columns have the required supports too. For a real column $f$ at original place $v$ with $L_c f=-\beta f$, we have $d_v\le\beta<4d_v$. At centre zero this uses $4+10\lambda<16$. From $|Jf|\le C$ apply $A^n$ and $e^{uL_c}$ in this order sense to get

$$
 (d_v/2)^n |Jf|\le C J A^n e,\qquad
 e^{-\beta u}|Jf|\le C J e^{u L_c}e .
$$

The first removes all waiting copies and the slower originals as $n\to\infty$. The second removes all faster originals as $u\to\infty$. An eigenbasis and the operation $P_w F$ give the assertion for all columns, including waiting copies. Thus place projections correspond to restriction to actual sets. This use of positivity does not require positivity of the interpolation polynomials.

On centre zero denote the images of $z,w,H_j,V_1,Y_{kq}$ by their capitalized or hatted versions. Their conditional second moments of absolute value are all one by isometry. The leaf inequalities hold pointwise almost everywhere after any integer number of translations, since the circuit and leaf extraction preserve positivity using the actual restrictions just proved. Intersect these countably many full-measure sets and use density and continuity in the translation parameters. From $1-\Re z$ at all rotations obtain $|Z|\le1$, hence $|Z|=1$. The square leaf is $3/2-2\Re z+\Re w/2$. Align $Z$ with one to get $\Re(\overline Z^2 W)\ge1$, hence $W=Z^2$ by the second moment. The individual difference leaves likewise force $|\widehat H_j|=1$ and $|\widehat V_1|=1$ when present. For (O5) we can align all $W,\widehat H_j,\widehat V_1$ with one at once. Its image then implies

$$
       \Re\left(\overline{\prod_b\widehat A_b^{n_b}}\,
                         \widehat Y_{kq}\right)\ge1 .
$$

The second moment again forces equality of the complex variables. We have genuine angular coordinates given by $Z$, $\widehat H_j/W$ and, when present, $\widehat V_1/W$.

For clarity, the one-point distribution of the coordinates is also forced. On an oriented cycle edge $v\to v'$ the operator from columns at $v'$ to $v$ is the edge translation times the rate $\lambda_v$. It preserves the conditional $L^2$ norm after division by the rate. To see its effect on distributions, take the joint law at times $0,h$ restricted to this ordered place pair and normalize by its mass. In target columns the cross transition is $h$ times that edge operator plus $O(h^2)$. By boundedness after $J$, the first marginal tends in TV to the original conditional law at $v$, since the conditional probability of $v'$ is $h\lambda_v+O(h^2)$ there. The reverse edge gives the corresponding assertion at $v'$. Take the vector of all real and imaginary coordinates from $v'$ and its translated vector on $v$. The conditional cross inner product in the restricted joint law tends to the squared norm of the translated vector by the same expansion. The two second moments have this same limit, so the mean squared difference tends to zero. The marginal coordinate distributions therefore agree after translation. This works for all edges using the linear action on the coordinates even before identifying their pointwise products away from zero. A full circuit gives invariance on centre zero under $\omega$. By the character argument in O.2 the conditional angular law there must be Haar probability.

### O.4. Stationary exit rates

Begin in the original centre zero and use rational lag $h>0$. Let $I$ indicate that the endpoint is also there, $\theta$ the main angular increment and $Y=1-\cos\theta$. Give the increments arbitrary values when $I=0$. With expectation conditional on the full past at the initial time, the compression to this centre is $I_{\rm op}+h(\lambda L-4I_{\rm op})+O(h^2)$. Errors in its fixed bounded columns are uniform almost everywhere. Equations for $z,w$ in O.1 and
$Y^2=2(1-\cos\theta)-(1-\cos(2\theta))/2$ give

$$
 \mathbb E I=1-4h+O(h^2),\qquad
 \mathbb E IY=\lambda h+O(h^2),\qquad
 \mathbb E IY^2=\lambda b(t)h+O(h^2).
 \tag{O6}
$$

In an exact jump realization with finite exits almost everywhere, condition now on the starting state. The probability of a second jump by $h$ is $o(h)$ at almost every fixed start by conditioning on the first destination and using bounded convergence of its probability of exiting within $h$. A destination in the exceptional set of infinite rates can be excluded, since visited states persist over a positive interval and stationarity excludes visits to null sets. Push the rate to other states within centre zero forward by $y=1-\cos\theta$ to get a measure $\nu$. Dividing (O6) by $h$ in the last two terms yields $\int y\,d\nu=\lambda$ and $\int y^2\,d\nu=\lambda b(t)$. Thus $q\ge\nu\{y>0\}\ge\lambda/b(t)$ by Cauchy–Schwarz.

As $v\downarrow0$ the Haar probability of $b(t)<v$ is asymptotic to $K_{lm} v^\alpha$, where

$$
 K_{lm}=\frac{(l\,2^{2m-1})^\alpha}{(2\pi)^l}
            \operatorname{vol}\{u\in\mathbb R^l:\sum_j|u_j|^{2m}<1\}.
$$

Indeed $b$ is bounded away from zero off any neighbourhood of the origin, while near zero it is asymptotic to $\sum|t_j|^{2m}/(l\,2^{2m-1})$. Rescale by $v^{1/(2m)}$. This proves (O2) with $c_*=P K_{lm}\lambda^\alpha$. In the construction all rates except the main phase rate sum to a uniformly bounded quantity, so this constant is attained. Tail integration gives the threshold $p<\alpha$ for a finite $p$-th moment of $q$ in some realization. In particular for $\alpha\le1$ activity is infinite. The expectation of the number of jumps is $U\int q\,d\pi$ even when infinite, by integrating the conditional jump rate first with a bounded truncation on the starting rate and then by monotone convergence.

### O.5. Preventing immediate escape from high rates

Use the second version. The rate bound (O2) alone gives no assurance that a path stays long enough in the high-rate region to move many times. We give a lower bound on (N2) valid for **every** law in $\mathcal R$, without assuming a real-time jump version. This also handles approximation sequences even when their counts are not tight.

On a rational time grid inside $(0,U)$ take the same indicator and increments as in (O6). All estimates below are conditional on the past through the current grid time, assuming the original centre zero there. From (O6), discarding the terms with $Y\le\lambda h/2$ leaves at least $\lambda h/4$ in the first moment for small $h$. Thus

$$
 \Pr(I=1,\ Y>\lambda h/2)\ge c_1\frac{h}{b(t)+h}
 \tag{O7}
$$

by Cauchy–Schwarz. Take $c_1\le1/2$. For the increments of the other angles use the weight

$$
 g=I\cos(2\theta)\frac{1+\cos\Delta\eta}{2}.
$$

Then, writing $g_-=\max(-g,0)$,

$$
 \mathbb E(1-g)=O(h),\qquad
 \mathbb E g_-=O(hb(t)+h^2),\qquad
 \mathbb E[g(e^{i\Delta t_j}-1)]=O(h^2).
 \tag{O8}
$$

The first bound uses $Y_{0q}$ for $q=-1,0,1$. A negative cosine of twice the increment requires $Y\ge1-1/\sqrt2$, giving the second bound by (O6). For the third, multiply the indicator by the ratio of $Y_{kq}$ at the two endpoints and take the conditional mean. Subtract the corresponding expression at $k=0$. The constant and the $(-5\lambda-4)h$ terms cancel in (O4). The remaining first-order term is proportional to $(-1)^q$ with coefficient independent of $q$. The weights $1/4,1/2,1/4$ for $q=-1,0,1$ annihilate it and give $(1+\cos\Delta\eta)/2$ in the average. Use $k=e_j$ and the conjugate of the expression at $k=-e_j$ and average them to obtain the real cosine factor in $g$. This proves (O8).

For an auxiliary probability argument keep each step with probability $g_+=\max(g,0)$ after observing its endpoints, using independent uniforms. The chance of rejection at an active step conditional on its start is at most $Ch$ by (O8). A kept step remains at the same centre at its endpoint. Put $R(t)=\sum_j(1-\cos t_j)$. Finite-dimensional norm equivalence gives $c_2 R^m\le b\le C_2 R^m\le C R$ on the torus, with the final constant chosen for fixed $l,m$. Replacing $g$ by $g_+$ in the last estimate of (O8) costs at most $2\mathbb E g_-$. Hence

$$
           \mathbb E[g_+ R(t+\Delta t)]\le (1+Ch)R(t)+Ch^2.
           \tag{O9}
$$

Indeed take the negative real part after multiplying the increment in (O8) by $e^{it_j}$ and sum.

Choose a fixed rational length $T<U$ small enough that $CT\le1/8$, and a rational starting time strictly inside $(0,U-T)$. For an integer threshold $n$ use $J=\lceil Kn\rceil$ steps of size $h=T/J$. Let $R_*=(\varepsilon/n)^{1/m}$. Start in the original centre zero with $R\le\zeta R_*$ and stop at the first rejected step or the first kept step ending above $R_*$, or after $J$ steps. Assign zero to the terminal value of $R$ on rejection and freeze it after crossing the boundary. Iterating (O9) gives expected final value at most $e^{CT}(\zeta R_*+CTh)$. Rejection has probability at most $1/8$, and the probability of crossing first is at most $e^{CT}(\zeta+CTh/R_*)$.

For clarity, choose the constants in this order. While still active the event in (O7) has conditional probability at least

$$
         p_n=\frac{c_1 h}{C_2\varepsilon/n+h},
        \qquad Jp_n\ge\frac{c_1 T n}{C_2\varepsilon+T/K}.
$$

First take $\varepsilon$ small, then $K$ large, so this lower bound exceeds $4n$. Choose $\zeta>0$ small enough and increase $K$ if necessary so the probability of crossing first is at most $1/8$, using $h/R_*\le T/(K\varepsilon^{1/m})$. All choices are independent of $n$.

Count a success for a true event in (O7) on each active step, including a possible stopping step, and a success on every subsequent step by convention. Conditional on the past each success probability is at least $p_n$. For their sum $S_J$,

$$
 \Pr(S_J<n)\le e^n\mathbb E e^{-S_J}
      \le\exp(n-(1-e^{-1})Jp_n)\le e^{-c_3 n}.
$$

Thus, conditional on the starting region, for large $n$ the probability of at least $n$ actual successes with neither rejection nor boundary crossing is at least $1/2$. Every actual success changes a coordinate of the conditional word vector and hence the rational state. The stationary mass of the starting region is at least a constant times $n^{-l/(2m)}$ since $R(t)\asymp|t|^2$ near zero and the conditional law is Haar. This proves $\Pr(\mathcal N_U\ge n)\ge c_U n^{-\alpha}$. For a jump realization the mapped count is at most the original count. For approximations first take a subsequence attaining the lower limit for the threshold in question and then apply (N3). This proves (O3) in full. For any fixed $M$ sum the bounds through $M$ weighted by $n^p-(n-1)^p$. Letting $M\to\infty$ gives divergence of the lower limiting moment for all $p\ge\alpha$, including the logarithmic boundary.

### O.6. Matching the count tail and approaching the law with finite states

For the explicit torus realization let $r$ locally denote the primary phase rate $\lambda/b(t)$ on original centre zero, zero elsewhere. Its tail is at most $C(1+v)^{-\alpha}$ at $v$. The other jump rates have bounded sum $C'$ and a primary jump preserves $r$. The probability of visiting $G_v=\{r>v\}$ in time $U$ is at most

$$
                   (1+C'U)\pi(G_v).
                   \tag{O10}
$$

Allow the initial mass and bound entries by their expectation. Equilibrium equates their stationary flow to the outward flow, bounded by $C'\pi(G_v)$. For $v=n/(4U)$ and $n$ large the total rate before entry is at most $n/(2U)$. Coupling up to entry to a Poisson clock at that rate bounds the probability of at least $n$ jumps without entry by the tail of a Poisson variable of mean $n/2$, exponentially small by the exponential moment bound. This proves the upper count estimate.

To keep the same polynomial upper bound **uniformly** on finite approximations, use an even number $M$ of equally spaced values on each circle. For each $t_j$ shift that grid by half a mesh, so it excludes zero. The $\eta$ grid is closed under the half turn. For $v_j=1-\cos(2\pi j/M)$, $1\le j\le M/2$, bracket $b(t)$ between adjacent $v_j$ and let $p_j$ be the linear interpolation weights with mean $b(t)$. At equality use that single point. Below $v_1$ take $p_1=1$. Use total rate $p_j/v_j$ for equally likely signs of the displacement $2\pi j/M$ before the place clock change. The decay at frequency one is exactly one. At frequency two it is $4-2\max(b(t),v_1)$, with uniform error $O(M^{-2})$. Moreover the primary rate after the time change satisfies

$$
                   r_M\le\frac{4\lambda}{\max(b(t),v_1)}
                   \tag{O11}
$$

since $v_{j+1}/v_j\le4$ by $v_j=2\sin^2(\pi j/M)$ and monotonic decrease of $\sin x/x$ up to $\pi/2$.

Use the same redraw and leaf formulas with grid averages. All fixed Fourier products used there have their exact integrals once $M$ is large, by summing roots of unity. On the translated edge interpolate in each coordinate between the two neighbouring grid shifts and take the transpose on the reverse edge. The interpolation is doubly stochastic on the grid and approximates every fixed Fourier column with uniform error $O(M^{-2})$ by the second derivative bound. The same place masses with uniform conditional grids give detailed balance for the entire finite chain.

Let $J_M$ evaluate the proposed finite representation on these grids. It preserves the unit, the pairing with the stationary mean and letter projections. The same-colour generator $L_{c,M}$ and cross-colour operator $F_M$ of the grid chain obey

$$
 \|L_{c,M}J_M-J_M L_c\|_{V\to\infty}
       +\|F_M J_M-J_M F\|_{V\to\infty}\le C M^{-2}
$$

by the computations above, where $V$ is the target space. The killed semigroups are sup-norm contractions in physical coordinates. Integrating the first residual compares their actions on translated columns over time $u$ with error $C u M^{-2}$ on bounded intervals. The cross-colour parts have uniformly bounded row sums. Telescope products in (3) and pair with the stationary mean to bound the density error for $k$ switches by $C_U C^k(U+k)M^{-2}$. Summing the simplex integrals gives path TV error $O_U(M^{-2})$.

Finally the fraction of any half-shifted auxiliary grid within radius $u$ of zero is at most $C u$, since there are no points closer than $\pi/M$. The condition $b(t)<v$ requires every $|t_j|\le C v^{1/(2m)}$ using representatives in $[-\pi,\pi]$. Thus uniformly on these grids $\Pr(b(t)<v)\le C v^\alpha$. Equation (O11) and the argument of (O10) give the required uniform count tail. This proves Theorem S. $\square$

The marked version uses $O(M^{l+2})$ states. Its activity is at most $O(M^{2(1-\alpha)})$ for $\alpha<1$, $O(\log M)$ for $\alpha=1$ and $O(1)$ for $\alpha>1$, by integrating the uniform rate tail up to the cutoff $O(M^2)$ in (O11). We do not claim optimal dependence of these finite costs on the path error.

### O.7. Checking dimensions and the marker with rational coefficients

The routine **heavy_tails** takes $m=1$ and uses $l=1$ without and with the marker, then $l=2$ with it. The leaf order is the first two functions of O.2, the separate $H_j$ leaves and the optional $V_1$ leaf. For (O5) it visits $k=0$, then the positive coordinate vectors, then the negative ones in axis order, and for each $k$ takes $q$ in increasing order, skipping the excluded frequencies. It ends with the residual leaf.

Row reduction on the constant and the cosines gives ranks $5,11,17$ respectively. Translation supplies each of the nonconstant sine directions by O.2–O.3. There are respectively $5,11,17$ leaves, giving total dimensions $82,190,298$ and sufficient grid lengths $163,379,595$. With the above order the original centre-zero masses are $3538944/27906325$, $81067507712/639252122103$ and $604731395276800/4768563224977273$. The script also checks the product frequencies in (O5), the sum of the leaf functions and the balance of the waiting flows. In the marked cases $c=3-2\sum_j\cos t_j/l$. For $k=\pm e_j$ the script expands the difference of the redraw coefficients in (O8) by Fourier frequency, summing the three signed terms. Every coefficient vanishes exactly. The tail bounds themselves use the conditional inequalities and the stopping argument.
