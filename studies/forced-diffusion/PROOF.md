# A binary observation law that forces circle diffusion in equilibrium

[Overview](README.md) · [Exact calculation](check.py)

## 1. Statement

Can a fixed, finite collection of color probabilities require a particular kind of hidden motion? We exhibit one stationary binary law for which the answer depends on the class of realizations. An equilibrium model exists. In every such model a hidden angle follows Brownian motion on a circle during certain intervals of constant color. A finite continuous-time chain satisfying reciprocity of the edges, but violating detailed balance, gives the very same law.

A **realization** is a stationary time-homogeneous continuous-time Markov process $X$ on a standard Borel space with stationary probability $\mu$ and a measurable map to red and blue. We observe $C_t=c(X_t)$ at specified physical times. Write $P_t$ for the transition operators on $L^2(\mu)$. **Equilibrium** means that these operators form a strongly continuous self-adjoint Markov semigroup. There is no involution of the hidden state in the definition of time reversal. At each $t>0$ self-adjointness is equivalent to symmetry of the joint distribution of $(X_0,X_t)$. Indeed the probability of a rectangle $A\times B$ is $\langle 1_A,P_t1_B\rangle_\mu$, and linear combinations of indicators are dense. Strong continuity in $L^2$ is a separate requirement. A law here specifies all finite-dimensional distributions. Conditional statements are up to stationary null sets for each fixed choice of times. We impose no path regularity on an arbitrary version of a candidate.

A **finite chain** below has transition matrices $e^{t\mathcal G}$ for a finite real generator $\mathcal G$ with nonnegative off-diagonal entries and zero row sums. Its edges are **reciprocal** if $\mathcal G_{xy}>0$ implies $\mathcal G_{yx}>0$ for $x\ne y$. This condition only compares the support of the rates. Detailed balance requires $\mu(x)\mathcal G_{xy}=\mu(y)\mathcal G_{yx}$. For a finite chain with positive stationary masses, detailed balance is equivalent to equilibrium by differentiation at zero and exponentiation.

In a **pure jump model with finite exit rates** on a general space the state stays fixed until its next jump. Given initial state $x$, the probability of no jump for time $t$ is $e^{-q(x)t}$ for an exit rate $0\le q(x)<\infty$. No common upper bound on $q$ is imposed.

For a finite chain ignore states of zero stationary probability. Its **activity** is the stationary mean number of jumps per unit time, including jumps that leave the color unchanged. For each unordered edge write $f,g$ for its two stationary fluxes, the products of a starting mass and a rate. We use the entropy production rate $\sum (f-g)\log(f/g)$, infinite if just one flux on some edge is positive. Section 11 specifies the reversal convention and units.

For an interval we define survival by equality to the initial color on a countable dense set including both endpoints.

**Theorem.** Let $Y$ be the binary law in Section 2. Fix any $h>0$.

1. The matrix of past and future word probabilities at spacing $h$, with the present time shared, has rank 46 as defined in Section 4. The same is true when arbitrary time gaps are allowed.
2. Suppose an equilibrium realization satisfies

   $$
     \mathcal L(C_0,C_h,\ldots,C_{90h})
       =\mathcal L(Y_0,Y_h,\ldots,Y_{90h}).
   $$

   Its color law then agrees at all times. Its state space has four disjoint positive-mass sets $O_i$, $0\le i\le3$, and a measurable circle coordinate $Z_i$ on each. Write $d_i=4^{i+1}$ and $(a_0,a_1,a_2,a_3)=(2/3,4,16,64)$. For each fixed $t>0$ and finite set of intermediate times, the following holds for almost every starting state in $O_i$. Survival in the starting color for time $t$ has probability $e^{-d_i t}$. Conditional on survival, the state is in $O_i$ at each specified intermediate time and at the endpoint. The conditional joint laws of $Z_i$ are those of Brownian motion on the unit circle with generator $a_i\partial_x^2$, started at the given coordinate. The stationary distribution conditional on $O_i$ gives this coordinate uniform angle.
3. In particular no countable equilibrium realization, and no equilibrium pure jump realization with finite exit rates even on an uncountable space, can agree. Section 7 also excludes a pure jump energy representation with possibly infinite jump measure when the test functions have common representatives respecting their pointwise relations.
4. Without equilibrium, an irreducible finite continuous-time Markov chain on $16\cdot128^2+6=262150$ states has exactly the law $Y$ at all times. Every positive off-diagonal rate has a positive reverse rate. Its stationary entropy production rate is positive and finite. [Appendix A](#appendix-a-how-little-dissipation-suffices-for-exact-agreement) gives a separate family with increasing state count and exact agreement in which this rate tends to zero. Every finite chain with reciprocal edges reproducing $Y$ at all times needs at least 56 states, by [Appendix B](#appendix-b-why-reciprocal-finite-chains-need-at-least-56-states).
5. For any sequence of finite chains whose 91-time joint distributions converge in total variation to this one and whose stationary entropy production rates tend to zero, both the [stationary mean jump rate and the number of occupied states tend to infinity](#why-the-mean-jump-rate-must-grow). The spacing $h$ is fixed.

The survival convention agrees with absence of a switch for the reference process. Section 6 proves that this convention is independent of the chosen dense set up to null sets in every matching equilibrium realization. The conditional finite-dimensional laws admit a continuous version of the circle motion, as explained in Section 6.3. They do not determine every version at random times, the entire hidden process or the angle from an individual color string.

The length 91 is sufficient. For exact agreement at all times by a finite chain with reciprocal edges the lower and upper bounds are 56 and 262150. Neither minimum is determined here. The proof turns on the distinction between two linear maps.

- At equilibrium, [Sections 2–4](#2-a-reference-process-and-its-finite-linear-representation) give an isometry from the reference predictions into the candidate. [Section 5](#5-from-word-vectors-to-a-genuine-angle) uses positivity to force a multiplication identity on that image. [Sections 6–7](#6-conditioning-on-survival-in-one-color) turn the identity and the two decay rates into a heat kernel and a jump obstruction.
- Outside equilibrium, [Sections 8–11](#8-a-finite-realization-without-equilibrium) use a map in the other direction. A space of functions of the finite chain maps onto the reference predictions. Some nonzero functions are sent to zero, and the two angular coordinates can vary independently while all measured probabilities agree. The [necessity argument](#why-a-finite-chain-needs-extra-functions) and [one-way example](#appendix-c-what-one-way-edges-allow) locate the role of reciprocal edges. For finite chains matching at all times, reciprocal edges force the conditional future span to exceed 46 dimensions. With one-way edges it can have dimension 46.

[Section 12](#12-scope-relative-to-earlier-results) compares the finite window, the identification of motion and the finite realization to earlier results. [Section 13](#13-reproducing-the-finite-calculations) explains which parts are checked by the offline calculation.

## 2. A reference process and its finite linear representation

Let $\rho(dx)=dx/(2\pi)$ on the circle $\mathbb R/(2\pi\mathbb Z)$ and $\alpha=2\pi(\sqrt2-1)$. At locations $0,1,2,3$, called centers, a state carries an angle $x$. Locations $4,5,6$ are single points, called leaves and indexed by $j=1,2,3$ in that order. Each location $v$ has a waiting copy $v'$ with the same state space. Use the rates

$$
 R=(3,2,2,2,1,1,1),\qquad
 d_v=4^{v+1},\qquad \lambda_v=d_v/2,\qquad a_v=\lambda_v/R_v.
$$

The centers form the square $0,1,2,3,0$. In center $i$ the angle diffuses with generator $a_i\partial_x^2$ and the rate to each neighbor is $a_i$. Jumps preserve the angle except that the edge $0\to1$ adds $\alpha$ and its reverse subtracts $\alpha$. To use a convention with the twist on $3\to0$ instead, subtract $\alpha$ from each angle at $1,2,3$ and their waiting copies. The new shift on $0\to1$ is zero and the shift on $3\to0$ becomes $\alpha$. This coordinate change preserves every color, diffusion coefficient and leaf rate.

At center 0 the rates to the leaves are $a_0 b_j(x)/6$, where

$$
 b_1=1-\cos x,\qquad
 b_2=(1-\cos x)^2=\tfrac32-2\cos x+\tfrac12\cos(2x),\qquad
 b_3=6-b_1-b_2 .
$$

All three are nonnegative since $b_1\in[0,2]$ and $b_2=b_1^2$. Their means are $\bar b=(1,3/2,7/2)$. Leaf $j$ at $v=3+j$ returns to center 0 at rate $a_v$, drawing the angle with density $b_j/\bar b_j$ relative to $\rho$.

From each main location $v$ a jump goes to its own copy at rate $\lambda_v$. The copy returns at rate 1. The angle is carried across both jumps and held still in the copy. These are all moves. Centers 0 and 2 are red. Centers 1 and 3 and all leaves are blue. Each copy has the opposite color to its main location. Every change of location changes the color. In particular the color exit rates are $d_v$ and 1.

Set $p_i=1/5$ for the centers, $p_{3+j}=\bar b_j/30$ and

$$
        D_0=\sum_v p_v(1/a_v+R_v),\qquad
        \pi_v=\frac{p_v}{a_v D_0},\qquad
        \pi_{v'}=\frac{p_v R_v}{D_0}.
$$

At stationarity the angle is uniform on each main circle and its waiting copy. The main-to-copy flux is $\pi_v\lambda_v=\pi_{v'}$. On a square edge carrying the shift $\theta$, the flux pairs $x$ with $x+\theta$ with weight $\rho(dx)/(5D_0)$. Reversing the pairs gives the reverse flux since $\rho$ is invariant under shifts. On the edge to leaf $j$ the measure is $b_j\rho/(30D_0)$ in both directions.

For an explicit construction let $\Lambda=\max_v d_v$. At each event of an independent rate-$\Lambda$ Poisson process use the jump rates divided by $\Lambda$ as transition probabilities, staying in place with any mass left over. Call this kernel $K_0$. Between events use the direct sum $U_t$ of the circle heat operators on main centers and identities elsewhere. At a main center $i$ this adds a normal angle of mean zero and variance $2a_i t$ modulo $2\pi$. Both $U_t$ and $K_0$ preserve $\pi$ and are self-adjoint, by symmetry of the normal increment and the flux calculation.

Start from $\pi$. Conditional on the number of Poisson events by time $t$, the transition is the average of

$$
                 U_{s_0}K_0 U_{s_1}\cdots K_0U_{s_n}
$$

over the spacings of the ordered event times, including the two end gaps. Their joint distribution is invariant under reversal, so this average equals its adjoint. The probability of at least one event is $O(t)$ near zero, and $U_t$ is strongly continuous by its Fourier action and density of trigonometric polynomials. These contraction bounds give strong continuity for the full process. Its color switches are locally finite. This defines the law $Y$.

Use real functions, with complex notation for pairs of real coordinates. Let $V$ contain independently on each circle the span of

$$
                    1,\ \cos x,\ \sin x,\ \cos(2x),\ \sin(2x)
$$

and independently on each singleton the constants. Its dimension is $8\cdot5+6=46$. Write $Q$ for the generator on $V$ and $E_c$ for multiplication by the indicator of color $c$. These maps preserve $V$. The zero-event and one-event terms give $Q=\dot U(0)+\Lambda(K_0-I)$ on this space, since the probability of two or more events is $O(t^2)$. Here $\dot U(0)$ denotes the derivative at zero of the heat part. The outgoing rates to the leaves sum to a constant, the incoming terms from the leaves use only the displayed modes, and every other move preserves frequencies or integrates them out. Equip $V$ with the stationary inner product. The restriction $Q$ is self-adjoint and nonpositive. Its kernel consists of constants. Zero energy forces each main center to be constant by the heat term and then forces equality on every edge by the positive fluxes. The real linear representation of a word at gaps $s_j$ is

$$
     \left\langle 1,E_{c_0}e^{s_1Q}E_{c_1}\cdots
                              e^{s_nQ}E_{c_n}1\right\rangle_\pi .
$$

## 3. What the words span

First work entirely in $V$. Let $o_v,h_v$ denote the indicators of $v,v'$ respectively. Put

$$
 L=\sum_c E_c Q E_c,\qquad F=Q-L,\qquad
 P=\lim_{t\to\infty}e^{t(L+I)},\qquad A=FPF.
$$

On a main center, $L$ multiplies mode $k$ by $-d_v-a_vk^2$, on a leaf by $-d_v$, and on a waiting copy by $-1$. Thus $P$ is the projection onto all copies. The operator $F$ consists of the moves between colors.

Let $U$ be the smallest linear subspace containing 1 and invariant under $Q$ and the two color projections. It is closed in this finite-dimensional space, so it is invariant under all the operations just displayed. On $h_u$ the operator

$$
                    M_t=P F e^{tL}F P
$$

acts by the multiplier $\lambda_u e^{-t d_u}$. Indeed $Fh_u=\lambda_u o_u$, $e^{tL}o_u=e^{-t d_u}o_u$ and $PFo_u=h_u$. After leaving the copy, the holding time at $u$ has density $d_u e^{-t d_u}$. The return rate to the copy is $\lambda_u=d_u/2$ at every state of $u$, independently of the angle. The multiplier is the density for this holding time and the next jump being back to the copy. For $t=1/d_v$ this multiplier is uniquely largest at $u=v$, since $x e^{-x/d_v}$ increases up to $d_v$ and decreases afterwards. Starting from $P1$ and iterating $M_t$ divided by that maximum gives $h_v$ in the limit. No nonconstant mode enters this iteration. Applying $F/\lambda_v$ then gives $o_v$.

On a main location $u$, $A$ is $\lambda_u I$, and it vanishes on the copies. Polynomial interpolation therefore selects each main location in $V$. Selecting center 0 after applying $F$ to the leaf indicators gives the $b_j$ up to positive scalars. These and the constant give both cosines there. Selecting the two ends of a square edge around $F$ transports a function by the corresponding angle shift, up to a positive scalar. A circuit of the square gives a translate through $\alpha$ or $-\alpha$. Since $\sin(k\alpha)\ne0$ for $k=1,2$, each translated cosine and the original span the corresponding sine and cosine. Transport them to the other centers and apply $PF$ to reach their copies. This proves $U=V$.

## 4. Why one grid of 91 times is sufficient

The window length below specializes [Chen's fixed-window formula](https://github.com/Yuteng-Chen/openrsi-physics-solutions/blob/df20d0bc5238e96afb2a99517884f1068d9b7dab/PC-90064/proof.md#1-extrapolating-a-short-block). Section 12.1 compares the hypotheses. Fix $h>0$ and put $B=e^{hQ}$. Since $Q$ is self-adjoint on a finite-dimensional space and the real exponential is injective, polynomial interpolation on the distinct eigenvalues of $B$ recovers $Q$ as a polynomial in $B$. This step allows repeated eigenvalues.

A future word with $n$ steps denotes the vector

$$
               f_w=E_{c_0}B E_{c_1}\cdots B E_{c_n}1.
$$

Let $V_n$ be the span of these vectors. These spaces are nested by summing the last color. They start at dimension 2 and $V_{n+1}$ is spanned by the $E_c B V_n$. Equality of successive spaces implies invariance under each $E_c$ and under $B=\sum_c E_c B$, hence under $Q$. By Section 3 the first equality occurs only at the full space. Thus $V_{44}=V$. To carry out this recursion one may retain a basis of actual words at each step and apply $E_c B$ to just those columns for each color. The result spans the next space. This is an argument about exact linear independence. No uniform numerical accuracy for choosing the basis is assumed.

Starting at a central time, read one word into the past and the other into the future, each including that time. By stationarity the earliest reading may always be placed at time zero. Their joint probability is $\langle f_u,f_w\rangle_\pi$, by stationarity and self-adjointness. If the central colors disagree, it is zero. This defines the past–future matrix. It is a Gram matrix of rank 46 because of the spanning argument. Arbitrary gaps also give a Gram matrix in $V$ containing this one. This proves both rank assertions.

This rank gives a state bound even without equilibrium. In any stationary Markov realization the past and future are conditionally independent given the hidden present. The shared color is deterministic there. If the chain is finite, denote those conditional word probabilities by $g^-_u(x)$ and $g^+_w(x)$. The matrix factors through its positive-mass states,

$$
                \mathsf H_{u,w}=\sum_x \mu(x)\,g^-_u(x)g^+_w(x).
$$

The rank of the submatrix with at most 44 steps per side is already 46, so any finite candidate matching the 91-time law has at least 46 states of positive stationary mass. This uses neither a bound on its generator nor agreement between readings.

Now suppose the candidate is in equilibrium. Put $K=P_h$, and denote its color projections by $\widehat E_c$. Use hats for its word vectors. For $j=0,1,2$, the values

$$
        \langle f_u,B^j f_w\rangle_\pi
           =\langle\widehat f_u,K^j\widehat f_w\rangle_\mu
                      \qquad (|u|,|w|\le44\text{ steps})           \tag{1}
$$

follow from the given distribution. The two initial times of the words are separated by $j$ grid steps. The total number of grid times is at most $44+44+j+1$, gaps being marginalized. For $j=0$ the initial time is shared. The same Gram interpretation on the candidate side uses its equilibrium assumption.

Here is exactly what the three sets of probabilities determine. Select 46 words $\mathcal W$ whose $j=0$ matrix is nonsingular, starting with the two single-letter words and completing them to a basis. This can be done by testing Gram determinants of words with at most 44 steps. Write $\Gamma_j$ for the three matrices in (1) on $\mathcal W$. In this basis the inner product has matrix $\Gamma_0$, each color projection keeps exactly the basis words beginning in that color, and $1$ is the sum of the first two vectors. The coordinate matrices of $B$ and $Q$ are

$$
         B_{\mathcal W}=\Gamma_0^{-1}\Gamma_1,\qquad
         Q_{\mathcal W}=h^{-1}\log B_{\mathcal W}.
$$

Indeed $\Gamma_1=\Gamma_0 B_{\mathcal W}$, and the logarithm acts by the real logarithm on the positive eigenvalues in a $\Gamma_0$-orthonormal eigenbasis. The third matrix obeys $\Gamma_2=\Gamma_1^\top\Gamma_0^{-1}\Gamma_1$. It tests whether advancing a prediction in the candidate could add a component perpendicular to the given predictions. The calculation below rules out any such component.

For $j=0$, (1) defines an isometry $J:V\to L^2(\mu)$ by $J f_w=\widehat f_w$. Linear relations transfer since zero squared norm transfers. We have $J1=1$ and $\widehat E_c J=J E_c$ by the first color in a word. Every $Jf$ is bounded since the spanning words have values between 0 and 1. The cases $j=1,2$ give $J^{\ast}KJ=B$ and $J^{\ast}K^2J=B^2$. In particular

$$
          (KJ-JB)^{\ast}(KJ-JB)=B^2-B^2-B^2+B^2=0 .
$$

Here is why repeated eigenvalues and additional hidden directions cause no ambiguity between samples. If $Bf=\eta f$, then $\eta>0$ and $KJf=\eta Jf$. Put $T=P_{h/2}$. We have $T^2=K$ and $T$ is nonnegative in the quadratic-form sense since $T=P_{h/4}^2$ with $P_{h/4}$ self-adjoint. Thus

$$
            (T+\sqrt\eta I)(T-\sqrt\eta I)Jf=0 .
$$

The left factor is injective by $\langle g,Tg\rangle\ge0$. Consequently $TJf=\sqrt\eta Jf$. An eigenbasis of $B$ now gives $P_{h/2}J=J e^{hQ/2}$. Iterating and taking integer powers gives $P_tJf=\eta^{t/h}Jf$ for every dyadic multiple $t$ of $h$.

For the other times put $g=Jf$ and $\varphi(t)=\langle g,P_tg\rangle_\mu=\|P_{t/2}g\|^2$. This is nonincreasing by contraction and equals $\eta^{t/h}\|g\|^2$ on a dense set, hence for every $t>0$. Therefore

$$
 \|P_tg-\eta^{t/h}g\|^2
   =\varphi(2t)-2\eta^{t/h}\varphi(t)+\eta^{2t/h}\|g\|^2=0 .
$$

An eigenbasis gives

$$
                  P_t J=J e^{tQ}\qquad(t\ge0).                    \tag{2}
$$

This proves agreement at all times. The argument derives continuity in time on the range of $J$ and does not use the assumed strong continuity. No finiteness of the candidate state space or boundedness of its generator was used.

For a given candidate even the map $J$ is independent of the choice of basis and sampling interval. By (2), $J1=1$ and the color identities, it sends **every** reference word vector at arbitrary gaps to the corresponding conditional prediction of the candidate. These vectors span $V$. What is recovered from the probabilities alone is the linear representation above, up to a change of basis. Evaluating its functions at a particular hidden state would require the conditional predictions at that state.

Fixing the clock matters for the numerical rates. Multiplying all jump rates and diffusion coefficients by a common constant $c>0$ leaves $\pi$ unchanged and replaces $Q$ by $cQ$. Sampling at $h/c$ in the new clock gives the original matrix $B$ and exactly the same block. The data in Section 1 include $h$ in a specified time unit.

## 5. From word vectors to a genuine angle

### 5.1. The order we can use

An isometry between word spaces need not be a map of algebras of functions. In particular, we must prove both that locations become sets and that the second coordinate is a square.

Call a real vector $f\in V$ positive in the candidate if $J f\ge0$ almost everywhere. This cone is closed. It is preserved by the color projections and by $e^{tQ}$ for $t\ge0$ by (2). It is also preserved by

$$
 F=\lim_{s\downarrow0}\frac1s\sum_{c\ne c'} E_c e^{sQ} E_{c'},\qquad
 e^{tL}=\lim_{n\to\infty}\left(\sum_c E_c e^{(t/n)Q}E_c\right)^n .
$$

Both limits are taken on $V$. They follow by expanding the finite matrix exponential to first order. In the second formula the matrix being powered is $I+tL/n+O(n^{-2})$. Consequently $P,A,M_t$ preserve this order. No differentiation of an arbitrary candidate function is involved.

The construction of $h_v,o_v$ in Section 3 uses only positive operations and limits starting from 1. Their images are therefore nonnegative. They are pairwise orthogonal and sum to 1. Products of distinct images vanish almost everywhere, so these images are indicators of disjoint sets forming a partition modulo null sets. Denote the sets by $H_v,O_v$ respectively. Their masses are $\pi_{v'},\pi_v$ and their colors are the prescribed ones.

### 5.2. Support of the modes

Take a real sine or cosine $f$ of order $k=1,2$ supported on center $v$. Write $|Jf|\le M$. Apply $A^n$ in the order just proved to $M1\pm f$. Since $Af=\lambda_v f$ this gives

$$
               \lambda_v^n |Jf|
                    \le M\sum_u\lambda_u^n 1_{O_u}\quad(n\ge1).
$$

It excludes the copies and every main location with $\lambda_u<\lambda_v$. Applying $e^{tL}$ instead gives on $O_u$

$$
                 e^{-t(d_v+a_vk^2)} |J f|\le M e^{-td_u}.
$$

For $u>v$ we have $d_u\ge4d_v>d_v+4a_v$, because the centers have $R_v\ge2$. Taking $t$ through positive integers excludes all these locations. Hence $J f$ is supported on $O_v$. The corresponding function on the waiting copy equals $PFf$. Applying $PF$ to $M o_v\pm f$ shows that its image is supported on $H_v$.

We may now restrict to a specified location by multiplying by its indicator in the candidate. Indeed the location decomposition of any $f\in V$ has the disjoint supports just proved. This is why polynomial interpolation of location projections in Section 3 did not require a positivity assumption on those polynomials.

### 5.3. The pointwise relation

Extend $J$ complex linearly and on $O_i$ put

$$
       Z=J(o_i e^{\mathrm i x}),\qquad W=J(o_i e^{2\mathrm i x}).
$$

Isometry gives $\mathbb E(|Z|^2\mid O_i)=\mathbb E(|W|^2\mid O_i)=1$. Applying $F$ to a leaf indicator, selecting center 0, and following a prescribed walk around the square by selecting consecutive endpoints of $F$, are all positive operations. We can make any integer number of circuits before transporting to $i$. After division by the positive rate factors, the images of the translates of $b_1,b_2$ are nonnegative. The circuit angle is an irrational multiple of a turn, so the translates are dense. Indeed, for each positive integer $m$, two of $m+1$ distinct multiples lie in one of $m$ equal half-open arcs. Taking their difference with the appropriate sign gives an available positive rotation of less than $1/m$ of a turn, whose multiples form a net of that precision. Intersecting countably many full-measure sets and using continuity in the shift gives, simultaneously for every real $\phi$,

$$
 \begin{split}
      1-\operatorname{Re}(e^{\mathrm i\phi}Z)&\ge0,\\
      \tfrac32-2\operatorname{Re}(e^{\mathrm i\phi}Z)
               +\tfrac12\operatorname{Re}(e^{2\mathrm i\phi}W)&\ge0 .
 \end{split}
$$

The first inequality gives $|Z|\le1$ and the second moment forces equality almost surely. Take $e^{\mathrm i\phi}=\overline Z$ in the second inequality. Then $\operatorname{Re}(\overline Z^2 W)\ge1$. The conditional mean of $|W-Z^2|^2$ is at most $1+1-2=0$. Thus $W=Z^2$ almost surely. We write $Z_i$ for this $Z$ and extend it by zero off $O_i$.

**Why the second inequality matters.** Consider two independent uniform fourth roots of unity $Z,W$. Replace them independently by fresh uniform roots at rates $a$ and $4a$, respectively. This finite reversible chain has the same inner products of $1,\operatorname{Re}Z,\operatorname{Im}Z,\operatorname{Re}W,\operatorname{Im}W$ as the corresponding five circle functions. Its two coordinates decay at the two rates used below, since each has mean zero after a refresh. Even the first inequality holds in every orientation. But $Z=1,W=-1$ occurs with positive probability, and at $\phi=0$ the second left-hand side is $-1$. This example fails the leaf test. It shows why orthogonality, norms and decay rates alone would not identify the motion.

### 5.4. Evaluating the angle from conditional predictions

There is a finite formula for the coordinate just proved to exist. Fix the basis $\mathcal W$ of Section 4 at the given $h$. For each center $i$ and $k=0,1,2$, form a column from the **reference** process,

$$
     b_{i,k}(w)=\pi_i\int f_w(i,\theta)e^{\mathrm i k\theta}\,\rho(d\theta),
       \qquad c_{i,k}=\Gamma_0^{-1} b_{i,k}.
$$

The integral just reads the coefficient of mode $-k$ on that center. Write $p_w(x)$ for the probability of word $w$ starting at time zero given hidden state $x$ in a matching equilibrium model. Then, almost everywhere,

$$
     \left(\sum_{w\in\mathcal W} c_{i,k}(w)\,p_w(x)\right)_{k=0,1,2}
                =\big(1_{O_i}(x),Z_i(x),Z_i(x)^2\big).
$$

Indeed the real basis vectors $f_w$ have Gram matrix $\Gamma_0$. Pairing them with $o_i e^{\mathrm i k\theta}$ gives $b_{i,k}$, so $c_{i,k}$ are its expansion coefficients. Apply $J$ to the expansion and use Section 5.3. In particular the square on the right is a pointwise consequence of equilibrium and the leaf tests, even though the expressions on the left are linear in the probabilities.

With the angle convention fixed in Section 2, the coefficients are the same for all such models. Conditional predictions for just these basis words, with at most 44 steps, determine the four indicators and the angle on each of their sets. The 91-time distribution is used to justify this interpretation of the coefficients. It does not supply the values $p_w(x)$ at a particular hidden state.

## 6. Conditioning on survival in one color

### 6.1. The survival semigroup

Let $D_t$ be any countable dense subset of $[0,t]$ containing its endpoints. Write $\mathcal S_t$ for the event that all the colors there equal $C_0$. In the reference process there are locally finitely many color changes and the color is right-continuous. The events for any two choices of $D_t$ thus agree up to a null set. Equality of the laws on their countable union follows from (2) and uniqueness on cylinder sets. The same equivalence holds for the candidate. In particular we can concatenate intervals using dense sets containing the joining time. The dense constraint is different from a finite string of identical readings. In the reference process a visit to a waiting room followed by a return between two readings has positive probability, even when there are no other jumps in that interval.

Define the positive kernel on bounded functions by

$$
                R_t f(x)=\mathbb E_x[1_{\mathcal S_t} f(X_t)] .
$$

Here the kernel is obtained by conditioning on the initial hidden state under stationarity. The standard Borel hypothesis gives a conditional law for the countable list of states used by the event and the endpoint. The operators are well defined modulo null sets since $|R_t f|\le P_t|f|$ and $\mu P_t=\mu$. The Markov property, first for finitely many constraints and then for decreasing intersections, gives $R_{s+t}=R_s R_t$. With nested dyadic grids, the finite product in Section 5.1 represents the corresponding event at the grid times. Bounded convergence and (2) therefore give

$$
                           R_t Jf=J e^{tL} f .                     \tag{3}
$$

In particular $R_t1_{O_i}=e^{-d_i t}1_{O_i}$ and $R_t1=e^{-d_i t}$ on $O_i$. Hence survival from $O_i$ ends in $O_i$ almost surely. The same holds at each prescribed intermediate time by the semigroup property. The identical indicator calculation for all other locations shows that no different location can be entered at a specified time during survival.

On $O_i$ write $a=a_i,d=d_i,Z=Z_i$. Extend input functions by zero outside $O_i$. The operators $S_t=e^{dt}R_t$ restricted to $O_i$ form a Markov semigroup of contractions in the essential supremum norm. They preserve the conditional stationary measure on $O_i$. In fact $R_t$ is self-adjoint by reversal of each dyadic grid event followed by a limit, and $R_t1_{O_i}=e^{-dt}1_{O_i}$. Its normalized kernels give the finite-dimensional laws conditional on survival to any fixed horizon. To see this, multiply the successive killed kernels at the prescribed gaps. The remaining survival factor after the final time is the constant $e^{-d(t-t_{\rm last})}$ on $O_i$. Dividing by $e^{-dt}$ normalizes each gap separately.

### 6.2. Two harmonics determine all the rest

By (3) and Section 5.3,

$$
                   S_t Z=e^{-at}Z,\qquad S_t Z^2=e^{-4at} Z^2 .
$$

At starting state $x$ let $U=Z(X_t)/Z(x)$ under this normalized kernel. Then $|U|=1$, $\mathbb E_x U=e^{-at}$ and $\mathbb E_x U^2=e^{-4at}$. In particular

$$
 \begin{split}
   \mathbb E_x|U-1|^2 &=2(1-e^{-at})=2at+O(t^2),\\
   \mathbb E_x|U-1|^4 &=6-8e^{-at}+2e^{-4at}=O(t^2),\\
   \mathbb E_x(U-1)^2 &= e^{-4at}-2e^{-at}+1=-2at+O(t^2).
 \end{split}                                                       \tag{4}
$$

These estimates are uniform in the essential supremum norm. In fact, with $y=e^{-at}$,

$$
  6-8y+2y^4=2(1-y)^2(y^2+2y+3)\le12a^2t^2 .
$$

Cauchy–Schwarz therefore gives $\mathbb E_x|U-1|^3\le\sqrt{24}(at)^{3/2}$ for every fixed $t$ off a stationary null set. For a fixed positive integer $n$, expand $U^n=(1+(U-1))^n$ through degree two. The remaining terms are bounded by a constant depending on $n$ times $|U-1|^3$, since $|U-1|\le2$. The linear coefficient in time is $-an-2a\binom n2=-an^2$. Thus

$$
           \|S_t Z^n-e^{-an^2t}Z^n\|_\infty=O_n(t^{3/2}).
$$

For fixed $t$ replace each of $m$ steps of length $t/m$ in turn by the scalar eigenvalue on $Z^n$. The error is at most $C_n m(t/m)^{3/2}\to0$ by contraction. Therefore

$$
                         S_t Z^n=e^{-an^2t}Z^n                     \tag{5}
$$

for all integers $n$, using conjugation for negative $n$.

These are precisely the moments of $Z(x)\exp(\mathrm i\sqrt{2at}\,G)$ for a standard real normal $G$. Trigonometric polynomials are dense in continuous functions on the circle, so they determine probability measures. Write $p_t(z,\cdot)$ for this wrapped normal law starting at $z$, and let $\Phi f(x)=f(Z(x))$ on $O_i$. For each fixed $t$ the countably many moment identities hold on a common full-measure set. Thus $S_t\Phi=\Phi p_t$ for bounded Borel functions. The transition of the angle given the full hidden state depends on it only through $Z(x)$.

Explicitly, fix $0=t_0<t_1<\cdots<t_m\le T$ and $z_0=Z(x)$. For almost every $x\in O_i$ the following is an equality of measures on the product of $m$ circles,

$$
 \Pr_x\big(\mathcal S_T,\ Z(X_{t_j})\in dz_j,\ 1\le j\le m\big)
       =e^{-dT}\prod_{j=1}^m p_{t_j-t_{j-1}}(z_{j-1},dz_j).
$$

Indeed, integrate a product of bounded functions of the $z_j$ from right to left. At each step use the killed kernel of Section 6.1 and $S_s\Phi=\Phi p_s$. The endpoint survival factor and all intervening factors give $e^{-dT}$. A countable generating family of rectangles suffices to identify the measures off one null set for this list of times. This gives the asserted independent Gaussian increments modulo $2\pi$ in angle after conditioning on survival.

Invariance and (5) make every nonconstant stationary Fourier coefficient zero. The conditional stationary angle is uniform. Even given $X_0\in O_i$, any deterministic estimate of $Z_i(X_0)$ from a fixed finite list of color readings takes only finitely many values, so the probability of exact recovery is zero.

### 6.3. What is continuous?

Fix $T>0$. Under stationarity conditioned on $X_0\in O_i$ and $\mathcal S_T$, the coordinate process $Z_i(X_t)$ on $[0,T]$ has a continuous modification. For example, (4) and the conditional joint laws just proved bound the fourth moment of an increment over a time gap $s$ by $C_T s^2$. At dyadic level $j$ the probability that some adjacent pair on the grid of mesh $T2^{-j}$ differs by more than $2^{-j/8}$ is at most

$$
       2^j C_T (T2^{-j})^2 2^{j/2}=C_T T^2 2^{-j/2}.
$$

This is summable. Almost surely, eventually all adjacent differences are at most $2^{-j/8}$. Approximating each time by its left grid point now gives uniform convergence, since the differences between successive approximations have a summable uniform bound. The limit is continuous. Indeed times less than one mesh apart have adjacent or equal grid points, and the two approximation tails tend to zero. All countably many grid values are on the unit circle almost surely, so the limit is too. For each fixed time the moment bound also gives convergence in probability to the original value. This proves the modification claim.

The qualification about versions is necessary. In the reference model replace the state at a single independently sampled time uniform in $(0,T)$ by a state of the opposite color. Each deterministic observation time and each fixed dense countable test set avoids that time almost surely. All finite-dimensional laws, including those defining the deterministic-time Markov property, are unchanged. On paths with no original switch this version nevertheless has an isolated change. This is why we specify the survival event and the sense of the conditional assertion.

## 7. Jump obstructions and a boundary example

The uniform angle at stationarity already rules out a countable state space. In a pure jump model with finite rate at the starting state, the event of no hidden jump has positive probability at each positive time and implies survival. It would give an atom at the initial angle. The wrapped Gaussian in (5) has none.

There is also an obstruction independent of holding probabilities. Suppose the stationary energy

$$
        \mathcal E(f)=\lim_{t\downarrow0}
                    t^{-1}\langle f,(I-P_t)f\rangle_\mu
$$

has a pure jump representation on three test functions. More precisely, fix $O=O_i$, $p=\mu(O)$, $a=a_i$, $d=d_i$. Take representatives $u,z,w$ of $1_O,Z_i,Z_i^2$, extended by zero off $O$ as elements of $L^2(\mu)$. Suppose one nonnegative measure $\nu$ on pairs of states, possibly of infinite mass, gives

$$
       \mathcal E(f)=\tfrac12\int|f(y)-f(x)|^2\,\nu(dx,dy)
                      \qquad(f=u,z,w).
$$

For a complex function use the sum of the energies of its real and imaginary parts. We require that for $\nu$-almost every pair **both endpoints** satisfy

$$
               u\in\{0,1\},\qquad |z|=u,\qquad w=z^2 .
$$

This is automatic if $\nu$ gives no mass to pairs with an endpoint in a given $\mu$-null set, for each such set. Otherwise the identities $\mu$-almost everywhere alone do not justify using them in the integral.

Equation (2) differentiates on the reference space $V$. The three functions there are supported at a single location, so only the corresponding diagonal block of $Q$ contributes to each inner product. Thus

$$
         \mathcal E(u)=pd,\quad
         \mathcal E(z)=p(d+a),\quad \mathcal E(w)=p(d+4a).
$$

Consequently $4\mathcal E(z)-\mathcal E(w)-3\mathcal E(u)=0$. For a pair with different values of $u$, all three squared differences are 1 and the terms cancel. For two zeros they vanish. For two ones the integrand before the factor $1/2$ is

$$
    4|z(y)-z(x)|^2-|z(y)^2-z(x)^2|^2
    = |z(y)-z(x)|^4 ,
$$

since $|z(y)+z(x)|^2+|z(y)-z(x)|^2=4$. The integral can vanish only if $z$ agrees at the ends of almost every such pair. Now $|z(y)-z(x)|^2=|u(y)-u(x)|^2$ for $\nu$-almost every pair, which contradicts $\mathcal E(z)-\mathcal E(u)=pa>0$.

### When the endpoint condition is automatic

Suppose the stationary energy is a **regular symmetric Dirichlet form** with domain $\mathcal F$ on a locally compact separable metric space $\mathsf X$ with a full-support Radon probability $\mu$. Regularity means that the core of continuous functions of compact support in $\mathcal F$ are dense both in $\mathcal F$ for the form norm $\|f\|_{\mathcal E,1}^2=\mathcal E(f)+\|f\|_2^2$ and among continuous functions vanishing at infinity for the uniform norm. In this setting the strongly local part of the form must be nonzero.

We use the Beurling–Deny decomposition in [Kuwae, *Functional calculus for Dirichlet forms*, Theorem 5.1(i)–(iv)](https://ir.library.osaka-u.ac.jp/repo/ouka/all/9037/ojm35_03_14.pdf#page=17). The jumping term has the displayed integral with $\nu$ twice the jumping measure in that theorem. It uses quasi-continuous versions and ignores pairs with either endpoint in a polar set. The killing measure vanishes since $1\in\mathcal F$ and $\mathcal E(1)=0$. The following details explain why even a singular jumping measure allows the argument above.

A nest is an increasing sequence of closed sets $H_n$ for which the union of form subspaces of functions vanishing $\mu$-almost everywhere off $H_n$ is dense in the form norm. A polar set is contained in the complement of the union of a nest. A quasi-continuous version is continuous on each set of some nest. The regular form here is quasi-regular as required in the theorem. An exhaustion by compacts with interiors covering the space gives a nest by core density. The core itself consists of continuous versions and has a countable subset separating points by uniform density and separability of $C_0(\mathsf X)$.

Take quasi-continuous versions of $u$ and the real and imaginary parts of $z,w$. They admit a common nest. Indeed for two nests approximate each nonnegative $f\in\mathcal F$ in the form norm by $f_n,g_n$ vanishing almost everywhere off the respective $n$th sets. The functions $\min(f_n^+,g_n^+)$ converge in $L^2$ to $f$ and are bounded in form norm by the contraction property applied to positive parts and absolute differences. A weakly convergent subsequence in the form Hilbert space has limit $f$. The closed linear span of the subspaces for the intersections is weakly closed, so contains $f$. The subspaces increase, so their union is dense by taking differences. Iteration gives the common nest.

Replace each $H_n$ of the common nest by the support of $\mu$ restricted to $H_n$. The supports increase, and second countability ensures that this replacement removes only a $\mu$-null subset of each $H_n$. The form subspaces are unchanged. Continuity now gives all three identities everywhere on the supports since they hold almost everywhere. The remaining exceptional set is polar. If the strongly local part were zero, the jumping integral alone would thus contradict the three energies.

### A jump model at every smaller ratio

Change only the angular dynamics at each center. For $0\le b<4$ take $\cos\varphi=b/2-1$ and jump by either sign of $\varphi$ with equal probability at total rate $2a_i/(4-b)$. The decay rates of the two harmonics are $a_i$ and $b a_i$, by $1-\cos(2\varphi)=2(1-\cos\varphi)(1+\cos\varphi)$. The symmetric jumps preserve the uniform measure. This is a finite-rate equilibrium jump model on an uncountable state space. Denote its generator restricted to $V$ by $Q_b$.

Three checks clarify the boundary.

- Its rank remains 46. In Section 3 the selectors act on constants exactly as before. The leaf functions and the transports giving both harmonics are unchanged. The interpolation argument of Section 4 applies to the self-adjoint $Q_b$.
- The stationary persistence probability $g(t)=\Pr(\mathcal S_t)=\sum_v(\pi_v e^{-d_vt}+\pi_{v'}e^{-t})$ is unchanged for every $t$. Internal jumps do not change the color exit rates.
- The fourth moment in (4) now has coefficient $2(4-b)a_i>0$ at zero. The second moment still has coefficient $2a_i$.

Despite the equal rank and persistence, the 91-time laws differ at every positive spacing. This can also be seen directly from the finite matrices. Use the matrices $\Gamma_0,\Gamma_1$ in the basis $\mathcal W$ of Section 4. The observed probabilities determine

$$
           h^{-1}\log\frac{\det\Gamma_1}{\det\Gamma_0}
             =h^{-1}\log\det B=\operatorname{tr}Q=-72221/3 .
$$

Indeed each main center contributes $-5d_i-10a_i$, each leaf contributes $-d_v$, and the waiting copies contribute $-23$ in total. If the jump model matched the same 91-time law, the same words would be a basis there since $\Gamma_0$ is positive definite and its space also has dimension 46. The expression would then also equal $\operatorname{tr}Q_b$. But each of the four main circles has two second-harmonic directions, giving

$$
        \operatorname{tr}(Q_b-Q)
             = 2(4-b)\sum_{i=0}^3 a_i = \tfrac{508}{3}(4-b)>0 .
$$

As $b$ tends to 4 the restricted generators nevertheless converge in the fixed space $V$, and so do all fixed finite-time color probabilities by continuity of the matrix exponential. Thus no positive tolerance in those probabilities alone forces diffusion.

### What a finite equilibrium chain can approximate

Replace every circle, including each waiting circle, by $n\ge5$ equally spaced vertices with mesh $\Delta=2\pi/n$. This gives a finite equilibrium chain with $8n+6$ states. On every fixed interval $[0,T]$ its **entire color path law** is within $O_T(n^{-2})$ in total variation of the reference law. This includes the times of all color switches. In particular the error in the block of Section 1 can be arbitrarily small.

Use the following rates.

- On main circle $i$, replace diffusion by jumps to each nearest neighbor at rate $a_i/\Delta^2$ in each direction.
- For the twist write $\alpha=(m+\theta)\Delta$ with integer $m$ and $0\le\theta<1$. Shift by $m$ or $m+1$ vertices with probabilities $1-\theta,\theta$. Use the negative shifts with the same probabilities on the reverse edge.
- Evaluate the leaf rates on the grid. On return from leaf $j$, use the density $b_j/\bar b_j$ relative to the uniform grid law. Keep the remaining moves as in Section 2.

Discrete uniform averaging is exact on harmonics through order four since $\sum_{l=0}^{n-1}e^{2\pi\mathrm i kl/n}=0$ for $0<|k|<n$. Thus the return densities are normalized, the return action on the two modes is exact, and evaluation embeds $V$ isometrically into the grid functions. Products used in each of these statements have degree at most four. The stationary location masses remain $\pi$, with uniform mass at every circle of vertices. The flux checks of Section 2 hold since the two shift kernels are transposes and the nearest-neighbor rates are symmetric. The chain is irreducible since the nearest-neighbor moves connect each main circle, the square connects the circles and every leaf has a positive incoming rate somewhere. In particular zeros of $b_j$ at individual vertices cause no problem.

The grid generator and its color blocks preserve this copy of $V$. Write $L_n,F_n$ for the restrictions corresponding to $L,F$. In the stationary norm,

$$
  \|L_n-L\|\le \tfrac{256}{3}\Delta^2,\qquad
  \|F_n-F\|\le \Delta^2 .
$$

Indeed, the extra decay of mode $k$ at $i$ becomes $2a_i(1-\cos(k\Delta))/\Delta^2$. Taylor's formula bounds its difference from $a_i k^2$ by $a_i k^4\Delta^2/12$. For the shift, expand $e^{\mathrm i kx}$ about $\alpha$ at the two possible destinations for the increment. The linear terms cancel and the averaged remainder is bounded by $k^2\theta(1-\theta)\Delta^2/2\le k^2\Delta^2/8$. Only the $0,1$ edge changes in $F$. In stationary orthonormal coordinates the multiplier error on this edge is scaled by $\sqrt{a_0a_1}$ in each orientation, since $\pi_0a_0=\pi_1a_1$. The resulting two-by-two self-adjoint error block has norm at most $\sqrt{a_0a_1}\Delta^2/2<\Delta^2$.

For the path estimate let $K=\max_v d_v$. Then $\|F\|,\|F_n\|\le K$. For the full cross-color kernel $F$, Cauchy–Schwarz gives $|Ff|^2\le K F(|f|^2)$ and integration uses symmetry and $F1\le K$. The same argument works on the grid. Also $\|e^{sL_n}-e^{sL}\|\le s\|L_n-L\|$ since both matrices are diagonal in the same modes with nonpositive exponents.

A right-continuous binary path with $j$ switches is specified by the initial color $c$ and the successive gaps $s_0,\ldots,s_j$ with sum $T$. The reference probability density in the first $j$ gaps is

$$
            \langle 1,E_c e^{s_0L} F e^{s_1L}\cdots F e^{s_jL}1\rangle_\pi .
$$

Each exponential gives survival in the current color, each $F$ the rate of the next switch and its destination kernel. This follows by conditioning on each next change of location in Section 2. At $j=0$ the expression gives the probability of no switch and initial color $c$. The grid version uses $L_n,F_n$ in the same formula. Both paths have finitely many switches on bounded intervals almost surely.

Replacing factors one at a time bounds the density difference by

$$
             \Delta^2\left(\tfrac{256}{3} T K^j+j K^{j-1}\right).
$$

Integrate over the simplex of volume $T^j/j!$, sum over $j$ and the two colors, and divide by two for total variation. The upper bound is $(259/3)\Delta^2 T e^{KT}$. This coarse estimate gives the stated order for each fixed $T$. The stationary rate of color switches is unchanged, and the total stationary jump rate exceeds it by $2\sum_{i=0}^3\pi_i a_i/\Delta^2$. This excess grows quadratically in $n$.

## 8. A finite realization without equilibrium

We now give a counterexample to removing self-adjointness. The key is to keep additional functions which mix locations of the same color. Each color projection retains or discards such a function as a whole. We arrange for their span to be invariant under time evolution and to have zero stationary average after normalization. These three properties prevent the extra functions from contributing to any word probability.

### Why a finite chain needs extra functions

For the rest of this argument let a finite chain with reciprocal edges match the law at **all** times. Delete any states of zero stationary mass. Let $W^+$ and $W^-$ be the spans of its conditional future and past words at arbitrary time gaps, as functions of the hidden present. The pairing between these spaces has rank 46. Both spans must in fact have dimension strictly greater than 46. The proof explains why we will work modulo a subspace of functions.

Map each future word vector of the chain to its counterpart in $V$. This is a surjection from $W^+$ to $V$. Any relation in $W^+$ pairs to zero with every past word. Hence its image is orthogonal to every reference word, so the map is well defined. If $\dim W^+=46$, the inverse $J_\star$ preserves the constant, color projections and time evolution by restriction and translation of words. For example, evolution by $s$ prepends a gap $s$ and sums over the new initial color. Since both spaces are finite dimensional, differentiation at zero also intertwines the generators. Inner products need not be preserved.

Write $L_\star, F_\star$ for the same-color and cross-color blocks of this chain's generator. The positive operations of Section 5.1 still give $J_{\star}o_v,J_{\star}h_v\ge0$ summing to one. These are eigenvectors of $L_\star$ with respective eigenvalues $-d_v,-1$. Reciprocity makes $L_\star$ block diagonal over the connected components within each color, with one irreducible block per component. On each component $e^{tL_\star}$ is entrywise strictly positive for $t>0$, by adding a sufficiently large multiple of the identity to $L_\star$ before expanding the exponential. Thus any nonzero nonnegative eigenvector there is strictly positive. Two strictly positive eigenvectors must have the same eigenvalue, as each bounds a positive multiple of the other and the bounds persist under iteration. Consequently each $J_{\star}o_v$ is the indicator of a union of components. All copies together fill the complement.

The two inequalities of Section 5.2 now apply with $J_\star$, since they use only order, boundedness and these main indicators. In particular each main mode is supported on its own set. The copy bound by a multiple of $J_{\star}h_v$ in Section 5.2 puts the waiting modes off all main sets. Restricting to a main location therefore commutes with $J_\star$. For adjacent centers $i,j$, the block of $F_\star$ with rows in the set for $i$ and columns in the set for $j$, divided by $a_i$, is a stochastic matrix. This follows by applying it to the indicator for $j$. The product for $0\to1\to2\to3\to0$ acts on the nonzero $J_\star(o_0 e^{\mathrm ix})$ by $e^{\mathrm i\alpha}$. A finite stochastic matrix cannot have this eigenvalue. From a point of maximum modulus, equality in the triangle inequality forces every positive step to rotate the value by $\alpha$ without changing its modulus. A repeated state would give a positive integer multiple of $\alpha$ equal to zero modulo a turn. This contradicts irrationality.

The reversed chain has reciprocal edges and the same observed law by symmetry of the reference, so the same argument applies to $W^-$. Since the pairing has rank 46, each space has a nonzero vector orthogonal to the entire other space. In particular a finite reciprocal realization cannot obtain all its conditional future predictions simply by evaluating the 46 reference functions on a finite set. This argument uses arbitrary time gaps in order to differentiate. The 91-time matching assumption alone gives the state bound in Section 4. [Appendix C](#appendix-c-what-one-way-edges-allow) shows why reciprocity is important here. A finite chain with a one-way edge can reproduce this entire law with $\dim W^+=46$.

### 8.1. Coordinates and parameters

Group the centers by color into $(L,H)=(0,2)$ and $(L,H)=(1,3)$. In a pair $L$ denotes the lower indexed center and $H$ the higher indexed center. Both waiting copies have the opposite color to their pair. Put $S=\operatorname{diag}(e^{\mathrm i\alpha},e^{2\mathrm i\alpha})$ for a move from the red pair, and use its inverse for a move from the blue pair. Thus the original transport to the other $L$ from $L$ is $S$, and the other three transports between the pairs are identities. Treat $\mathbb C^2$ as a real four-dimensional vector space. Use the constants

$$
    n=128,\quad r_1=17/25,\quad r_2=9/50,\quad
    m=1/2,\quad x_{\min}=1/4,\quad \tau=1/1024,\quad \beta=1/4 .
$$

Use the $n^2$ pairs $z=(z_1,z_2)$ of vertices of the two regular $n$-gons centered at zero with radii $r_1,r_2$. The coordinates vary independently. Set

$$
 \begin{gathered}
   D=\operatorname{diag}(-1,-4),\qquad T_S=(1-\tau)S+\tau I,\qquad
   V_S(x)=x T_S-S,\\
   \gamma=128\ \text{in the red pair},\qquad
   \gamma=512\ \text{in the blue pair},\qquad
   B_i=I+\frac{a_i}{\gamma-d_i}D .
 \end{gathered}
$$

Here $\gamma$ belongs to the pair containing $i$. Attach a two-valued flag $u$ at each center. In the finite construction $x=1+u$ denotes a weight, while $z$ carries the two angular coordinates. At $L$ use $x\in\{x_{\min},2\}$ and at $H$ use $u\in\{-1/2,3\}$. A mean for either two-point variable in the open interval between its values specifies a distribution positive at both values. The state space of each waiting copy has the same vertex pairs and two flag values as its host. Section 9.3 specifies the flag changes on the way into and out of a copy. Leaves and their copies are singletons. The state count is

$$
             4\cdot 2\cdot n^2\cdot 2+6=262150 .
$$

The following rule fixes the probabilities whenever we prescribe a mean $w$ with $|w_k|<r_k\cos(\pi/n)$. Take the vertices at angles $2\pi j/n$, $0\le j<n$. In component $k$, if $w_k=0$ use the uniform distribution. Otherwise choose consecutive vertices $v_0,v_1$ whose sector contains $w_k$ in counterclockwise order, and solve

$$
                    w_k=s_0 v_0+s_1 v_1,\qquad s_0,s_1\ge0.
$$

For example $s_1=\operatorname{Im}(\overline v_0 w_k)/\operatorname{Im}(\overline v_0 v_1)$ and $s_0=\operatorname{Im}(\overline w_k v_1)/\operatorname{Im}(\overline v_0 v_1)$. The projection on the outward unit normal to that side is $(s_0+s_1)r_k\cos(\pi/n)$, so $s_0+s_1<1$. Give the two vertices masses $s_0,s_1$ and distribute the remainder uniformly among all $n$ vertices, whose sum is zero. This yields the exact mean with full support. On a sector boundary the two choices coincide. Choose the components independently given the two-point variable. Section 10 checks all strict inequalities needed for this rule.

Define $J_0:V\to\mathbb R^{262150}$ by evaluating the constant at each appropriate location and replacing $\cos(kx_{\rm angle}),\sin(kx_{\rm angle})$ there by $\operatorname{Re}z_k,\operatorname{Im}z_k$. This linear map respects colors and sends 1 to 1. It is injective. On either regular polygon the constant and the two Cartesian coordinates are independent because three distinct vertices are noncollinear. Varying one component at a time gives independence of the five affine functions on the product. We will construct a real matrix $G$ with nonnegative off-diagonal entries and a subspace $\mathcal N$ such that

$$
          GJ_0 f-J_0Q f\in\mathcal N,\qquad G\mathcal N\subseteq\mathcal N .
                                                                    \tag{6}
$$

The rows of $G$ need not sum to zero yet.

### 8.2. Functions that will disappear

In each pair let $N$ be a real function and $M$ a vector of four real functions represented as two complex values. They vanish off the two main centers of this pair and have values

$$
 \begin{aligned}
   L:\ &N=a_L u,\qquad M=a_L V_S(x)z,\\
   H:\ &N=a_H u,\qquad M=a_H u z .
 \end{aligned}
$$

Use functions $N',M'$ supported on the waiting copies, with the same formulas at the copy of $L$ and the formulas multiplied by $\beta$ at the copy of $H$. Let $\mathcal N$ span these functions from both pairs. Each function is supported on a single color. They are independent modulo $J_0 V$. At $H$ take the difference between the two values of $u$. The resulting constant and four coordinate functions on the vertex pairs are linearly independent, so every coefficient of $N,M$ for this pair vanishes in any relation modulo $J_0V$. The same argument works on each waiting copy of $H$. There are $2\cdot2\cdot(1+4)=20$ independent real directions in $\mathcal N$. Thus color projections preserve the direct sum and its subspace $\mathcal N$.

## 9. The rows of the matrix

In describing a row we specify its total weight to a group and the probability distribution used within that group. A prime on a random variable denotes the destination value. For the other color pair use the subscript $+$.

### 9.1. Inside a center

Use $(\gamma-d_i)P_i-\gamma I$, where $P_i$ chooses $u'$ with mean zero. At $H$, independently of $u'$, take the mean of $z'$ to be $B_i z$. At $L$ impose

$$
           \mathbb E z'=B_i z,\qquad
           \mathbb E[x'z']=T_S^{-1} S B_i z.                       \tag{7}
$$

For clarity, whenever $x'\in\{x_{\min},2\}$ has mean $b$, and the required means of $z'$ and $x'z'$ are $v,w$, the conditional means at $2,x_{\min}$ respectively are

$$
                \frac{w-x_{\min} v}{b-x_{\min}},\qquad
                \frac{2v-w}{2-b}.                                \tag{8}
$$

Use $b=1$ in (7). The matrix $P_i$ annihilates $N,M$. For $M$ at $L$ this follows from $T_S\mathbb E[x'z']-S\mathbb E z'=0$. On $J_0V$ the same-center block gives the desired killing $-d_i$ and decay $a_i D$. At the leaves and waiting copies the same-color block is just the original negative exit rate on the diagonal.

### 9.2. To the opposite pair of centers

From $(i,x,z)$ give total weight $a_i x$ to $L_+$ and $a_i$ to $H_+$. Preserve $z$ except from $L$ to $L_+$. Write $c_+=a_{L_+}/a_{H_+}$.

* From $H$ choose $\mathbb E x'=1/(1-\tau)$ at $L_+$ and $\mathbb E u'=-c_+ x\tau/(1-\tau)$ at $H_+$.
* From $L$ choose $\mathbb E u'=c_+ x(1-m)$ at $H_+$. At $L_+$ take $\mathbb E x'=m$ and impose

  $$
        \mathbb E z'=T_S z,\qquad
        \mathbb E[x'z']=U_S z,\qquad
        U_S=T_{S^{-1}}^{-1}\big[mI+\tau(S^{-1}-I)\big].
                                                                    \tag{9}
  $$

  The conditional means use (8) with $b=m$.

All two-point means are strictly interior, since $c_+\le1/16$ and $x\le4$. To check that the opposite $N,M$ are annihilated, start with a row at $H$. For arrivals at $L_+$ the mean of $u'$ is $\tau/(1-\tau)$ and

$$
      \mathbb E V_{S^{-1}}(x')=\frac{\tau}{1-\tau}I .
$$

The contribution from $H_+$ cancels both terms after multiplication by the stated weights. In a row at $L$, the mean of $u'$ at $L_+$ is $m-1$, and

$$
          T_{S^{-1}}U_S-S^{-1}T_S=(m-1)I .
$$

Again the two contributions cancel. On $J_0V$ the prescribed weight and angle transport to $H_+$ agree with the reference exactly. To $L_+$ the excess in the action on the indicator is $a_i(x-1)=N$. The excess on the two harmonics is $a_L(x T_S-S)z$ at $L$ and $a_H u z$ at $H$, exactly $M$.

### 9.3. Leaves and waiting copies

In the rates to leaves, use the affine extensions

$$
   b_1(z)=1-\operatorname{Re}z_1,\qquad
   b_2(z)=3/2-2\operatorname{Re}z_1+\operatorname{Re}z_2/2,\qquad
   b_3(z)=6-b_1(z)-b_2(z).
$$

Use weights $a_0 b_j(z)/6$. The return from leaf $j$ has total weight $a_{3+j}$ and desired pair of moments

$$
  y_j=\int (e^{\mathrm ix},e^{2\mathrm ix})\,b_j(x)\rho(dx)/\bar b_j,\qquad
  y_1=(-1/2,0),\quad y_2=(-2/3,1/6),\quad y_3=(3/7,-1/14).
$$

Here $\rho(dx)$ is the uniform measure of Section 2. Choose $x'$ of mean 1 and use (7) with $B_i z$ replaced by $y_j$. This annihilates $N,M$ and gives the exact return action on $J_0 V$.

Use the original waiting weights $\lambda_i$ and 1 in the two directions. Keep $z$ fixed throughout. At $L$ also keep $u$ fixed. At $H$ in either direction keep it with probability $\beta$ and otherwise draw it afresh with mean zero. Since $\lambda_H\beta^2=\lambda_L$, for each of the functions $U=N$ or a component of $M$ and its copy $U'$ the full action is

$$
                    G U=-\gamma U+U',\qquad
                    G U'=\lambda_L U-U'.                         \tag{10}
$$

Keep the original moves between a leaf and its copy. This finishes (6). The restriction to $\mathcal N$ is invertible because $\gamma-\lambda_L>0$ in both pairs.

## 10. A strict feasibility certificate

We verify that the construction uses true probabilities even for the irrational rotations. Only the following cases require a polygon mean. Angle-preserving rows use the given vertex pair.

Let $c_n=1-5/n^2$. The bound $\cos u\ge1-u^2/2$ gives $\cos(\pi/n)>c_n$ since $\pi^2<10$. For instance, polynomial division and integration give $22/7-\pi=\int_0^1 x^4(1-x)^4/(1+x^2)\,dx>0$, and $(22/7)^2<10$. For the leaf rates we have

$$
    b_1(z)\ge 1-r_1,\qquad
    b_2(z)\ge 3/2-2r_1-r_2/2,\qquad
    b_3(z)\ge 7/2-3r_1-r_2/2 ,
$$

all strictly positive. Componentwise the largest $|(y_j)_k|/r_k$ is $50/51$. For the four center choices the eight absolute diagonal entries of $B_i$ are at most $185/186$ since the largest occurs at center 0 in the first harmonic. On either component $s$ of $S$, the denominator $|(1-\tau)s+\tau|$ is at least $1-2\tau>0$. Hence

$$
             |T_S^{-1}S-I|\le\frac{2\tau}{1-2\tau}.
$$

Formula (8) with $b=1$ therefore gives the upper bound

$$
           \max(50/51,185/186)
                \left(1+\frac43\frac{2\tau}{1-2\tau}\right)<c_n     \tag{11}
$$

for both normalized conditional means in (7) and for both means on return from a leaf. It also bounds the means inside $H$.

For (9), let $s$ denote either diagonal entry of $S$, put $q=1-\operatorname{Re}s$, $y=\operatorname{Im}s$ and $D_s=1+\tau(s-1)$. Then $1/2\le q\le2$. Indeed $2/5<\sqrt2-1<5/12$ by squaring, so the two fractions of a turn are between $2/5$ and $5/12$ and between $4/5$ and $5/6$, with signs irrelevant to the cosine. In this paragraph read $T_S,U_S$ as their respective entries in this component. The two conditional means at $x'=2$ and $x'=x_{\min}$ act by the respective multipliers

$$
            C_2=(U_S-x_{\min} T_S)/(m-x_{\min}),\qquad C_{\min}=(2T_S-U_S)/(2-m).
$$

Multiplication by $\bar s D_s$ gives, respectively,

$$
          1-(2+2\tau)\tau q-4\mathrm i\tau y,\qquad
          1-(2-8\tau/3)\tau q+(2/3)\mathrm i\tau y .
$$

Indeed $\bar s D_s U_S=m+\tau(\bar s-1)$ and $\bar s D_s T_S=|D_s|^2=1-2\tau(1-\tau)q$. Write either numerator as $1-A\tau q+\mathrm i C\tau y$. Using $y^2=q(2-q)$, its squared modulus equals

$$
    1-\tau q\left[2A-\tau\{A^2q+C^2(2-q)\}\right].
$$

For $(A,C)=(2+2\tau,-4)$ and $(2-8\tau/3,2/3)$ the bracket is at least $2A-2\tau\max(A^2,C^2)\ge4-32\tau$. Subtracting the squared numerator from $|D_s|^2$ therefore gives at least $(2-32\tau)\tau q$. Dividing the difference by $0<|D_s|^2\le1$ yields

$$
        |C_2|^2,\ |C_{\min}|^2\le 1-(2-32\tau)\tau q
                  \le 1-(1-16\tau)\tau < c_n^2 .                 \tag{12}
$$

All inequalities needed for strict feasibility thus follow from rational comparisons. Every conditional distribution specified by a mean can be taken positive on the whole corresponding polygon product. In particular the opposite $L$ centers have positive weights in both directions between all vertex pairs. All other square edges preserve the vertex pair in both directions and choose both variable values with positive probability. Inside each main center every point communicates with every other point, and every leaf communicates with every point in center 0. The copy edges have reciprocal supports. This verifies irreducibility and positivity of each reverse edge whenever the forward edge is used.

## 11. Normalizing the finite chain and comparing laws

Here $H$ denotes the normalizing function. The name of the high center is used only as an index in this section. The only discrepancy on the constant vector is $G1=\sum_{\rm pairs}N$. By (10)

$$
          H=1+\sum_{\rm pairs}\frac{N+N'}{\gamma-\lambda_L}
                      \quad\text{satisfies}\quad G H=0 .
$$

The function $H$ is strictly positive. In either pair the negative part of $N$ or $N'$ is at most $\max(3a_L/4,a_H/2)$, strictly less than $\gamma-\lambda_L$, and the supports in this sum are disjoint. Thus

$$
              \widehat Q=\operatorname{diag}(H)^{-1}
                              G\operatorname{diag}(H)
$$

has zero row sums, nonnegative off-diagonal entries, and the same reciprocal support. Let $\widehat\pi$ be its stationary row probability and $\ell=\widehat\pi\operatorname{diag}(H)^{-1}$. Then $\ell G=0$ and $\ell H=1$. Invertibility in (10) gives $\ell\mathcal N=0$, so $\ell1=1$. Equation (6) gives $\ell J_0 Q=0$. Since $Q$ has a one-dimensional kernel, $\ell J_0$ equals the reference stationary functional on $V$.

Here is the probability calculation explicitly. Define the linear map $\Pi:J_0 V\oplus\mathcal N\to V$ by $\Pi(J_0 f+n)=f$. Denote the chain's color projections by $\widehat E_c$. On this space

$$
 \begin{gathered}
       \Pi H=1,\qquad \Pi G=Q\Pi,\qquad \Pi \widehat E_c=E_c\Pi,\\
       \ell u=\langle 1,\Pi u\rangle_\pi .
 \end{gathered}
$$

The second relation is (6) and gives $\Pi e^{tG}=e^{tQ}\Pi$ by the power series. In a word probability, commute the diagonal similarity through the color projections. The result is

$$
 \begin{aligned}
   &\widehat\pi\,\widehat E_{c_0} e^{s_1\widehat Q}
                       \widehat E_{c_1}\cdots e^{s_n\widehat Q}\widehat E_{c_n}1\\
   &\quad=\ell\,\widehat E_{c_0} e^{s_1G}\widehat E_{c_1}\cdots
                     e^{s_nG}\widehat E_{c_n}H\\
   &\quad=\left\langle 1,E_{c_0}e^{s_1Q}E_{c_1}\cdots
                            e^{s_nQ}E_{c_n}1\right\rangle_\pi .
 \end{aligned}
$$

All arguments of $\Pi$ stay in its domain. Thus 66 dimensions suffice for this invariant space of functions, with 20 discarded by $\Pi$. After diagonal similarity this gives an upper bound on the dimension of the conditional future span. Its observable quotient has dimension exactly 46 by Section 4. The shared return multipliers that allow the extra functions to cancel are identified in [B.3](#b3-which-projections-are-positive).

This proves exact equality of the color probabilities for arbitrary times. Both color processes have right-continuous versions with locally finite switches, so this also gives equality of the usual color path laws.

**A cancellation one can see in a single interval.** Start at center 2 with the same vertex pair in two trials but with different flags. Write $y=e^{-64t}$. In the reference process the probability of no color switch up to time $t$ at this center is $y$. In the finite chain the two probabilities are

$$
      \frac{63y-4y^2}{59}\quad(u=-1/2),\qquad
      \frac{21y+8y^2}{29}\quad(u=3).
$$

The first exceeds $y$ and the second is below $y$ at every $t>0$. To compute them, let $G_{\rm same}=\sum_c\widehat E_c G\widehat E_c$. The no-switch probability column is $\operatorname{diag}(H)^{-1}e^{tG_{\rm same}}H$, by the killed matrix formula in Section 5.1 and diagonal similarity. On center 2 the normalizer is $1+8u/63$. By Section 9.1 the constant at this center has eigenvalue $-d_2=-64$ for $G_{\rm same}$, while the flag has eigenvalue $-\gamma=-128$. Thus the answer there is $(y+8u y^2/63)/(1+8u/63)$.

The color record does not specify this center. In the red pair the coefficient of $e^{-128t}$ in $e^{tG_{\rm same}}H$ on the main centers is the whole vector $N/(\gamma-\lambda_0)$, supported on 0 and 2. It disappears when paired with $\ell$, even with the red projection inserted. The extra terms from the waiting copies and the other pair disappear in the same manner. With further readings, the word calculation removes every contribution in $\mathcal N$. What disappears is a particular vector. The exponent alone cannot identify it, since $d_2+4a_2=128$ is also the visible second-harmonic decay including killing at center 2.

**A direct test of nonequilibrium.** Fix any vertex pair. Consider a cycle alternating between centers 2 and 1, using $(i,u)$ to name each main state at these vertices,

$$
 (2,-1/2)\longrightarrow (1,x_{\min}-1)\longrightarrow
 (2,3)\longrightarrow (1,1)\longrightarrow (2,-1/2).
$$

All its edges preserve the vertex pair. The diagonal change by $H$ cancels in either product around a cycle. In $G$ the rows from center 2 to 1 choose the new flag with a distribution independent of the old one. Their two total weights and both flag probabilities cancel between orientations. The two total weights in the other direction are both $a_1$. From center 1 with $x=1+u$ the probability of the high flag $u'=3$ at 2 is

$$
 p(x)=\frac{1/2+(a_0/a_2)x(1-m)}{7/2}
      =\frac{1/2+x/48}{7/2}.
$$

The ratio of forward to reverse products is

$$
 \frac{p(x_{\min})(1-p(2))}{p(2)(1-p(x_{\min}))}
     =\frac{6887}{7475}\ne 1 .
$$

Detailed balance would make these products equal by cancellation of stationary masses. This independently checks the obstruction from Section 7.

For each unordered edge let $f,g$ be its two positive stationary fluxes. We use natural logarithms and compare the stationary chain to its time reverse without relabeling states. The stationary entropy production rate in units with Boltzmann constant one is the sum of $(f-g)\log(f/g)$. The sum is finite. Every term is nonnegative, and the cycle forces at least one strictly positive term. This is a statistical rate for the hidden chain. Interpreting it as heat production would require extra physical assumptions. This calculation concerns the fixed chain. Appendix A treats a family with growing state count.

### Why the mean jump rate must grow

Sections 7 and 11 give two ways to relax the problem. Allow error in the law and a finite equilibrium chain can approximate it. Allow positive entropy production and a finite chain can match the law exactly. Are the fast jumps in Section 7 and Appendix A just features of those particular constructions?

**Proposition.** Fix $h>0$. For any sequence of finite stationary chains let $\delta_n$ be the total variation error in the joint law at $0,h,\ldots,90h$, $\sigma_n$ the entropy production rate and $A_n$ the stationary mean number of hidden jumps per unit time. If $\delta_n\to0$ and $\sigma_n\to0$, then $A_n\to\infty$ and $N_n\to\infty$, where $N_n$ counts states of positive stationary probability. Neither irreducibility nor a common size or exit-rate bound is assumed.

**Proof.** Suppose a subsequence satisfies either $A_n\le M$ throughout or $N_n\le M$ throughout. Remove states of zero stationary probability. Eventually $\sigma_n<\infty$, so the remaining edges have positive rates in both directions, since a one-way stationary flux gives infinite entropy production. On each edge replace the two stationary fluxes $f,g$ by their arithmetic mean, retaining the stationary weights. This is the reversible companion of [Aznagulov, Lemma D.0](https://arxiv.org/pdf/2609.14623v2#page=10), also used in [Chen, Section 1](https://github.com/Yuteng-Chen/openrsi-physics-solutions/blob/df20d0bc5238e96afb2a99517884f1068d9b7dab/PC-90064/proof.md#1-extrapolating-a-short-block). The exit rates are unchanged since total incoming and outgoing flux agree at each state.

We recall the comparison since the state-count assertion must allow arbitrarily fast jumps. Write $\mathbb P,\mathbb R$ for the original and companion stationary path laws up to time $T$. The holding factors in the likelihood ratio agree. Each jump contributes the ratio of its rates, and the expected traversal counts in the two directions of an edge are $Tf$ and $Tg$. Thus

$$
  D_{\rm KL}(\mathbb P\|\mathbb R)
     =T\sum_{\rm edges}\left(f\log\frac{2f}{f+g}
                         +g\log\frac{2g}{f+g}\right)
     \le T\sigma_n/4 .
$$

For the inequality set $z=|f-g|/(f+g)<1$. Subtract the summand from $(f-g)\log(f/g)/4$ and divide by $f+g$. The difference vanishes at zero and has derivative $\tfrac12(z/(1-z^2)-\operatorname{arctanh}z)\ge0$, by integrating $1/(1-z^2)$ from zero. For an event with respective probabilities $p,q$, Jensen's inequality on the event and its complement gives the lower bound $p\log(p/q)+(1-p)\log((1-p)/(1-q))$ on the divergence. As a function of $p$ this is minimized at $q$ and has second derivative at least 4, so the bound is at least $2(p-q)^2$ with boundary cases by continuity. Taking $T=90h$, the companion's block error is at most $\delta_n+\sqrt{90h\sigma_n/8}$. It tends to zero. The size and activity remain unchanged.

Choose a basis of 46 word vectors as in Section 4 with at most 44 steps, including the two single-letter words. Write $J_n$ for the linear map sending those basis words to the corresponding conditional predictions of the new chains, and $K_n$ for their time-$h$ operators. Then $J_n1=1$ and $J_n$ intertwines color projections exactly. The three Gram comparisons in (1) converge entrywise on this fixed basis, so

$$
 J_n^\ast J_n\longrightarrow I,\qquad
                \|K_nJ_n-J_nB\|\longrightarrow0
$$

in the respective Hilbert space norms, by expanding the squared error as in Section 4. For every fixed $s>0$ the time-$s$ operators are $K_n^{s/h}$ by self-adjointness. For each eigenvalue $\lambda>0$ of $B$, the ratio $|x^{s/h}-\lambda^{s/h}|/|x-\lambda|$ is bounded on $[0,1]$ after filling in its value at $\lambda$. Applying this estimate in an eigenbasis of $K_n$ to each column $J_n f$ for $Bf=\lambda f$ gives

$$
                      \|K_n^{s/h}J_n-J_n e^{sQ}\|\longrightarrow0 .
$$

Map each hidden state to the list of its 46 basis predictions in the cube $[0,1]^{46}$. The stationary laws of these points have a weakly convergent subsequence by compactness of the space of probability measures on the cube. Denote its limit by $\nu$. For $f\in V$ define $Jf$ on the cube by the linear combination of the coordinates with the basis coefficients of $f$. The Gram limit makes $J$ an isometry into $L^2(\nu)$. The two single-letter coordinates are indicators summing to 1, and multiplication by them realizes the color projections, since all these identities on the cube are closed conditions holding before the limit.

For each fixed $s>0$, take a further weak limit $\Gamma_s$ of the joint laws of the prediction points at times 0 and $s$. Both marginals are $\nu$ and

$$
 \int g(x)Jf(y)\,\Gamma_s(dx,dy)
     =\int g(x)J(e^{sQ}f)(x)\,\nu(dx).
$$

The equality follows first for continuous $g$ by the operator estimate, then for bounded Borel $g$ by uniqueness of measures. The joint laws may be chosen separately for each $s$. No semigroup on the limiting cube is required.

In particular $Jf\ge0$ implies $J(e^{sQ}f)\ge0$. The order and isometry arguments of Section 5 now apply, yielding a center set $O$ of mass $p>0$ and a unit coordinate $Z$ there, with $J(o_i e^{\mathrm i x})=Z$ and $J(o_i e^{2\mathrm i x})=Z^2$ on $O$. For $k=0,1,2$ let $f_k=o_i e^{\mathrm i kx}$ on the reference center. Then

$$
 I_k(s)=\int_{O\times O}(\overline{Z(x)}Z(y))^k\,d\Gamma_s
   =\langle f_k,e^{sQ}f_k\rangle_\pi
   =p\big(1-(d_i+a_i k^2)s\big)+O(s^2).
$$

Here we require just the two endpoints to lie in $O$. If $D_r(s)$ is the integral of $|Z(y)-Z(x)|^r$ over $O\times O$, then

$$
  D_2=2 I_0-2\operatorname{Re}I_1=2pa_i s+O(s^2),\qquad
  D_4=6 I_0-8\operatorname{Re}I_1+2\operatorname{Re}I_2=O(s^2).
$$

This rules out either kind of bounded subsequence.

- If $A_n\le M$, a change of prediction point requires a jump, with probability bounded by the expected jump count $Ms$. Thus $\Gamma_s\{x\ne y\}\le Ms$, by passing to the limit using $\min(1,k|x-y|)$ and then letting $k$ increase. The displacement vanishes when $x=y$, so Cauchy–Schwarz gives $D_2^2\le Ms D_4$, impossible as $s\downarrow0$.
- If $N_n\le M$, then $\nu$ is supported on at most $M$ points. Indeed, take convergent subsequences of their weights and positions in the cube, padding by zero weights. The positive leading coefficient of $D_2$ requires at least two distinct angle values on $O$. Their minimum nonzero chord distance $b$ gives $D_4\ge b^2 D_2$, again impossible as $s\downarrow0$.

Thus both state count and activity diverge. The activity conclusion counts all jumps of the hidden chain. Section 7 keeps the rate of observed switches constant throughout.

### If the location is also reported

The finite example matches the two colors. Consider reporting the 14 locations of Section 2 separately, with no angle reported. **No finite stationary chain can reproduce this finer observation law at all times**, even with one-way edges. This distinction also explains why $\mathcal N$ is supported on pairs of places. Cutting $N$ down to its low center, for example, gives a nonzero function vanishing on the high center. It cannot belong to $\mathcal N$ by the high-center independence in Section 8.2.

For the proof denote the 14 location projections by $\mathcal D_v$, including the primed indices. They all preserve $V$, and words in them span $V$ since summing them by color recovers the original words. The surjection of Section 8 therefore works for these words too. It intertwines each location projection, each color projection and the generator, hence also $F$. Here $F$ still uses the two color classes. Consider the product acting on functions

$$
        \frac{\mathcal D_0 F\mathcal D_1 F\mathcal D_2 F\mathcal D_3 F\mathcal D_0}
             {a_0a_1a_2a_3}.
$$

In the reference this rotates by $\alpha$ on the main circle at 0 and vanishes elsewhere. In the candidate the corresponding product has nonnegative entries and must have eigenvalue $e^{\mathrm i\alpha}$ by the quotient argument of [B.1](#b1-what-transfers-to-the-reference). Its powers are bounded because their stationary totals are all $\pi_0$ for positive exponents. These facts alone contradict the finite matrix argument of [B.3](#b3-which-projections-are-positive). Reciprocity was needed there to infer positive projections from the two colors. Here those projections are part of the observation.

### If reversal may change the hidden state

Suppose one replaces self-adjointness by $P_t^{\ast}=\mathcal R P_t\mathcal R$ for a stationary-measure-preserving involution $\mathcal R$ that leaves colors unchanged. There is a finite counterexample to forced diffusion under this different hypothesis.

Take two copies of the chain of Section 11 with the same color map. Use $\widehat Q$ on the positive copy and its stationary time reverse $\widehat Q^\dagger=\operatorname{diag}(\widehat\pi)^{-1}\widehat Q^\top\operatorname{diag}(\widehat\pi)$ on the negative copy. Give either copy of $x$ the weight $\widehat\pi_x/2$. Then add one link. The waiting room $z=6'$ of leaf 6 is a single state of the chain. Join its two copies by transitions at rate one in each direction. The resulting chain has $2\cdot262150=524300$ states and is irreducible. The stated weights remain stationary because the link carries equal flows.

Let $\mathcal R$ act on functions by exchanging the copies. The adjoint swaps the two generator blocks and fixes the link, so $P_t^{\ast}=\mathcal R P_t\mathcal R$.

*The color law.* It is enough that every word has the same conditional probability from $z$ in either copy, before the link is added. Let $f_w\in V$ be the prediction of a word in the reference. In the positive copy, the calculation of Section 11 expresses the prediction as $H^{-1}u$ with $u\in J_0V\oplus\mathcal N$ and $\Pi u=f_w$. All functions in $\mathcal N$ vanish at $z$ and $H(z)=1$, so its value there is $f_w(6')$. In the negative copy, the prediction at $z$ is the probability of seeing the reversed word in the positive copy and then being at $z$, divided by $\widehat\pi_z$. The indicator of $z$ is $J_0h_6$, where $h_6$ is the indicator of $6'$. The formula for $\ell$ in Section 11 gives

$$
 \langle f_w,h_6\rangle_\pi=\pi_{6'}f_w(6'),
$$

and the empty word gives $\widehat\pi_z=\pi_{6'}$. The value is again $f_w(6')$.

Now consider the pairs of predictions of one word in the two unlinked copies, for arbitrary gaps. Their span contains the constant and is preserved by the color projections and the unlinked generator. The link acts as zero on it. The linked chain therefore gives every word the mean of its probabilities in the two copies. These are equal because the color law is invariant under time reversal.

Thus an irreducible finite chain with all edges reciprocal and this weaker symmetry has exactly the law $Y$ at all times. Its state space is finite, so it cannot supply a uniformly distributed angle. It violates ordinary detailed balance on each copy.

The relation $\widehat\pi_x\widehat Q_{xy}=\widehat\pi_y\widehat Q^\dagger_{yx}$ is precisely the within-copy skew detailed balance relation of [Turitsyn, Chertkov and Vucelja, before (2)](https://arxiv.org/pdf/0809.0916#page=2), in row convention, or [Monthus, equation (79)](https://arxiv.org/pdf/2106.09429#page=11) for rates. Each block already preserves its own stationary measure, so the rate of the link is free. The entropy production in Section 11 uses ordinary reversal throughout.

## 12. Scope relative to earlier results

### 12.1. Which parts of the finite window are standard?

[Petkov, *Complete positivity and equilibrium realizations of reversible observations*, Appendices A.1–A.3](https://hexagonmath.org/pdf/2611.00658v1#page=12) gives the reflected inner product, interpolation from any positive spacing and the same-color product limit. In his notation take $A=Q$, $v=1$ with the stationary inner product, and $\Delta=h$. Equations (29) and (30) give the word formula in Section 2 and the interpolation in Section 4. Taking his $A_a$ to be the restriction of $E_c Q E_c$ to the color space gives the corresponding block of $L$ and the product limit in Section 5.1. His [equation (59)](https://hexagonmath.org/pdf/2611.00658v1#page=17) uses the word isometry and intertwining when the law already agrees, without assuming that the isometry preserves products. His [Theorem 3.3 and Corollary 3.4](https://hexagonmath.org/pdf/2611.00658v1#page=4) concern a law with no ordinary symmetric Markov extension on the same clock. Here Section 2 supplies such an extension, so a test excluding every symmetric extension cannot apply.

The closest length bound is [Yuteng Chen, *A fixed-window criterion for dissipation and exact reversible reconstruction from word ranks*, Theorem 1 and Section 1](https://github.com/Yuteng-Chen/openrsi-physics-solutions/blob/df20d0bc5238e96afb2a99517884f1068d9b7dab/PC-90064/proof.md#1-extrapolating-a-short-block). He uses exactly the reflected matrix with a shared present, allowing the empty word, which adds no rank. His formula gives

$$
 k=r-d_{\rm act}+1=46-2+1=45\ \text{letters},\qquad 2k+1=91\ \text{times}.
$$

His short-block estimate for finite equilibrium candidates of unrestricted size bounds the norm of a one-letter prediction residual by a constant times the square root of the block error. At zero error the residual vanishes, giving exact extrapolation on the grid. Formula (1) uses the same squared-norm mechanism for equilibrium candidates on arbitrary standard Borel spaces. It is followed here by the positive-root argument and the identification of hidden motion. For the [fixed-spacing problem PC-90064](https://github.com/OpenRSI-Foundation/physics-commons/issues/1009), Sections 8–11 supply exact realizability by a finite irreducible chain with reciprocal edges. Section 7 gives $\delta_\ast=0$ in Chen's notation and $E_{\rm fin}=0$ in the problem's notation. Indeed at every fixed block length and every positive error tolerance a finite chain with zero entropy production qualifies. No finite equilibrium chain achieves zero error on the 91-time block. The different assertion $E_{\rm exact}=0$ requires control of **exact** finite realizations. Appendix A supplies such a sequence. Multiplication of $\sigma_n$ by the fixed sampling interval $h$ preserves convergence to zero. Thus both quantities are zero even though no admissible exact chain attains zero. PC-90064 asks whether $E_{\rm exact}>0$ always implies $E_{\rm fin}>0$. The premise fails here, so the example does not decide that implication.

For a fixed state-count ceiling the problem statement already gives a relevant [baseline under “What has been tried”](https://github.com/OpenRSI-Foundation/physics-commons/issues/1009). Equilibrium approximations of all finite blocks with one common ceiling would imply an exact finite equilibrium model on the grid. In the irreducible setting of that problem, apply the arithmetic companion on the same states and Chen's extrapolation to each fixed length. Vanishing entropy production and vanishing error on the 91 readings would give precisely these approximations, contradicting Section 7. Thus the state-count conclusion of Section 11 is consistent with, and in that setting follows from, the stated baseline. Section 11 gives a direct argument using the distances between angle values, and separately rules out bounded activity when the state counts are unrestricted.

Chen’s Theorems 2–3 about **finite equilibrium reconstruction** have additional rank hypotheses. In our example the two color subspaces both have dimension 23, since each main basis element occurs with a copy of the other color. These are the conditional word ranks by Section 4. Both incoming ranks are also 23. Indeed $h^{-1}\log B=Q$, and in the block $E_c Q(I-E_c)$ order the target rows as mains followed by copies. Order the opposite-color columns as the corresponding copies followed by mains. The matrix between these spaces is block triangular with diagonal blocks $\operatorname{diag}(\lambda_v)$, repeated by mode, and $I$. Thus neither label has conditional rank at most two or incoming rank at most one.

[Kuang, *A generator factorization that permits equilibrium reconstruction beyond the prediction rank*, v1](https://github.com/fykuang02/PC-90064/blob/v1/README.md#factorization-and-exact-minimum) allows higher ranks. His sufficient condition asks, in particular, that each off-diagonal label block be a finite sum of operators $u\langle v,\cdot\rangle_\pi$ with factors in the corresponding prediction cones. For this law every vector in either cone is a nonnegative function in the reference representation. Indeed their generators are probabilities with arbitrary nonnegative time gaps since $B^s=e^{shQ}$, and the nonnegative cone is closed.

It is useful to check first the weaker [finite dictionary lemma in Kuang](https://github.com/fykuang02/PC-90064/blob/v1/README.md#input-the-intrinsic-symmetric-representation). This concerns inner products of prediction vectors within each label. For this calculation alone, take the five-point grids of Section 7. On each circle of the given color evaluate a prediction at the five angles and multiply each value by $\sqrt{p/5}$, where $p$ is the mass of that circle. Use a single coordinate weighted by the square root of the mass at each singleton. Each prediction is nonnegative at every such point since its restriction to each circle is continuous and nonnegative almost everywhere. The product of two predictions has degree at most four, so the inner products are exact by the grid averaging formula. There are four circles and three singletons per color. The $4\cdot5+3=23$ nonnegative coordinates suffice for all the vectors in that cone, and a spanning list requires at least 23 by rank.

This static calculation does not turn the grid into an exact chain. Undo the positive coordinate weights and consider the block of $Q$ from center 0 to center 1. Its rows must sum to $a_0$, by the indicator of center 1. At angle zero, applying the block to the fundamental mode at 1 gives $a_0 e^{\mathrm i\alpha}$. If the entries were nonnegative, $e^{\mathrm i\alpha}$ would be a convex combination of fifth roots of unity. Modulus one forces every positively weighted term to equal that number, which is impossible. This explains the interpolation step in Section 7.

Kuang's stronger generator factorization fails independently of these grid coordinates. Take rows on a waiting circle $i'$ and columns on its main circle $i$. These are different colors, so no diagonal shift enters. This part of $Q$ carries an angle back unchanged at rate one. Restricting such a decomposition would give a nonnegative density

$$
             k(x,y)=\pi_i\sum_j u_j(i',x)v_j(i,y)
$$

relative to $\rho(dy)$. Applying the block to the constant and the fundamental mode on $i$ gives $\int k(x,y)\rho(dy)=1$ and $\int k(x,y)e^{\mathrm i y}\rho(dy)=e^{\mathrm i x}$ for almost every $x$. Thus $\int k(x,y)|e^{\mathrm i y}-e^{\mathrm i x}|^2\rho(dy)=0$. A probability with a density cannot be concentrated on the one angle $x$. This checks the factorization hypothesis itself, beyond the failure of the low-rank sufficient tests.

[Schönhuth, *Generic identification of binary-valued hidden Markov processes*, equations (6.11)–(6.12)](https://arxiv.org/pdf/1101.3712#page=17) gives length $2r-1$ within a class of rank at most $r$. He uses the concatenation matrix $[p(vw)]$ of (6.10), with adjacent positions for the two words. For our grid law this matrix also has rank 46, as shown in Section 12.3. The number $2\cdot46-1=91$ follows for comparisons **within** that rank bound. The same number follows immediately from [Kiefer, Murawski, Ouaknine, Wachter and Worrell, Proposition 3.1](https://lmcs.episciences.org/908/pdf#page=5), attributed there to Tzeng. Take the real field and form the direct sum of the two sampled word representations with a minus sign on the second initial row. Their dimension parameter for this difference is at most $46+46=92$. If the probabilities differ, some string of length at most $92-1$ distinguishes them. Marginalizing the 91-time distribution includes those shorter strings.

These two comparisons assume a bound on the competing representation and concern sampled words. In Section 4 the identity $J^\ast K^2J=(J^\ast KJ)^2$ instead uses equilibrium to exclude motion of the prediction vectors out of their span. The candidate may have unrestricted dimension. Recovering motion between samples requires a further step.

[Jia, Theorem 1](https://arxiv.org/pdf/1605.03502#page=5) gives uniqueness of a reversible embedding of a finite irreducible transition matrix $P$. For a fully observed finite chain one takes $P=e^{h\mathcal G}$ with embedding $h\mathcal G$. The operator $B$ here acts on the linear word space, which need not be a space of functions on 46 hidden states. Section 4 takes positive square roots on a possibly infinite candidate Hilbert space to recover the action on the word vectors.

### 12.2. Why a circle, and why diffusion?

The [equilibrium existence criterion in Terra Incognita](https://github.com/rykwfcyd-spec/terra-incognita-open/blob/12a131fc15797eedf7654f283635120f616718d6/studies/equilibrium-test/proofs/tension.md#L3-L39) takes a symmetric generator, a unit stationary vector and label projections. In orthonormal coordinates ours are $Q,1,E_c$ on $V$. Section 2 supplies an equilibrium realization directly. The question here concerns what each of those realizations must contain.

In a different setting, the [near-equilibrium cost calculation](https://github.com/rykwfcyd-spec/terra-incognita-open/blob/12a131fc15797eedf7654f283635120f616718d6/studies/near-equilibrium-savings/proofs/dynamics.md#L1-L29) gives convergence of a scaled exit-rate process to a Jacobi diffusion when the drive tends to zero and the cost gap is of smaller order than its fourth power. Here the law is fixed. No limit of machines and no cost optimality assumption enter the conditional Brownian motion statement.

[Terra Incognita, *Hidden dissipation*, Section 4](https://github.com/rykwfcyd-spec/terra-incognita-open/blob/12a131fc15797eedf7654f283635120f616718d6/studies/hidden-dissipation/proofs/vanishing-dissipation.md#L123-L154) uses the same waiting-copy selector. Substituting $d_v=4^{v+1}$ gives exactly $(d_v/2)e^{-td_v}$ on the constant of each copy. With diffusion the nonconstant copy modes acquire an additional factor $e^{-ta_vk^2}$ in this operation. This is why the argument in Section 5.2 separately proves where each mode is supported.

#### Constructing a point on a circle

There is a close precedent for the radius argument in Section 5.3. [Petkov, (60)–(61)](https://hexagonmath.org/pdf/2611.00658v1#page=17) and the [proof of his Corollary D.3](https://hexagonmath.org/pdf/2611.00658v1#page=19) use nonnegative rates to several observable probe labels. These force a planar prediction vector $\xi$ into a polygon inscribed in the unit circle. Its conditional second moment is $17/35+18/35=1$, so it is concentrated on the vertices. In our notation the corresponding point is $\xi=(\operatorname{Re}Z,\operatorname{Im}Z)$ and the first family of probes is

$$
                    1-(\cos\phi,-\sin\phi)\cdot \xi\ge0 .
$$

The probes here come from one leaf and repeated hidden transports. The allowed set is the whole disk, so the same second-moment argument puts $\xi$ on the circle but leaves a continuum of possible angles. The other leaf constrains a second vector. At the direction of equality in the first probe it forces $\operatorname{Re}(\overline Z^2W)\ge1$. The norm identity for $W$ then yields the multiplication relation.

One must distinguish the Gram matrix in Section 4 from a **pointwise** trigonometric moment matrix. In [the classical Vandermonde decomposition as stated by Yang and Xie, Theorem 1, (5)](https://arxiv.org/pdf/1605.02431v3#page=4), take $N=3$ and first column $(1,Z,W)^\top$. The criterion for $Z,W$ to be the first two moments of a probability on the unit circle is

$$
        T=\begin{pmatrix}
              1 & \overline Z & \overline W\\
              Z & 1 & \overline Z\\
              W & Z & 1
           \end{pmatrix}\succeq0 .
$$

Indeed the atoms give columns $(1,z,z^2)^\top$ and the weights sum to 1. At $|Z|=1$ the identity $\det T=(1-|Z|^2)^2-|W-Z^2|^2$ would then immediately give $W=Z^2$. But the rotated leaf inequalities on their own allow the point $Z=0,W=2$. The three rates up to scale are then $1$, $3/2+\cos(2\phi)$ and $7/2-\cos(2\phi)$, all positive, while $\det T=-3$. This point illustrates the gap between the tests at one state. Section 5.3 uses the conditional second moments furnished by the isometry before concluding that each point comes from an angle almost surely.

The [eight-layer rotation example](https://github.com/rykwfcyd-spec/terra-incognita-open/blob/12a131fc15797eedf7654f283635120f616718d6/studies/rotation-states/proofs/rotation-dissipation.md#L1-L32) uses positivity under irrational rotations to exclude countable equilibrium realizations. Its uncountable equilibrium model uses jumps. Here the two different inequalities from the leaves force the pointwise relation $W=Z^2$. Only then can the two decay rates be used as moments of one displacement. The jump perturbation in Section 7 preserves the rank and the rotation, and isolates the role of the ratio 4.

#### Determining the transition law

The moment estimate in Section 6.2 is the finite-time inequality used in [Pawula's truncation lemma, Section III, (5)–(6)](https://www.zib.de/userpage/donati/stochastics2023/03/references/Pawula1967.pdf#page=2). For an explicit form see also [Oppenheim, Sparaciari, Šoda and Weller-Davies, Appendix B, (B1)](https://arxiv.org/pdf/2203.01332v1#page=11). Take the distribution of $D=|U-1|$ conditional on the starting hidden state and survival, with test functions $f(D)=D$ and $g(D)=D^2$. This gives $(\mathbb E_x D^3)^2\le\mathbb E_x D^2\,\mathbb E_x D^4$. Pawula considers infinitesimal moments of a real displacement and the truncation of a Kramers–Moyal expansion. Here the two leaf tests give a single circular displacement, (4) bounds its chord moments uniformly, and iteration of the hidden transition operators identifies the law without a density or an assumed expansion for the projected motion.

The last step in Section 6.2 has the form of [Dynkin's criterion as stated by Pitman and Tang immediately after Theorem 3.11](https://arxiv.org/pdf/1610.01524v2#page=20). In their notation use $P_t=S_t$ on $O_i$, $\Phi f=f\circ Z_i$ and $Q_t=p_t$ for the heat kernel. The intertwining $P_t\Phi=\Phi Q_t$ makes the projection Markov. Their pointwise criterion applies to every initial distribution. Here we derive the identity for each fixed time up to stationary null sets, and use it only in that sense. The work preceding it is to find $Z_i$, prove the square relation and derive the identity for every Fourier mode.

A related identification problem starts with a stationary **scalar diffusion on an interval**. [Hansen, Scheinkman and Touzi, Section 5, assumptions 5–7 and equation (5.2)](https://larspeterhansen.org/wp-content/uploads/2016/10/Spectral-Methods-for-Identifying-Scalar-Diffusions.pdf#page=17) recover its diffusion coefficient using the stationary density and a suitable increasing eigenfunction with its eigenvalue. Neither $\cos x$ nor $\sin x$ is strictly increasing over a full turn. More fundamentally, our data are colors and we do not assume a scalar diffusion model for the hidden coordinate. Section 5 constructs the coordinate before Section 6 identifies its dynamics.

#### Comparison via continuous martingales

There is a second way to see the role of the two harmonics using [Lévy's characterization as given by Pitman and Yor, Section 5.1](https://arxiv.org/pdf/1802.09679#page=22). For a continuous unit-circle coordinate, the conditional first harmonic from Section 6.2 already suffices. To check the hypotheses without assuming continuity, work on $[0,T]$ conditional on starting in $O_i$ and surviving to $T$. Section 6.1 and (4) alone give the fourth-moment bound over each subinterval, so the dyadic proof in Section 6.3 gives a continuous modification before using (5).

Write $Z_t$ for this version of the angle as a real unit vector, and use its history together with $X_0$ as the filtration $\mathcal F_t$. With $a=a_i$, the first harmonic and Section 6.1 give $\mathbb E[Z_t\mid\mathcal F_s]=e^{-a(t-s)}Z_s$ for $s\le t$. It suffices to test against finitely many past coordinates and the initial state, so the modification preserves this identity. The usual augmentation preserves the identity by boundedness and continuity. Integrating in time shows that $M_t=Z_t-Z_0+a\int_0^t Z_s\,ds$ is a continuous martingale. Apply [the vector Itô formula following (53) in Pitman and Yor](https://arxiv.org/pdf/1802.09679#page=27) to the squared norm. With $[M]$ the matrix of quadratic covariations,

$$
          0=2\int_0^t Z_s\cdot dM_s-2at+\operatorname{tr}[M]_t .
$$

The stochastic integral is a continuous local martingale of finite variation, so it vanishes. Let $J_\perp(y_1,y_2)=(-y_2,y_1)$. Resolving $dM$ in the orthonormal frame $Z,J_\perp Z$ leaves only the tangent component. The sum of the two component brackets equals $\operatorname{tr}[M]$, so the tangent projection gives

$$
 B_t=(2a)^{-1/2}\int_0^t J_\perp Z_s\cdot dM_s,\qquad
 [B]_t=\operatorname{tr}[M]_t/(2a)=t .
$$

Thus $B_t$ and $B_t^2-t$ are martingales on the finite interval. Lévy's criterion gives Brownian motion relative to this filtration, with increments independent of the initial hidden state. Reconstructing $dM=\sqrt{2a} J_\perp Z\,dB$ gives, in complex notation, $dZ=-aZ\,dt+\mathrm i\sqrt{2a}Z\,dB$, so $Z_t=Z_0 e^{\mathrm i\sqrt{2a} B_t}$ by Itô's formula. The additional harmonic supplies the continuity estimate here. Section 6 proves the same conclusion by elementary moment estimates without stochastic calculus.

#### Infinitesimal tests for jumps

For a circle process **already assumed to be a Lévy process** the zero fourth-moment coefficient has a familiar interpretation. Take the initial value to be the identity and assume stationary independent increments and stochastic continuity. In [Hunt's formula, as stated by Applebaum, Theorem 0.2](https://eprints.whiterose.ac.uk/id/eprint/9794/1/Applebaum_Levy_Processes.pdf#page=10), apply the generator at the identity to $f(e^{\mathrm i x})=|e^{\mathrm i x}-1|^4$. Both derivatives of orders one and two vanish there. The remaining term is the integral of $f$ against the Lévy measure, forcing that measure to vanish if the integral is zero. Section 6 starts without a Markov or increment assumption on the projected coordinate. It derives the transition law conditional on the full hidden state.

For the energy comparison, [Chen, Fukushima and Ying, Theorem A.1(i), equation (A.2)](https://arxiv.org/pdf/math/0606784#page=49) give a Beurling–Deny decomposition for an irreducible quasi-regular Dirichlet form on a Hausdorff space with an associated symmetric Borel right process. Setting the strongly local and killing terms to zero and their jumping measure to $\nu/2$ gives the integral used in Section 7. Section 7 uses Kuwae’s version of the decomposition for the regular case, including reducible forms. The conditional-law proof in Section 6 requires no Dirichlet form regularity.

### 12.3. What the finite realization adds

#### Repeated colors and successive switches

The irrational-eigenvalue obstruction in Section 8 has a discrete-time precedent in the processes of Fox and Rubin and of Dharmadhikari and Nadkarni. In [Fanizza, Lumbreras and Winter, (9) and the discussion after Theorem 5](https://arxiv.org/pdf/2209.11225v2#page=5), put $\lambda=1/2$ and use $\alpha$ from Section 2. After observing $a$, the hidden state is zero. If the next state is positive, it counts down to zero deterministically. For $\ell\ge1$ the conditional probability of seeing $b^\ell a$ next is therefore

$$
             2^{-\ell}\sin^2(\ell\alpha/2)
              =\tfrac12(1/2)^\ell
                 -\tfrac14(e^{\mathrm i\alpha}/2)^\ell
                 -\tfrac14(e^{-\mathrm i\alpha}/2)^\ell .
$$

Thus repeating a single symbol already exposes a conjugate pair at the same modulus as the real exponential. Fanizza and coauthors explain why the irrational peripheral phases rule out every finite classical realization.

In our grid law the operator for repeating a single color is $E_c B$. It is similar to $B^{1/2}E_c B^{1/2}$, since $B=e^{hQ}$ is positive definite. All eigenvalues are real and nonnegative. Consequently the same repeated-symbol test cannot yield that pair. In Section 8 the rotation comes from a product with four selected internal locations. Constructing their indicators in a finite reciprocal chain uses the hypothesis that its conditional future span has dimension 46. Extra directions in this span allow the finite model to escape the obstruction.

A continuous-time version of the obstruction appears in [Oscar Peralta, *Rational arrival processes with strictly positive densities need not be Markovian*, (1)](https://arxiv.org/pdf/2603.28047v1#page=1) and [Proposition 8 and Theorem 9](https://arxiv.org/pdf/2603.28047v1#page=8). He takes all the interarrival times to zero in the joint density. In his example the generating function of these boundary values has a pole at an irrational rotation on the unit circle, precluding any finite Markovian arrival process.

Apply the same test to the changes of color here. Start at stationarity and let $t_1$ be the time to the next switch, then $t_2,\ldots,t_k$ the successive gaps. In his (1) take $G_0=L$, $G_1=F$ and $\nu=\langle1,\cdot\rangle_\pi$ in a basis with terminal vector 1. The joint density is

$$
             \langle1,e^{t_1L}F\cdots e^{t_kL}F1\rangle_\pi .
$$

Indeed $e^{tL}$ imposes no switch over the gap and $F$ gives the density of the next switch in Section 2. The boundary sequence is $\langle1,F^k1\rangle_\pi$. Since $F$ is self-adjoint, its generating function has only real poles, by expanding in an eigenbasis. The irrational angle appears in a product with **selected locations**, as in Section 8 and Appendix B. It is absent from the peripheral spectrum of the single switch operator. Section 11 gives a finite Markovian arrival representation directly by splitting $\widehat Q$ into its same-color and cross-color blocks.

[Thon and Jaeger, Proposition 21](https://www.jmlr.org/papers/volume16/thon15a/thon15a.pdf#page=13) give the rank bound for a sampled hidden Markov model. Their subsequent example is [Jaeger's probability clock](https://publica-rest.fraunhofer.de/server/api/core/bitstreams/c5799916-b434-4186-94ab-717cb74db946/content#page=20). Use the starting vector $(9/10,0,1/10)$ from his [addendum](https://www.ai.rug.nl/minds/uploads/addendumProbClock.pdf#page=1) and the angle $\alpha$ from Section 2. The addendum gives valid probabilities for this vector, and $\alpha/\pi=2(\sqrt2-1)$ is irrational, so the clock has finite linear rank and admits no finite hidden Markov model. In our construction the finite model can use more prediction directions than the rank of the record.

#### The cone for sampled words

The [Heller criterion in Boyle and Petersen, Theorem 4.38](https://petersen.web.unc.edu/wp-content/uploads/sites/17054/2018/04/06Jan2010.pdf#page=38) characterizes finite Markov representations in discrete time by an invariant polyhedral cone. The [two corollaries of Fliess, Theorem 5.4](https://www.numdam.org/item/AIHPB_1975__11_1_1_0.pdf#page=20), give the corresponding nonnegative matrix and Hankel column formulations.

To apply these criteria, fix $h>0$, put $T_c=E_c B$ and for a string $w$ let $T_w$ be the product in reading order, with $T_\varnothing=I$. The terminal vector is $1$ and the initial functional is $l(f)=\langle1,f\rangle_\pi$. Then $p(w)=l(T_w1)$ is the grid probability of $w$. A nonnegative matrix representation in the first corollary of Fliess is given explicitly by the initial row $\widehat\pi$, symbol matrices $\widehat E_c e^{h\widehat Q}$ and terminal column $1$ of Section 11.

For the second corollary work in the smaller space $V$. The vectors $T_w1$ are the word vectors of Section 4 since $B1=1$, so they span $V$. Transposing each nonempty product against $1$ in the stationary inner product gives $B$ times a reversed word vector. The matrix $B$ is invertible, so the functionals $l T_u$ span the dual. Thus

$$
                 \Psi(f)=\big(l(T_u f)\big)_{u}
$$

is injective. Its images of $T_w1$ are the columns $(p(uw))_u$ of the Hankel matrix. This proves that the representation is reduced and this conventional matrix, with past and future in adjacent positions, also has rank 46.

Take the cone $C$ of images under $\Pi$ of nonnegative vectors in $J_0 V\oplus\mathcal N$. It is polyhedral by finite-dimensional linear projection. It contains $1=\Pi H$. Positivity of $e^{hG}$ and (6) give $T_c C\subseteq C$ by applying $\widehat E_c e^{hG}$ before projection. Moreover $l(\Pi v)=\ell v>0$ for every nonzero nonnegative $v$ in this domain, so $C$ contains no line. Hence $\Psi(C)$ is a polyhedral cone of nonnegative sequences containing every column. It is stable under the required shifts since $\Psi(T_c f)_u=\Psi(f)_{uc}$.

These criteria address words at a fixed step. Here $C$ is independent of the step, and Sections 8–11 give one continuous-time generator working at every spacing with reciprocal edges.

#### Dissipation and approximation

Apply [Petkov, (8)–(11) and Theorem 4.1](https://hexagonmath.org/pdf/2611.00658v1#page=5) to the finite chain of Section 11. Use the same classifier with finitely many possible outputs on the two halves of a color path, reading outwards from the midpoint and using independent randomness if needed. The resulting pair matrix $M$ can be computed under the equilibrium reference process, since the color path laws agree.

Let $v(x)$ be the probability vector of the classifier output on the future half given the hidden midpoint $x$ in the reference. By equilibrium the past half gives the same vector. The halves are conditionally independent given $x$. These assertions hold for the path classifiers because the right-continuous color paths, including the right-continuous reversal, are determined by countably many readings, and there is almost surely no jump at any one fixed reading time. Thus in his notation

$$
             S=M=\int v(x)v(x)^\top\,\pi(dx).
$$

This matrix is completely positive, meaning a finite sum of outer products of nonnegative vectors. Indeed it is a barycenter of the compact set of such products $v v^\top$ for probability vectors $v$. In finite dimension the convex hull is compact, since affine dependence allows any finite mixture to be reduced to at most one more term than the dimension. Taking $G=S$ in his (9) gives $\Delta_{\rm cp}=0$ and the lower bound in (11) is zero. This holds for every allowed classifier.

There is also no bounded statistic of a fixed window giving this law the strict separation in [Petkov, Theorem 3.5, (6)](https://hexagonmath.org/pdf/2611.00658v1#page=4). The expectation of any bounded statistic of a fixed color window is approached by finite equilibrium chains by Section 7. Appendix A separately shows that the infimum over exact finite realizations is zero.

[Dobrynin and Stroujkova, equations (5)–(7)](https://arxiv.org/pdf/2611.24898#page=4) use a negative value of $g(2t)-g(t)^2$ for a binary sensor's persistence function $g$ in one parameter regime and give a positive entropy production floor there. Here $g(t)=\sum_v(\pi_v e^{-d_vt}+\pi_{v'}e^{-t})$, so the difference is a variance and cannot be negative. The positive entropy production of each exact finite chain here has no positive lower bound uniform over its state count, by Appendix A.

For finite lists of observation times there is also a general compression argument. In the [finite tree approximation in Terra Incognita](https://github.com/rykwfcyd-spec/terra-incognita-open/blob/12a131fc15797eedf7654f283635120f616718d6/studies/equilibrium-test/proofs/trees.md#L24-L44) take $\delta/K=2s$ and replace the tree's one-step matrix by $D_{s,n}=D_n\mathcal P_s D_n$. Here $\mathcal P_s$ is the full reference semigroup and $D_n$ averages over $n$ equal arcs per circle, keeping locations distinct. On cells $(D_{s,n}^2-I)/(2s)$ is a reversible generator. For fixed $s$, $D_n\to I$ strongly on $L^2(\pi)$ by density of continuous functions. The uniformly bounded operators $(D_{s,n}^2-I)/(2s)$ on this space then converge strongly to $(\mathcal P_{2s}-I)/(2s)$, as do the corresponding exponentials at fixed times by the power series. Words in the limit stay in $V$, where $(e^{2sQ}-I)/(2s)\to Q$ as $s\downarrow0$. This proves convergence on any fixed list by taking $s$ small and then $n$ large. Section 7 uses the specific circle geometry to control the full color path and give an explicit rate.

[Kontoyiannis and Meyn, Theorem 1.2](https://arxiv.org/pdf/0906.0259v2#page=6) study operator approximations of the full state dynamics under regularity assumptions including [condition (A2)](https://arxiv.org/pdf/0906.0259v2#page=2), a continuous transition density. Starting at any point of a waiting circle here, the transition at time $t>0$ assigns mass at least $e^{-t}$ to that point. Thus the full reference dynamics fail the density assumption.

The distinction between strictly positive dissipation in each finite realization and an infimum of zero already occurs in [Terra Incognita, *Hidden dissipation*](https://github.com/rykwfcyd-spec/terra-incognita-open/blob/12a131fc15797eedf7654f283635120f616718d6/studies/hidden-dissipation/proofs/vanishing-dissipation.md#L1-L13). In [its construction](https://github.com/rykwfcyd-spec/terra-incognita-open/blob/12a131fc15797eedf7654f283635120f616718d6/studies/hidden-dissipation/proofs/vanishing-dissipation.md#L103-L121) evaluation intertwines the generators directly and the maximum exit rates are bounded independently of the number of states. For the present law, an evaluation map from $V$ preserving 1 and intertwining both the generators and the colors would put every conditional future word in its image. Section 8 rules this out for any finite chain with reciprocal edges. Appendix A uses the grid shift and comparison of flux ratios from [the countable rotation construction](https://github.com/rykwfcyd-spec/terra-incognita-open/blob/12a131fc15797eedf7654f283635120f616718d6/studies/rotation-states/proofs/rotation-dissipation.md#L43-L75), with the two angular layers of A.2 and the additional functions of Section 8 at the ends of a finite row of grids. The fast jumps in A.2 reproduce both harmonic decay rates.

For the continuous color path law, let $V_M$ denote the infimum over irreducible exact finite realizations with at most $M$ states, as in [Aznagulov, version 2, Section 6](https://arxiv.org/pdf/2609.14623v2#page=8). Appendix A gives $\inf_M V_M=0$. For fixed $M$, Section 11 implies $V_M>0$ since even matching the 91-time block at bounded size excludes entropy production tending to zero. For the full path law this also follows by applying [his Theorem A](https://arxiv.org/pdf/2609.14623v2#page=4) to a hypothetical sequence at that count with entropy production tending to zero. The observed path laws are identical throughout. They are stationary and ergodic since the chain of Section 11 is finite and irreducible, so its unit-time transition has positive entries and gives mixing. Section 2 gives a right-continuous color process with left limits. The theorem would give an exact finite realization with zero entropy production, contrary to Section 7. This is Aznagulov's case (iii) for a law different from the renewal family excluded there. This application concerns the complete path law. It does not apply the path topology to a fixed block of samples.

## 13. Reproducing the finite calculations

Run `python check.py` with Python 3.8 or later in this directory. It needs only the standard library. For the specified law and the single explicit chain of Sections 8–11 the script checks all four centers, all three leaves, both colors, both flag values wherever present and both signs of both nonzero frequencies. It uses no sampled trajectories, random search or fitted tolerance.

### Reading a word probability from the matrices

The call `Q, cross, pi = reference()` supplies the matrices $Q,F$ and the stationary masses of Section 2. An index `(v, room, k)` represents $e^{\mathrm i kx}$ restricted to main location $v$ for `room=0`, or its waiting copy for `room=1`. Only $k=0$ occurs on singletons. The function `color` returns 0 for red and 1 for blue. The dictionary `one` has coefficient 1 precisely at the zero modes.

Matrices are stored by **column**. For an input basis vector `j` the coefficient of output direction `i` is zero if absent and otherwise is

$$
                Q_{ij}=\sum_r c_r e^{\mathrm i r\alpha},
$$

where `Q[j][i].terms` maps $r$ to its rational coefficient $c_r$. For example the column for $(1,0,k)$ has coefficient $a_0 e^{\mathrm i k\alpha}$ in row $(0,0,k)$, since a jump from 0 to 1 adds $\alpha$. In particular there is no need to round the rotation to a grid angle.

For any proposed string, begin with `one` and erase indices of the wrong final color. Work from right to left. At each gap $s$ apply $e^{sQ}$ to the column and keep only the preceding color. For the resulting column $v$, the probability is

$$
        \sum_{i=0}^6\big(\pi_i v_{(i,0,0)}+\pi_{i'}v_{(i,1,0)}\big).
$$

This evaluates the formula of Section 2 without listing the other strings.

For example, the exponential may be interpreted by its power series. With $K=\max_i d_i$, we have $\|L\|\le K$ by its diagonal entries and $\|F\|\le K$ by Section 7. On the spectrum of $Q$, contained in $[-2K,0]$, the scalar Taylor remainder through degree $m$ is bounded by $\varepsilon=(2Ks)^{m+1}/(m+1)!$. By self-adjointness this bounds the operator error in the stationary norm. For 90 equal gaps, expanding the product with each approximate exponential written as the exact one plus an error bounds the probability error by $(1+\varepsilon)^{90}-1$, since the projections and exact semigroups are contractions. This bound concerns series truncation in exact arithmetic. The script itself compares identities before exponentiation.

### What is checked exactly

- `reference` computes the Fourier coefficients of the leaf rates and checks conservation, weighted adjoint symmetry and the same-color blocks. `span` verifies the algebra of the selectors and the generation of every basis direction. It checks the angle interval by squaring rational endpoints. The dimension argument of Section 4 gives the observation length. `conditional_ranks` checks both triangular blocks used in the comparison with Chen, the five-point inner products and the failure of the twist to be a shift of those five points.
- `harmonics` checks the finite counterexample in Section 5.3, the identities in (4), the endpoint slopes in the activity proof of Section 11, the energy cancellation and the dependence of the fourth-moment slope and the trace difference on the perturbation $b$.
- `mesh_approximation` checks the largest frequency in the grid averages, the two generator error coefficients, the interpolation weights and the count and jump-rate formulas for the reversible approximation in Section 7.
- `feasibility` checks the rational bounds in (11) and (12), the flag means and the state count. It uses $\cos(\pi/n)>1-5/n^2$ as proved in Section 10.
- `finite_action` works on affine functions of the polygon coordinates for each location and flag. The complexified basis has $4\cdot2\cdot2\cdot5+6=86$ directions. The row specifications determine their images exactly. Treat the rotation as a formal variable $q=e^{\mathrm i\alpha}$. Clear the nonzero common factor $\prod_{k=\pm1,\pm2}((1-\tau)q^k+\tau)$ and compare Laurent coefficients over the rationals. The calculation checks (6) on all 46 columns of $J_0$, (10) on all 20 columns of $\mathcal N$, compatibility with the colors and the positive solution of $GH=0$.
- `direct_sum` recovers each of the 66 coefficients of $J_0 V\oplus\mathcal N$ by the flag differences in Section 8.2 followed by subtraction. It checks the resulting left inverse on all basis columns.
- `cycle_ratio` reads the individual edge rates from the action on the flag indicators along the four-state cycle of Section 11. The angular coordinate is unchanged on each of those edges.
- `return_flags` checks the two separate flag updates, the within-color decay, the no-switch probabilities for the two flags at center 2 in Section 11 and the coincident return eigenvalues described at the end of B.3.
- `return_walks` computes the waiting-copy matrices of Appendix B. It enumerates each restricted walk, checks the direction and exact fraction of full laps against the matrix products on all five modes, and checks the angle comparison and final count. The dimension bound for an arbitrary chain uses the proof in B.1–B.5.
- `flag_multipliers` checks the two exact identities in A.4 and the flag cancellations from Section 9.2 with variable parameters. Once the denominators are cleared and $x_{\min}=m/2$, the residuals have degree at most one in $m$ and two in $\tau$, with Laurent coefficients in a diagonal entry of $S$. Checking $m=0,1$ and $\tau=-1,0,1$ suffices by polynomial interpolation. These six pairs are evaluation points for polynomials. Feasible parameters for the chain are specified in A.3–A.4.
- `small_dissipation` checks the two layer decay identities, the placement of flags and the state count for Appendix A. It verifies the moment errors in A.6 for each leaf, using the constant Fourier coefficients and then clearing the denominator of $\eta$. It integrates $M_\circ$ exactly and checks the positive pivots. The estimates for large $n$, the existence of suitable parameters and the stationary flux bounds use the arguments in the appendix.
- `directed_action` checks Appendix C on both color pairs. It reads the four square transports from the reference matrix, composes the two mixed updates on each basis column and checks the coefficients at unequal exit rates, including the split on entry to the waiting copies. The choice of the interior polytope uses the proof in C.2–C.5.

These checks use the prescribed conditional means, so they cover every choice of positive vertex probabilities with those means. The existence of such probabilities and the passage from these identities to all finite-time laws are proved above. The calculation neither builds a dense matrix of 262150 rows nor assumes that tests on a sample of words can prove universal agreement.

## Appendix A. How little dissipation suffices for exact agreement?

The following sharpens the role of equilibrium in the theorem. For each sufficiently large even $n$ there is an irreducible finite chain with reciprocal edges and the **exact** color law at all times, with

$$
 \#\text{states}=16n^2+24n+6,\qquad
 0<\sigma_n=O(n^{-2}),\qquad
 \text{stationary mean jump rate}=\Theta(n^2).
$$

Here $\sigma_n$ is the entropy production rate of Section 11. Thus even an arbitrarily small positive allowance for this rate admits a finite jump realization if there is no common bound on its size or activity. The infimum is zero and is never attained. The same follows for exact matching at all multiples of any fixed $h>0$, and even for its 91-time block, since either includes the equilibrium obstruction of Section 1. The estimates give one sequence, with no optimality assertion for its rate of convergence.

We use the finite construction of Sections 8–11 only at the ends of a row of angular grids. On the other grids, two layers reproduce the two decay rates exactly. The index of the grid changes by one on the twisted edge. Returns from leaves put little mass at either end. This keeps the stationary flux through the exceptional states small.

### A.1. Coordinates on the grids

Use the angular origin of Section 2, with the twist on $0\to1$. Put

$$
 \Delta=2\pi/n,\quad \epsilon=2\sin(\Delta/2),\quad
 \delta=\epsilon^2,\quad f=1-\epsilon,\quad r=3-\epsilon .
$$

On grid $k$, $0\le k<n$, let $\phi=k\alpha+l\Delta$ with $0\le l<n$. Use both layers

$$
   z^{(1)}(\phi)=(f e^{\mathrm i\phi}, f e^{2\mathrm i\phi}),\qquad
   z^{(2)}(\phi)=(0,-r e^{2\mathrm i\phi}).
$$

Distinct indices label distinct states even when the coordinates coincide. Write $\widetilde b_j(z)$ for the affine leaf functions of Section 9.3, reserving $B_i$ for the matrices of Section 8.1. On layer 1 they equal $f b_j(\phi)+\epsilon\bar b_j$. On layer 2 they are $1$, $3/2-(r/2)\cos(2\phi)$ and $7/2+(r/2)\cos(2\phi)$. All are at least $\epsilon/2$.

Let $K_\epsilon$ be the convex hull of both curves with **continuous** $\phi$. Uniformly for $0\le\epsilon\le1/2$ it lies in a fixed ball and contains a ball about zero of fixed positive radius. Indeed the first curve has full affine span by Fourier independence and average zero. No nonzero linear functional can have its maximum equal to that average. The same argument with the positive-almost-everywhere densities $b_j/\bar b_j$ shows that the three return moments $y_j$ of Section 9.3 are interior to the first curve's convex hull at $\epsilon=0$. They stay a fixed distance inside for all sufficiently small $\epsilon$.

The convex hull of the $2n$ points on any grid lies within Hausdorff distance $O(n^{-2})$ of $K_\epsilon$, by linear interpolation of curves with uniformly bounded second derivatives. Consequently, any mean at distance at least $c\epsilon$ from the boundary inside $K_\epsilon$ can be realized on **any** destination grid with probability at least $c'/n^2$ on each point, for fixed $c>0$ and all large $n$. Indeed reserve a small fixed multiple of $\epsilon$ of the mass for the uniform distribution on the $2n$ points, which has mean zero. Rescaling the desired mean by the reciprocal of the remaining mass uses less than half the clearance. The point is then in the grid hull since the two support functions on unit normals differ by $O(n^{-2})=o(\epsilon)$.

### A.2. The two layers away from the ends

For the moment consider a center with no flag. Before multiplying by $a_i$, switch from layer 1 to layer 2 at rate $q$ and back at rate 1, where

$$
              q=\frac{\delta}{r/f-3+\delta},\qquad
              \eta=\frac{q}{1+q}.
$$

Both $q$ and $\eta$ are $\Theta(\epsilon)$ since $r-3f=2\epsilon$. At each switch keep $\phi$ or add $\pi$ with equal probabilities. This is possible because $n$ is even. Within the layers jump by $\pm\Delta$, with rate in **each** direction given respectively by

$$
             \frac{1-q}{\delta},\qquad
             \frac{3-f/r}{\delta(4-\delta)} .
$$

On this grid the probability $\nu_k$ uniform in $l$ with layer weights $1-\eta,\eta$ balances all these moves. The first harmonic decays at rate $(1-q)+q=1$ on layer 1 and has zero mean on leaving layer 2, where it vanishes. Since $2(1-\cos(2\Delta))=\delta(4-\delta)$, the second harmonic has decay rates

$$
   (4-\delta)(1-q)+q(1+r/f)=4,\qquad (3-f/r)+(1+f/r)=4.
$$

Thus the two coordinate functions have exactly the required action $D=\operatorname{diag}(-1,-4)$. Multiplying these internal rates by $a_i$ and adding $-d_i I$ gives the same-center block in the unnormalized matrix $G$ on an unflagged grid.

### A.3. Where to use flags

Use the red and blue pairs $(L,H)$ of Section 8.1. Every center and its waiting copy carry all $n$ grids. Give the following center grids and their copies the two flag values of Section 8.1.

- At red $L$ use $k=n-1$, and at blue $L$ use $k=0$.
- At each $H$ use both $k=0$ and $k=n-1$.

At other points put $u=0$, $x=1$. This gives $8\cdot n\cdot 2n$ points before flags, $2\cdot6\cdot 2n$ additional points from flags and six singletons. Evaluate $J_0$ on the new coordinates. Use $N,M,N',M'$ exactly as in Section 8.2 on flagged grids and set them to zero everywhere else, including at unflagged $L$. They remain independent modulo $J_0 V$ by the two flag values at each flagged $H$ and Fourier independence on layer 1. For $n>4$ the frequencies $0,\pm1,\pm2$ are distinct modulo $n$.

For this family replace the constants of Section 8.1 as follows. Keep $\beta=1/4$. Fix $\gamma$ so large that $0<a_i/(\gamma-d_i)<1/4$ at every center and the normalizer in Section 11 lies between $1/2$ and $2$ for all allowed flags. Take a sufficiently small fixed $m>0$, $x_{\min}=m/2$, then $\tau=c_0\epsilon$ with a sufficiently small fixed $c_0>0$. All two-point means in Section 9 are interior with probabilities bounded below independently of $n$. Indeed as $\tau\to0$ the prescribed low-center means tend to 1 or $m$, and the high-center means tend to 0 or $c_+x(1-m)$ with $c_+\le1/16$, $x\le 4$. The waiting rule at $H$ is unchanged.

### A.4. Means needed at flagged points

Two estimates ensure the strict interior conditions used in A.1. Use $\mathbb B$ for the unit ball in $\mathbb C^2$ with its real Euclidean norm.

First, for $0<t<1/4$,

$$
          (I+tD)K_\epsilon\subseteq (1-2\epsilon t/r)K_\epsilon .
$$

For a linear functional $\operatorname{Re}(U z_1+V z_2)$ write $h$ for its maximum on $K_\epsilon$. Then $h\ge r|V|$ by layer 2. On layer 1 the transformed maximum is at most $(1-t)h+3tf|V|$, and on layer 2 it is at most $(1-4t)h$. Use $r-3f=2\epsilon$. Since $K_\epsilon$ contains a fixed ball at zero, the means $B_i z$ in Section 9.1 have clearance at least $c\epsilon$. For (7) the two conditional means from (8) differ from $B_i z$ by $O(\tau)$ uniformly, so a sufficiently small $c_0$ retains this clearance up to a constant factor. The same perturbation of the leaf means $y_j$ leaves a fixed positive clearance.

Second, for either choice of $S$ and $0<t\le1/2$ there is $b>0$ independent of $t,\epsilon$ such that

$$
       [I+t(S^{-1}-I)]K_\epsilon + bt\mathbb B\ \subseteq\ K_\epsilon .
$$

It suffices by convexity to prove a uniform strict inclusion at $t=1/2$. Otherwise compactness over unit normals, the curves and $0\le\epsilon\le1/2$ would give a common supporting plane for a curve point and its rotation by $S^{-1}$. On layer 2 this is impossible since $h>0$ and $2\alpha$ is nonzero modulo a turn. On layer 1 the nonnegative trigonometric polynomial

$$
          h/f-\operatorname{Re}(U e^{\mathrm i x}+V e^{2\mathrm i x})
$$

would vanish at two points $x_1,x_2$ separated by $\alpha$ up to sign. It must be a positive multiple of $(1-\cos(x-x_1))(1-\cos(x-x_2))$. Indeed multiplying each expression by $e^{2\mathrm i x}$ gives a polynomial in $e^{\mathrm i x}$ of degree at most four with the same two double roots. Comparing constant and second-harmonic amplitudes gives $V\ne0$ and $(h/f)/|V|=2+\cos\alpha<3$, contrary to $h\ge r|V|$ and $r/f\ge3$.

For the two multipliers $C_2,C_{\min}$ of Section 10 put $A=S^{-1}-I$, $B=S-I$ and $R=I+\tau B$. We have $S^{-1}T_S=I+\tau A$ and $R S^{-1}U_S=mI+\tau A$ by (9). Clearing denominators gives the exact identities

$$
 \begin{aligned}
 (m-x_{\min})R(S^{-1}C_2-I)&=\tau\big[(1-x_{\min})A-mB-x_{\min}\tau BA\big],\\
 (2-m)R(S^{-1}C_{\min}-I)&=\tau\big[A+mB+2\tau BA\big].
 \end{aligned}
$$

For $\tau\le1/4$ we have $\|R^{-1}\|\le2$ and $\|R^{-1}-I\|\le4\tau$ since $\|B\|\le2$. With $m$ fixed, each $S^{-1}C_j$ thus has the form $I+\tau(u_j A+v_j B)+O_m(\tau^2)$ uniformly in $\epsilon$. Both $u_j$ are positive, and the ratios $|v_j|/u_j$ are $m/(1-x_{\min})$ and $m$, respectively.

Recall that $x_{\min}=m/2$. Fix $m$ so small that both ratios times $\sup_{z\in K_\epsilon}|Bz|$ are at most $b/2$ uniformly in $\epsilon$ and the choice of $S$. Set $t=\tau u_j$. For large $n$ we have $t\le1/2$, so $I+tA$ gives clearance $bt$ by the second inclusion. The $B$ term uses at most $bt/2$ and the remaining error at most $bt/4$ for large $n$. Since $S K_\epsilon=K_\epsilon$ and $\tau=c_0\epsilon$, both conditional means have clearance at least a fixed positive multiple of $\epsilon$. Thus A.1 applies to every required angular redistribution.

### A.5. Joining the grids

The following rules complete $G$. All references to preserving the angular indices mean preserving both $l$ and the layer. New means are chosen on the stated destination grid as in A.1.

- Within a flagged center grid use Section 9.1, keeping $k$ fixed. Within an unflagged one use A.2. Use the waiting rules of Section 9.3, preserving the grid and angular indices. At unflagged points there is no flag to change.
- Across the square keep the weights $a_i x$ to $L_+$ and $a_i$ to $H_+$. On the $L$ to $L_+$ edge increment $k$ by one from red and decrement it by one from blue, modulo $n$. Between $n-1$ on red and 0 on blue use (9) in both directions. Otherwise both ends are unflagged and the angular indices are preserved. The change in $k$ then realizes the rotation exactly.
- All other square edges preserve $k$ and the angular indices. From a flagged $L$ to $H_+$ use Section 9.2. From $H$, if the destination $L_+$ at this $k$ is flagged, both destination centers are flagged and we use both rules from $H$ in Section 9.2. In the remaining cases choose the destination flag with mean zero whenever present.
- Use the original leaf and leaf-copy diagonals and the original edges between each leaf and its copy. From center 0 use the weights $a_0 \widetilde b_j(z)/6$. From leaf $j$ use total weight $a_{3+j}$ and first choose the grid with probabilities

  $$
       w_k=\min(k+1,n-k),\qquad p_k=w_k^2\Big/\sum_{l=0}^{n-1}w_l^2 .
  $$

  Here $p_k$ denotes grid weights only. On a flagged destination grid use the return rule of Section 9.3. On an unflagged one use A.6 below.

To check the cancellations of Section 9.2, a flagged $L$ reaches two flagged centers, even though their grid indices differ. An unflagged $L$ goes to an unflagged $L_+$ and any destination flag at $H_+$ has mean zero. In a row at $H$, either the two cancellations of Section 9.2 apply or there is only a possible mean-zero flag at $H_+$. Thus in every case the opposite $N,M$ contribute zero. The excess on the indicator and modes of $L_+$ is exactly the source $N,M$, vanishing at unflagged points. The same-center and waiting calculations of (10) hold on flagged points, and both sides vanish on unflagged points for these functions.

### A.6. Correcting the return from a leaf

On an unflagged destination grid $k$ use a density $\widetilde b'_j/\bar b_j$ with respect to $\nu_k$. We require the same mass and both complex moments as in Section 9.3, together with $\widetilde b'_j/\widetilde b_j=1+O(\epsilon)$ uniformly.

Write $v(z)=(1,\operatorname{Re}z_1,\operatorname{Im}z_1,\operatorname{Re}z_2,\operatorname{Im}z_2)^\top$, $z_\star(x)=(e^{\mathrm i x},e^{2\mathrm i x})$ and

$$
   e_{j,k}=\int b_j(x)v(z_\star(x))\,\rho(dx)
                      -\int \widetilde b_j(z)v(z)\,d\nu_k .
$$

The error vector is explicit. Write $b_j(x)=\bar b_j+c_{j1}\cos x+c_{j2}\cos(2x)$. Put $A_\epsilon=1-(1-\eta)f^2$ and $B_\epsilon=A_\epsilon-\eta r^2$. Then

$$
      e_{j,k}=\tfrac12(0,c_{j1}A_\epsilon,0,c_{j2}B_\epsilon,0)^\top.
$$

The uniform shifted grids integrate all harmonics through order four exactly. A cosine of frequency one or two has mean square $1/2$ and is orthogonal to the other four basis functions. Its amplitude enters twice, once in the rate and once in the coordinate. The amplitudes are $(f,f)$ and $(0,-r)$ on the two layers. This proves the formula, including independence of $k$. Both errors are $O(\epsilon)$ since $1-f=\epsilon$ and $\eta=O(\epsilon)$. Also $\sum_j e_{j,k}=0$ because the three rates have constant sum.

Put $\chi(\phi)=b_1(\phi)b_2(\phi)b_3(\phi)$ on layer 1 and zero on layer 2. Use

$$
      M_k=\int\chi vv^\top\,d\nu_k,\qquad
      \widetilde b'_j=\widetilde b_j+\chi v^\top M_k^{-1}e_{j,k} .
$$

Let $M_\circ$ be the uniform circle integral of $\chi vv^\top$ at $z_\star$. With $D_f=\operatorname{diag}(1,f,f,f,f)$ the exact factorization for $n>9$ is

$$
 M_k=(1-\eta)D_f M_\circ D_f,\qquad
 \det M_k=(1-\eta)^5 f^8\det M_\circ.
$$

Indeed $\chi$ vanishes on layer 2 and the integrands on layer 1 have degree at most nine. Summing the roots of unity gives their circle integrals for every grid shift. The matrix $M_\circ$ is positive definite since a nonzero linear combination of the five trigonometric functions cannot vanish on an open arc where $\chi>0$. The calculation in Section 13 gives $\det M_\circ=28209375/67108864$ from constant Fourier coefficients. Hence the inverse norms stay bounded uniformly. Since $\chi\le C b_j(\phi)$ on layer 1 and $\widetilde b_j\ge f b_j(\phi)$ there, the desired relative error follows even close to zeros of a leaf rate. The correction integrates against $v$ to $e_{j,k}$, supplying the exact mass and moments with positive density.

This completes (6) and (10). All positive edges have positive reverses. For a square edge preserving angular indices, both directions allow every available destination flag. For the edge joining the ends every pair of angular indices has positive weight in both directions. The other support checks follow from positivity of both leaf directions, the symmetric supports in A.2, the flag rules and the full support in A.1. Every point can reach a leaf and a leaf can reach every point in center 0, from which the square and copies are accessible. The normalized generator of Section 11 is therefore finite and irreducible. The same proof using the normalizer $H$, the row $\ell$ and the projection $\Pi$ gives exact agreement at all times. In A.7 and A.8 the symbol $H$ always denotes the normalizer.

### A.7. Stationary mass near the ends

Write $\widehat Q$ for the normalized generator and $\widehat\pi$ for its true stationary distribution. Let $P_k$ be the total stationary mass on grid $k$ at all centers and their copies. We need the bound

$$
                              P_k\le C p_k .
$$

There is no assumption that $p_k$ is stationary. Consider the time between entering center 0 from a leaf and next reaching any leaf. Ignore internal moves when counting changes of location. The rate of a location change is bounded above and below by fixed positive constants, as are the rates of the prescribed square and waiting moves and the total rate from center 0 to the leaves. Indeed $x$ and the ratios of $H$ are bounded above and away from zero and $\sum_j \widetilde b_j=6$. These bounds hold in every state even as internal motion speeds up. In detail, take a lower bound $c>0$ on the rate of a prescribed next location along a route to a leaf, with the last step allowed to reach any leaf, and an upper bound $C$ on total location-change rate. The probability of no location change up to time $s$ lies between $e^{-Cs}$ and $e^{-cs}$ by integrating the conditional rate. Hence the expected waiting time is at most $1/c$ and the probability that the desired move occurs next is at least $\int_0^\infty c e^{-Cs}\,ds=c/C$. There is a route of at most four changes from every starting location, including any initial return from a waiting copy. Thus the number of changes before a leaf has a uniform geometric tail.

Each change shifts the grid by at most one in cyclic distance. Starting in grid $l$, the expected occupation time of grid $k$ before hitting a leaf is therefore bounded by $C\theta^{\operatorname{dist}(k,l)}$ for some $0<\theta<1$, by summing the tail from that distance onwards. The stationary rate of entries from leaves to grid $l$ is at most $C p_l$ by the return rule and the bounds on $H$. Multiplying entry fluxes by these occupation times gives the stationary masses. Indeed on the set of centers and their copies the restricted stationary row solves $\widehat\pi_{\rm res}\widehat Q_{\rm res}=-j$ with $j$ the row of entry fluxes, so $\widehat\pi_{\rm res}=j\int_0^\infty e^{t\widehat Q_{\rm res}}\,dt$. The integral is finite by the uniform mean hitting-time bound. Since $w_l\le w_k+\operatorname{dist}(k,l)$ and $w_k\ge1$, summing the geometric bound gives $P_k\le C p_k$. In particular the flagged states have total mass $O(n^{-3})$.

### A.8. Entropy production

On each unordered edge choose an orientation and let $F_{xy}=\widehat\pi_x\widehat Q_{xy}$. For any strictly positive reference weights $\xi$ put

$$
      A_{xy}=\log\frac{\xi_x\widehat Q_{xy}}{\xi_y\widehat Q_{yx}} .
$$

Stationarity cancels the differences of $\log(\widehat\pi/\xi)$ in the entropy sum. Hence

$$
 \sigma_n=\sum_{\{x,y\}}(F_{xy}-F_{yx})A_{xy}
   \ \le\ \tfrac12\sum_{\{x,y\}}(F_{xy}+F_{yx})A_{xy}^2 .
$$

Indeed $(u-v)\log(u/v)\ge2(u-v)^2/(u+v)$ for $u,v>0$, since $\log t-2(t-1)/(t+1)$ vanishes at 1 and has derivative $(t-1)^2/[t(t+1)^2]\ge0$. Apply Cauchy–Schwarz with weights $F_{xy}+F_{yx}$ and divide out $\sqrt{\sigma_n}$ if positive.

For the reference weights $\xi$ take the location masses $\pi$ of Section 2, multiplied at centers and their copies by $p_k$, by the point mass under $\nu_k$, and where applicable by the probability of the flag under its mean-zero distribution.

- On edges with no flagged endpoint, $H=1$ at both ends. Internal moves and waiting edges have $A_{xy}=0$. On leaf edges the reference flow ratio reduces to $\widetilde b_j/\widetilde b'_j$ or its reciprocal, so $|A_{xy}|=O(\epsilon)$ and the total flow is bounded.
- On square edges with no flagged endpoint, $A_{xy}=0$ if $k$ is unchanged. Otherwise $|A_{xy}|=|\log(p_k/p_l)|\le C/w_k$ for neighboring grids. The stationary flux out of grid $k$ on square edges is at most $C P_k$. Using the same bound for either orientation gives a contribution at most $C\sum_k p_k/w_k^2=O(n^{-2})$, since $\sum_k w_k^2=\Theta(n^3)$.
- On edges touching a flagged state, $|A_{xy}|=O(\log n)$. All reference weights and positive rates are bounded below by inverse powers of $n$ by A.1–A.6, and rates are $O(n^2)$. The total flux here is $O(n^{-3})$. Flagged points have bounded exit rates, and stationarity equates total entrance and exit flux across their boundary. This gives $O(n^{-3}\log^2 n)$.

It follows that $\sigma_n=O(n^{-2})$. It is strictly positive by the impossibility of finite equilibrium in Section 7. Finally, the main centers together retain mass bounded away from zero since $\ell J_0$ is the reference stationary functional and $1/2\le H\le 2$. The flagged mass vanishes. At each remaining main center both layers have jump rates of order $n^2$, and no rate of leaving any state exceeds a constant times $n^2$. This proves the mean activity assertion.

## Appendix B. Why reciprocal finite chains need at least 56 states

The rank 46 counts observable directions. How many states must implement them? Suppose a finite continuous-time chain has reciprocal edges and agrees with $Y$ for **all** finite sets of observation times. We prove that the number $N$ of states of positive stationary mass satisfies $N\ge56$. We allow reducible chains, repeated eigenvalues, generalized eigenvectors and functions invisible in the color probabilities. This argument uses arbitrarily short and long gaps. It gives no such bound for agreement on the 91-time block alone.

The proof finds four spaces, one for each waiting circle. Each must have room for at least six directions even though only five are visible there. The reason is that a sequence of four moves can leave a trace of rotation in just one direction. A further dimension is needed because projections onto all four circles cannot be implemented simultaneously by positive matrices.

### B.1. What transfers to the reference

Use hats for the finite chain and discard states of zero mass. Write $\mu$ for its positive stationary row. By Section 8 the map $\Phi:W^+\to V$ sending future word vectors to their reference counterparts is onto, even when its kernel is nonzero. It preserves 1 and intertwines the color projections and the semigroups. This follows on each word by specifying the starting color or prepending an interval and summing over its starting color. Differentiation at zero then gives the generators.

Say that a matrix $\widehat D$ **induces** $D$ if it preserves $W^+$ and $\Phi\widehat D=D\Phi$ there. This property persists under linear combinations, products and simultaneous limits, since the spaces have finite dimension. We will use two consequences.

- The characteristic polynomial of $D$ divides that of $\widehat D$. Take a basis adapted to $\ker\Phi\subset W^+$ to see the quotient as a diagonal block. The same argument works for an invariant subspace of $W^+$ mapped onto a chosen subspace of $V$.
- The stationary total is $\mu\widehat D1=\langle1,D1\rangle_\pi$, since the two stationary functionals already agree on words. For nonnegative $\widehat D$, each entry in row $x$ is at most this total divided by $\mu(x)$. Thus a bounded sequence of totals gives a convergent subsequence of matrices. If the reference matrices converge, every subsequential limit induces the intended limit. In particular, a nonnegative matrix is power bounded if its reference counterpart has bounded stationary totals for all powers.

Here are the finite matrix facts used below. A nonnegative irreducible matrix with positive diagonal has a strictly positive power, by padding paths with loops. Its powers divided by the corresponding powers of the spectral radius converge to a rank-one projection with strictly positive entries. To recall the proof, for a strictly positive matrix $B$ of spectral radius $r>0$ take

$$
              u_s=\sum_{k\ge0}s^{-k}B^k1,\qquad s>r .
$$

Its sum of coordinates diverges as $s\downarrow r$ since $\|B^k1\|_\infty=\|B^k\|_\infty\ge r^k$ for the maximum row-sum norm. Normalize by the coordinate sum and pass to a limit. The identity $Bu_s=s(u_s-1)$ gives an eigenvector at $r$, strictly positive by positivity of $B$. Diagonal similarity using this vector makes $B/r$ stochastic. A maximal-modulus coordinate of an eigenvector on the unit circle forces all coordinates equal by equality in the triangle inequality. Bounded powers rule out a nontrivial Jordan block there. The same argument on the transpose supplies the strictly positive left vector. This proves the limit by Jordan form. For a matrix with a strictly positive power, that power's positive eigenline is preserved by the original matrix, which acts there by a positive scalar. The same limit follows for every residue class of the exponent.

For an irreducible same-color block $L_D$ of $\widehat L$, every $e^{tL_D}$ is strictly positive for $t>0$ by shifting the diagonal before expanding. Applying the preceding fact at $t=1$ shows that $L_D$ acts on the positive eigenline by a real number $-c_D$, with all other eigenvalues of strictly smaller real part. Hence $e^{c_Dt}e^{tL_D}$ converges to the positive rank-one projection. Reciprocity separates the blocks, with no one-way links between them. Since

$$
                     \mu e^{t\widehat L}1
                      =\langle1,e^{tL}1\rangle_\pi\le e^{-t},
$$

each $c_D\ge1$. Consequently $\widehat P=\lim_{t\to\infty}e^{t(\widehat L+I)}$ exists and induces $P$. It is the positive projection on each block with $c_D=1$ and zero elsewhere.

### B.2. Two measurements of a return

Using $M_t$ from Section 3 put

$$
         \mathcal A=M_0=PF^2P,\qquad T=PF^3P .
$$

On the copy $j'$ the reference multipliers of $\mathcal A$ and $M_t$ at mode $k$ are

$$
                \lambda_j,\qquad \lambda_j e^{-(d_j+a_jk^2)t}.
$$

For a leaf only $k=0$ occurs. Both operators vanish on main locations. The order of factors in $\mathcal A$ differs from that in $A=FPF$ of Section 3.

For $t>0$ the support of $\widehat M_t$ is independent of $t$ and symmetric. The factors have symmetric supports and reversing their order gives the same list. The support of $\widehat{\mathcal A}$ is symmetric and contained in it. Every active row of $\widehat M_t$ already has a positive diagonal entry in $\widehat{\mathcal A}$, since a path through the first two factors $\widehat P\widehat F$ can be reversed. Omit inactive rows and columns. For a connected component $C$ of the support of $\widehat M_t$ let

- $b_C>0$ be the spectral radius of $\widehat{\mathcal A}|_C$,
- $c_C$ be the smallest $c_D$ among the same-color blocks contributing through $e^{t\widehat L}$ to $\widehat M_t|_C$.

On $C$ both $b_C^{-n}\widehat{\mathcal A}^n$ and $e^{c_C t}\widehat M_t$ have nonzero nonnegative limits. For the first limit split the support of $\widehat{\mathcal A}|_C$ further if necessary and apply B.1 on each piece. For the second use the positive limiting projections on contributing blocks with minimal decay rate, between nonnegative outer factors.

**Claim.** For every $C$ some $j\in\{0,\ldots,6\}$ satisfies both $b_C\le\lambda_j$ and $c_C\ge d_j$.

Use the partial order $(b,c)\preceq(b',c')$ if $b\le b'$ and $c\ge c'$. Choose any maximal pair $(b,c)$ among $(b_C,c_C)$. Fix an integer $r$ large enough that $\widehat M_1^r$ is strictly positive within every $C$. For integers $n\ge1$ and $t>0$, B.1 gives

$$
  \mu\widehat{\mathcal A}^n\widehat M_1^r\widehat M_t1
     =\sum_{j=0}^6\pi_{j'}\lambda_j^{\,n+r+1}e^{-rd_j}e^{-td_j}.
$$

For sufficiently large $n$ the left side is a finite sum of terms $z^ne^{wt}$ times polynomials in $n,t$, by Jordan form. Zero eigenvalues for the powers give only a finite initial transient. A component contributing to the pair $z=b,w=-c$ must have $b_C\ge b$ and $c_C\le c$, so both are equalities by maximality. Its coefficient is a strictly positive constant. Indeed the two normalized limits on $C$ are nonzero and nonnegative, with the strictly positive middle factor between them. The leading terms have no polynomial growth.

Distinct pairs in this expansion are independent over polynomial coefficients. First separate the bases $z$ by applying powers of the forward shift minus each unwanted base, then separate the exponents $w$ by powers of differentiation minus each unwanted exponent. On the retained polynomial the corresponding operations are invertible since they have nonzero diagonal in degree order. Thus the pair must occur on the right, giving $(b,c)=(\lambda_j,d_j)$. Each component is dominated by a maximal pair, proving the claim.

### B.3. Which projections are positive?

Set $d_7=\infty$. Work over the complex numbers and let $\mathcal E_j$ be the generalized eigenspace of $\widehat{\mathcal A}$ at $\lambda_j$. Its spectral projection $\widehat S_j$ is a real polynomial in $\widehat{\mathcal A}$. Prescribe 1 modulo the full power of the factor at $\lambda_j$ in the minimal polynomial and 0 modulo each other factor. These factors are coprime, and conjugate conditions agree. By B.1 this projection induces the reference projection $S_j$ onto all modes at $j'$.

Split $\mathcal E_j=G_j\oplus D_j$ according to components $C$ with $c_C<d_{j+1}$ and $c_C\ge d_{j+1}$, respectively. A component contributing to $G_j$ has $b_C\ge\lambda_j$. The claim in B.2 forces $b_C=\lambda_j$ and $c_C\ge d_j$, since the index dominating it must be exactly $j$. Let $\widehat Z_j$ be $\widehat S_j$ on these components and zero elsewhere. This matrix is nonnegative. On the retained components it equals the limit of $(\widehat{\mathcal A}/\lambda_j)^n$. Its image $G_j$ has a basis of nonnegative vectors with disjoint supports, one per retained irreducible block of spectral radius $\lambda_j$. We do **not** yet know whether $\widehat Z_j$ induces $S_j$.

On $\mathcal E_j$ consider

$$
            B_j(t)=\widehat S_j\widehat M_t\widehat S_j
                    \big|_{\mathcal E_j}.
$$

It preserves both summands. On $\widehat S_j W^+$ it induces the action on the waiting copy $j'$ via the restriction of $\Phi$. Thus its characteristic polynomial contains the factors for all $r_j$ reference modes there, with multiplicity, where $r_j=5$ at a center and $r_j=1$ at a leaf. On $D_j$ its norm is $O(e^{-d_{j+1}t})$ by B.2, with $D_6=0$. All reference decay rates at $j'$ are strictly below $d_{j+1}$ since $d_j+4a_j\le2d_j<d_{j+1}$ at centers. For all sufficiently large $t$ every reference eigenvalue must therefore occur on $G_j$, with its full multiplicity. In particular $\dim G_j\ge r_j$.

Choose $t_0$ so the preceding separation of the **reference** eigenvalues from $D_j$ holds at all seven locations for $t\ge t_0$. If $\dim G_j=r_j$, the spectra of the two summands are disjoint for such $t$. More generally, suppose that for one $t\ge t_0$ the spectra of $B_j(t)$ on $G_j$ and $D_j$ are disjoint. Polynomial interpolation on $B_j(t)$, again including generalized eigenspaces, gives identity on $G_j$ and zero on $D_j$. Composing with $\widehat S_j$ on the full space gives precisely $\widehat Z_j$, and induces $S_j$ since the polynomial is identity on the reference modes. The same conclusion holds trivially when $D_j=0$. The interpolation does not require positive coefficients. Positivity of the resulting matrix came from its block limits.

**There is a fixed center $j$ where the two spectra overlap for every $t\ge t_0$.** In particular $D_j\ne0$ there. The common eigenvalue cannot be one of the reference modes because it occurs on $D_j$. To prove this, suppose each center admits one $t\ge t_0$ with disjoint spectra. The four choices may differ. Then all four $\widehat Z_j$ induce $S_j$. Between two adjacent waiting circles the operator $T$ pulls a function from $j'$ back to $i'$ with weight $a_i\lambda_j$ and with the angular shift of $i\to j$. The three moves are $i'\to i\to j\to j'$. Thus

$$
                 S_0 T S_1 T S_2 T S_3 T S_0
$$

divided by the product of its four weights is a rotation by $\alpha$ on $0'$ and zero elsewhere. The analogous nonnegative matrix using $\widehat Z_j,\widehat T$ is power bounded by B.1, since the stationary total of every positive power is $\pi_{0'}$. Yet its spectrum must include $e^{\mathrm i\alpha}$. This is impossible. In a block triangular decomposition some irreducible diagonal block would have this eigenvalue and spectral radius 1. Adding identity to that block gives a matrix with positive diagonal and a strictly positive eigenvector at its spectral radius by B.1. The same vector is a positive eigenvector of the block itself, whose eigenvalue must be 1 by diagonal scaling to constant row sum. This scaling makes the block stochastic, contradicting the maximum-modulus argument of Section 8.

**Where the overlap occurs in the finite chain.** Use the matrix $G$ of Section 9 before normalization. Diagonal similarity by the positive function of Section 11 preserves the supports, decompositions by components and eigenvalues used here. In the following calculation we use the names of the subspaces for their images in these coordinates. A vector $v$ computed before normalization corresponds to $v/H$ pointwise after normalization. Consider a pair of centers $l,h$ with $h=l+2$, using $l$ for the low center and $h$ for the high one in this paragraph. In these coordinates the long-time projection keeps just waiting states, since the main same-color blocks have row sums $-d_i$. On the copy $i'$ of either center, the return operator is

$$
          \lambda_i K_i
            \exp\!\big(t[(\gamma-d_i)P_i-\gamma I]\big)K_i ,
$$

where $K_i$ preserves the vertex pair and performs the flag update of Section 9.3. For $t>0$ this block is strictly positive by the full support of $P_i$. Its row sum is $\lambda_i e^{-d_i t}$. Thus $i'$ forms a component with $b_C=\lambda_i$ and $c_C=d_i$.

The flag function $u$ on each copy obeys $P_i u=0$ on identifying the copy with its host, whereas $K_lu=u$ and $K_hu=\beta u$. Its return eigenvalue is therefore

$$
                \lambda_l e^{-\gamma t}
                      = \lambda_h\beta^2 e^{-\gamma t}
$$

on both copies. At $t=0$ this places both flag vectors in $\mathcal E_l$. The low one belongs to $G_l$ and the high one to $D_l$, since $d_h>d_{l+1}$. For all $t>0$ their common eigenvalue survives compression by the spectral projection, and $\gamma>d_h$ places its decay beyond the visible rates at $l'$. The combination with coefficients $a_l,\beta a_h$ is exactly the function $N'$ of Section 8.2. This is how the construction maintains equality of the two color laws while combining directions from two different waiting copies.

### B.4. A return with just one orientation

Suppose now that $\dim G_j=5$ for **one** center $j$. We have its nonnegative $\widehat Z_j$ inducing $S_j$. The other center projections might be unavailable. To isolate a single directed edge, let $a$ denote the color of the waiting copies of 0 and 2, and $b$ the color of the other five copies. Write $\mathcal A_c=E_c\mathcal A E_c$ and form

$$
 \begin{aligned}
     U_2&=\lim_{n\to\infty}(\mathcal A_a/\lambda_2)^n,\\
     V_{23}&=\lim_{n\to\infty}U_2T(\mathcal A_b/\lambda_3)^n,\\
     V_{32}&=\lim_{n\to\infty}(\mathcal A_b/\lambda_3)^n T U_2 .
 \end{aligned}
$$

The first limit is $S_2$ since $\lambda_0<\lambda_2$. A single $T$ connects $2'$ only with $1'$ and $3'$, and $\lambda_1<\lambda_3$. Thus the next two limits keep just the indicated edge, including its weight. The larger leaf multipliers never enter these products. Obtain nonnegative matrices inducing the limits by B.1, first taking a convergent subsequence for $U_2$, then using this fixed lift for the products defining the two $V$'s. We only bound the products, since the powers involving $\mathcal A_b$ alone grow.

Take the product with $S_j$ at each end and four steps in between. Use $V_{23}$ or $V_{32}$ for the indicated edge and $T$ for every other step. In the walks below indices stand for waiting copies, and a star allows any intermediate copy.

- From 0 use $0\to \ast\to 2\to 3\to 0$.
- From 1 use $1\to 2\to 3\to \ast\to 1$.
- From 2 use $2\to 3\to \ast\to \ast\to 2$.
- From 3 use $3\to 2\to \ast\to \ast\to 3$.

For instance the first product is $S_0 T T V_{23} T S_0$. A walk through a leaf would have to visit 0 on both sides of that leaf, leaving too few steps to use the indicated edge and close. There is exactly one full lap, forward in the first three cases and backward in the fourth. All other closed walks on the square have zero net rotation. There is one such walk in each of the first two cases and three in each of the last two. Equivalently, for the last two cases the remaining three steps can reverse the given step with a two-step detour, or complete the circuit.

The weight of a closed walk is the product of $a_i\lambda_i$ over its four departure indices, counted with multiplicity. After division by the total weight the operator is, on $j'$,

$$
                        (1-p)I+p\,\mathcal R_{\pm\alpha},
              \qquad (\mathcal R_\theta f)(x)=f(x+\theta).
$$

It is zero off $j'$. The fractions $p$ in order are $1/257,1/385,1/98945,1/98945$. For example from 0 the two choices of intermediate index have weights in the ratio $(a_1\lambda_1)/(a_3\lambda_3)=1/256$.

The lifted product is nonnegative, power bounded by B.1 and maps into $G_j$ because its left factor is $\widehat Z_j$. Every nonzero eigenvalue must occur on this image space. In the disjoint nonnegative basis of $G_j$ the restriction is a nonnegative matrix of order five, since a nonnegative vector in this span has nonnegative coefficients. The **second** harmonic of the reference rotation, taking a conjugate if needed, forces an eigenvalue

$$
              1-p+p e^{\mathrm i\beta},\qquad
              \beta=2\pi(3-2\sqrt2)\in(0,2\pi/5).
$$

Here $2\alpha=2\pi-\beta$, and $7/5<\sqrt2<3/2$.

### B.5. The eigenvalue sector and the count

For a power-bounded nonnegative matrix $M$ of order $m\ge3$, an eigenvalue $1-a+\mathrm i b$ with $a,b>0$ satisfies

$$
                              a/b\ge\tan(\pi/m).
$$

This is the classical sector bound. See Dmitriev and Dynkin, [On characteristic roots of stochastic matrices](https://www.mathnet.ru/eng/im3595), [summary, points 4 and 5](https://www.mathnet.ru/php/getFT.phtml?jrnid=im&option_lang=eng&paperid=3595&what=fullt#page=18). The chords out of 1 give the inequality at spectral radius 1. Their Theorem IX scales the region by the spectral radius, which is at most 1 here. The phase-type generator form is given in [Commault and Mocanu, Theorem 6, (27)](https://people.smp.uq.edu.au/YoniNazarathy/AMSIschool2016/CommaultMocanu_forAssignment.pdf#page=10), attributed there to Dmitriev and Dynkin and to O'Cinneide. We give a proof to make the dimension dependence explicit.

For $\eta>0$ put $u=\sum_{k\ge0}(1+\eta)^{-k}M^k1$. Then $Mu=(1+\eta)(u-1)$. Conjugating $M/(1+\eta)$ by the diagonal of $u$ gives a nonnegative matrix $B$ with row sums strictly below one. In the generator version just cited, $B-I$ has leading real part $\rho(B)-1$, where $\rho(B)$ denotes the spectral radius of $B$. The gap from the real part of the chosen eigenvalue is $\rho(B)-(1-a)/(1+\eta)\le(a+\eta)/(1+\eta)$ and the imaginary part is $b/(1+\eta)$.

For a direct argument take the convex hull of 0 and the complex coordinates of an eigenvector of $B$ for $\zeta=(1-a+\mathrm i b)/(1+\eta)$. Multiplication by $\zeta$ preserves inclusion in this hull since the rows are substochastic. The origin lies in the interior. Iterating any nonzero point gives directions either dense on the circle or equally spaced in a full cycle of at least three directions. Neither set can lie in a closed half-plane through 0.

List the $q\le m$ vertices counterclockwise, with radii $s_i$ and successive angular gaps $\theta_i\in(0,\pi)$. Rotate the picture so that vertex $i$ lies at $s_i>0$ on the real axis. The image $\zeta s_i$ lies on or to the left of the directed edge to $s_{i+1}e^{\mathrm i\theta_i}$. Taking the signed area gives

$$
        s_i/s_{i+1}\le\cos\theta_i+\frac{a+\eta}{b}\sin\theta_i .
$$

The right side is positive. Its logarithm is concave on the positivity interval in $(0,\pi)$ since the expression is a shifted cosine times a positive constant. Take logarithms, sum around the polygon and use Jensen's inequality with $\sum_i\theta_i=2\pi$. This gives

$$
                1\le \cos(2\pi/q)+\frac{a+\eta}{b}\sin(2\pi/q).
$$

Hence $(a+\eta)/b\ge\tan(\pi/q)\ge\tan(\pi/m)$. Send $\eta$ to zero. The eigenvalue in B.4 has $a/b=(1-\cos\beta)/\sin\beta=\tan(\beta/2)<\tan(\pi/5)$, a contradiction.

Therefore every center has $\dim G_j\ge6$. For $\mathcal E=\bigoplus_{j=0}^6\mathcal E_j$ we have

$$
           \dim\mathcal E\ge 4\cdot6+3\cdot1+1=28,
$$

using the leaves and at least one nonzero $D_j$ from B.3. The operator $\widehat{\mathcal A}$ is invertible on $\mathcal E$, which is consequently contained in the image of $\widehat P$. On the other hand $\widehat P\widehat F\widehat P=0$, since this nonnegative product induces zero and has zero stationary total. Thus $\widehat F$ maps $\mathcal E$ into $\ker\widehat P$. Its restriction to $\mathcal E$ is injective by $\widehat{\mathcal A}=\widehat P\widehat F^2\widehat P$. Since $\widehat P$ is a projection, $\mathcal E$ and $\widehat F\mathcal E$ intersect only at zero and $N\ge2\dim\mathcal E\ge56$. The minimal state count between this bound and the explicit construction in Section 11 remains undetermined.

## Appendix C. What one-way edges allow

The reciprocity assumption in Section 8 matters even for the dimension of the predictions. We give a finite irreducible realization of the entire law with $\dim W^+=46$. It necessarily has a one-way edge and therefore infinite entropy production in our convention. This is a different construction from the finite chain in Sections 8–11. The dimension counts linearly independent predictions. We leave the size of this one-way construction unspecified.

### C.1. Realizing predictions directly

Choose finitely many real linear functionals $y$ on $V$ with $y(1)=1$, each supported on a single color. Require that for one common $s>0$ each $y(I+sQ)$ is a convex combination of the chosen functionals. Put the combination weights in a stochastic matrix $P_\ast$ and write $J_\ast f(y)=y(f)$. Then

$$
          P_\ast J_\ast=J_\ast(I+sQ),\qquad
          Q_\ast=(P_\ast-I)/s,\qquad Q_\ast J_\ast=J_\ast Q.
$$

The middle formula defines a generator. The cone generated by the chosen rows is invariant under right multiplication by $E_c(I+sQ)$ for each color, since $yE_c$ is either $y$ or zero. This is the row version of the finite cone method in Section 12.3, applied to an auxiliary step.

The conversion to continuous time is ordinary uniformization. In [Whitt, Section 3.4, (3.29)–(3.30)](https://www.columbia.edu/~ww2040/3106F13/CTMCnotes121312.pdf#page=17) set $\lambda=1/s$ and $\widetilde P=P_\ast$. Then $\lambda$ dominates every exit rate of $Q_\ast$ and

$$
       e^{tQ_\ast}=e^{-t/s}\sum_{k\ge0}
                     \frac{(t/s)^k}{k!}P_\ast^k.
$$

Applying this identity to $J_\ast$ gives $e^{tQ_\ast}J_\ast=J_\ast e^{tQ}$ for every $t\ge0$. The convexity requirement concerns $I+sQ$, while the actual observation at spacing $s$ uses $e^{sQ}$. The former is used inside the Poisson sum, with $s$ chosen independently of the observation gaps.

Restrict to any closed irreducible class. The intertwining and the color identities still hold, and its stationary row $\mu$ satisfies $\mu J_\ast Q=0$ and $\mu J_\ast1=1$. By Section 2 this makes $\mu J_\ast$ the reference stationary functional. Word probabilities agree at all times. The conditional future vectors are evaluations by $J_\ast$, so their span has dimension at most 46. Section 4 gives the reverse inequality. By Section 8 the class cannot have reciprocal edges. Taking the stationary time reverse gives an example with $\dim W^-=46$ since the reference color law is reversible.

### C.2. A set of admissible angular moments

For $z\in\mathbb C^2$ let $\mathcal Y_i(z)$ be the functional supported at center $i$ that evaluates the constant and uses the two coordinates of $z$ for its complex modes as in Section 8.1. Write $\mathcal Y_{i'}(z)$ for the corresponding copy. Let

$$
   K_\circ=\operatorname{conv}\{(e^{\mathrm i x},e^{2\mathrm i x}):0\le x<2\pi\}.
$$

This is a compact convex set in real dimension four. Its interior contains the origin and the three return moments $y_j$ of Section 9.3. Indeed a supporting plane through one of these averages would, by positivity almost everywhere of the averaging density, contain the whole curve. This contradicts Fourier independence. For a closed unit ball $\mathbb B$ choose $b>0$ with $b\mathbb B\subset K_\circ$. For a small fixed $\epsilon>0$ put

$$
                K=(1-\epsilon)K_\circ+\epsilon b\mathbb B .
$$

Thus $K\subseteq K_\circ$ and the three return moments stay in its interior, since $(1-\epsilon)K_\circ\subseteq K$. All affine leaf rates are nonnegative on $K$. The two choices of rotation $S$ in Section 8.1 preserve $K$.

Two facts will let us use a finite polytope inside $K$.

- For each center $i$, for all sufficiently small $\sigma\ge0$ and all sufficiently small $t>0$ we have

  $$
             [I+t(a_i D+\sigma I)]K+c t\mathbb B\subseteq K
  $$

  with a common $c>0$. The heat operator on moments $e^{ta_iD}$ preserves inclusion in $K_\circ$ by averaging rotations with the wrapped normal law. It maps $\mathbb B$ into $e^{-ta_i}\mathbb B$, leaving clearance $\epsilon b(1-e^{-ta_i})$. Replacing the exponential by $I+t a_iD$ costs $O(t^2)$ uniformly on $K$. The extra term costs at most $t\sigma\max_K |z|$. This proves the assertion.
- For $0<q<1$, the map $C_q(S)=q S+(1-q)I$ sends $K$ a positive distance inside itself. It maps $K_\circ$ into itself by convexity. On the ball the operator norm is strictly below 1 since neither diagonal entry of $S$ is 1. The same holds for $S^{-1}$.

### C.3. Passing to the other pair

Within a color pair write $i$ for the low center and $j$ for the high one. Use $(i,j)=(0,2)$ or $(1,3)$ as in Section 8.1. We allow the mixed functional

$$
               \mathcal Y(z,w)=\tfrac12\big(\mathcal Y_i(z)+\mathcal Y_j(w)\big)
$$

and its waiting copy $\mathcal Y'(z,w)$. The opposite pair is denoted by $+$. Let $q=a_i/(a_i+a_j)$ and let $q_+$ denote the corresponding fraction in the other pair. The two fractions are $1/25$ in the red pair and $1/17$ in the blue pair.

Consider just the terms of $F$ along the square. From $\mathcal Y_i(z)$ they give $2a_i\mathcal Y_+(S z,z)$, and from $\mathcal Y_j(w)$ they give $2a_j\mathcal Y_+(w,w)$. From $\mathcal Y(z,w)$ the result is $(a_i+a_j)\mathcal Y_+(M(z,w))$, where

$$
       M(z,w)=\big(q S z+(1-q)w,\ q z+(1-q)w\big).
$$

The return uses $M_+$ with $S^{-1}$ and $q_+$. Direct substitution gives

$$
 \begin{aligned}
      M_+(S z,z)&=\big(z,\ C_{q_+}(S)z\big),\\
      M_+ M(z,w)&=\big(q z+(1-q)C_{q_+}(S^{-1})w,\quad
                         q C_{q_+}(S)z+(1-q)w\big).
 \end{aligned}
$$

In the second line each component lies a fixed positive distance inside $K$ for all $z,w\in K$, by C.2 and convexity. In the first line the second component has this property and the first returns to the original point exactly.

### C.4. Accounting for different exit rates

Use $L$ for the same-color generator block of Section 3. Let $g=d_j-d_i>0$. Choose $0<\theta<1$ close enough to 1 that $\sigma=g(1-\theta)$ is small enough for C.2 in both pairs. Take $s>0$ sufficiently small, in particular $s\max_v d_v<1$. On a single center

$$
      \mathcal Y_i(z)(I+sL)=(1-sd_i)\,
               \mathcal Y_i\left(z+\frac{s a_i D z}{1-sd_i}\right)
$$

and the same formula holds at $j$. On a mixed functional we have

$$
 \begin{aligned}
    \mathcal Y(z,w)(I+sL)
       &= (1-sd_j)\mathcal Y(z',w')+\tfrac12 s g\,\mathcal Y_i(\theta z),\\
    z' &= z+\frac{s}{1-sd_j}\big(a_iD z+g(1-\theta)z\big),\\
    w' &= w+\frac{s}{1-sd_j}a_jD w .
 \end{aligned}
$$

Here $\theta z$ multiplies both angular coordinates by $\theta$ because the evaluation is affine in the pair. The low mass is $(1-sd_j+s g)/2=(1-sd_i)/2$ and twice its unnormalized angular moment is $(1-sd_i)z+s a_i D z$. The high mass and unnormalized angular moment are those of the single high center divided by two. With $s$ fixed as above, all destination coordinates lie uniformly inside $K$ by C.2, including $\theta z$ because $0$ is interior. At a leaf or waiting copy $I+sL$ only multiplies the functional by the positive Euler coefficient $1-sd_v$ or $1-s$, respectively.

### C.5. Finite closure

Now take the convex hull $\mathcal P$ of a sufficiently fine finite net in $K$. It contains the three return moments and all coordinates shown to be uniformly interior in C.3–C.4. Indeed the support functions of $\mathcal P$ and $K$ differ on unit normals by at most the net radius. A point with a larger interior clearance cannot be separated from $\mathcal P$.

Choose the following finite list on the main centers, with $x,y$ ranging over vertices of $\mathcal P$.

- In each pair take $\mathcal Y_i(x),\mathcal Y_j(x)$ and $\mathcal Y(x,y)$.
- For each direction of travel add the destinations $\mathcal Y_+(Sx,x)$ and $\mathcal Y_+(M(x,y))$ in the opposite pair.

Add their waiting copies and the six singleton evaluations. A coordinate in $\mathcal P$ can be used by convex combination. The same holds for a pair of coordinates in $\mathcal P\times \mathcal P$ by multiplying the two sets of weights.

All square destinations are now available. Those from the first group are on the list and those from the second group return to $\mathcal P\times \mathcal P$ by C.3. In every mixed functional the low coordinate belongs to $K$ and the high one to $\mathcal P$, since the latter is either an original vertex or a convex combination of two vertices. The terms for jumps to the waiting rooms are therefore available as well. For a mixed functional they are

$$
               \lambda_i\mathcal Y'(z,w)
                +\frac{\lambda_j-\lambda_i}{2}\mathcal Y_{j'}(w).
$$

Expanding gives weights $\lambda_i/2,\lambda_j/2$ on the two copies. For single centers and leaves use their own copies directly. Each waiting functional returns to its corresponding main functional with weight 1. For the leaf terms from 0 use $a_0 b_k(z)/6$ for leaf $k$, with half this weight in the mixture. Return from leaf $k$ at $v=3+k$ uses $a_v\mathcal Y_0(y_k)$, available since $y_k\in \mathcal P$.

These terms account for $F$. Multiply them by $s$ and add C.4 to obtain $y(I+sQ)$ on each row. All coefficients are nonnegative and sum to 1 by evaluating on the constant. This proves C.1. The mixing of locations used here respects the two colors. It would fail to respect the separate location reports in Section 11.
