# Forcing a finite reversible chain with two colors

## The question

Can two colors force a hidden Markov process to contain a prescribed motion while its color stays constant? They can if the motion is a finite reversible chain and we are free to design the color law. A finite set of observation times suffices. The conclusion is a map of the **current hidden state** in any competing equilibrium model. It does not decode the state from the observed colors of a single run.

## Theorem and construction

Let $Q$ be a conservative generator on $I=\lbrace 1,\ldots,m\rbrace$ with $m\ge 1$. Rows index the departure state and operators act on column functions. Let $p$ be a probability vector with $p_i>0$ and $p_iQ_{ij}=p_jQ_{ji}$. The chain may be reducible. Fix a common $d>0$ and pairwise distinct $\lambda_i>0$. Add a private waiting state $i'$ to each $i$. Write $A=I$ for red, $B=I'$ for blue and $\Lambda=\operatorname{diag}(\lambda_i)$. On $A\cup B$ use

$$
H=\begin{pmatrix}Q-dI_m & dI_m\\ \Lambda & -\Lambda\end{pmatrix},
\qquad
Z=1+\sum_i dp_i/\lambda_i,\qquad
\pi_i=p_i/Z,\quad \pi_{i'}=dp_i/(\lambda_i Z).
$$

The rows sum to zero. The red edges retain detailed balance and $\pi_i d=\pi_{i'}\lambda_i$ balances each added edge. Run this chain in stationarity. At each time observe only the color of the current state.

A competing equilibrium model is a stationary time-homogeneous Markov process $X$ on a standard Borel space $S$ with invariant probability $\mu$ and a measurable color map to $\lbrace A,B\rbrace$. Its transition semigroup $P_t$ on real $L^2(\mu)$ is strongly continuous and self-adjoint. This is ordinary reversibility, with no change of state under time reversal. There is no bound on the number of states. All statements about functions and conditional laws are up to stationary null sets.

**Theorem.** Fix any $\tau>0$. Suppose that the joint law of the colors at $0,\tau,\ldots,(4m-2)\tau$ agrees exactly with the constructed law.

1. Every competing equilibrium model has a measurable map $\phi:S\to A\cup B$ respecting the colors and satisfying, for each $s\in A\cup B$, each $t\ge 0$ and every function $f$ on the finite set,

   $$
   \mu(\phi=s)=\pi_s,\qquad P_t(f\circ\phi)=(e^{tH}f)\circ\phi .
   $$

   The map is unique up to $\mu$-null sets. The current value of $\phi(X_t)$ determines the conditional law of its future values even given the full current hidden state. This is a Markov factor. Its finite-dimensional distributions are those of the stationary chain with generator $H$.

   In the right-continuous version of this factor, the probability of staying red on $[0,u]$ is $Z^{-1}e^{-du}$. Conditional on that event the vertex path on this interval has the law of $Q$ started at $p$.
2. Among finite state-emitting hidden Markov models matching this joint law the minimum number of states is $2m$. The lower bound holds without reversibility, even when the current state emits a random color. The dimension of the space of prediction vectors of the constructed process is $2m$ at every such spacing.

The sufficient count $4m-1$ is [Chen's short-block formula](https://github.com/Yuteng-Chen/openrsi-physics-solutions/blob/df20d0bc5238e96afb2a99517884f1068d9b7dab/PC-90064/proof.md#1-extrapolating-a-short-block) evaluated at prediction rank $2m$ and two colors. If the prediction vectors already span after fewer steps, the argument in Section 3 uses that smaller step count. The minimum number of states concerns the particular color law above.

**Proof outline.** The state count uses the [linear span](#2-why-one-spacing-suffices) and a [rank bound across a cut](#6-the-finite-state-lower-bound). For the factor, we [recover transitions between readings](#3-identifying-a-subspace-in-an-arbitrarily-large-model) and transfer [positive operations](#1-a-positive-operation-for-each-waiting-state) to the competitor. They give the [partition](#4-why-the-coordinates-are-a-partition) and its [paths during red](#5-which-motion-occurs-during-red).

**Example.** For the [pentagon](#8-the-pentagon-and-an-exact-finite-rank-certificate) the count gives 19 readings at any positive spacing. The [nine-reading calculation](#why-nineteen-is-a-sufficient-count) uses spacing one. Both windows give the same [reconstruction](#reading-the-pentagon-back-from-the-color-probabilities) there. Two counterexamples keep the observed probabilities and remove either [continuous time](#why-a-reversible-discrete-step-is-insufficient) or [reversibility](#what-changes-without-reversibility). [Section 9](#9-scope-relative-to-earlier-results) compares the scope of earlier work.

## 1. A positive operation for each waiting state

Use the inner product weighted by $\pi$. Write $E_A,E_B$ for the projections that multiply functions by the color indicators, $T_t=e^{tH}$ and $\mathbf 1$ for the constant function. Products act from the rightmost factor. For different colors $C,D$ put

$$
F_{CD}=\lim_{h\downarrow0} h^{-1}E_C T_h E_D=E_C H E_D,\qquad
S_B(t)=\lim_{n\to\infty}(E_B T_{t/n} E_B)^n .
$$

These are limits in finite matrix norm. The second operator vanishes off the blue block. There the single step is $I_m-t\Lambda/n+O(n^{-2})$, so its power tends to $e^{-t\Lambda}$. In particular all the displayed limits use products of transitions, masks and nonnegative scalars. For a blue-supported function the operator $F_{BA}F_{AB} S_B(t)$ is diagonal, with entries $d\lambda_j e^{-t\lambda_j}$.

[Chen, Section 3](https://github.com/Yuteng-Chen/openrsi-physics-solutions/blob/df20d0bc5238e96afb2a99517884f1068d9b7dab/PC-90064/proof.md#labels-with-a-single-direction-of-incoming-transitions) uses the same cross-color derivative to preserve the prediction cone. [Kuang's direct block test](https://github.com/fykuang02/PC-90064/blob/e83ee16f0572f6a0c8faa8e602e8c9d3884b89c5/README.md#a-direct-block-test) also takes the repeated within-color compression to obtain the restricted exponential. Here their product, with the two switches in succession, supplies the factor $\lambda_j$ that makes a chosen room the unique maximizer.

For fixed $i$ choose $t=1/\lambda_i$. The derivative of $u e^{-u/\lambda_i}$ has the sign of $1-u/\lambda_i$ for $u>0$. The maximum is strict, and the distinct rates select exactly $j=i$. Write $\delta_s$ for the indicator of the singleton $s$. Then

$$
\left(\frac{e}{d\lambda_i}F_{BA}F_{AB} S_B(1/\lambda_i)\right)^k E_B\mathbf{1}
\ \longrightarrow\ \delta_{i'},\qquad
d^{-1}F_{AB}\delta_{i'}=\delta_{i} .
$$

This gives every singleton indicator by successive limits of positive operations. In particular the linear span generated by $\mathbf{1}$, the masks and the transitions is the whole $2m$-dimensional space. Positivity of this construction will matter when the indicators are transported to a different model.

For a version with rational arithmetic when the rates are rational, average the same positive operators before iterating. For $u=\lambda_i$ take

$$
D_i=\frac{4u}{d}F_{BA}F_{AB}\int_0^\infty t e^{-ut} S_B(t)\,dt .
$$

The integral is a norm limit of sums with nonnegative coefficients, since $\lVert S_B(t)\rVert\le 1$ and $t e^{-ut}$ is integrable. Integration by parts gives $\int_0^\infty t e^{-vt}\,dt=1/v^2$ for $v>0$. On the blue block the integral is $(uI_m+\Lambda)^{-2}$. The multiplier at $j'$ is

$$
\frac{4u\lambda_j}{(u+\lambda_j)^2}
=1-\left(\frac{u-\lambda_j}{u+\lambda_j}\right)^2 .
$$

Thus $D_i^k E_B\mathbf{1}$ has the same limit. The finite example below uses this selector.

## 2. Why one spacing suffices

Set $T=T_\tau$. For a word $v=c_0\cdots c_j$ let

$$
g_v=E_{c_0} T E_{c_1}\cdots T E_{c_j}\mathbf{1} .
$$

This function gives the probability of the word conditional on the current hidden state, including the current color. Let $V_j$ be the span for words with $j$ steps. Summing over one last letter gives $V_j\subseteq V_{j+1}$. Also $V_{j+1}$ is spanned by $E_C T V_j$ for the two choices of $C$. Each $V_j$ is invariant under both masks since a mask keeps or kills a word according to its first letter.

If $V_{j+1}=V_j$, then $V_j$ is invariant under $T$ by summing over $C$. The operator $H$ is self-adjoint in the weighted inner product. On its finitely many distinct real eigenvalues $\rho$, the numbers $e^{\tau\rho}$ are distinct. Interpolating $e^{t\rho}$ at those numbers expresses every $T_t$ as a polynomial in $T$. This is [Petkov's equation (30)](https://hexagonmath.org/pdf/2611.00658v1#page=12) with the sampling interval set to $\tau$ and the distinct eigenvalues taken from $H$.

For the dimension alone there is a short calculation. The same interpolation, now fitting $\rho$ at $e^{\tau\rho}$, gives invariance under $H$. In the observable-space description of [van Handel, Corollary 6.3, Lemma 6.4 and Remark 6.6](https://arxiv.org/pdf/0708.3412#page=14), substitute $H$ for the signal generator and $E_A,E_B$ for the observation masks. The stabilized subspace contains $E_B\mathbf{1}$ and hence

$$
(-E_BHE_B)^k E_B\mathbf{1}
=\left(0,(\lambda_i^k)_{i=1}^m\right),\qquad 0\le k<m .
$$

These vectors span the blue block. A linear dependence would give a polynomial of degree less than $m$ vanishing at the $m$ distinct rates. Applying the block $H_{AB}=dI_m$ from blue to red gives the red block as well. This calculation allows signed linear combinations. Section 1 gives the additional control of signs needed for a partition.

This blue-block calculation also appears in [Chen, Section 4](https://github.com/Yuteng-Chen/openrsi-physics-solutions/blob/df20d0bc5238e96afb2a99517884f1068d9b7dab/PC-90064/proof.md#arbitrarily-large-conditional-ranks-with-one-incoming-direction). Take two labels, $m$ states per label, positive distinct red weights summing to one and blue weights $\lambda_i$. The blue diagonal block is then exactly $-\Lambda$. In Chen's example the cross-color rates are products of the two endpoint weights, giving rank one. Here $H_{AB}=dI_m$ has rank $m$, so each isolated blue coordinate gives its own red vertex even with arbitrary reversible motion inside red.

Starting with $\dim V_0=2$, growth by at least one at every strict step gives

$$
V_\ell=\mathbb{R}^{2m},\qquad \ell=2m-2.
$$

## 3. Identifying a subspace in an arbitrarily large model

In Sections 3–6 we may use any $\ell$ with $V_\ell=\mathbb{R}^{2m}$ provided that $2\ell+3$ consecutive readings have the required joint law. The general choice is $\ell=2m-2$.

Use tildes for the competing model's masks and its word probabilities, replacing $T$ by $P_\tau$. For words $u,v$ of at most $\ell$ steps and $j=0,1,2$, self-adjointness gives

$$
\langle g_u,T^j g_v\rangle_\pi
=\langle\widetilde g_u,P_{j\tau}\widetilde g_v\rangle_\mu .
$$

Indeed, moving the operators of the left word across the inner product reverses its letters. The resulting probability asks for $u$ in reverse order, then $v$ in forward order with their starting letters $j$ steps apart. For $j=0$ the two starting letters occupy the same time, so a conflict gives zero. For $j=2$ the color in the gap is summed out. Each probability is a marginal of the specified block, by stationarity. The longest placement uses $2\ell+3$ consecutive samples, or $4m-1$ for the general choice.

At $j=0$ equality of Gram matrices gives an isometry $J$ from the target space into $L^2(\mu)$ taking each $g_v$ to $\widetilde g_v$. In detail, the squared norm of any linear combination is the same on both sides, so every relation is respected. The single-letter words show $J\mathbf{1}=\mathbf{1}$, and the starting-letter rule gives $J E_C=\widetilde E_C J$.

Bilinearity gives $J^{\ast}P_{j\tau}J=T^j$ for $j=1,2$. The second step excludes transition components outside the image of $J$. For every $f$,

$$
\lVert P_\tau Jf-JTf\rVert^2
=\langle f,T^2 f\rangle_\pi -2\langle Tf,Tf\rangle_\pi+\lVert Tf\rVert_\pi^2=0 .
$$

This is the equality case of the compression inequality in [Pietrzycki and Stochel, Lemma 3.1](https://arxiv.org/pdf/2103.09964#page=7). With $\Pi=JJ^{\ast}$, the two observed steps give $\Pi P_\tau^2\Pi=(\Pi P_\tau\Pi)^2$ because both sides equal $JT^2J^{\ast}$. It imposes no finite-rank assumption on the competitor.

To pass to all times, each $P_s$ is positive semidefinite as a Hilbert space operator since $P_s=P_{s/2}^2$ with self-adjoint half step. If $Tf=b f$ then $b>0$ and $P_\tau Jf=bJf$. For $k\ge 1$ the operator $R=P_{\tau/k}$ has $R^kJf=bJf$. Factoring $R^k-bI$ shows $(R-b^{1/k}I)Jf=0$. The other factor is a sum of nonnegative powers of $R$ with positive coefficients, including the constant $b^{(k-1)/k}I$, hence has zero kernel. Taking powers gives $P_tJf=b^{t/\tau}Jf$ for every rational multiple $t$ of $\tau$.

For the remaining times put $g=Jf$ and $\varphi(t)=\langle g,P_tg\rangle=\lVert P_{t/2}g\rVert^2$. Contraction makes $\varphi$ nonincreasing, and it equals $b^{t/\tau}\lVert g\rVert^2$ on a dense set of times. Therefore it does so for every $t>0$, and

$$
\lVert P_tg-b^{t/\tau}g\rVert^2
=\varphi(2t)-2b^{t/\tau}\varphi(t)+b^{2t/\tau}\lVert g\rVert^2=0 .
$$

This derives continuity in time on the range of $J$ without using the assumed strong continuity of $P_t$. An eigenbasis now gives

$$
P_tJ=JT_t\qquad(t\ge0).
$$

## 4. Why the coordinates are a partition

An isometry between prediction spaces alone need not preserve products of functions. Here it preserves nonnegativity for the particular limiting procedure of Section 1. Start with $J\mathbf{1}=\mathbf{1}$. Every transition and mask can be passed through $J$ by Section 3. On the competing side these operators preserve pointwise nonnegativity, as do multiplications by positive constants. The nonnegative cone is closed in $L^2(\mu)$. For instance, the norm of the negative part of a limit is at most its distance from any nonnegative approximant. Thus each successive limit in Section 1, applied to the vector already obtained, has nonnegative image. Only convergence on these transported vectors is needed. No derivative or operator-norm limit on the whole competing space is assumed.

For $s\in A\cup B$ set $h_s=J\delta_{s}$. These finitely many functions are nonnegative, pairwise orthogonal and sum to one. Every product $h_sh_u$ for $s\ne u$ is nonnegative with integral zero. Almost everywhere exactly one function equals one and the others equal zero. Taking measurable representatives gives the required map $\phi$ on a set of full measure, with an arbitrary color-respecting assignment on the exceptional set. The masks enforce the colors, $\int h_s\,d\mu=\pi_s$ and $Jf=f\circ\phi$. The intertwining identity is the one claimed.

There is also a finite formula for the map. Choose $2m$ basis words $v_1,\ldots,v_{2m}$ of at most $\ell$ steps from Section 2. Let $G_{sr}=g_{v_r}(s)$, so $G$ is invertible. For a competing state $x$ form two row vectors. Put the $h_s(x)$ in state order into $h(x)$, and the $\widetilde g_{v_r}(x)$ in word order into $\widetilde g(x)$. Then, almost everywhere,

$$
h(x)=\widetilde g(x)G^{-1}.
$$

Indeed, apply $J$ to the columns of $GG^{-1}=I_{2m}$. The inverse can have negative entries. The positivity argument above is what makes the result a row with a single one. This uses the competitor's **conditional** predictions at $x$, while the hypothesis uses **unconditional** probabilities. These conditional probabilities cannot in general be read from one observed word.

By the Markov property, successive conditioning also gives the law at any finite list of future times given the present hidden state. For instance, multiplication by $h_s$ on the range of $J$ is now exactly multiplication by the corresponding singleton indicator on the target. This statement is for each fixed choice of times up to null sets. It does not constrain transitions from every exceptional state.

The readout fixes the meaning of the parts. If $\psi$ is another map to this same labeled chain satisfying the stated conditional identity, multiplication by the color indicators and induction along each basis word give $\widetilde g_{v_r}=g_{v_r}\circ\psi$. Thus its indicator row must also be $\widetilde g(x)G^{-1}$. The maps agree almost everywhere. In particular a finite equilibrium competitor with exactly $2m$ states of positive mass has one state in each part, so its transition matrices agree with the target up to relabeling. A larger competitor can have multiple states in a part, as in Section 8.

**If the partition is already given.** Suppose a specified map $\psi$ already yields the stationary chain with generator $H$ in law. The conditional identity then follows directly in equilibrium. The pullback $J_\psi f=f\circ\psi$ is an isometry by the one-time law. The two-time laws at lags $t$ and $2t$ give $J_\psi^{\ast} P_{jt} J_\psi=T_t^j$ for $j=1,2$. The squared norm in Section 3 then vanishes at lag $t$. For a finite irreducible reversible step this implication from weak to strong lumpability also follows from [Gurvits and Ledoux, Corollary 19(2)](https://www.researchgate.net/profile/James-Ledoux/publication/222531625_Markov_Property_for_a_Function_of_a_Markov_chain_a_linear_algebra_approach/links/5f8b63d3299bf1b53e2f15b8/Markov-Property-for-a-Function-of-a-Markov-chain-a-linear-algebra-approach.pdf#page=19), since a self-adjoint step is normal. Here only two colors are given initially. The positive operations determine the missing partition into $2m$ parts.

### A shorter argument at minimum size

In a competing equilibrium model with exactly $2m$ states of positive mass, one can check the conclusion directly from generator signs. This uses the isometry of Section 3 and the same cross-color product that is diagonalized in the [MIR construction of Bruno, Yang and Pearson](https://www.pnas.org/doi/10.1073/pnas.0409110102).

The isometry $J$ is now onto. The mask identities give $m$ states of each color and two invertible blocks $J_A,J_B$. In ordinary function coordinates the competing transition is $J e^{tH}J^{-1}$. Its derivative at zero is $\widetilde H=JHJ^{-1}$ with nonnegative off-diagonal entries. Conjugating $H_{BA}H_{AB}=d\Lambda=-d H_{BB}$ gives

$$
\widetilde H_{BA}\widetilde H_{AB}=-d\widetilde H_{BB}.
$$

Off the diagonal the left side is nonnegative and the right side is nonpositive. Thus $\widetilde H_{BB}$ is diagonal. Its eigenvalues $-\lambda_i$ are distinct, so $\widetilde H_{BB}J_B=-J_B\Lambda$ allows just one nonzero entry per row of $J_B$. The rows sum to one because $J$ fixes constants. Thus $J_B$ is a permutation matrix. Now $J_A=\widetilde H_{AB}J_B/d$ is nonnegative. Its columns are mutually orthogonal in the stationary inner product. Each row has a single one by the same sum rule, and invertibility makes $J_A$ a permutation as well.

In a larger finite model the displayed identity is guaranteed only on the transported subspace. Individual state indicators can lie outside it, so comparing matrix entries on the whole space would be unjustified. The positive limits in Sections 1 and 4 avoid that step.

## 5. Which motion occurs during red

The finite factor has a version with right-continuous paths and left limits. To see this, restrict the process to nonnegative rational times. Its law there is determined by the finite-dimensional distributions because the index set is countable. A chain of generator $H$ can be run at Poisson times of rate $c=\max_s(-H_{ss})>0$ with step matrix $I_{2m}+H/c$, as the Poisson series gives $e^{tH}$. Its number of changes is finite on each bounded interval almost surely. On the rational skeleton the number of changes is a supremum over finite increasing rational lists, so this property transfers. Taking right limits along rationals defines the required paths. At each fixed time this limit agrees almost surely with the original coordinate by stochastic continuity, since its two-time law is that of the finite chain.

Use this version to discuss whole spells. Conditional on red at time zero the vertex distribution is $p$. Run $Q$ from this distribution with an independent exponential clock of rate $d$. When it rings at vertex $i$, enter $i'$. Wait there at rate $\lambda_i$ and return to $i$. The rates of this construction are exactly $H$. Consequently the probability of staying red throughout $[0,u]$ is $Z^{-1}e^{-du}$, and conditional on this event the vertex process on that interval has the stationary $Q$ law. A fixed initial red vertex gives the same conclusion with $Q$ started there. Red at a finite list of samples allows a blue visit between samples.

The choice of version matters. If the original color paths are right-continuous, agreement at all rational times almost surely makes the two color paths agree everywhere almost surely. Without path regularity, take the stationary finite chain and independently choose $U$ uniform on $[0,1)$. At times $U+k$ for integers $k\ge0$, replace the state at that instant only by $1'$. Each fixed-time variable is unchanged almost surely. The deterministic-time Markov property still holds, even with $U$ given, since it is independent of the original chain. All finite-dimensional laws and the semigroup are unchanged. Yet the modified paths are never red throughout $[0,1]$. The whole-spell conclusion concerns the right-continuous version.

## 6. The finite state lower bound

Take all words of $\ell$ steps as both row and column indices. The matrix of probabilities for a reversed row word ending at the center and a column word starting there is their Gram matrix in the target. Its rank is $2m$ by Section 2 and positivity of every $\pi_s$. Equivalently the future and reflected past vectors span $2m$ dimensions. Even for a cut **between** samples the matrix $\langle g_u,Tg_v\rangle_\pi$ has this rank because $T$ is positive definite.

This disjoint matrix is a block of the usual Hankel matrix of word probabilities, with its rows permuted by reversing the row words. See [Schönhuth, equation (6.3)](https://arxiv.org/pdf/1101.3712#page=15). The bound on its rank is the elementary direction of [Proposition 3.8](https://arxiv.org/pdf/1101.3712#page=8) and [Theorem 6.6](https://arxiv.org/pdf/1101.3712#page=16). We give the finite-block argument since agreement beyond the given window is not assumed.

The latter matrix uses $2\ell+2=4m-2$ samples with the general choice of $\ell$. In a state-emitting hidden Markov model the hidden states form a Markov chain. Conditional on their path, the colors are independent draws with each distribution specified by the corresponding state. Given the hidden state $Y$ at the last sample of the first block, the two blocks are independent. For $k$ possible hidden states and left and right word events $L_u,R_v$,

$$
\Pr(L_u\cap R_v)=\sum_{z=1}^k\Pr(L_u,Y=z)\Pr(R_v\mid Y=z).
$$

A term of zero weight can be omitted. This factors the joint matrix through $k$ coordinates. No reversibility is required of this model. The rank cannot exceed $k$. The sampled target itself attains $k=2m$.

This explains the use of disjoint blocks for stochastic emissions. A one-state machine emitting independent fair colors has rank one across the cut. If the two single-letter words shared one reading instead, their joint matrix would be $\operatorname{diag}(1/2,1/2)$, of rank two. The shared random draw destroys the conditional independence. In Section 3 the color is a function of the state, so the shared letter is fixed under conditioning.

## 7. A boundary of the construction

If all return rates equal a common $\lambda$, the two color classes have constant total rates to the other class. Indeed $H$ sends any function constant on each color to a function of the same kind, acting there by the two-state generator with off-diagonal rates $d,\lambda$. Exponentiation preserves this subspace, as do the masks. With the induced stationary law this gives every color probability, for every $Q$. For $m>1$ the resulting two-state model cannot carry a partition into $2m$ parts of positive mass. This disproves the unrestricted statement with no separation assumption on the return rates.

## 8. The pentagon and an exact finite rank certificate

Take the five vertices in cyclic order with rate one from each to each neighbor, $p_i=1/5$, $d=1$ and $\lambda_i=i$ for $1\le i\le5$. Then $Z=437/300$. The five red masses are each $60/437$. In order, the blue masses have numerators $60,30,20,15,12$ over $437$. The largest multiplier away from the selected room is $80/81$, attained by the pair of rates $4,5$. Indeed among unequal rates the smallest value of $|i-j|/(i+j)$ is $1/9$.

Here $\ell=8$, so the theorem applies to $19$ consecutive observations. Nevertheless **no finite color string identifies a vertex at a red reading**. All entries of $T_\tau$ are strictly positive for every $\tau>0$ by connectedness and the Poisson construction in Section 5. Fix a compatible vertex at that reading, and choose any states of the required colors at the other readings. Their joint probability is a positive initial mass times a product of positive transition probabilities. The argument works for each of the five red vertices.

This also explains why Section 1 uses arbitrarily small time gaps. Put $T=T_\tau$ and $\alpha=\min_{s,t}T_{st}>0$. For any two starting states $x,y$ of the same color and any grid word $v$, one has $g_v(x)\ge\alpha g_v(y)$. For a matching first letter and a nonempty suffix with vector $f$, the two values are entries of $Tf$, between $\alpha\sum_s f(s)$ and $\sum_s f(s)$. Single letters and mismatched first letters satisfy the inequality directly. It persists under nonnegative linear combinations and limits, so no such operations on these fixed-grid predictions alone can produce a singleton indicator. Interpolation recovers the extra transitions before taking positive limits.

For a separate finite certificate choose $\tau=1$ and write $T=e^H$. Take five words starting in each color,

$$
A B^k\quad(k=1,2,4,6,8), \qquad B^k\quad(k=1,3,5,7,9).
$$

Here powers mean repeated letters at consecutive samples. Choose odd total lengths $1,3,5,7,9$ to cover the available range. After the first letter use only blue. For a red start replace the length-one word by $AB$ to include a switch in every such word. Form the matrix $G$ with the ten conditional word vectors as columns, red first. It is block diagonal because of the initial letter. This is a concrete choice for the matrix in Section 4, once invertibility is verified below. To make an observable matrix $M$, put the starting letters of the row and column at times $8$ and $10$. Read the row backwards from time $8$ and the column forwards from time $10$. Marginalize every unused sample, including time $9$. All entries of $M$ are therefore sums of probabilities of length-$19$ words. As in Section 3,

$$
M=G^{\mathsf{T}}\operatorname{diag}(\pi) T^2 G .
$$

For instance, take the row $AB^8$ and the column $B^9$. In chronological order the row ends with red. An overlapping start for the column is impossible. One step apart the joint event is $B^8AB^9$, using 18 readings. Two steps apart the matrix entry is

$$
M_{AB^8,B^9}=\Pr(B^8 A A B^9)+\Pr(B^8 A B^{10}).
$$

These are the only two complete records for this entry. They differ at time 9.

The matrix $\operatorname{diag}(\pi) T^2$ is positive definite, since $T$ is self-adjoint in the weighted space and invertible. The two diagonal blocks of $G$ have absolute determinants greater than $10^{-16}$ and $10^{-13}$, respectively. The following rational procedure verifies these inequalities. A second calculation evaluates all $100$ observable entries and bounds the determinant directly,

$$
10^{-94}<\det M<10^{-93}.
$$

Both calculations use the same generator and stationary weights. The second uses another series for $e^H$ and forward probabilities throughout, without factoring $M$ through $G$. Thus this specific matrix of observable probabilities has rank ten. Conditioning on the hidden state at time $9$ gives the finite-model lower bound directly.

### Enclosures used in the calculation

For the pentagon generator $H$ take $a=5$, $C=H+aI$. Then $C$ is nonnegative and every row sum is $a$. For the scalar generator with killing $H=[-1]$ take $a=1$. In both cases the row sums of $C^j$ are at most $a^j$. Set $n=125$ and

$$
S=\sum_{j=0}^n \frac{n!}{j!} C^j,\quad
f=\sum_{j=0}^n \frac{n!}{j!} a^j,\quad
b=\frac{a^{n+1}}{n+1}\frac{n+2}{n+2-a}.
$$

The omitted part in each entry and in the scalar sum is bounded by $b$ because successive tail terms have ratio at most $a/(n+2)$. Hence every entry of $e^H$ is between $S_{ij}/(f+b)$ and $(S_{ij}+b)/f$. All masks and conditional-word recursions have nonnegative entries, so applying the lower and upper matrices separately encloses every column. For each block of $G$, expand the determinant over permutations. Subtract the upper bounds for the negative terms to obtain a lower bound and reverse the choices for the upper bound.

The scalar estimate is also used in [Qian's verifier for reflected scores](https://github.com/QingyunQian/OpenProblemHunter/blob/5c720eba028e118766236a500a5cc1a7a7327ecf/verifiers/PC-090064/verify.py#L131-L163). Put $N=n$ and $x=a$ in its transition routine. At the last term its weight is $a^n/n!$ and its normalizer is $f/n!$, so the returned tail bound is exactly $b/f$. Here the entrywise bounds on the numerator and denominator allow signed determinants and changes of coordinates to be enclosed as well.

For the chronological calculation use a second bound, retaining the signs of the original generator. Let $N=200$. Put $L_0=I_{10}$ and $L_j=jL_{j-1}+H^j$ for $1\le j\le N$. Then $L_N/N!$ is the Taylor polynomial of $e^H$. Taylor's formula with integral remainder gives

$$
e^H-\frac{L_N}{N!}
=\int_0^1 \frac{(1-t)^N}{N!}\,H^{N+1}e^{tH}\,dt .
$$

In maximum absolute row sum norm, $H$ has norm ten and $e^{tH}$ has norm one because it is stochastic. Each entry therefore has error at most $10^{N+1}/(N+1)!$, less than $2^{-400}$. Round both bounds outwards to multiples of $2^{-400}$. The lower endpoints remain positive. Also round the bounds from the nonnegative series to the same grid. The two sets of bounds intersect for each transition probability.

To check all three placements from Section 3, take the same row and column words with their starts now at $8$ and $8+j$ for $j=0,1,2$. Write $M_j$ for each joint matrix, so $M_2=M$. For $j=0$ exactly $2\cdot5^2=50$ of the ordered pairs give contradictory colors at the same time. These entries vanish. For the remaining events use the signed Taylor bounds. For each pair of words start a row vector at $\pi$ and read the $19$ positions in chronological order. At a specified position zero out entries of the wrong color. Leave the vector unchanged at an unspecified position. Between each pair of positions multiply by the transition matrix. Summing at the end gives the required marginal probability. Again all operations preserve the bounds. For each $j$ also evaluate the product $G^{\mathsf{T}}\operatorname{diag}(\pi)T^jG$ by the two endpoint recursions with the nonnegative series bounds. In this computation the weights are in units of $1/437$. Conditional words of length $a$ have denominator $2^{400(a-1)}$. Scaling each column to denominator $2^{400\cdot 8}$ and the final product to denominator $437\cdot 2^{400\cdot18}$ gives the same denominator as the chronological calculation. For all $300$ entries the two intervals overlap and their combined span is less than $10^{-110}$. This checks the implementation. The exact identities follow from reversibility as in Section 3.

**Direct sum over all records.** A further check uses all $2^{19}=524288$ strings with the central sample at time $9$. Write each string as $\operatorname{rev}(u)c v$ for nine-letter words $u,v$ and a center color $c$. The words are read outwards from the center, excluding the center itself. Given the central state, the two sides are independent and reversibility gives them the same conditional prediction rule. For $r_w=Tg_w$ this yields

$$
\Pr(\operatorname{rev}(u)c v)=\sum_{s\in c}\pi_s r_u(s)r_v(s).
$$

Here $s\in c$ means that state $s$ has color $c$. To compute lower bounds, start with $r_{\mathrm{empty}}=\mathbf 1$ and prepend a letter $a$ by $r_{aw}=T E_a r_w$. Take the lower transition bounds from the nonnegative series. Round them and each new vector down to multiples of $2^{-440}$. All operations preserve lower bounds. The products and sums in the display use exact integers with denominator $437\cdot 2^{880}$.

The sum of these lower bounds falls short of one by less than $10^{-124}$. The shortfall bounds the error in **any** sum over a subset of the records, since every omitted contribution to the mass is nonnegative. For the row event, match the beginning of $u$. For the column event, match from offset $j$ in the sequence consisting of the initial letter of $u$, then $c$, then $v$. This compares the starts at $8$ and $8+j$ without using the chronological routine to place the words. For the $300$ joint events, the ten individual word probabilities and all $512$ nine-letter prefixes, the resulting intervals lie inside the chronological bounds. Contradictory specifications are checked as exact zeros.

**Determinant calculation.** Use only the forward bounds for $M_2$, rounded outwards to the same $2^{-400}$ grid.

To enclose the signed determinant efficiently, for each subset $U$ of columns take the minor using the first $|U|$ rows and the columns of $U$ in increasing order. The empty minor is one. Expand along the last row. The sign for column $j\in U$ is $(-1)^{|\lbrace k\in U:k>j\rbrace|}$, and its smaller minor uses $U\setminus\lbrace j\rbrace$. Enclose each product by the smallest and largest of the four products of endpoints, since minors can be negative. With denominator $2^{400|U|}$ throughout that level, integer addition and subtraction suffice. [The script](check.py) verifies both strict determinant bounds by cross multiplication. No numerical rank tolerance is used.

One can check the scale of the determinant separately. In the target, $T$ has eigenvalues $e^\rho$ with $\rho$ running over the eigenvalues of $H$ with multiplicity. Thus $\det T=e^{\operatorname{tr} H}$. The five red exit rates are three each and the blue exit rates sum to fifteen, so $\operatorname{tr} H=-30$. Therefore

$$
\det M=(\det G_A\det G_B)^2\left(\prod_s\pi_s\right)e^{-60},
$$

where $G_A,G_B$ are the two blocks of $G$. The script combines the two block enclosures with the bound on $e^{-1}$ raised to the sixtieth power. The interval from this formula and the interval from the forward calculation overlap. Both certify that $10^{94}\det M$ rounds to $4.671049652160$ at twelve decimal places.

For the same spacing, the event of red at all samples has probability $\pi^{\mathsf{T}}E_A(T E_A)^{18}\mathbf{1}$. Continuous red throughout $[0,18]$ has probability $(300/437)e^{-18}$ by Section 5. Both are evaluated by the above enclosures. The script prints a decimal only when both endpoints give that rounding.

### Reading the pentagon back from the color probabilities

The calculation can also run in reverse. In the pentagon take the ten words just certified at spacing one. The algebra works for the entire construction in the theorem at a known spacing $\tau>0$. It recovers the forced chain. A larger competitor may still have more hidden states than this chain.

**Choosing words from the observations.** Fix $m$ as in the theorem. When no basis is specified, form the $j=0$ matrix of Section 3 for all words of $\ell+1$ letters. Use $\ell=2m-2$ or any shorter length in steps already known to give the full span. The two diagonal blocks for the starting colors have rank $m$ each by Section 2. In each block begin with an empty list. Consider the words in any fixed order and retain a word if adding it keeps the corresponding principal determinant strictly positive. This test uses only marginal probabilities. Since the matrix is a Gram matrix, it retains precisely the columns independent of those already selected, and ends with $m$ words per color.

List the $2m$ selected words with red starts first. The inputs are the three observable matrices $M_0,M_1,M_2$ for these words and their stationary probabilities $b$ as a column. Order the vertices and their rooms by increasing return rate. This fixes a convention for the output labels. Apply the same ordering to the target in the derivation. The first step uses [Chen's symmetric representation](https://github.com/Yuteng-Chen/openrsi-physics-solutions/blob/df20d0bc5238e96afb2a99517884f1068d9b7dab/PC-90064/proof.md#2-a-symmetric-representation-with-positive-fractional-time-words) in an orthonormal basis. We then identify the rooms.

Set $W=M_0^{-1/2}$, the symmetric positive definite inverse square root, and compute

$$
z=Wb,\qquad S=W M_1 W,\qquad L=\frac{1}{\tau}\log S .
$$

The logarithm acts on each eigenspace by the real logarithm of its eigenvalue. To justify the formulas, take $T=e^{\tau H}$ and $G$ for the chosen words as in Section 4. Write $D=\operatorname{diag}(\pi)$ and $O=D^{1/2}GW$. Since $G^{\mathsf T}DG=M_0$, the matrix $O$ is orthogonal. It respects the two colors because $G$ and $W$ are block diagonal. Also $b=G^{\mathsf T}\pi$, so

$$
z=O^{\mathsf T} D^{1/2}\mathbf 1,\qquad
S=O^{\mathsf T}D^{1/2}T D^{-1/2}O,\qquad
L=O^{\mathsf T}D^{1/2}H D^{-1/2}O .
$$

The second identity makes $S$ symmetric positive definite and justifies the third by diagonalizing the symmetric generator in these coordinates. The two-step check is $W M_2 W=S^2$. In Section 3, after orthonormalizing the words by $W$, the difference of the two sides is the Gram matrix of the components of one-step predictions perpendicular to their original space. Knowing a matrix for the projected step alone does not exclude these components.

The eigenvalues of $-L_{BB}$ are the return rates. List them in increasing order. For a corresponding unit eigenvector $v_i$ set $b_i'=v_i(v_i^{\mathsf T}z_B)$. This removes the arbitrary sign of $v_i$. Read $d$ from $L_{AB}z_B=d z_A$ by taking the inner product with $z_A$ and dividing by its nonzero squared norm. Set $a_i'=L_{AB}b_i'/d$. Extend $a_i'$ by zero on blue and $b_i'$ by zero on red. Put these columns in a matrix $C$, red first.

Indeed $-L_{BB}=O_B^{\mathsf T}\Lambda O_B$. Its eigenvalues are distinct, so the projected blue vector is exactly $O^{\mathsf T} D^{1/2}\delta_{i'}$ after extension. Applying the red-to-blue block to it gives $d$ times $O^{\mathsf T} D^{1/2}\delta_i$. Summing over the rooms gives the formula for $d$. Thus $C=O^{\mathsf T}D^{1/2}$ and

$$
C^{\mathsf T}z=\pi,\qquad C^{-1}LC=H,\qquad WC=G^{-1}.
$$

The first two identities recover the stationary probabilities and rates. In particular $Q=H_{AA}+dI_m$ and $p_i=\pi_i/\sum_{j\in A}\pi_j$. The factor $1/\tau$ in the logarithm uses the physical duration of a step. If the duration is left unspecified, multiplying all rates by a positive constant and dividing $\tau$ by that constant leaves the sampled law unchanged. The last identity gives the readout of Section 4. It still takes a competing state's conditional predictions as input. The signed changes of coordinates do not replace the positivity proof.

The offline script evaluates these formulas for the pentagon at spacing one using midpoints of the chronological enclosures and 120-digit decimal arithmetic. Symmetric eigenproblems use Jacobi rotations, stopping when the largest absolute off-diagonal entry is below $10^{-100}$. The routine receives no target rates or masses. Its two-step residual is checked numerically at tolerance $10^{-70}$. The determinant certificates and algebraic identities do not depend on a numerical eigensolver.

**Checking the returned numbers.** The script treats every returned decimal as an exact rational number. It compares each recovered rate and mass to its specified value by rational subtraction, with absolute error below $10^{-70}$. To check the inverse, write $X$ for the returned approximation of $WC=G^{-1}$. Use the nonnegative series bounds to enclose every entry of $G$ from the conditional-word recursion. In multiplying by $X$, exchange lower and upper endpoints whenever a coefficient is negative. Let $\epsilon$ be the largest row sum of the entrywise upper bounds on $|I-GX|$. With $\lVert\cdot\rVert_\infty$ denoting the maximum absolute row sum, the script verifies

$$
\lVert I-GX\rVert_\infty\le\epsilon<10^{-70},\qquad
\lVert X-G^{-1}\rVert_\infty
\le\frac{\lVert X\rVert_\infty\epsilon}{1-\epsilon}<10^{-60}.
$$

The second inequality follows by expanding $G^{-1}=X\sum_{k\ge0}(I-GX)^k$. The checks cover the 19-reading basis, the nine-reading basis below and the frozen example. For any exact qualifying competitor the ten conditional probabilities in $\widetilde g(x)$ each lie in $[0,1]$. Using $X$ in place of $G^{-1}$ in Section 4 changes each output coordinate by less than $10^{-59}$. Rounding to the nearest integer therefore recovers the exact part almost everywhere, given those conditional probabilities exactly. These bounds check the computed matrices for the stated inputs. They give no tolerance for errors in estimating the input law.

The script also holds $X$ from the 19-reading walk fixed and computes conditional word probabilities separately in the equilibrium split and discrete rotation below. For the split it uses the same nonnegative series on eleven states. For the rotation it encloses the signed change of coordinates entry by entry. In each case multiplying the resulting conditional rows by $X$ gives maximum absolute row-sum error below $10^{-70}$ relative to the merging matrix or the signed rotation, respectively. The negative entry of the rotation survives this error bound.

**A check with no walk.** Set $Q=0$, keeping the same masses, entry rate and return rates. The process is now a stationary mixture of five disconnected vertex-room pairs. Each pair has its own transition matrix at spacing one,

$$
\begin{pmatrix}1-c_i&c_i\\ \lambda_i c_i&1-\lambda_i c_i\end{pmatrix},
\qquad c_i=\frac{1-e^{-(1+\lambda_i)}}{1+\lambda_i}.
$$

This follows by exponentiating the two-state generator, whose square is $-(1+\lambda_i)$ times itself. The script evaluates these probabilities separately and reverses the order of the basis words within each color before passing the moments to the same readout. The recovered room rates and masses stay fixed. The five red edges disappear.

The matrix $G$ is invertible also in this check. Write $q_i=1-\lambda_i c_i$. These numbers are positive and distinct, since both $\lambda/(1+\lambda)$ and $1-e^{-(1+\lambda)}$ increase strictly in $\lambda>0$. The blue words yield the powers $0,2,4,6,8$ of $q_i$, giving a Vandermonde matrix in $q_i^2$. The red words yield $c_i$ times the powers $0,1,3,5,7$ of $q_i$. A nonzero polynomial using only these powers cannot have five distinct positive roots. Its derivative would have at least four distinct positive roots by Rolle's theorem, yet is a polynomial of degree at most three in the squared variable. A zero derivative would leave a constant. Thus the same exact formulas apply.

### Why nineteen is a sufficient count

For this same pentagon at $\tau=1$, a necessity claim for nineteen would be false. Use **all** sixteen words of four letters. For each $C=A,B$, let $W_C$ have five rows indexed by states of color $C$ and eight columns indexed by all words starting in $C$ with three further letters. The entries are the conditional word probabilities from Section 2. Applying the nonnegative series bounds to the two row Gram matrices gives

$$
2\cdot10^{-17}<\det(W_A W_A^{\mathsf{T}})<3\cdot10^{-17},
$$

$$
10^{-14}<\det(W_B W_B^{\mathsf{T}})<2\cdot10^{-14}.
$$

For a direct check, each entry of $W_C$ uses three transitions. The Gram entries are sums of eight nonnegative products and their determinants are signed sums over permutations of five columns. If $D_0$ is the common transition denominator, a common denominator for each determinant is $D_0^{30}$. These are Gram matrices of the **rows** in ordinary Euclidean coordinates, used solely to certify the span.

Both ranks are five. The two supports are disjoint, so $V_3$ is the full ten-dimensional space. Applying Section 3 with $\ell=3$ gives $2\cdot3+3=9$ consecutive samples for the factor at this spacing. Section 6 also gives the state lower bound within this window.

**Check from the nine-reading law alone.** Compute enclosures for all $2^9=512$ string probabilities with the signed Taylor series and chronological rule. Each uses eight steps, so their common denominator is $437\cdot 2^{400\cdot 8}$. Pass just this list and its denominator to the short-window calculation. For each pair of four-letter words put their starting letters at $3$ and $3+j$, $j=0,1,2$. Sum over all completions at unspecified positions in the nine-letter record and round the bounds outward to multiples of $2^{-400}$. At $j=0$ the block for color $C$ is $W_C^{\mathsf T}D_C W_C$, where $D_C$ is diagonal with the individual stationary masses on $C$. These are inner products of the columns, unlike the row calculation above. For each color, all $56$ choices of five out of eight words have strictly positive Gram determinant by the signed minor recursion above. In particular any such choice yields a basis in that color.

Use the first five in lexicographic order in each color, taking $A$ before $B$. The suffixes after the initial letter are $AAA,AAB,ABA,ABB,BAA$. For these ten words write $M_j^{(9)}$ for the resulting observable matrices. The same determinant calculation gives

$$
10^{-77}<\det M_2^{(9)}<10^{-76}.
$$

Here the two words occupy positions zero through three and five through eight, with position four summed out. This is a rank-ten certificate directly from the short law. The script also takes the ten word means from that law by summing out the last five positions. Using only these means and $M_j^{(9)}$ in the inverse formulas recovers the same masses and generator in the decimal check. The calculation tests one spacing and proves sufficiency, leaving the shortest possible window undetermined.

### What the spell lengths explain on their own

An ordinary explanation of the visible information is a mixture of exponential waiting times. To specify how spells are sampled, use the stationary flux into blue. Entry into room $i'$ has rate $\pi_i d$, so the vertex of a randomly selected entry, weighted by these fluxes, has distribution $p$. Sampling a blue room at a stationary time instead would bias the weights toward longer visits.

Let $s,t,u>0$ be the lengths of that blue spell, the next red spell and the following blue spell. In the constructed chain their joint density is

$$
d e^{-dt}\sum_{i,j} p_i
  \lambda_i e^{-\lambda_i s} (e^{tQ})_{ij} \lambda_j e^{-\lambda_j u}.
$$

Indeed blue returns to its own vertex. During red, the independent entry clock of Section 5 rings at $t$ with density $d e^{-dt}$. At that time the vertex has transitioned according to $e^{tQ}$. A single blue duration has density $\sum_i p_i\lambda_i e^{-\lambda_i s}$ and a single red duration has density $d e^{-dt}$. Neither depends on the edges of $Q$ when $p$ is fixed. Even a pair of adjacent spells has density equal to the product of its marginals. Integrating over $u$ uses $e^{tQ}\mathbf{1}=\mathbf{1}$ and leaves the blue-red product. Integrating instead over $s$ uses $p^{\mathsf{T}}e^{tQ}=p^{\mathsf{T}}$ and leaves the red-blue product. The three-spell density retains the missing information. For distinct rates the exponentials are linearly independent, as seen by multiplying a vanishing linear combination by the inverse of the slowest exponential and letting time go to infinity, then repeating. Applying independence in $s$ and $u$ recovers the coefficients $p_i(e^{tQ})_{ij}$ from the density after the common clock and known rates are removed.

One can even integrate out the intervening red duration. Let $S,U$ be the two successive blue durations. The transition matrix for the room numbers at successive blue entries is

$$
R=\int_0^\infty d e^{-dt}e^{tQ}\,dt=d(dI_m-Q)^{-1}.
$$

Multiplying the integral by $dI_m-Q$ verifies the equality by integrating the derivative of $-e^{-dt}e^{tQ}$ and then multiplying by $d$. The boundary at infinity vanishes because $e^{tQ}$ is stochastic.

To compare ranks, use the basis of distinct exponentials $e^{-\lambda_i s}$ in blue and $e^{-dt}$ in red. For a blue spell and the next red spell the coefficients form a single nonzero column with entries $dp_i\lambda_i$. Its rank is one. For the joint density of $S,U$ the coefficients of $e^{-\lambda_i s-\lambda_j u}$ form the matrix

$$
K=\Lambda\operatorname{diag}(p)R\Lambda .
$$

The rank is $m$ because all factors are invertible. This is a concrete instance of [Flomenbom and Silbey's equation (A2)](https://arxiv.org/pdf/q-bio/0703013#page=17), with $R$ supplying the probabilities of returning through each vertex after the intervening spell. Within the constructed family the single-spell densities already give $d$ and the pairs $(\lambda_i,p_i)$ up to ordering, by the same independence of exponentials applied to the union of two candidate rate lists. The joint density of $S,U$ then gives $K$, hence $R$ and $Q=d(I_m-R^{-1})$. This recovery uses complete durations measured at entries.

For $d=1$ in the pentagon, $R$ is circulant with first row $(5,2,1,1,2)/11$. Direct multiplication by $I_5-Q$ gives the identity. Put $z_i=\lambda_i/(\lambda_i+1)$, the conditional mean of $e^{-S}$ upon entering room $i'$. Then

$$
\mathbb E[e^{-S-U}]=z^{\mathsf{T}}\operatorname{diag}(p)Rz
=\frac{20161}{39600}.
$$

Compare with the same rooms, entry rate and uniform $p$ but with $Q=0$. This freezes the vertex, so $R=I_5$. Both adjacent spell densities stay unchanged, yet this expectation becomes $9329/18000$, larger by $907/99000$. The frozen law mixes all five starting vertices in the stationary ensemble. One trajectory of that law remains at a single vertex and its room.

**Can six states imitate the pentagon?** Try the alternating-renewal construction in the [proof of Theorem 9 of *An architecture-independent dissipation floor for alternating-renewal observations*, candidate version 1.1](https://github.com/ipitchford/hidden-dissipation-floor/blob/v1.1.0-candidate/PAPER.tex#L416-L431). Take one red component of rate $d$ and blue components with weights $p_j$ and rates $\lambda_j$. Use a single red state $a$ and the $m$ rooms, with rates $a\to j'$ equal to $dp_j$ and $j'\to a$ equal to $\lambda_j$. Give $a$ mass $1/Z$ and keep the original blue masses. Both flows on edge $a,j'$ are $dp_j/Z$.

The red state is a [gateway in both directions in the terminology of Flomenbom and Klafter](https://arxiv.org/pdf/q-bio/0501029#page=7). Its exponential holding time is independent of its exit choice, which selects a fresh room with law $p$ at each visit. All complete durations at successive switches are independent. This reproduces the same single and adjacent duration laws. But $R$ now has every row equal to $p^{\mathsf T}$. Thus $K=(\Lambda p)(\Lambda p)^{\mathsf T}$ has rank one. In the six-state comparison the mean of $e^{-S-U}$ is $(\sum_i p_i z_i)^2=5041/10000$, strictly below the pentagon value. Section 6 already rules out a six-state match on the prescribed grid without observing any durations.

These comparisons use complete durations measured from one switch to the next. Sections 1–4 require no knowledge of spell lengths or of the competing model's graph.

### Why a reversible discrete step is insufficient

Keep the same unit spacing and the same ten states. If an equilibrium competitor is required to be reversible **only in discrete time**, even a strictly positive transition matrix with strictly positive eigenvalues need not carry the sampled chain as a conditional factor.

Let $U$ act on the first three red coordinates by the following matrix, and by the identity elsewhere.

$$
\frac{1}{10101}
\begin{pmatrix}
10100 & -100 & 101 \\
101 & 10100 & -100 \\
-100 & 101 & 10100
\end{pmatrix}.
$$

These are cyclic shifts of $(a(a+1),-a,a+1)/(a^2+a+1)$ with $a=100$. The rows have sum one, norm one and zero mutual inner products. Increasing $a$ brings the matrix close to the identity, so strict positivity of the transformed transition matrix is possible. The red masses are equal, hence $U$ commutes with $\operatorname{diag}(\pi)$ and both masks. It fixes $\mathbf 1$ and $\pi$.

Set $T'=U T U^{\mathsf T}$. It has row sums one, is reversible for $\pi$ and has the same positive eigenvalues as $T$. To check entrywise positivity, use the transition bounds above. In each sum $\sum_{k,l}U_{ik}U_{jl}T_{kl}$ take the lower endpoint of $T_{kl}$ for nonnegative coefficients and the upper endpoint for negative ones. The resulting lower bounds all exceed $1/1000$. Thus $T'$ is a valid discrete transition.

All conditional word vectors transform to $Ug_v$, by cancellation between consecutive factors and commutation with the masks. Their stationary probabilities are unchanged. This works for words of every length. A color-respecting map giving the conditional factor at the grid times would have a matrix $C$ with one entry one in each row and all others zero. Applying the map to the ten basis words gives $CG=UG$. Since $G$ is invertible, this would require $C=U$, impossible because $U$ has a negative entry. The grid isometry of Section 3 is exactly $U$, and the first coordinate of $U\delta_2$ is negative.

Where does the continuous-time argument exclude this example? A reversible generator for $T'$ would have to be $U H U^{\mathsf T}$. Indeed its eigenvalues would be real, so on each eigenspace of $T'$ the generator must act by the logarithm of the corresponding eigenvalue. This is the test in [Jia, Theorem 1 and Lemma 4](https://arxiv.org/pdf/1605.03502#page=5). The red-to-blue block of this logarithm is the red block of $U$ since $H_{AB}=I_5$. Its entry from $1$ to $2'$ is $-100/10101$. It cannot be a jump rate.

One can see the obstruction after just six halvings. By the root argument of Section 3 the equilibrium step of length $t=1/64$ would be $U e^{tH}U^{\mathsf T}$. Write $q_i(t)=(e^{tH})_{i,2'}$ for the original probability of being in room $2'$ from vertex $i$. For $i=1,3$ let $r_i(t)$ be the probability of being at either $2$ or $2'$. The only entries into this pair are from $1$ and $3$, each at rate one. Their total inflow is at most the sum of the two state probabilities. Therefore $r_i'(t)\le 1$ and $q_i'(t)\le r_i(t)$. Both start at zero, giving $q_i(t)\le t^2/2$. From $2$, the event of exactly one jump to $2'$ gives

$$
q_2(t)\ge\int_0^t e^{-3s}e^{-2(t-s)}\,ds\ge t(1-3t).
$$

The rightmost rotation fixes the blue column. At $t=1/64$ the proposed entry thus satisfies

$$
(U e^{tH}U^{\mathsf T})_{1,2'}
=\frac{10100 q_1(t)-100 q_2(t)+101 q_3(t)}{10101}
\le\frac{10201t^2/2-100t(1-3t)}{10101}<-\frac{1}{50000}.
$$

The script checks this bound separately using the nonnegative series for $H/64$ with the same shift five and order 125. This rules out a reversible interpolation of the particular matrix $T'$. Its color law still has the original continuous-time realization $H$.

The similarity itself is a familiar mechanism for states with identical outputs. In the column convention of [Weiss and Nadler, equation (9)](https://proceedings.mlr.press/v37/weiss15.pdf#page=4) take the transition matrix $T^{\mathsf T}$ and change of basis $U^{-1}$, giving $(T')^{\mathsf T}=U T^{\mathsf T}U^{-1}$. They mix two states with the same output. [Bruno and Pearson](https://pubmed.ncbi.nlm.nih.gov/17147480/) describe similarities preserving detailed balance in continuous time in terms of orthogonal matrices. Here an orthogonal change on three equally weighted red states preserves both detailed balance and the masses for the sampled transition. The negative logarithm entry is what prevents this change from producing another continuous-time equilibrium realization.

### What changes without reversibility

The ten-state lower bound holds for nonequilibrium competitors as well. The conditional factor assertion can fail even if the colors agree at **every** finite list of times. Here is one such competitor for this pentagon.

Split red vertex $1$ into red copies $x,y$, each with mass $30/437$. Both have the original rates out of $1$ with no edge between them. Divide each unit rate into $1$ between the copies. Keep the remaining rates and masses. Write $w$ for these masses and $C$ for the matrix pulling back a function on the ten states under the map merging the copies. Any such split has generator $L$ satisfying

$$
w^{\mathsf{T}}C=\pi^{\mathsf{T}},\qquad LC=CH
$$

by the sums of each row into each part. The second identity gives $e^{tL}C=Ce^{tH}$ by the exponential series.

**Equilibrium comparison.** Split every incoming rate equally. The forward and backward stationary flows on each split edge are both half of their original values. Detailed balance holds and the merging map gives the required factor. This illustrates the readout in Section 4. Since the color masks commute with pullback, the conditional word matrix in these eleven states is $\widetilde G=CG$. Thus $\widetilde G G^{-1}=C$ recovers the parts, including a part with two distinct states.

**Unequal arrivals.** Give the two copies shares $(3/4,1/4)$ of the rate from $1'$, shares $(1/4,3/4)$ from vertex $2$, and shares $(1/2,1/2)$ from vertex $5$. Each source has mass $60/437$. Relative to the equal split this transfers stationary flow $15/437$ from the edge $1'\to y$ to $1'\to x$ and exactly the opposite amount from $2\to x$ to $2\to y$. Each copy receives flux $(60/437)(3/2)$ and sends flux $(30/437)3$. Every other state retains its total stationary inflow and outflow. Thus $w$ is invariant for this generator $L$ too. The merging identity still gives the stationary law of $H$.

Now use the **time reversal** of $L$ as the competitor. Its rates are $L_{ab}^{\ast}=w_bL_{ba}/w_a$. Indeed exponentiation gives the same formula for transition matrices, so in a stationary path probability the mass ratios telescope and reverse the order of visits. Merging copies commutes with reversing any such list of visits. Since $H$ is reversible, merging the reversed process still gives the stationary law of $H$ and hence the same color law.

From $x$ and $y$ in the reversed process, however, the total rates to blue are $(60/30)(3/4)=3/2$ and $(60/30)(1/4)=1/2$. A color-respecting factor satisfying the theorem would give rate one at **every** red state. To see this, take $f=E_B\mathbf{1}$ and differentiate the finite transition identity at time zero. Both copies have positive mass. This contradiction rules out every such factor, regardless of which red vertices the copies are assigned to. Merging still works at the level of stationary path laws. It fails when conditioning on the full current state. The script verifies the generator and stationary flow identities exactly.

The failure is visible even if the conditional prediction is required only at the sample spacing one. Write $T=e^H$ and $\widetilde T=e^{L^{\ast}}$. With $x$ the first copy, the nonnegative series enclosures from Section 8 give

$$
\max_{i\in A}\sum_{j'\in B}T_{ij'} < \frac{7}{20},
\qquad
\sum_{j'\in B}\widetilde T_{xj'} > \frac{2}{5}.
$$

The same shift $a=5$ and order $125$ work in both cases, since the reversed generator also has maximum exit rate five. The new red copy is excluded from the blue sum. Thus no red vertex gives the correct next-sample prediction from $x$, even though the unconditional probabilities of all grid words agree.

The predictions agree **after averaging the copies**. The weighted adjoint $C^{\ast}$ has entries $C_{sz}^{\ast}=w_z C_{zs}/\pi_s$. It averages $x$ and $y$ with equal weights and leaves the other states alone. Taking the adjoint of $LC=CH$ gives $C^{\ast}L^{\ast}=HC^{\ast}$, since $H$ is reversible. Consequently

$$
C^{\ast}e^{tL^{\ast}}C=e^{tH} C^{\ast} C=e^{tH}.
$$

For the blue indicator and initial vertex $1$, this says that the mean of the two copies' predictions equals the original prediction at every time. At time one the prediction from $y$ must therefore be less than $2(7/20)-2/5=3/10$. The script verifies the averaging identity for generators and checks this last bound directly. A factor would require the prediction from each copy separately to agree with a red vertex.

This averaging is the Rogers–Pitman condition in [Gurvits and Ledoux, equation (2.11)](https://www.researchgate.net/profile/James-Ledoux/publication/222531625_Markov_Property_for_a_Function_of_a_Markov_chain_a_linear_algebra_approach/links/5f8b63d3299bf1b53e2f15b8/Markov-Property-for-a-Function-of-a-Markov-chain-a-linear-algebra-approach.pdf#page=14). They act on probability columns. Take $P=(e^{tL^{\ast}})^{\mathsf T}$, $V=C^{\mathsf T}$ and $\Gamma=(C^{\ast})^{\mathsf T}$ for $t>0$. Then $V\Gamma=I$, $\Gamma\pi=w$ and $P\Gamma=\Gamma(e^{tH})^{\mathsf T}=\Gamma VP\Gamma$. Their [Corollary 19(1)](https://www.researchgate.net/profile/James-Ledoux/publication/222531625_Markov_Property_for_a_Function_of_a_Markov_chain_a_linear_algebra_approach/links/5f8b63d3299bf1b53e2f15b8/Markov-Property-for-a-Function-of-a-Markov-chain-a-linear-algebra-approach.pdf#page=19) relates this condition to strong lumpability of the time reversal. Here the time reversal of the competitor has step $e^{tL}$ in our convention, and $e^{tL}C=Ce^{tH}$.

The role of reversibility in Section 3 is visible with just three readings. Use the word $AB$ twice with $j=0$. The observed event is $BAB$ at three successive readings. At a red state $z$ of the reversed split, let $b_z^-$ and $b_z^+$ be the probabilities of blue one step into the past and future, respectively. In a stationary Markov process the two sides are conditionally independent, so the true probability is the sum of $w_z b_z^- b_z^+$ over red $z$. The past is governed by the forward split $L$ and hence gives the same prediction at both copies. It equals their average future prediction. At unsplit states both predictions agree, by the averaging identity. Therefore

$$
\lVert\widetilde g_{AB}\rVert_w^2-\Pr(BAB)
=\frac{\pi_1}{4}(b_x^+-b_y^+)^2>0 .
$$

The squared norm uses two copies of the future prediction. The script bounds it from below and the actual three-letter probability from above, both in the reversed split. The strict gap prevents the isometry in Section 3 despite agreement of all the color laws.

**Reversal that exchanges states.** The same split shows what fails if equilibrium is weakened to $P_t^{\ast}=RP_tR$ for an involution $R$ preserving colors and stationary masses. Take $L$ on one copy of the eleven states and $L^{\ast}$ on another, with masses $w/2$ on each, and add transitions at rate one in both directions between the two copies of room $1'$. Exchanging the copies reverses time. The chain has 22 states and is irreducible.

Its color law is still the target law. A word with prediction $g$ on the ten states has prediction $Cg$ under $L$. Under $L^{\ast}$ its prediction has average $g$ over the merged copies, by the averaging identity, and hence equals $g$ at every unsplit state. The two predictions agree at $1'$, so the added transitions act as zero on them. The masks and both generators preserve the span of these pairs of predictions, which contains the constant. Every word probability is the mean of the two equal values from $L$ and $L^{\ast}$. The copies of $x$ and $y$ under $L^{\ast}$ still enter blue at rates $3/2$ and $1/2$, so there is no color-preserving map onto the pentagon satisfying the theorem. The script decides equality of the two laws exactly from the spans of their predictions.

### A six-state equilibrium chain with nearly the same law

The ten-state lower bound uses exact probabilities. Here is a smaller equilibrium chain whose nineteen-reading law is close. It has red states $a,b,c$ and blue states $A,B,C$. In units of $1/437$ the stationary masses are

$$
(a,b,c,A,B,C)=(78,167,55,55,41,41),
$$

and the stationary flows in each direction along the six edges are

$$
ab:67,\quad bc:41,\quad aA:52,\quad bB:153,\quad cC:61,\quad aC:22 .
$$

The rate from $s$ to $s'$ is the flow divided by the mass of $s$, so detailed balance holds. Red has probability $300/437$, as in the pentagon. Let $P$ and $R$ be the laws of nineteen consecutive colors at unit spacing for the pentagon and for this chain. Rounded to the digits shown,

$$
\operatorname{TV}(P,R)=\tfrac12\sum_w|P(w)-R(w)|=0.0002808,
\qquad
h=1-\sum_w\sqrt{P(w)R(w)}=8.60\cdot10^{-8}.
$$

For nine readings the total variation distance is $0.0001435$. No single string of nineteen colors changes its probability by more than $2.8\cdot10^{-7}$.

**Enclosure.** The nonnegative series of the [enclosures above](#enclosures-used-in-the-calculation), with $a=5$ in both chains and orders $125$ and $60$, give lower bounds $p_w\le P(w)$ and $r_w\le R(w)$ for all $2^{19}$ strings. In each law the total shortfall is less than $10^{-30}$. The error in the total variation distance is at most half the sum of the shortfalls. For $h$ use

$$
\frac{(p-r)^2}{2(p+r)}\le(\sqrt p-\sqrt r)^2\le\frac{(p-r)^2}{p+r+2\min(p,r)}
$$

on each string. Since $\sum_w(\sqrt{P(w)}-\sqrt{p_w})^2\le\sum_w(P(w)-p_w)$, replacing both laws by their lower bounds moves $\sqrt{2h}$ by less than $2\cdot10^{-15}$. All these comparisons are rational.

**Number of records.** Take $n$ independent records of nineteen readings each, all from $P$ or all from $R$. The affinity $\sum\sqrt{PR}$ of the product laws is $(1-h)^n$. The least sum of the two error probabilities of a test therefore satisfies

$$
1-\sqrt{1-(1-h)^{2n}}\ \le\ \text{least error sum}\ \le\ (1-h)^n .
$$

An error sum of at most $1/10$ requires $(1-h)^{2n}\le19/100$. The bound $-\log(1-h)\le h/(1-h)$ shows that this fails for $n\le9\,000\,000$. Conversely $(1-h)^n\le e^{-nh}\le1/10$ at $n=27\,000\,000$, so the likelihood ratio test then suffices.

**The distance has a positive minimum.** Consider all stationary state-emitting hidden Markov models with at most nine states. Their transition matrices, invariant laws and emission probabilities form a compact set, on which the law of nineteen readings is continuous. The distance from $P$ is therefore attained, and Section 6 makes it positive. The example shows that this minimum is less than $0.000281$.

## 9. Scope relative to earlier results

### The observation length

The closest match is [Yuteng Chen, *A fixed-window criterion for dissipation and exact reversible reconstruction from word ranks*, Theorem 1 and Section 1](https://github.com/Yuteng-Chen/openrsi-physics-solutions/blob/df20d0bc5238e96afb2a99517884f1068d9b7dab/PC-90064/proof.md#1-extrapolating-a-short-block). Chen's reflected word matrix shares the central letter. It is the Gram matrix in Section 6 with arbitrary word lengths. The empty word adds no rank, since its vector is the sum of the two one-letter vectors. Here $r=2m$ and $d_{\mathrm{act}}=2$, so the formula for the number of samples gives

$$
2(r-d_{\mathrm{act}})+3=2(2m-2)+3=4m-1.
$$

For the pentagon this is $2(10-2)+3=19$. Chen's argument bounds a one-letter prediction residual by a constant times the square root of the short-block error. At zero error the residual vanishes, yielding exact extrapolation of the sampled law for finite equilibrium competitors of unrestricted size in the [problem class](https://github.com/OpenRSI-Foundation/physics-commons/issues/1009). The problem assumes finite irreducible chains and reciprocal support. The pentagon satisfies those hypotheses. Section 3 here proves the zero-error identity directly for arbitrary standard Borel equilibrium competitors, allows reducible chains, and passes to intervening times. Section 4 turns it into a statement about the hidden states themselves.

It matters which space is used for the two-step test. In the label-only test attributed to Asagiri by [Chen, Section 5](https://github.com/Yuteng-Chen/openrsi-physics-solutions/blob/df20d0bc5238e96afb2a99517884f1068d9b7dab/PC-90064/proof.md#5-relation-to-earlier-results-and-remaining-scope) and described in the [review of that argument](https://github.com/OpenRSI-Foundation/physics-commons/issues/1227), let $K_j$ give the conditional color probabilities $j$ steps after a given color. Write $\Pi_0$ for orthogonal projection onto $V_0$ in the target, and $e_C=E_C\mathbf 1/\sqrt{\pi(C)}$ for its orthonormal basis, $C=A,B$. Then

$$
\operatorname{tr}(K_2-K_1^2)
=\sum_{C=A,B}\lVert (I-\Pi_0)T e_C\rVert_\pi^2 .
$$

Indeed, the matrix of the compression of $T^j$ in this basis has entries $\sqrt{\pi(C)/\pi(D)}(K_j)_{CD}$. The diagonal similarity preserves the trace, and the squared norms follow by orthogonal projection. For $m>1$ this trace is strictly positive at every positive spacing. Zero would imply $TV_0\subseteq V_0$, hence $V_1=V_0$, contrary to Section 2. The residual in Section 3 vanishes after using the full space of word predictions.

To compare [Chen's Theorems 2 and 3](https://github.com/Yuteng-Chen/openrsi-physics-solutions/blob/df20d0bc5238e96afb2a99517884f1068d9b7dab/PC-90064/proof.md#results), the ranks with the starting color fixed are $r_A=r_B=m$. Indeed the two masks applied to the full span in Section 2 give the two coordinate blocks. The generator of the canonical representation is $H$ in these coordinates, since $T=e^{\tau H}$ and the self-adjoint logarithm recovers $\tau H$. Hence the ranks $n_A,n_B$ of the cross-color generator blocks are both $m$, from $dI_m$ and $\Lambda$. In the pentagon each of the four ranks is five. The sufficient conditions $r_C\le 2$ or $n_C\le 1$ for each color in Theorem 3 fail here. This example has an explicit equilibrium realization from the outset. The additional question is what every such realization must contain.

Learning a prediction representation from small joint-probability matrices is also a standard spectral method. [Hsu, Kakade and Zhang, Condition 1](https://arxiv.org/pdf/0811.4413#page=4) use a single-observation emission matrix of full column rank in their stated [observable representation, Lemma 3](https://arxiv.org/pdf/0811.4413#page=6). They explicitly discuss grouping observations to raise the rank. Here a single letter has emission rank two. The ten selected words give rank ten, and the logarithm on the resulting space separates the return rates within the shared blue color.

Even a full set of long words can fail a geometric hypothesis for identification. For the pentagon let $N_{vs}=g_v(s)$ for all words $v$ of one fixed length. The matrix of pairs read in opposite directions with their starts one step apart has the form $N\Theta N^{\mathsf T}$ with $\Theta=\operatorname{diag}(\pi)T$. This is the factorization in [Huang, Fu and Sidiropoulos, equation (5)](https://proceedings.mlr.press/v80/huang18c/huang18c.pdf#page=4). Columns of $N$ are probability vectors, and $\Theta$ is nonnegative and invertible with row and column sums $\pi$. Their Theorem 1 requires a sufficiently scattered matrix $N$. Part (i) of their Definition 1 requires $Nx\ge 0$ to imply $\lVert x\rVert_2\le\mathbf 1^{\mathsf T}x$.

Choose two different red vertices $i,j$ and put $x=\delta_i-\alpha\delta_j$, with $\alpha=\min_{s,t}T_{st}>0$. The fixed-grid inequality in Section 8 gives $Nx\ge0$ for **every** such word length, yet $\lVert x\rVert_2=\sqrt{1+\alpha^2}>1-\alpha=\mathbf 1^{\mathsf T}x$. Thus this condition fails even after the words have reached full rank. The singleton construction uses the additional transitions obtained from continuous-time reversibility.

### The equilibrium state count

For irreducible $Q$, [Feng-Yuan Kuang's factorization theorem](https://github.com/fykuang02/PC-90064/blob/e83ee16f0572f6a0c8faa8e602e8c9d3884b89c5/README.md#factorization-and-exact-minimum) also gives the equilibrium minimum directly once Section 1 is established. The hypothesis of zero finite-window dissipation cost holds since the given chain itself is in equilibrium. The theorem uses the closed cone of nonnegative linear combinations of predictions at arbitrary time gaps, separately for each color. In the coordinates obtained by multiplying functions by $D^{1/2}$, with $D=\operatorname{diag}(\pi)$, this cone is the entire nonnegative orthant of that color. Indeed all predictions are nonnegative, and the products and limits of Section 1 supply every coordinate ray.

Here is the substitution. Write $a_s=D^{1/2}\delta_s$ and take $c=\max_s(-H_{ss})$. The symmetric shifted generator is

$$
D^{1/2}(H+cI_{2m})D^{-1/2}
=\sum_{s,t}\frac{(H+cI_{2m})_{st}}{\pi_t}\,a_s a_t^{\mathsf{T}} .
$$

The coefficients are nonnegative and symmetric by detailed balance. This is the required outer-product decomposition on every block. For each color the list of factors contains each of its $m$ coordinate rays because the private edges have positive rates. Kuang includes the color vector, the sum of these $a_s$, in the list as well. The least number of coordinates needed to realize its Gram matrix by nonnegative vectors is the completely positive rank. It is at most $m$ by these coordinates, and at least $m$ by the orthogonal nonzero rays. Kuang's sum is therefore $m+m=2m$. In the pentagon $c=5$ and each contribution is five.

Kuang's converse proof already embeds the entire prediction cone nonnegatively into any exact finite equilibrium realization in that class. Together with Chen's zero-error extrapolation and the singleton selectors here, this also yields the finite irreducible factor by the partition argument in Section 4. The proof above gives the argument directly without a finiteness or irreducibility assumption on the equilibrium competitor. The state-count proof in Section 6 also covers nonequilibrium models with stochastic emissions.

[Rydén](https://doi.org/10.2307/3215346) studies identifiability and the minimum order of a continuous-time aggregated chain. [Larget](https://doi.org/10.1239/jap/1032192850) gives a canonical representation of an equivalence class under regularity assumptions. See [Ephraim and Mark, Section 6.1](https://napl.gmu.edu/pubs/JPapers/EphraimMark-FnT-2013.pdf#page=46) for a discussion of both results. The two eleven-state examples in Section 8 explain why the distinction matters. They have the same observable law at all times, so any representation determined by that law must be identical for both. Only one has the conditional factor. The equilibrium hypothesis lets us go from a representation of the law to an assignment of the competitor's individual states.

### A finite realization and a partition with prescribed transitions

[Petkov, *Complete positivity and equilibrium realizations of reversible observations*, Appendix A.2](https://hexagonmath.org/pdf/2611.00658v1#page=12) identifies the prediction span at every positive spacing by polynomial interpolation, as in Section 2. [Equation (59)](https://hexagonmath.org/pdf/2611.00658v1#page=17) and the [proof of Corollary D.3](https://hexagonmath.org/pdf/2611.00658v1#page=19) use a reflected Gram isometry, intertwining and positivity, including for standard Borel competitors. In the corollary a hypothetical equilibrium realization already leads to a measurable partition into ten classes. The example has six labels, with a separate one for each of five probes. Its prediction space has dimension eight. The resulting finite reduction gives a contradiction, excluding equilibrium.

[Petkov's Lemma D.2](https://hexagonmath.org/pdf/2611.00658v1#page=18) constructs a finite equilibrium realization when the functions in the invariant prediction space are constant on a finite partition. For each qualifying realization of the pentagon law the ten class indicators span the entire transported prediction space. For different classes $r,s$, the lemma's short-time quantities satisfy

$$
c_{rs}(t)=\frac{\langle h_r,P_t h_s\rangle_\mu}{t}
=\pi_r\frac{(e^{tH})_{rs}}{t}\ \longrightarrow\ \pi_r H_{rs}.
$$

Here $h_r,h_s$ are the indicators in Section 4. The equality follows from the isometry and intertwining. The lemma divides the limit by the mass $\pi_r$, giving exactly $H_{rs}$. Moreover $P_t h_s$ is constant throughout each part up to null sets. The general reduction uses the indicators as test functions and need not assume they belong to the invariant space. The selectors here put every indicator in that space, using distinct return rates under one common blue label.

### What projection keeps in the split example

[Larget's Definition 2](https://www.researchgate.net/profile/Bret-Larget-2/publication/2673841_A_canonical_representation_for_aggregated_Markov_processes/links/02e7e53be7fc6cb6d2000000/A-canonical-representation-for-aggregated-Markov-processes.pdf#page=4) uses the span of conditional prediction columns and the span of rows obtained by starting with the initial law and applying word operators. The time gaps may vary. For the ten-state chain both spans are full by Section 2 and detailed balance. Now take either eleven-state competitor from Section 8 with generator $M$, stationary masses $w$ and merging matrix $C$.

The reachable rows are exactly the row space of $C^{\ast}$. In both cases $w^{\mathsf T}=\pi^{\mathsf T}C^{\ast}$ and $C^{\ast}M=HC^{\ast}$. The averaging map respects colors, so each row for a word is the corresponding ten-state row times $C^{\ast}$. The two copies have equal masses, so their columns in $C^{\ast}$ are identical. After transposition the reachable rows span exactly the ten-dimensional space of functions equal on the two copies, the range of $C$.

For the equilibrium split the prediction columns also span the range of $C$, by $\widetilde G=CG$. For the reversed split they span **all eleven coordinates**. Indeed, their finite-dimensional span is invariant under the masks and the generator, by prepending readings and differentiating at zero. The blue block is still $-\Lambda$, so the Vandermonde argument gives every blue indicator. Applying the red-to-blue block gives the red indicators at vertices $2$ through $5$, and $(3\delta_x+\delta_y)/2$ from room $1'$. The red color indicator then supplies $\delta_x+\delta_y$, separating the two copies.

In both examples the reachable space lies in the prediction space. Their intersection, the effective space, is the range of $C$. Its ordinary Euclidean orthogonal projector is $P=CC^{\ast}$ because the averaging weights are equal. In [Larget's Theorem 1, equation (8)](https://www.researchgate.net/profile/Bret-Larget-2/publication/2673841_A_canonical_representation_for_aggregated_Markov_processes/links/02e7e53be7fc6cb6d2000000/A-canonical-representation-for-aggregated-Markov-processes.pdf#page=6) take projections $P,I_{10}$ and comparison matrix $C$. The equations become

$$
(PMP)C=CH,\qquad w^{\mathsf T}PC=\pi^{\mathsf T},\qquad P\mathbf 1=C\mathbf 1.
$$

They follow from $C^{\ast}C=I_{10}$ and the row identities above. Without projection, $(MC-CH)E_B\mathbf 1$ is zero in equilibrium and $(\delta_x-\delta_y)/2$ in the reversed example. The script checks both the projected identities and these residuals. The extra direction in the latter prediction space is lost on projection.

### The same color at successive readings

How can a single exponential holding time coexist with five independent predictions for red? [Larget's conditions C6 and C7](https://www.researchgate.net/profile/Bret-Larget-2/publication/2673841_A_canonical_representation_for_aggregated_Markov_processes/links/02e7e53be7fc6cb6d2000000/A-canonical-representation-for-aggregated-Markov-processes.pdf#page=7) let us check this directly. Use the stationary initial distribution, and for color $C$ let $D_C$ contain its stationary masses on the diagonal. For $M=H$ in continuous time or $M=T$ for the sampled process, form the matrix of columns

$$
K_C(M)=\left[\mathbf 1,\,M_{CC}\mathbf 1,\,\ldots,\,(M_{CC})^{m-1}\mathbf 1\right].
$$

Condition C7 requires invertibility in each color. Condition C6 asks the same of the matrix whose rows are $\pi_C^{\mathsf T}(M_{CC})^j$ for $0\le j<m$, where $\pi_C$ is the restriction of $\pi$. By detailed balance the latter matrix equals $K_C(M)^{\mathsf T}D_C$. These are the hypotheses of the direct canonical construction in [Theorem 2](https://www.researchgate.net/profile/Bret-Larget-2/publication/2673841_A_canonical_representation_for_aggregated_Markov_processes/links/02e7e53be7fc6cb6d2000000/A-canonical-representation-for-aggregated-Markov-processes.pdf#page=8) and its [discrete version](https://www.researchgate.net/profile/Bret-Larget-2/publication/2673841_A_canonical_representation_for_aggregated_Markov_processes/links/02e7e53be7fc6cb6d2000000/A-canonical-representation-for-aggregated-Markov-processes.pdf#page=9).

For the generator, $H_{AA}\mathbf 1=-d\mathbf 1$, so $K_A(H)$ has rank one. Both tests fail for $m>1$. The blue matrix $K_B(H)$ is a Vandermonde matrix and has rank $m$. The more general word conditions C1 and C2 do hold in both colors. Section 2 supplies the column spans using both letters. Reversing the words and weighting by the positive stationary masses supplies the row spans.

Now let $q_k(C)$ be the probability that the first $k$ samples all have color $C$. At unit spacing in the pentagon put

$$
R_C=\left(q_{i+j+1}(C)\right)_{0\le i,j<5}
=K_C(T)^{\mathsf T}D_C K_C(T).
$$

Indeed $q_k(C)=\pi_C^{\mathsf T}(T_{CC})^{k-1}\mathbf 1$. The script sums the appropriate prefixes of the nine-reading law and uses the signed minor calculation in Section 8. It gives

$$
1<10^{31}\det R_A<2,\qquad 1<10^{24}\det R_B<2 .
$$

Thus both discrete tests hold. Replacing $q_k(A)$ by the probability of uninterrupted red over $[0,k-1]$ would give $Z^{-1}e^{-d(k-1)}$, whose matrix has rank one. The sampled red block includes excursions through the blue rooms.

These discrete tests even hold for the rotated chain in Section 8. Put $K=\operatorname{diag}(K_A(T),K_B(T))$. Its counterpart for $T'=UTU^{\mathsf T}$ is $K'=UK$ because $U$ respects colors and fixes constants. Therefore $(K')^{-1}T'K'=K^{-1}TK$, $\pi^{\mathsf T}K'=\pi^{\mathsf T}K$ and $(K')^{-1}\mathbf 1=K^{-1}\mathbf 1$. The canonical representations agree exactly, while the only possible linear readout $U$ has a negative entry.

### What the observer sees

[Blåsten, Isozaki, Lassas and Lu, Theorem 1.6](https://arxiv.org/pdf/2107.00494#page=8) recover a graph and transition matrix from a single infinite discrete walk under a distance condition. Their observer distinguishes every visited vertex in a fixed set and records one common symbol elsewhere. Our observer sees the same blue symbol in every waiting room and is given exact finite-word probabilities.

There is a second difference even if one were to reveal the room numbers. At positive spacing in the pentagon, $T_\tau$ has all entries positive. Indeed the Poisson construction in Section 5 assigns positive probability to following any fixed path along edges. The discrete step therefore has a complete graph as its support. From each blue vertex, two distinct red vertices are then both at distance one. For the subset consisting of those two vertices, neither is uniquely nearest to any blue vertex, violating the [Two-Points Condition](https://arxiv.org/pdf/2107.00494#page=6) with the rooms as the observed set. The original jump graph and the graph of the sampled transition have different edges.

### Independent links and observed durations

The pattern of edges between colors already occurs in [Bruno, Yang and Pearson, *Using independent open-to-closed transitions to simplify aggregated Markov models of ion channel gating kinetics*, Methods and Results](https://www.pnas.org/doi/10.1073/pnas.0409110102). In their manifest interconductance rank (MIR) form, links between colors have disjoint endpoints, and every link within a color touches a state incident to such a link. Our graph is a subgraph of their full-rank pattern with $m$ states on each side. The two blocks crossing between colors are already diagonal. The products they diagonalize are both $d\Lambda$. The canonical form concerns identifiability for almost all parameters. The common red exit rate here gives just one visible red exponential even when the red block has many modes.

In particular, one must distinguish the rank of a generator block from the rank of the coefficients of the two adjacent durations in their equation (1). [Fredkin and Rice, Theorem A](https://nvlpubs.nist.gov/nistpubs/jres/090/jresv90n6p517_A1b.pdf#page=3) bounds the latter by the former. The inequality is strict here for $m>1$. In the pentagon the two ranks are five for the block and one for the observable coefficients after grouping equal exponents. [Flomenbom and Silbey, *Utilizing the information content in two-state trajectories*, Supporting Information A](https://arxiv.org/pdf/q-bio/0703013#page=17) already explain how durations of two visits to the same color can carry additional information. Section 8 calculates their coefficient matrix $K$ explicitly. Its rank is five in the pentagon. All three comparisons concern continuous observation of visits. Our finite-window proof instead works with probabilities on a fixed grid and forces a partition in every qualifying realization.

### Related constructions and methods

- [Terra Incognita, *Every finite machine must dissipate, yet no smallest amount exists*, Section 4](https://github.com/rykwfcyd-spec/terra-incognita-open/blob/12a131fc15797eedf7654f283635120f616718d6/studies/hidden-dissipation/proofs/vanishing-dissipation.md#L136-L154) already separates hidden letters by taking powers of a positive operation and obtains a partition from nonnegative orthogonal functions. Its multiplier for a letter of rate $v$ is $(v/2)e^{-vt}$. Setting $v=\lambda_j$ and multiplying by $2d$ gives exactly the exponential multiplier of Section 1. There the parent rates encode the letters and the waits return at a common rate. Here the blue return rates encode the vertices, so a single red class retains every original transition of an arbitrary $Q$.
- [Fredkin and Rice, *Aggregated Markov Processes and Channel Gating Kinetics*, pp. 518–519](https://nvlpubs.nist.gov/nistpubs/jres/090/jresv90n6p517_A1b.pdf#page=2) relate aggregate holding times to exponential components and matrix ranks. Their within-blue subgenerator specializes to $-\Lambda$, giving the blue mixture in Section 8. Their Theorem B determines higher spell densities from adjacent pairs when each within-color spectrum is simple and all components appear with nonzero coefficients. For $m>1$ those hypotheses fail here. The red subgenerator $Q-dI_m$ has $m$ eigenvalues with multiplicity, yet the red density has only one exponential component. If its spectrum is simple, coefficients of the other modes vanish. If eigenvalues coincide, simplicity fails.
- [Goel, *Timing Alone Catches Single Molecules Secretly Burning Energy*, Theorem 2.4](https://hexagonmath.org/pdf/2612.07033v1#page=6) uses products of exponential functions of consecutive spells in one color. With blue as that color and probe value one, the scalar in Section 8 is an entry of the raw matrix there. Its calculation above is direct and also covers the reducible frozen comparison. [Theorem 2.9](https://hexagonmath.org/pdf/2612.07033v1#page=9) adds one shared blocked state with a common entry rate. Setting that rate to $d$ gives the same shift $-dI_m$ in the original block. Its added rates form the single column $d\mathbf{1}$, whereas ours form $dI_m$. Each room now retains its own return vertex.
- [Schönhuth, *Generic identification of binary-valued hidden Markov processes*, equations (6.11)–(6.12)](https://arxiv.org/pdf/1101.3712#page=17) gives the finite word-length criterion within a class of rank at most $r$. Substituting $r=2m$ yields $2r-1=4m-1$. The same numerical length here comes from a squared norm with two possible outer words and a two-step gap. The competing equilibrium process has no assumed rank bound.
- [Jia, *A solution to the reversible embedding problem for finite Markov chains*, Theorem 1](https://arxiv.org/pdf/1605.03502#page=5) proves uniqueness for reversible embedding of a finite transition matrix. Section 3 deals directly with an invariant subspace in a possibly infinite-dimensional competitor, using positive roots.
- [Marin and Rossi, *On the relations between Markov chain lumpability and reversibility*, Example 5](https://www.dais.unive.it/~srossi/Papers/acta16.pdf#page=15) show that a strongly lumpable partition may lose that property under time reversal. Their partition has two classes. The stationary quotient is already reversible because the flows between the two classes balance. The same mechanism preserves the stationary path law of the merged chain in Section 8. There the ten target states carry just two colors. The common rate of entry into blue rules out assigning the copies to any of the five red vertices.

The rank calculation alone would only exclude smaller state counts. The positive selectors are what force the individual measurable parts of the factor.
