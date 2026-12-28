# All equilibrium machines behind one record

[English overview](README.md) · [Exact calculation](check.py)

## Abstract

Fix the law of a stationary finite-alphabet record. Consider all equilibrium Markov machines that produce it, on every standard Borel state space, including diffusions and jump processes with infinite activity. Give each hidden state its vector of predictions for the visible future. We determine which probability laws of this random vector occur. They are the laws admitting, at arbitrarily short times, an exchangeable pair whose conditional predictions are those prescribed by the record. When the predictions span a finite-dimensional space, this is equivalent to one quadratic moment identity and one linear inequality for every monotone vector field. The admissible laws form a compact convex set. The extreme values of an average over the prediction vector therefore have dual certificates. In dimension $r$ a chain with $r$ states is a factor of every equilibrium machine exactly when this set is one law with $r$ atoms. Two colors never force an irreducible three-state chain with unequal red rates, and they can force a four-state chain. Examples show that positivity of one-sided predictions, second moments and the monotone inequality are different sources of information.

## 1. Setting and results

An **equilibrium machine** consists of a standard Borel probability space $(S,\pi)$, a measurable letter map to a finite alphabet and a strongly continuous semigroup $P_t$ of self-adjoint Markov operators on real $L^2(\pi)$. Reversal leaves each hidden state in place. Its record is the letter of the stationary process. A **word** $w=i_0u_1i_1\cdots u_ki_k$ has letters $i_j$ and gaps $u_j\ge0$. Write $M_i$ for multiplication by the indicator of letter $i$ and

$$
 h_w=M_{i_0}P_{u_1}M_{i_1}\cdots P_{u_k}M_{i_k}1
$$

for the conditional probability of $w$ given the present hidden state. Let $W$ be the countable set of words with rational gaps, with the empty word included and $h_\varnothing=1$. The **prediction vector** of a hidden state $s$ is $z(s)=(h_w(s))_{w\in W}$ in the compact metrizable space $X=[0,1]^W$. Throughout, $P$ is the law of a stationary record that is continuous in probability. Every machine has such a record, because its semigroup is strongly continuous. Let

$$
 \mathcal M(P)\subset\operatorname{Prob}(X)
$$

be the set of laws of $z$ under $\pi$ in all equilibrium machines producing $P$. Reversibility gives

$$
 \int h_vh_w\,d\pi=P(\bar v\,w), \tag{1}
$$

where $\bar vw$ is the word $v$ read backward followed by $w$, with their starting letters placed at one time. It has probability zero if those letters differ. Thus the Gram matrix of the $h_w$ depends on $P$ alone.

**Theorem 1 (all equilibrium machines).** For a probability $\mu$ on $X$ the following are equivalent.

1. $\mu\in\mathcal M(P)$.
2. $\mu$ occurs for a machine with state space $X$, stationary law $\mu$ and the property that every state is its own prediction vector.
3. $\int x_vx_w\,d\mu=P(\bar vw)$ for all $v,w\in W$, and there are rational times $h\downarrow0$ and exchangeable pairs $(X_0,X_h)$ with marginal $\mu$ satisfying

$$
 \mathbb E[(X_h)_w\mid X_0]=\sum_i (X_0)_{i\,h\,w}\qquad(w\in W). \tag{2}
$$

Here $ihw$ is the word that reads $i$, waits $h$ and then reads $w$. If these conditions hold, pairs satisfying (2) exist for every rational $h>0$. The set $\mathcal M(P)$ is convex and compact. It is nonempty exactly when $P$ has an equilibrium machine.

Now assume the finite-dimensional case. The record has the representation of the [resource study, equation (1)](../resource-tradeoffs/PROOF.md#symmetric-targets): a Euclidean space $V$ of dimension $r$, a unit vector $e$, a symmetric $Q\le0$ with $Qe=0$, orthogonal letter projections $E_i$ summing to $I$, word vectors spanning $V$, and

$$
 P(i_0u_1i_1\cdots u_ki_k)=\langle e,E_{i_0}e^{u_1Q}E_{i_1}\cdots e^{u_kQ}E_{i_k}e\rangle .
$$

Use the compact set $K\subset V$ of its equation (2). It is a disjoint union of cubes $K_i\subset E_iV$, one per letter, and it contains the prediction vectors of every machine. A machine's prediction vector is the point $z\in K$ with $\langle z,g_w\rangle=h_w$, where $g_w\in V$ is the word vector. We regard $\mathcal M=\mathcal M(P)$ as a set of probabilities on $K$. A map $f:K\to V$ is **monotone** if $(f(x)-f(y))\cdot(x-y)\ge0$ for all $x,y\in K$.

**Theorem 2 (finite prediction dimension).** A probability $\mu$ on $K$ belongs to $\mathcal M$ if and only if

$$
 \int xx^*\,d\mu=I
 \qquad\text{and}\qquad
 \int f(x)\cdot Qx\,d\mu\le0\ \text{ for every monotone } f. \tag{3}
$$

It is enough to test maps that are polynomial on each $K_i$, and for $\mu\in\mathcal M$ the inequality holds for all continuous monotone maps.

**Theorem 3 (certificates).** For continuous $g:K\to\mathbb R$,

$$
 \sup_{\mu\in\mathcal M}\int g\,d\mu=
 \inf_{H,f}\ \max_{x\in K}\big[g(x)-x^*Hx+\operatorname{tr}H-f(x)\cdot Qx\big], \tag{4}
$$

over symmetric $H$ and blockwise polynomial monotone $f$, with supremum $-\infty$ over the empty set. In particular $P$ has no equilibrium machine if and only if some such pair satisfies $x^*Hx-\operatorname{tr}H+f(x)\cdot Qx>0$ throughout $K$. If $g$ is blockwise polynomial, (4) is the limit of a decreasing sequence of semidefinite programs.

**Theorem 4 (when a finite chain is forced).** Let $\dim V=r$ and $\mathcal M\ne\varnothing$. The following are equivalent.

1. Some chain with exactly $r$ states of positive mass is a letter-preserving Markov factor of every equilibrium machine producing $P$.
2. $\mathcal M$ consists of one law, and that law has exactly $r$ atoms.
3. There is a set $Z\subset K$ of $r$ points such that for every $\varepsilon>0$ some symmetric $H$ and blockwise polynomial monotone $f$ satisfy

$$
 \operatorname{dist}(x,Z)\le\varepsilon+x^*Hx-\operatorname{tr}H+f(x)\cdot Qx\qquad(x\in K). \tag{5}
$$

Under these conditions $r$ is the least number of states among equilibrium machines, and the factor is the chain on $Z$ with masses $|x|^{-2}$ and rates $\langle x,Qy\rangle/|y|^2$ from $x$ to $y\ne x$.

**Theorem 5 (three states).** Let an irreducible equilibrium chain have red states $1,2$ and blue state $3$, with different rates from the two red states into blue. No three-state chain is a letter-preserving Markov factor of every equilibrium machine with this color law. Four states are enough for an irreducible chain to be forced by two colors.

## 2. Proof of Theorem 1

*A machine gives the pairs.* The first identity in item 3 is (1). For a stationary machine let $X_0,X_h$ be its prediction vectors at times $0,h$. Reversibility makes the pair exchangeable. Conditional on the hidden state at time zero, the mean of $(X_h)_w$ is $P_hh_w=\sum_iM_iP_hh_w=\sum_ih_{ihw}$. This is a function of $X_0$, so (2) follows.

*The space of predictions.* Conversely assume item 3. Let $V$ be the closed span in $L^2(\mu)$ of the coordinates $x_w$. Their Gram matrix is that of the predictions in the law $P$. Write $V_P$ for the Hilbert space generated by abstract word vectors $g_w$ with this Gram matrix, $E_i$ for the letter projections and $B(t)$ for the operator that prefixes a wait $t$, so $B(t)g_w=\sum_ig_{itw}$. Then $Jg_w=x_w$ defines an isometry from $V_P$ onto $V$. For the letter coordinates, $\int x_i^2\,d\mu=\int x_i\,d\mu$ and $0\le x_i\le1$ give $x_i\in\{0,1\}$ almost surely. The Gram matrix also gives $\sum_ix_i=1$ and $x_ix_w=0$ when $w$ starts with another letter. Hence multiplication by $x_i$ on $V$ is $JE_iJ^{-1}$. Equation (2) says that conditional expectation satisfies

$$
 G_hJ=JB(h),\qquad (G_hu)(x)=\mathbb E[u(X_h)\mid X_0=x], \tag{6}
$$

on the word vectors, for the times $h$ of the given sequence.

The operators $B(h)$ are determined by $P$ for every rational $h\ge0$. Indeed $\langle g_v,B(h)g_w\rangle=P(\bar v\,h\,w)$, the probability of the backward word $\bar v$, a wait $h$ and then $w$. The Gram identity in item 3 makes $P$ invariant under reversal of words, since its left side is symmetric in $v,w$. Hence $B(h)$ is symmetric on the span of the word vectors and is well defined there: a null vector is orthogonal to every $B(h)g_w$. These operators satisfy $B(h)B(k)=B(h+k)$, and $\|B(h)g_w\|^2=P(\bar w\,2h\,w)\le1$. For $u$ in the span, $\|B(h)u\|^2=\langle u,B(2h)u\rangle\le\|u\|\,\|B(2h)u\|$. Iterating this along doublings, with $\|B(2^nh)u\|$ bounded in $n$, gives $\|B(h)u\|\le\|u\|$. So $B(h)$ extends to a self-adjoint contraction, and $B(h)=B(h/2)^2\ge0$. Continuity in probability gives $\langle g_v,B(h)g_w\rangle\to\langle g_v,g_w\rangle$ as $h\downarrow0$. Therefore $B(h)=e^{hQ}$ for a self-adjoint $Q\le0$, which also defines $B(t)$ for real $t\ge0$. Both sides of (6) are contractions, so (6) holds on all of $V_P$.

*Passing to short times.* Let $\mathcal E_h(u)=h^{-1}\langle u,(I-G_h)u\rangle$. This is a nonnegative quadratic form on $L^2(\mu)$, and exchangeability gives $\mathcal E_h(u)=\frac1{2h}\mathbb E|u(X_0)-u(X_h)|^2$. It decreases when $u$ is replaced by $(0\vee u)\wedge1$, and it vanishes on constants. By compactness of $\Gamma$-convergence on a separable metric space, a subsequence has a $\Gamma$-limit $\mathcal E$ in the norm topology. The limit is a lower semicontinuous nonnegative quadratic form. Applying the contraction to a recovery sequence shows that $\mathcal E$ has the same contraction property, and $\mathcal E(1)=0$.

Let $v\in D(Q)$ and put $q_h=(Jv-JB(h)v)/h$. Then $q_h\to q=-JQv$ in norm. By (6), $\mathcal E_h(u)-2\langle q_h,u\rangle=\mathcal E_h(u-Jv)-\langle q_h,Jv\rangle\ge-\langle q_h,Jv\rangle$. For $u\in L^2(\mu)$ take a recovery sequence to obtain

$$
 \mathcal E(u)-2\langle q,u\rangle\ge-\langle q,Jv\rangle .
$$

The constant sequence $Jv$ gives $\mathcal E(Jv)\le\lim\mathcal E_h(Jv)=\langle q,Jv\rangle$. The choice $u=Jv$ in the display gives the reverse inequality. Thus $Jv$ minimizes $\mathcal E(u)-2\langle q,u\rangle$. The first variation is

$$
 \mathcal E(Jv,u)=-\langle JQv,u\rangle\qquad(u\in D(\mathcal E)). \tag{7}
$$

*The domain is dense.* For $\lambda>0$ the vector $\lambda(\lambda-Q)^{-1}g_w=\lambda\int_0^\infty e^{-\lambda t}B(t)g_w\,dt$ lies in $D(Q)$. Its image under $J$ has values in $[0,1]$, since $JB(t)g_w$ is an $L^2$ limit of such functions $\sum_ix_{ihw}$. It converges to $x_w$ as $\lambda\to\infty$. Bounded functions in the domain of a form with the contraction property are closed under products. Products of bounded sequences converging in $L^2$ converge in $L^2$, so the closure of $D(\mathcal E)$ contains every polynomial in the coordinates. By Stone–Weierstrass it is $L^2(\mu)$.

*The machine.* A densely defined closed form with this contraction property is a Dirichlet form. It generates a strongly continuous self-adjoint Markov semigroup $T_t$ on $L^2(X,\mu)$, conservative because $\mathcal E(1)=0$. Equation (7) says that the generator $A$ satisfies $AJv=JQv$ on $D(Q)$. For $v\in D(Q)$ the function $JB(t)v$ solves $u'=Au$, so $T_tJ=JB(t)$ there and then on all of $V_P$. Multiplying out a word gives the law $P$, and the conditional probability of $w$ given the state $x$ is $(Jg_w)(x)=x_w$. This proves item 2. Item 2 implies item 1. The first step then gives pairs for every rational $h$.

*Convexity and compactness.* Both the Gram identity and the existence of an exchangeable pair satisfying (2) are preserved by mixtures. Let $\mu_n\to\mu$ in $\mathcal M(P)$. For each rational $h$ take a convergent subsequence of the pairs. Equation (2) can be tested with continuous functions of $X_0$, and its two sides are continuous coordinates. It therefore holds in the limit, and item 3 applies to $\mu$. The space $\operatorname{Prob}(X)$ is compact. $\square$

The state space of a machine is generally larger than its space of prediction vectors, and $z$ of the original hidden process need not be Markov. Item 2 supplies a different Markov process with the same law of $z$ at one time and the same record.

## 3. Proof of Theorem 2

*Necessity.* The first condition is (1) in coordinates. For a machine and a continuous monotone $f$, put $B(h)=e^{hQ}$. Conditioning at time zero and then exchanging the two times gives

$$
 \int f(x)\cdot\frac{B(h)x-x}{h}\,d\mu
 =\frac1h\mathbb E\,f(X_0)\cdot(X_h-X_0)
 =-\frac1{2h}\mathbb E\,(f(X_h)-f(X_0))\cdot(X_h-X_0)\le0. \tag{8}
$$

Let $h\downarrow0$.

*A closed cone.* Let $\mathcal F$ be the space of maps $f:K\to V$ that are $C^1$ on each cube. For $x\ne y$ put $\Phi_f(x,y)=(f(x)-f(y))\cdot(x-y)/|x-y|^2$. Let $\widehat K$ be the closure in $K\times K\times S(V)$ of the triples $(x,y,(x-y)/|x-y|)$. It is compact. Different cubes are separated, and each cube is convex. Hence $\Phi_f$ extends continuously to $\widehat K$, with value $\omega\cdot Df(x)\omega$ at a limiting triple $(x,x,\omega)$. The map $f$ is monotone exactly when $\Phi_f\ge0$ on $\widehat K$. Consider the cone of functionals

$$
 \ell_\rho(f)=-\tfrac12\int_{\widehat K}\Phi_f\,d\rho,\qquad \rho\ge0\text{ finite}. \tag{9}
$$

It is closed for pointwise convergence on $\mathcal F$. Indeed $\Phi_{\mathrm{id}}=1$, so convergence of $\ell_\rho(\mathrm{id})$ bounds the masses of $\rho$, and bounded measures on a compact space have convergent subnets.

*Separation.* Let $\mu$ satisfy (3) for blockwise polynomial monotone maps. Suppose $\ell_\mu(f)=\int f(x)\cdot Qx\,d\mu$ is not of the form (9). Separation gives $f\in\mathcal F$ with $\ell_\mu(f)>0\ge\ell_\rho(f)$ for all $\rho$. Point masses show $\Phi_f\ge0$. For small $\varepsilon>0$ the map $f+\varepsilon\,\mathrm{id}$ still has $\ell_\mu>0$ and has $\Phi\ge\varepsilon$. Polynomials are dense in $C^1$ on each cube, and $\Phi$ depends continuously on the map in blockwise $C^1$. A close polynomial approximation is monotone and has $\ell_\mu>0$, a contradiction. Thus there is a $\rho$ with

$$
 \int f(x)\cdot Qx\,d\mu=-\tfrac12\int_{\widehat K}\Phi_f\,d\rho\qquad(f\in\mathcal F),
 \qquad \rho(\widehat K)=-2\operatorname{tr}Q . \tag{10}
$$

*From the representation to a machine.* For functions $u,v$ on $K$ that are $C^1$ on each cube define

$$
 a(u,v)=\frac12\int_{\widehat K}\frac{(u(x)-u(y))(v(x)-v(y))}{|x-y|^2}\,d\rho,
$$

using the product of directional derivatives $\partial_\omega u\,\partial_\omega v$ on the limiting triples. Write $u\mapsto a(u)$ for the quadratic form. The measure $\rho$ may charge places of zero $\mu$-mass. Take the lower semicontinuous envelope in $L^2(\mu)$,

$$
 \mathcal E(u)=\inf\{\liminf a(u_n):u_n\to u\text{ in }L^2(\mu)\}. \tag{11}
$$

The parallelogram identity passes to the envelope, first as an inequality from recovery sequences of $u$ and $v$ and then in the other direction after replacing them with $u\pm v$. The form $\mathcal E$ is closed. It is densely defined since its domain contains all blockwise $C^1$ functions, and $\mathcal E(1)=0$. Smooth increasing maps $\theta$ with derivative at most one, vanishing at zero, reduce $a$. Approximating the unit contraction uniformly by such maps and using lower semicontinuity gives the contraction property for $\mathcal E$.

For $v\in V$ let $Jv(x)=\langle x,v\rangle$. The field $f=u\,v$ in (10) gives $a(u,Jv)=-\int u\,JQv\,d\mu$ for every blockwise $C^1$ function $u$. With $q=-JQv$ we get $a(u)-2\langle q,u\rangle=a(u-Jv)-\langle q,Jv\rangle\ge-\langle q,Jv\rangle$, with equality at $u=Jv$. The linear term is continuous on $L^2(\mu)$. The bound therefore passes to $\mathcal E$, and $\mathcal E(Jv)\le a(Jv)=\langle q,Jv\rangle$. As in Section 2, $Jv$ is a minimizer and $\mathcal E(Jv,u)=-\langle JQv,u\rangle$. The associated semigroup satisfies $T_tJ=Je^{tQ}$. The first condition in (3) makes $J$ an isometry. The definition of $K$ gives $Je=1$ and $M_iJ=JE_i$. The machine on $K$ consequently has the law $P$, with prediction vector $x$ at the state $x$. $\square$

The part of $\rho$ over distinct points is a symmetric jump flow with weight $|x-y|^{-2}$, possibly of infinite total mass. The part over the diagonal is a matrix-valued measure and describes a diffusion before the envelope is taken. For a finite jump flow (10) is [equation (7) of the resource study](../resource-tradeoffs/PROOF.md#4-the-least-mean-number-of-hidden-jumps). The envelope replaces its removal of flow through places of zero occupancy.

## 4. Certificates, computation and approximate records

*Proof of Theorem 3.* If $\mu\in\mathcal M$, integrating the bracket in (4) gives at least $\int g\,d\mu$. This proves one inequality. The bracket is affine in $\mu$ after integration and affine in $(H,f)$, which ranges over a convex cone. The probabilities on $K$ are compact. Sion's minimax theorem therefore exchanges the infimum over $(H,f)$ with the supremum over $\mu$. For fixed $\mu$ the infimum is $\int g\,d\mu$ if (3) holds and $-\infty$ otherwise. Theorem 2 gives (4). For $g=0$ and $\mathcal M=\varnothing$ the value is $-\infty$, which supplies the strict certificate. Conversely such a certificate contradicts (3).

For computation, let a competitor in (4) have value below $\gamma$. Adding a small multiple of the identity to $f$ preserves this and makes $\omega\cdot Df(x)\omega\ge\varepsilon$ for unit $\omega$ tangent to a cube. It also makes $(f(x)-f(y))\cdot(x-y)$ strictly positive on products of different cubes. On a single convex cube monotonicity is equivalent to the derivative condition. All constraints are now strictly positive polynomials on compact sets given by finitely many polynomial inequalities, with quadratic bounds included in the description. Putinar's theorem represents each by sums of squares of some finite degree. Bounding the degree by $1,2,\ldots$ gives semidefinite programs with decreasing values converging to (4). $\square$

Applying (4) to $g$ and $-g$ gives an interval. A hidden average $\int g\,d\mu$ is the same in all machines exactly when both certificates close on the same number. Quadratic functions $g(x)=x^*Hx$ always have the value $\operatorname{tr}H$. The [variance forced in the foundations study](../foundations/PROOF.md#5-a-property-forced-under-equilibrium) is of this kind.

**Approximate records.** Let a stationary finite jump machine fit the grid of the resource study with total variation error $\xi$ and have hidden dissipation rate at most $s$. Put $\varepsilon=\xi+s\le1$. Let $z$ be the prediction vector supplied by its [Lemma 1](../resource-tradeoffs/PROOF.md#2-what-a-finite-grid-supplies), using the reversible companion on the same states with the same stationary law. If

$$
 g(x)\le\gamma+x^*Hx-\operatorname{tr}H+f(x)\cdot Qx\quad(x\in K)
$$

with $f$ continuous and monotone, then

$$
 \mathbb E\,g(z)\le\gamma+C\varepsilon^{1/4},\qquad
 \mathbb E\,g(z)\le\gamma+C\varepsilon\ \text{ if }f=0. \tag{12}
$$

The constant depends on the record, grid and certificate and is uniform over the machines, including their state counts and rates. *Proof.* Lemma 1 gives $\int xx^*d\mu=I+O(\varepsilon)$ and $\mathbb E[z(X_u)\mid X_0]=B(u)z(X_0)+O(\sqrt\varepsilon)$ in $L^2$. Apply the identity in (8) to the companion at time $u$. It gives $\int f\cdot Qx\,d\mu\le C(u+\sqrt\varepsilon/u)$. Take $u=\varepsilon^{1/4}$. $\square$

As $\varepsilon\to0$ all limit points of the laws of $z$ belong to $\mathcal M$. The moment identity and the pairs at each fixed $h$ pass to the limit by the same estimates. In particular a quantity with one value on $\mathcal M$ is approached uniformly by all good approximate machines.

## 5. Proof of Theorem 4

*From an atomic law to a factor.* Suppose $\mathcal M=\{\mu\}$ and $\mu$ has atoms $x_1,\ldots,x_r$ with masses $p_i$. Since $\sum p_ix_ix_i^*=I$ in dimension $r$, the vectors $v_i=\sqrt{p_i}x_i$ are orthonormal, so $p_i=|x_i|^{-2}$. In every machine $J(\sqrt{p_i}\,v_i)=p_i\langle z,x_i\rangle$ equals one on $z=x_i$ and zero on the other atoms. It is the indicator of $\{z=x_i\}$. Therefore

$$
 P_t1_{\{z=x_i\}}=J e^{tQ}(\sqrt{p_i}v_i)=\sum_jp_i\langle x_j,e^{tQ}x_i\rangle1_{\{z=x_j\}} .
$$

Thus $z$ is a Markov factor with the stated rates. Each $x_i$ lies in one letter cube, so letters are preserved.

*From a factor to an atomic law.* Let a chain with $r$ states be a letter-preserving factor $\phi$ of every machine. Iterating the factor identity through letters and waits shows $h_w=\widehat h_w\circ\phi$, where $\widehat h_w$ is the prediction in the chain. Hence $z$ is a fixed function of $\phi$, and its law is the same in all machines. It has at most $r$ atoms. The identity $\int xx^*d\mu=I$ requires at least $r$.

*Certificates.* If item 2 holds, apply (4) to $g=\operatorname{dist}(\cdot,Z)$, whose maximum over $\mathcal M$ is zero. Conversely (5) shows that every $\mu\in\mathcal M$ is supported on $Z$. The identity $\int xx^*d\mu=I$ requires the $r$ points to be a basis with every mass positive. Since the matrices $xx^*$ are then linearly independent, the masses are unique.

Any machine with $n$ states has at most $n$ prediction vectors and needs $r$ of them to span, so $n\ge r$. The chain on $Z$ attains $r$. $\square$

### Two sufficient tests

Let the record come from a chain whose $r$ states have independent predictions, so $V$ is the space of all functions on its states. Write $1_i$ for the indicator of state $i$ and $\theta_i(z)=J1_i$. In every machine $\sum\theta_i=1$, separately in each letter, and

$$
 \mathbb E\,\theta_i=p_i,\qquad \mathbb E\,\theta_i\theta_j=p_i\,1_{\{i=j\}}. \tag{13}
$$

The $\theta_i$ can be negative, because $J$ need not preserve positivity.

- **One-sided test.** If every $1_i$ is a limit of nonnegative combinations of word predictions, then $\theta_i\ge0$. The sum of the $\theta_i$ is one, so $\theta_i^2\le\theta_i$. Equation (13) makes this an equality almost surely. The chain is forced. The [finite-motion study](../finite-motion/PROOF.md#1-a-positive-operation-for-each-waiting-state) constructs such limits.
- **Two-sided test.** Let $\Theta$ be the closed set of coordinate vectors for which every word prediction is nonnegative. If symmetric numbers $c_{ij}$ make $\sum_{i<j}c_{ij}\theta_i\theta_j$ positive on $\Theta$ away from its coordinate vertices, summing over pairs with the same letter, then the chain is forced. The expectation of this sum is zero by (13). This uses the same prediction for the past and for the future.

The one-sided test makes $\Theta$ a union of simplices, on which every positive $c_{ij}$ works for the second. Section 7 gives a chain passing only the second.

## 6. Proof of Theorem 5

Let the red masses be $m_1,m_2$, the rates into blue $s_1<s_2$ and the stationary flow between the red states $k\ge0$. Put $D=s_2-s_1$. Irreducibility gives $s_1>0$ if $k=0$.

*Conditions for more red states.* Take red states with masses $w_j$ and rates $t_j$ into the single blue state, and symmetric flows among them. Map the functions red, blue and rate-into-blue of the original chain to the corresponding functions. On the original red states the generator applied to the rate function is an affine function $\ell(s)$ of the rate. The part due to motion inside red is

$$
 d(s)=\ell(s)+s^2,\qquad d(s_1)=kD/m_1,\quad d(s_2)=-kD/m_2 .
$$

The three functions are a basis. The map preserves the law if the new red states have the same total mass, first moment and second moment of the rate, and the same drift function $d$. The condition at blue follows from the first and second moments. For three red states in increasing order the flows between neighbors must be

$$
 F_{12}=\frac{w_1d(t_1)}{t_2-t_1},\qquad F_{23}=-\frac{w_3d(t_3)}{t_3-t_2}. \tag{14}
$$

The total drift is $\int\ell+\int s^2=0$, the same as in the original chain, so the balance at the middle state is automatic.

*Case $k>0$.* For small $\delta>0$ use rates $s_1+\delta^2,\ s_2-\delta,\ s_2+\delta$. The three moment equations determine the masses. By interpolation they have the signs of

$$
 m_1(D^2-\delta^2)-m_2\delta^2,\qquad
 m_2\delta(D-\delta^2)-m_1\delta^2(D+\delta),\qquad
 m_1\delta^2(D-\delta)+m_2\delta(D-\delta^2),
$$

all positive for small $\delta$. By continuity $d>0$ at the first rate and $d<0$ at the last, so the flows (14) are positive.

*Case $k=0$.* Now $d(s)=(s-s_1)(s-s_2)$. Use rates $s_1-a,s_1+a,s_2$ with $0<a<\min(s_1,D)$ small. The total drift requires $w_1:w_2=(D-a):(D+a)$. The mean then gives $w_1+w_2=m_1D^2/(D^2-a^2)$, which is smaller than $m_1+m_2$ for small $a$. The first flow is positive and the second is zero.

In both cases there is an equilibrium machine with three different red prediction vectors, one for each rate. Together with blue, its law of $z$ has four atoms. Here $r=3$, so Theorem 4 excludes a forced three-state chain.

*Four states.* Take the [finite-motion theorem](../finite-motion/PROOF.md#theorem-and-construction) with two red states joined in both directions, a common rate into two private blue states and different return rates. This four-state chain is irreducible and is a factor of every equilibrium machine with its color law. $\square$

For the reference lamp of the foundations study, $m_1=m_2=1/3$, $(s_1,s_2)=(2,4)$, $k=1$ and $d(s)=s^2-12s+26$. Red rates $1,3,5$ with masses $1/12,1/2,1/12$ and neighboring flows $5/8,3/8$ give the same law.

**A diffusing copy.** The same lamp law also has a machine in which the red rate moves continuously. In red use a coordinate $x\in(-2,2)$ with total mass $2/3$ and density proportional to $\rho(x)=\sqrt{4-x^2}$. Enter blue at rate $3+x$. While red, let $x$ have generator

$$
 \frac1\rho\frac{d}{dx}\Big(\rho\,a\,\frac{d}{dx}\Big),\qquad a(x)=\tfrac14(4-x^2)(8-x). \tag{15}
$$

From blue, return at total rate $6$ with density proportional to $(3+x)\rho(x)$. The semicircle law has mean zero and variance one, matching the mean $3$ and variance $1$ of the red rate. Since $(\rho a)'/\rho=x^2-6x-1=d(3+x)$, the drift also matches. The flux $\rho a$ vanishes at both ends. The form $\int a\rho\,|u'|^2$ on red plus the bounded symmetric jump form is a Dirichlet form, and (15) is its generator on polynomials. Within red no jump of the hidden rate occurs. Hence this color law does not force the hidden rate to jump between values during red.

## 7. What each condition contributes

**A forced chain outside the one-sided test.** Put seven sites on a line with rate one across every edge in both directions. Read the letters

$$
 a,\ \mathrm{room},\ b,\ \mathrm{room},\ c,\ \mathrm{room},\ d .
$$

The stationary law is uniform and the seven predictions are independent. From a room site the total exit rate is two, there is no motion between room sites, and each of $a,b,c,d$ is one site. Conditioning on the first exit shows that every word prediction restricted to the room is a nonnegative combination of the four exit rates

$$
 a=(1,0,0),\quad b=(1,1,0),\quad c=(0,1,1),\quad d=(0,0,1).
$$

A combination positive at the middle site is also positive at a neighbor, so its indicator is not a limit of such combinations. In any equilibrium machine let $a,b,c,d$ now denote the images of these functions. They are nonnegative with $a+c=b+d=1$ in the room. The record never passes through the room directly from $a$ to $c$, from $a$ to $d$ or from $b$ to $d$. These probabilities are, up to positive factors, the expectations of $ac,ad,bd$, which therefore vanish almost surely. Hence all four are zero or one, and the only possibilities are

$$
 (a,b,c,d)=(1,1,0,0),\ (0,1,1,0),\ (0,0,1,1).
$$

The law of $z$ is supported on seven points in dimension seven. Theorem 4 forces the whole chain. In the coordinates $\theta_1,\theta_2,\theta_3$ of the sites in their order, $ac+ad+bd=\theta_1\theta_2+3\theta_1\theta_3+\theta_2\theta_3$. This is a two-sided test in the sense of Section 5.

**The monotone inequality does not follow from second moments.** Let a room have three states with symmetric rates $1$ between states $1,2$ and $2$ between states $2,3$. Each room state leaves at total rate two, to site $a$ at rates $3/2,1,1$ and to site $b$ at rates $1/2,1,1$. All five states have mass $1/5$ and all flows are symmetric. The predictions have dimension five. Replace the room functions by their images under

$$
 O_1=\frac17\begin{pmatrix}6&-2&3\\3&6&-2\\-2&3&6\end{pmatrix},\qquad
 O_2=\frac17\begin{pmatrix}6&3&-2\\-2&6&3\\3&-2&6\end{pmatrix}.
$$

Both are orthogonal and fix constants. Every word prediction on the room has ratio of maximum to minimum at most three, since the exit rates do, motion in the room averages, and the total exit rate is constant. Thus both turns keep all word predictions nonnegative, and both give five prediction vectors with $\int xx^*d\mu=I$. A law with five atoms determines the rates of its chain by Theorem 4's calculation. The room rates between pairs $12,13,23$ are

$$
 \tfrac1{49}(104,10,33)\ \text{ for }O_1,\qquad \tfrac1{49}(-6,65,88)\ \text{ for }O_2 .
$$

The first is another equilibrium machine with the same record. The second has a negative rate, so its law is outside $\mathcal M$. By Theorem 2 a monotone field detects it, although every one-sided positivity condition and every second moment agrees.

## 8. Relation to prior work

[Heller](https://doi.org/10.1214/aoms/1177700000) characterized finite hidden Markov realizations of a stationary law through invariant polyhedral cones. [Vidyasagar's survey](https://personal.utdallas.edu/~m.vidyasagar/Research/HMM-paper.pdf) describes this line. A finite realization corresponds there to finitely many generators of a cone. Equilibrium identifies past and future predictions, and Theorem 1 replaces the cone by a probability with prescribed second moments and exchangeable pairs. It places no bound on the hidden space. [Arveson](https://www.isibang.ac.in/~soumyashant/misc/collected-works-of-arveson/1980s/1986_Markov_operators_and_OS-positive_processes.pdf#page=60) gave reflection-positive laws with no symmetric Markov realization. For those laws $\mathcal M(P)$ is empty.

[Cavalletti and Westdickenberg, Theorem 2.1](https://arxiv.org/abs/1305.2692) represent functionals that are nonnegative on monotone maps of $\mathbb R^d$ by measures with values in positive semidefinite matrices. Their theorem covers the separation step for a single convex letter block. Equation (10) keeps jumps between separate blocks. The additional step (11) turns the representation into a reversible process for the prescribed stationary law.

Dirichlet forms on images of a space under finitely many functions are classical, as in Bouleau and Hirsch, *Dirichlet Forms and Analysis on Wiener Space* (1991). Compactness of $\Gamma$-limits and their quadratic structure are in Dal Maso, *An Introduction to Γ-Convergence* (1993), Chapters 8 and 11. The correspondence between Dirichlet forms and symmetric Markov semigroups is in Fukushima, Oshima and Takeda, *Dirichlet Forms and Symmetric Markov Processes* (2011), Chapter 1. The certificates use [Putinar's theorem](https://doi.org/10.1512/iumj.1993.42.42045).

[Petkov, Theorem 3.1](https://hexagonmath.org/pdf/2611.00658v1#page=3) constructs an equilibrium realization of minimum size when the rank is at most the number of letters plus one, and [Chen, Theorem 2](https://github.com/Yuteng-Chen/openrsi-physics-solutions/blob/df20d0bc5238e96afb2a99517884f1068d9b7dab/PC-90064/proof.md) relates its existence to vanishing cost when every letter block has dimension at most two. [Kuang](https://github.com/fykuang02/PC-90064/blob/e83ee16f0572f6a0c8faa8e602e8c9d3884b89c5/README.md) constructs larger ones under a factorization condition. [Aznagulov](https://arxiv.org/abs/2609.14623) characterizes equilibrium realizability with a bounded state count by vanishing entropy cost. These results ask for one machine, or its cost. The three-state records of Theorem 5 belong to both classes. They have a minimum-size equilibrium machine, and it is never a factor of all the others.

## 9. Scope and open cases

Theorems 2–5 assume a finite prediction dimension. Theorem 1 covers infinite dimension through pairs at short times. All results require reversal to leave hidden states in place. If reversal may exchange states, (1) becomes an indefinite pairing, and the [six-state example](../foundations/PROOF.md#if-reversal-may-exchange-states) changes even the second moment of a prediction. The certificates in (5) may need unbounded degree as $\varepsilon\to0$. No finite procedure is given here that decides from rational data whether $\mathcal M$ is a single law. For two letters, consider irreducible chains whose states have independent predictions. A two-state chain is its own record and is forced trivially, no three-state chain is forced, and some four-state chain is. The corresponding sizes for more letters are not determined here.

A counterexample to any of the following would refute the corresponding result: a law of prediction vectors from an equilibrium machine violating (3), a law satisfying (3) without a machine, a three-state lamp in the class of Theorem 5 whose chain is a factor of every equilibrium machine, or an equilibrium machine for the seven-site record without the seven-site chain as a factor.
